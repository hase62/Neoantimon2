# Merge verified Core pages and already loaded extension groups in the same
# radix order as the full export. The first record keeps all non-link fields.
external_merged_candidate_pages <- function(store, added, include_core = FALSE) {
  ids <- vapply(added, `[[`, "", "candidate_id")
  groups <- split(seq_along(ids), ids)
  keys <- sort(names(groups), method = "radix")
  if (is.null(keys)) keys <- character()
  maximum <- with_peptide_store(store, function(db)
    DBI::dbGetQuery(db, "SELECT max(length(payload)) AS bytes FROM candidates")$bytes)
  core <- peptide_candidate_pages(store, external_export_page_size(maximum, store$index$batch))
  function(consume) {
    first <- 1L
    emit_page <- function(rows, page_ids, last) {
      if (include_core) original <- rows
      extra <- if (last >= first) keys[seq.int(first, last)] else character()
      remaining <- setdiff(extra, page_ids)
      append <- lapply(remaining, function(id) external_merge_candidate(added[groups[[id]]]))
      for (i in seq_along(rows)) rows[[i]] <- external_merge_candidate(
        c(rows[i], added[groups[[page_ids[[i]]]]]))
      first <<- last + 1L
      all_ids <- c(page_ids, remaining)
      combined <- c(rows, external_plain_peptides(append))
      if (length(combined)) {
        page <- combined[order(all_ids, method = "radix")]
        if (include_core) consume(page, original) else consume(page)
      }
    }
    merge_page <- function(rows, page_ids, last) {
      while (last - first + 1L > 256L) {
        end <- first + 255L
        key <- keys[[end]]
        # Both input ranges are ordered; a shared ID belongs to this page.
        cut <- match(key, sort(c(page_ids, key), method = "radix"))
        cut <- cut - as.integer(!key %in% page_ids)
        emit_page(rows[seq_len(cut)], page_ids[seq_len(cut)], end)
        keep <- seq_along(rows) > cut
        rows <- rows[keep]
        page_ids <- page_ids[keep]
      }
      emit_page(rows, page_ids, last)
    }
    core(function(rows) {
      page_ids <- vapply(rows, `[[`, "", "candidate_id")
      key <- tail(page_ids, 1L)
      # Search the sorted remainder by byte order, independent of LC_COLLATE.
      lo <- first
      hi <- length(keys)
      while (lo <= hi) {
        mid <- lo + (hi - lo) %/% 2L
        if (order(c(keys[[mid]], key), method = "radix")[[1L]] == 1L) lo <- mid + 1L
        else hi <- mid - 1L
      }
      merge_page(external_plain_peptides(rows), page_ids, hi)
    })
    while (first <= length(keys)) merge_page(list(), character(), min(first + 255L, length(keys)))
    invisible(NULL)
  }
}

external_query_fields <- function()
  c("peptide_sequence", "mhc_key", "hla_class", "hla_alpha", "hla_beta", "hla_allele")

external_query_eligible <- function(key) {
  p <- peptide_presenters(key)
  length(p) == 1L && p[[1L]]$status == "RESOLVED" && identical(p[[1L]]$mhc_key, key)
}

# A per-export inventory preserves the same first Candidate and exact
# sequence/presenter identity while avoiding a global Candidate/query graph.
external_indexed_candidate_plan <- function(visit, project_batch, directory, project, peptide_fragment) {
  database <- tempfile(".query-inventory-", tmpdir = directory)
  db <- DBI::dbConnect(RSQLite::SQLite(), database)
  on.exit({ DBI::dbDisconnect(db); unlink(database) }, add = TRUE)
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  # A failed private index is discarded and rebuilt from verified inputs.
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbExecute(db, "CREATE TABLE sequences (seq TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "CREATE TABLE queries (id TEXT PRIMARY KEY, payload BLOB) WITHOUT ROWID")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "CREATE TEMP TABLE query_page (id TEXT, payload BLOB)")
  required <- c("candidate_id", "sample_id", "peptide_sequence", "mhc_key", "hla_class", "origin_ids")
  raw_fields <- fields <- required
  provisional <- list()
  raw_bytes <- bytes <- count <- 0
  unsupported <- 0L
  presenters <- new.env(hash = TRUE, parent = emptyenv())
  inline_limit <- if (is.null(peptide_fragment)) 64 * 1024^2 else 8 * 1024^2
  has_legacy_fragment <- !is.null(peptide_fragment) && !identical(project_batch, identity)

  path <- function(name) file.path(directory, name)
  produce_coverage <- function(emit) visit(function(rows) {
    seqs <- vapply(rows, `[[`, "", "peptide_sequence")
    keys <- vapply(rows, `[[`, "", "mhc_key")
    eligible <- vapply(keys, function(key) {
      known <- presenters[[key]]
      if (is.null(known)) {
        known <- external_query_eligible(key)
        presenters[[key]] <- known
      }
      known
    }, TRUE, USE.NAMES = FALSE)
    DBI::dbExecute(db, "INSERT OR IGNORE INTO sequences VALUES (?)", params = list(unique(seqs)))
    if (any(eligible)) {
      ids <- paste(seqs[eligible], keys[eligible], sep = "\037")
      items <- lapply(rows[eligible], function(c) c[external_query_fields()])
      DBI::dbAppendTable(db, "query_page", data.frame(id = ids, payload = peptide_store_blobs(items)))
      DBI::dbExecute(db, "INSERT OR IGNORE INTO queries SELECT id, payload FROM query_page ORDER BY rowid")
      DBI::dbExecute(db, "DELETE FROM query_page")
    }
    emit(Map(function(c, ok) list(candidate_id = c$candidate_id,
      pmhc_query_status = if (ok) "ELIGIBLE" else "UNSUPPORTED_PRESENTER"), rows, eligible))
    raw_fields <<- external_fields(rows, raw_fields)
    raw_bytes <<- raw_bytes + external_array_payload_bytes(rows)
    count <<- count + length(rows)
    # When the existing large-envelope branch is selected, it derives the
    # header from the raw fields plus the two Evidence columns. An additional
    # display projection during inventory cannot change that contract.
    if (!has_legacy_fragment || !is.null(provisional)) {
      projected <- project_batch(rows)
      fields <<- external_fields(projected, fields)
      bytes <<- bytes + external_array_payload_bytes(projected)
      if (!is.null(provisional))
        provisional <<- if (bytes > inline_limit && count > 16L) NULL else c(provisional, projected)
    }
    unsupported <<- unsupported + sum(!eligible)
  })
  DBI::dbWithTransaction(db, external_write_tsv_visit(produce_coverage,
    c("candidate_id", "pmhc_query_status"), path("query_coverage.tsv"), project))
  external_write_tsv_visit(function(emit) peptide_store_rows(db, "sequences", "seq",
    function(page) { emit(lapply(page$seq, function(seq) list(peptide_sequence = seq))); FALSE }, 4096L),
    "peptide_sequence", path("peptides.tsv"), project)
  external_write_tsv_visit(function(emit) peptide_store_rows(db, "queries", "id",
    function(page) { emit(peptide_store_decode(page$payload)); FALSE }, 4096L),
    external_query_fields(), path("pmhc_queries.tsv"), project)

  legacy_fragment <- has_legacy_fragment && is.null(provisional)
  candidate_visitor <- function(emit) visit(function(rows) emit(project_batch(rows)))
  if (legacy_fragment) fields <- sort(unique(c(raw_fields, "tumor_vaf", "dna_vaf_display")), method = "radix")
  if (is.null(provisional))
    external_write_tsv_visit(candidate_visitor, fields, path("candidates.tsv"), project)
  else external_write_tsv(provisional, fields, path("candidates.tsv"), project)

  # Include the list slots when planning legacy envelope sizes. For large
  # arrays the record payload alone already proves the old threshold.
  payload <- if (legacy_fragment) raw_bytes else bytes
  charge <- external_record_charge(payload, count)
  fragment <- if (is.null(provisional)) function(emit, encode, leaf_bytes)
    json_write_array_batches(candidate_visitor, emit, encode, leaf_bytes)
  list(rows = provisional, fragment = fragment, charge = charge, unsupported = unsupported)
}

external_indexed_candidate_links <- function(candidates, view) {
  function(visit) with_peptide_store(view$store, function(db) {
    emit <- function(rows) {
      ids <- unique(vapply(rows, `[[`, "", "origin_id"))
      ids <- setdiff(ids, names(view$added))
      found <- character()
      for (start in seq_len(ceiling(length(ids) / 256L))) {
        first <- (start - 1L) * 256L + 1L
        part <- ids[seq.int(first, min(first + 255L, length(ids)))]
        marks <- paste(rep("?", length(part)), collapse = ",")
        found <- c(found, DBI::dbGetQuery(db, paste0("SELECT id FROM origins WHERE id IN (", marks, ")"),
          params = as.list(part))$id)
      }
      missing <- setdiff(ids, found)
      if (length(missing)) {
        row <- rows[[match(missing[[1L]], vapply(rows, `[[`, "", "origin_id"))]]
        external_error("MISSING_ORIGIN", paste(row$candidate_id, row$origin_id))
      }
      visit(rows)
    }
    external_candidate_link_pages(candidates)(emit)
  })
}
