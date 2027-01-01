# Experimental private Source candidate staging. Candidates and their Origin
# links are separate: this object is not a public result or a checkpoint.
source_candidate_file <- function() "intermediate/source_candidates.sqlite"

source_candidate_build <- function(project, origins, self_lookup, path) {
  if (!is.function(self_lookup)) stop("Source self lookup must be a function")
  link <- Sys.readlink(path)
  if (file.exists(path) || dir.exists(path) || (!is.na(link) && nzchar(link)))
    stop("Source candidate staging path already exists")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  DBI::dbExecute(db, paste("CREATE TABLE candidates (ordinal INTEGER PRIMARY KEY,",
    "id TEXT NOT NULL, payload BLOB NOT NULL)"))
  DBI::dbExecute(db, paste("CREATE TABLE links (ordinal INTEGER NOT NULL,",
    "origin_id TEXT NOT NULL, PRIMARY KEY (ordinal, origin_id)) WITHOUT ROWID"))
  DBI::dbExecute(db, "CREATE TEMP TABLE group_ids (id TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "CREATE TEMP TABLE group_genes (gene TEXT PRIMARY KEY) WITHOUT ROWID")
  policy <- peptide_policy(project$config$peptides)
  registry <- lapply(project$hla, function(x) Filter(function(p) p$status == "RESOLVED",
    peptide_presenters(x)))
  group <- NULL
  candidate_count <- link_count <- 0
  source_record_visit_groups(origins, function(key, rows, peptides, ordinals, first, last) {
    if (first) {
      if (!is.null(group)) stop("Source candidate group order mismatch")
      row <- rows[[1L]]
      binding <- peptide_binding(project, row$sample_id)
      presenters <- registry[[binding$presenter_subject_id]]
      presenters <- Filter(function(p) row$peptide_length %in%
        peptide_class_lengths(policy, p$hla_class), presenters)
      group <<- list(key = key, first = row, presenters = presenters, count = 0)
    }
    if (is.null(group) || !identical(group$key, key)) stop("Source candidate group order mismatch")
    if (length(group$presenters)) {
      ids <- vapply(rows, `[[`, "", "origin_id")
      genes <- as.character(unlist(lapply(rows, `[[`, "gene_symbol"), use.names = FALSE))
      genes <- unique(genes[!is.na(genes)])
      DBI::dbWithTransaction(db, {
        DBI::dbAppendTable(db, "group_ids", data.frame(id = ids))
        if (length(genes)) {
          DBI::dbExecute(db, "CREATE TEMP TABLE IF NOT EXISTS incoming_genes (gene TEXT NOT NULL)")
          DBI::dbAppendTable(db, "incoming_genes", data.frame(gene = genes))
          DBI::dbExecute(db, "INSERT OR IGNORE INTO group_genes SELECT gene FROM incoming_genes")
          DBI::dbExecute(db, "DELETE FROM incoming_genes")
        }
      })
      group$count <<- group$count + length(ids)
    }
    if (!last) return(invisible(NULL))
    if (length(group$presenters)) {
      self <- self_lookup(group$first$ligand_sequence)
      prepared <- peptide_candidate_group(list(group$first), self, peptide_contract())
      prepared$origin_ids <- list()
      prepared$gene_symbols <- as.list(DBI::dbGetQuery(db,
        "SELECT gene FROM group_genes ORDER BY gene")$gene)
      for (presenter in group$presenters) {
        candidate <- peptide_candidate(list(group$first), presenter, project, self,
          prepared = prepared)
        candidate$n_origins <- as.integer(group$count)
        candidate$not_evaluated_codes <- list("NOT_APPLICABLE")
        candidate_count <<- candidate_count + 1
        DBI::dbWithTransaction(db, {
          DBI::dbAppendTable(db, "candidates", data.frame(ordinal = candidate_count,
            id = candidate$candidate_id, payload = I(list(serialize(candidate, NULL, version = 3L)))))
          DBI::dbExecute(db, "INSERT INTO links SELECT ?, id FROM group_ids", params = list(candidate_count))
        })
        link_count <<- link_count + group$count
      }
      DBI::dbExecute(db, "DELETE FROM group_ids")
      DBI::dbExecute(db, "DELETE FROM group_genes")
    }
    group <<- NULL
    invisible(NULL)
  })
  if (!is.null(group)) stop("Incomplete Source candidate group")
  DBI::dbDisconnect(db)
  structure(list(version = 1L, count = candidate_count, links = link_count,
    checksum = external_sha(path), path = path), class = "neo_source_candidate_staging")
}

source_candidate_with <- function(store, code) {
  if (!inherits(store, "neo_source_candidate_staging") || !identical(store$version, 1L) ||
      !is.function(code) || !file.exists(store$path) ||
      !identical(external_sha(store$path), store$checksum))
    stop("Source candidate staging checksum or inventory mismatch")
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  code(db)
}

# Origin IDs are intentionally absent from these internal candidate pages.
# Consumers must visit links separately, not treat these as public results.
source_candidate_visit <- function(db, visit, batch = 128L) {
  if (!is.function(visit) || !is.numeric(batch) || length(batch) != 1L ||
      !is.finite(batch) || batch != floor(batch) || batch < 1L || batch > 256L)
    stop("Invalid Source candidate visitor")
  cursor <- 0
  count <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT ordinal, id, payload FROM candidates",
      "WHERE ordinal > ? ORDER BY ordinal LIMIT ?"), params = list(cursor, as.integer(batch)))
    if (!nrow(page)) break
    rows <- lapply(as.list(page$payload), unserialize)
    if (!identical(vapply(rows, `[[`, "", "candidate_id"), page$id) ||
        any(vapply(rows, function(row) length(row$origin_ids) != 0L, TRUE)))
      stop("Source candidate index mismatch")
    visit(rows, page$ordinal)
    cursor <- page$ordinal[[nrow(page)]]
    count <- count + nrow(page)
  }
  invisible(count)
}

source_candidate_visit_links <- function(db, ordinal, expected, visit, batch = 256L, candidate_id = NULL) {
  valid_count <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= 0 && x == floor(x)
  if (!valid_count(ordinal) || ordinal < 1 || !valid_count(expected) ||
      !is.function(visit) || !valid_count(batch) || batch < 1 || batch > 256)
    stop("Invalid Source candidate link visitor")
  candidate <- DBI::dbGetQuery(db, "SELECT id, payload FROM candidates WHERE ordinal = ?",
    params = list(ordinal))
  if (nrow(candidate) != 1L) stop("Source candidate is missing")
  row <- unserialize(candidate$payload[[1L]])
  if (!identical(row$candidate_id, candidate$id[[1L]]) ||
      (!is.null(candidate_id) && !identical(row$candidate_id, candidate_id)) ||
      !valid_count(row$n_origins) || row$n_origins != expected || length(row$origin_ids) != 0L)
    stop("Source candidate linkage mismatch")
  cursor <- NULL
  count <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT origin_id FROM links WHERE ordinal = ?",
      if (!is.null(cursor)) "AND origin_id > ?" else "",
      "ORDER BY origin_id LIMIT ?"), params = c(list(ordinal),
        if (!is.null(cursor)) list(cursor) else list(), list(as.integer(batch))))
    if (!nrow(page)) break
    visit(page$origin_id)
    cursor <- page$origin_id[[nrow(page)]]
    count <- count + nrow(page)
  }
  if (count != expected) stop("Source candidate linkage mismatch")
  invisible(count)
}

# The callbacks are valid only within code(), while the verified connection is
# open. This prevents persisted closures from masquerading as checkpoints.
source_candidate_provider <- function(store, origins, code) {
  if (!is.function(code)) stop("Source Candidate provider requires a callback")
  source_candidate_validate(store, origins)
  source_candidate_with(store, function(db) {
    pages <- function(visit) source_candidate_visit(db, function(rows, ordinals) {
      for (i in seq_along(rows)) {
        attr(rows[[i]], "neo_linked_origins") <- TRUE
        attr(rows[[i]], "neo_link_ordinal") <- ordinals[[i]]
      }
      visit(rows)
    })
    links <- function(candidate, visit) source_candidate_visit_links(db,
      attr(candidate, "neo_link_ordinal"), candidate$n_origins, visit,
      candidate_id = candidate$candidate_id)
    lookup <- function(ids) {
      rows <- source_record_get(origins, ids)$origins
      stats::setNames(rows, ids)
    }
    code(list(candidates = pages, candidate_links = links, origins = lookup))
  })
}

# Check every relation against the separately verified Source Origin store.
# Neither the candidate set nor any Origin group is expanded in full.
source_candidate_validate <- function(store, origins) {
  if (!inherits(origins, "neo_source_record_store") || is.null(origins$path) ||
      !file.exists(origins$path) || !identical(external_sha(origins$path), origins$checksum))
    stop("Source Origin store checksum mismatch")
  source_candidate_with(store, function(db) {
    origin_db <- DBI::dbConnect(RSQLite::SQLite(), origins$path, flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(origin_db))
    DBI::dbExecute(origin_db, "PRAGMA cache_size=-8192")
    totals <- DBI::dbGetQuery(db, paste("SELECT",
      "(SELECT COUNT(*) FROM candidates) AS candidates,",
      "(SELECT COUNT(*) FROM links) AS links,",
      "(SELECT COUNT(*) FROM links l LEFT JOIN candidates c ON c.ordinal = l.ordinal",
      "WHERE c.ordinal IS NULL) AS orphan_links"))
    if (totals$candidates[[1L]] != store$count || totals$links[[1L]] != store$links ||
        totals$orphan_links[[1L]] != 0) stop("Source candidate inventory mismatch")
    if (nrow(DBI::dbGetQuery(db, paste("SELECT id FROM candidates GROUP BY id",
        "HAVING COUNT(*) > 1 LIMIT 1")))) stop("Duplicate source candidate identity")
    contract <- peptide_contract()
    definition <- contract$tables$neoantigen_results
    origin_field <- Filter(function(f) identical(f$name, "origin_ids"), definition$fields)[[1L]]
    seen <- links <- 0
    source_candidate_visit(db, function(rows, ordinals) {
      for (i in seq_along(rows)) {
        candidate <- rows[[i]]
        validate_record(candidate, definition, contract, "source candidate")
        if (!identical(candidate$final_grade, "NOT_GRADED")) stop("Invalid source candidate grade")
        previous <- NULL
        source_candidate_visit_links(db, ordinals[[i]], candidate$n_origins, function(ids) {
          validate_value(as.list(ids), origin_field, contract, "source candidate.origin_ids")
          boundary <- c(previous, ids[[1L]])
          if (!identical(boundary, sort(boundary, method = "radix")))
            stop("Source candidate Origin links are not sorted")
          previous <<- ids[[length(ids)]]
          marks <- paste(rep("?", length(ids)), collapse = ",")
          found <- DBI::dbGetQuery(origin_db, paste0(
            "SELECT id, grp, ordinal, origin, peptide FROM origins WHERE id IN (", marks, ")"),
            params = as.list(ids))
          if (nrow(found) != length(ids) || !setequal(found$id, ids))
            stop("Source candidate references a missing Origin")
          source_record_decode(found, origins$emitted)
          if (any(found$grp != candidate$sample_peptide_id))
            stop("Source candidate/Origin group mismatch")
          links <<- links + length(ids)
        })
        seen <<- seen + 1
      }
    })
    if (seen != store$count || links != store$links) stop("Source candidate inventory mismatch")
    invisible(TRUE)
  })
}

# This explicit materializer is for comparisons and full-object R APIs only.
# The ordinary CLI must consume candidates and links separately once integrated.
source_candidate_materialize <- function(store) {
  if (!inherits(store, "neo_source_candidate_staging") ||
      !identical(external_sha(store$path), store$checksum)) stop("Source candidate staging checksum mismatch")
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  page <- DBI::dbGetQuery(db, "SELECT ordinal, id, payload FROM candidates ORDER BY ordinal")
  if (nrow(page) != store$count) stop("Source candidate count mismatch")
  rows <- lapply(as.list(page$payload), unserialize)
  seen_links <- 0
  for (i in seq_along(rows)) {
    ids <- DBI::dbGetQuery(db, "SELECT origin_id FROM links WHERE ordinal = ? ORDER BY origin_id",
      params = list(page$ordinal[[i]]))$origin_id
    if (!identical(rows[[i]]$candidate_id, page$id[[i]]) || length(ids) != rows[[i]]$n_origins)
      stop("Source candidate linkage mismatch")
    rows[[i]]$origin_ids <- as.list(ids)
    seen_links <- seen_links + length(ids)
  }
  if (seen_links != store$links) stop("Source candidate link count mismatch")
  rows
}
