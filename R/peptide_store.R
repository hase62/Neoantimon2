# SQLite owns ordering and identity; XDR blobs retain the existing R record
# contract. Each published database is immutable and bound by its checkpoint.
peptide_store_rows <- function(db, table, key, visit, batch, columns = "*",
                               where = "1", params = list()) {
  sql <- paste("SELECT", columns, "FROM", table, "WHERE", where)
  cursor <- NULL
  count <- 0
  repeat {
    query <- paste(sql, if (!is.null(cursor)) paste("AND", key, "> ?") else "",
      "ORDER BY", key, "LIMIT ?")
    page <- DBI::dbGetQuery(db, query, params = c(params, cursor, list(batch)))
    n <- nrow(page)
    if (!n) break
    cursor <- list(page[[key]][[n]])
    count <- count + n
    if (isTRUE(visit(page)) || n < batch) break
  }
  count
}

peptide_store_blobs <- function(rows) I(lapply(rows, serialize, connection = NULL))
peptide_store_decode <- function(column) lapply(as.list(column), unserialize)

# SQLite may automatically roll a transaction back after a full-disk error.
# A second rollback must not replace the original diagnostic.
peptide_store_transaction <- function(db, code) {
  DBI::dbBegin(db)
  tryCatch({
    value <- force(code)
    DBI::dbCommit(db)
    value
  }, error = function(e) {
    try(DBI::dbRollback(db), silent = TRUE)
    stop(e)
  })
}

# dbAppendTable() uses a savepoint that can itself mask SQLITE_FULL when the
# engine has already rolled back. Bind the typed columns directly instead.
peptide_store_append <- function(db, table, rows) {
  if (!nrow(rows)) return(invisible(NULL))
  fields <- paste(DBI::dbQuoteIdentifier(db, names(rows)), collapse = ", ")
  markers <- paste(rep("?", length(rows)), collapse = ", ")
  statement <- DBI::dbSendStatement(db, paste("INSERT INTO", DBI::dbQuoteIdentifier(db, table),
    "(", fields, ") VALUES (", markers, ")"))
  tryCatch(DBI::dbBind(statement, unname(as.list(rows))),
    finally = try(DBI::dbClearResult(statement), silent = TRUE))
  invisible(NULL)
}

peptide_store_field <- function(field) switch(field,
  origins = list(table = "origins", key = "id", columns = "id, origin AS payload"),
  peptides = list(table = "origins", key = "id", columns = "id, peptide AS payload"),
  self_matches = list(table = "self", key = "seq", columns = "seq, payload"),
  statuses = list(table = "statuses", key = "ordinal", columns = "ordinal, payload"),
  candidates = list(table = "candidates", key = "id", columns = "id, payload"),
  predictor_inputs = list(table = "candidates", key = "id", columns = "id, payload"),
  stop("Unknown peptide record field: ", field))

peptide_store_page <- function(db, field, page) {
  rows <- peptide_store_decode(page$payload)
  if (field %in% c("candidates", "predictor_inputs") && length(rows)) {
    for (i in seq_along(rows)) {
      group <- attr(rows[[i]], "neo_peptide_link_group", exact = TRUE)
      if (is.null(group)) next
      candidate <- rows[[i]]
      if (!identical(group, candidate$sample_peptide_id) || length(candidate$origin_ids) ||
          length(candidate$phase_supporting_origin_ids) || length(candidate$phase_conditional_origin_ids) ||
          !is.numeric(candidate$n_origins) || length(candidate$n_origins) != 1L ||
          !is.finite(candidate$n_origins) || candidate$n_origins < 0 ||
          candidate$n_origins != floor(candidate$n_origins)) stop("Invalid linked Peptide Candidate")
      query <- DBI::dbSendQuery(db, paste("SELECT id, phase_flag FROM candidate_origin_links",
        "WHERE grp = ? ORDER BY id"), params = list(group))
      all_ids <- supporting <- conditional <- list()
      count <- 0
      tryCatch(repeat {
        part <- DBI::dbFetch(query, n = 256L)
        if (!nrow(part)) break
        if (anyNA(part$phase_flag) || any(!part$phase_flag %in% 0:2))
          stop("Invalid Candidate Origin phase flag")
        all_ids[[length(all_ids) + 1L]] <- part$id
        supporting[[length(supporting) + 1L]] <- part$id[part$phase_flag == 1L]
        conditional[[length(conditional) + 1L]] <- part$id[part$phase_flag == 2L]
        count <- count + nrow(part)
      }, finally = DBI::dbClearResult(query))
      if (count != candidate$n_origins) stop("Candidate Origin inventory mismatch")
      candidate$origin_ids <- as.list(unlist(all_ids, use.names = FALSE))
      candidate$phase_supporting_origin_ids <- as.list(unlist(supporting, use.names = FALSE))
      candidate$phase_conditional_origin_ids <- as.list(unlist(conditional, use.names = FALSE))
      attr(candidate, "neo_peptide_link_group") <- NULL
      rows[[i]] <- candidate
    }
  }
  if (field == "peptides" && length(rows)) {
    ids <- page$id
    marks <- paste(rep("?", length(ids)), collapse = ",")
    extras <- DBI::dbGetQuery(db, paste0("SELECT id, payload FROM occurrences WHERE id IN (",
      marks, ") ORDER BY id, ordinal"), params = as.list(ids))
    extra <- split(peptide_store_decode(extras$payload), extras$id)
    for (i in seq_along(rows)) {
      repeated <- extra[[ids[[i]]]]
      if (length(repeated)) {
        record <- rows[[i]]
        record$provenance_occurrences <- unlist(
          c(list(record$provenance_occurrences), repeated), recursive = FALSE)
        rows[[i]] <- record
      }
    }
  }
  if (field == "predictor_inputs") return(lapply(rows, function(candidate)
    peptide_request(candidate, list(peptide_version = candidate$schema_version))))
  if (field == "self_matches") stats::setNames(rows, page$seq) else rows
}

peptide_store_visit <- function(store, field, visit) {
  info <- peptide_store_field(field)
  with_peptide_store(store, function(db) peptide_store_rows(db, info$table, info$key,
    function(page) visit(peptide_store_page(db, field, page)), store$index$batch, info$columns))
}

# The indexed identity and grouping keys are also part of the typed payload.
# Verify their correspondence before using the index to prove relationships.
peptide_store_origins <- function(store, db, visit, group = NULL) {
  whole <- is.null(group)
  count <- peptide_store_rows(db, "origins", "id", function(page) {
    rows <- peptide_store_decode(page$origin)
    if (!identical(vapply(rows, `[[`, "", "origin_id"), page$id) ||
        !identical(vapply(rows, `[[`, "", "sample_peptide_id"), page$grp))
      stop("Peptide Origin index identity mismatch")
    visit(rows)
    FALSE
  }, store$index$batch, "id, grp, origin", if (whole) "1" else "grp = ?",
  if (whole) list() else list(group))
  if (whole && count != store$index$counts[["origins"]]) stop("Peptide Origin count mismatch")
  invisible(count)
}

peptide_candidate_pages <- function(store, batch = min(256L, store$index$batch)) {
  force(store)
  force(batch)
  function(visit) {
    count <- with_peptide_store(store, function(db)
      peptide_store_rows(db, "candidates", "id", function(page) {
        records <- peptide_store_page(db, "candidates", page)
        if (!identical(vapply(records, `[[`, "", "candidate_id"), page$id))
          stop("Peptide Candidate index identity mismatch")
        visit(records)
        FALSE
      }, batch))
    if (count != store$index$counts[["candidates"]]) stop("Peptide Candidate count mismatch")
    invisible(NULL)
  }
}

# Internal scope for consumers that can process a Candidate and its Origin
# links independently. Public full-object readers continue to materialize the
# exact legacy Candidate record through peptide_store_page().
peptide_linked_candidate_provider <- function(store, code) {
  if (!inherits(store, "neo_peptide_store") || !inherits(store$index, "neo_peptide_sqlite_v3") ||
      !is.function(code)) stop("A version 3 Peptide store and callback are required")
  with_peptide_store(store, function(db) {
    pages <- function(visit) {
      count <- peptide_store_rows(db, "candidates", "id", function(page) {
        rows <- peptide_store_decode(page$payload)
        if (!identical(vapply(rows, `[[`, "", "candidate_id"), page$id))
          stop("Peptide Candidate index identity mismatch")
        for (i in seq_along(rows)) {
          group <- attr(rows[[i]], "neo_peptide_link_group", exact = TRUE)
          if (is.null(group) || !identical(group, rows[[i]]$sample_peptide_id) ||
              length(rows[[i]]$origin_ids) || length(rows[[i]]$phase_supporting_origin_ids) ||
              length(rows[[i]]$phase_conditional_origin_ids)) stop("Invalid linked Peptide Candidate")
          attr(rows[[i]], "neo_linked_origins") <- TRUE
          attr(rows[[i]], "neo_link_count") <- rows[[i]]$n_origins
        }
        visit(rows)
        FALSE
      }, min(128L, store$index$batch), "id, payload")
      if (count != store$index$counts[["candidates"]]) stop("Peptide Candidate count mismatch")
      invisible(NULL)
    }
    links <- function(candidate, visit) {
      group <- attr(candidate, "neo_peptide_link_group", exact = TRUE)
      if (!is.function(visit) || is.null(group) || !identical(group, candidate$sample_peptide_id) ||
          !isTRUE(attr(candidate, "neo_linked_origins"))) stop("Invalid linked Peptide Candidate")
      row <- DBI::dbGetQuery(db, "SELECT payload FROM candidates WHERE id = ?",
        params = list(candidate$candidate_id))
      if (nrow(row) != 1L) stop("Peptide Candidate identity mismatch")
      recorded <- unserialize(row$payload[[1L]])
      if (!identical(recorded$candidate_id, candidate$candidate_id) ||
          !identical(attr(recorded, "neo_peptide_link_group", exact = TRUE), group) ||
          !identical(recorded$n_origins, candidate$n_origins)) stop("Peptide Candidate identity mismatch")
      cursor <- NULL
      seen <- 0
      repeat {
        part <- DBI::dbGetQuery(db, paste("SELECT id FROM candidate_origin_links WHERE grp = ?",
          if (!is.null(cursor)) "AND id > ?" else "", "ORDER BY id LIMIT 256"),
          params = c(list(group), if (!is.null(cursor)) list(cursor)))
        if (!nrow(part)) break
        visit(part$id)
        seen <- seen + nrow(part)
        cursor <- part$id[[nrow(part)]]
      }
      if (seen != predictor_candidate_link_count(candidate)) stop("Candidate Origin inventory mismatch")
      invisible(NULL)
    }
    origins <- function(ids) peptide_store_get(db, "origins", ids)
    code(list(candidates = pages, candidate_links = links, origins = origins))
  })
}

# Validate the typed relation before publishing the v3 checkpoint, without
# expanding any Candidate's entire Origin group. Its source is the original
# first-occurrence Origin row, just as for the legacy grouping algorithm.
peptide_validate_candidate_links <- function(db, tick = NULL) {
  DBI::dbExecute(db, "CREATE TEMP TABLE IF NOT EXISTS validated_candidate_groups (grp TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "DELETE FROM validated_candidate_groups")
  cursor <- NULL
  inspected <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT l.grp, l.id, l.phase_flag, o.grp AS origin_grp,",
      "o.origin FROM candidate_origin_links l LEFT JOIN origins o ON o.id = l.id",
      if (length(cursor)) "WHERE (l.grp, l.id) > (?, ?)" else "",
      "ORDER BY l.grp, l.id LIMIT 256"), params = cursor)
    if (!nrow(page)) break
    if (anyNA(page$origin_grp) || !identical(page$grp, page$origin_grp))
      stop("Peptide Candidate link points to the wrong Origin group")
    records <- peptide_store_decode(page$origin)
    if (!identical(vapply(records, `[[`, "", "origin_id"), page$id) ||
        !identical(vapply(records, `[[`, "", "sample_peptide_id"), page$grp))
      stop("Peptide Candidate link identity mismatch")
    states <- vapply(records, function(o) if (is.null(o$peptide_phase_status))
      "not_applicable" else o$peptide_phase_status, "")
    flags <- integer(length(states))
    flags[peptide_phase_resolved(states)] <- 1L
    flags[states %in% c("phase_dependent", "undetermined")] <- 2L
    if (!identical(flags, page$phase_flag)) stop("Peptide Candidate link phase mismatch")
    inspected <- inspected + nrow(page)
    if (!is.null(tick)) tick(inspected, list(origin_links = inspected))
    cursor <- list(page$grp[[nrow(page)]], page$id[[nrow(page)]])
  }
  peptide_store_rows(db, "candidates", "id", function(page) {
    records <- peptide_store_decode(page$payload)
    if (!identical(vapply(records, `[[`, "", "candidate_id"), page$id))
      stop("Peptide Candidate index identity mismatch")
    for (candidate in records) {
      group <- attr(candidate, "neo_peptide_link_group", exact = TRUE)
      if (is.null(group) || !identical(group, candidate$sample_peptide_id) ||
          length(candidate$origin_ids) || length(candidate$phase_supporting_origin_ids) ||
          length(candidate$phase_conditional_origin_ids)) stop("Invalid linked Peptide Candidate")
      count <- DBI::dbGetQuery(db, "SELECT count(*) AS n FROM candidate_origin_links WHERE grp = ?",
        params = list(group))$n[[1L]]
      if (!is.numeric(candidate$n_origins) || length(candidate$n_origins) != 1L ||
          !is.finite(candidate$n_origins) || candidate$n_origins != count)
        stop("Candidate Origin inventory mismatch")
      DBI::dbExecute(db, "INSERT OR IGNORE INTO validated_candidate_groups VALUES (?)", params = list(group))
    }
    FALSE
  }, 128L, "id, payload")
  orphan <- DBI::dbGetQuery(db, paste("SELECT l.grp FROM candidate_origin_links l",
    "LEFT JOIN validated_candidate_groups g ON g.grp = l.grp WHERE g.grp IS NULL LIMIT 1"))
  if (nrow(orphan)) stop("Peptide Candidate link has no Candidate")
  invisible(TRUE)
}

peptide_store_read <- function(store, fields = NULL) {
  if (is.null(fields)) fields <- store$index$order
  if (any(!fields %in% store$index$order)) stop("Unknown peptide field")
  stats::setNames(lapply(fields, function(field) {
    size <- store$index$counts[field]
    if (is.na(size)) return(store$index$metadata[[field]])
    rows <- vector("list", size)
    if (field == "self_matches") names(rows) <- character(size)
    offset <- 0
    peptide_store_visit(store, field, function(batch) {
      at <- offset + seq_along(batch)
      rows[at] <<- batch
      if (field == "self_matches") names(rows)[at] <<- names(batch)
      offset <<- offset + length(batch)
      FALSE
    })
    if (offset != size) stop("Peptide record count mismatch: ", field)
    rows
  }), fields)
}

with_peptide_store <- function(store, code) {
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, "PRAGMA cache_size=-32768")
  code(db)
}

peptide_store_get <- function(db, field, ids) {
  info <- peptide_store_field(field)
  if (!length(ids)) return(list())
  marks <- paste(rep("?", length(ids)), collapse = ",")
  page <- DBI::dbGetQuery(db, paste0("SELECT ", info$columns, " FROM ", info$table,
    " WHERE ", info$key, " IN (", marks, ") ORDER BY ", info$key), params = as.list(ids))
  result <- peptide_store_page(db, field, page)
  stats::setNames(result, page[[info$key]])
}

peptide_store_evidence <- function(db, ids) {
  if (!length(ids)) return(list())
  marks <- paste(rep("?", length(ids)), collapse = ",")
  page <- DBI::dbGetQuery(db, paste0(
    "SELECT id, peptide AS payload FROM origins WHERE id IN (", marks, ") ORDER BY id"),
    params = as.list(ids))
  rows <- peptide_store_decode(page$payload)
  query <- DBI::dbSendQuery(db, paste0(
    "SELECT id, reconstruction FROM occurrence_reconstructions WHERE id IN (",
    marks, ") ORDER BY id, reconstruction"), params = as.list(ids))
  on.exit(DBI::dbClearResult(query), add = TRUE)
  links <- vector("list", nrow(page))
  repeat {
    batch <- DBI::dbFetch(query, n = 256L)
    if (!nrow(batch)) break
    groups <- split(batch$reconstruction, match(batch$id, page$id))
    for (key in names(groups)) {
      i <- as.integer(key)
      links[[i]][[length(links[[i]]) + 1L]] <- groups[[key]]
    }
  }
  for (i in seq_along(rows)) {
    p <- rows[[i]]
    first <- vapply(p$provenance_occurrences, `[[`, "", "reconstruction_id")
    rows[[i]] <- list(peptide_id = p$peptide_id, provenance = p$provenance,
      reconstruction_ids = as.list(sort(unique(c(first,
        unlist(links[[i]], use.names = FALSE))), method = "radix")))
  }
  stats::setNames(rows, page$id)
}

peptide_store_build <- function(project, contexts, events, self_path, self_identity,
                                sec_encoding, germline_audit, metadata, budget,
                                linked_candidates = FALSE) {
  pending <- tempfile("peptide-store-", tmpdir = dirname(peptide_stage_path(project)), fileext = ".sqlite")
  published <- FALSE
  on.exit(if (!published) unlink(c(pending, paste0(pending, "-journal"))), add = TRUE)
  db <- DBI::dbConnect(RSQLite::SQLite(), pending)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db), add = TRUE)
  # The database is private to this writer until it is closed and hashed.
  # Rolling back transactions in-process does not require a disk journal.
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  statements <- c("PRAGMA temp_store=FILE", "PRAGMA cache_size=-32768",
    "CREATE TABLE origins (id TEXT PRIMARY KEY, grp TEXT, seq TEXT, ordinal INTEGER, origin BLOB, peptide BLOB)",
    "CREATE TABLE incoming (id TEXT, grp TEXT, seq TEXT, ordinal INTEGER, origin BLOB, peptide BLOB, provenance BLOB)",
    "CREATE TABLE incoming_reconstructions (id TEXT, ordinal INTEGER, reconstruction TEXT)",
    "CREATE TABLE occurrences (id TEXT, ordinal INTEGER, payload BLOB, PRIMARY KEY (id, ordinal)) WITHOUT ROWID",
    "CREATE TABLE occurrence_reconstructions (id TEXT, reconstruction TEXT, PRIMARY KEY (id, reconstruction)) WITHOUT ROWID",
    "CREATE TABLE sequences (seq TEXT PRIMARY KEY) WITHOUT ROWID",
    "CREATE TABLE self (seq TEXT PRIMARY KEY, payload BLOB) WITHOUT ROWID",
    "CREATE TABLE statuses (ordinal INTEGER PRIMARY KEY, payload BLOB)",
    "CREATE TABLE candidates (id TEXT PRIMARY KEY, payload BLOB) WITHOUT ROWID")
  for (sql in statements) DBI::dbExecute(db, sql)
  if (linked_candidates) DBI::dbExecute(db, paste("CREATE TABLE candidate_origin_links",
    "(grp TEXT NOT NULL, id TEXT NOT NULL, phase_flag INTEGER NOT NULL CHECK(phase_flag BETWEEN 0 AND 2),",
    "PRIMARY KEY(grp, id)) WITHOUT ROWID"))
  policy <- peptide_policy(project$config$peptides)
  active <- peptide_active_lengths(policy)
  contract <- phase_window_contract()
  batch <- min(256L, budget$record_batch)
  byte_limit <- budget$byte_batch / 4
  buffer <- vector("list", batch)
  status_buffer <- vector("list", batch)
  occupied <- statuses <- 0L
  bytes <- status_bytes <- ordinal <- batches <- max_batch_bytes <- 0
  flush <- function() {
    if (!occupied) return(invisible(NULL))
    rows <- buffer[seq_len(occupied)]
    incoming <- data.frame(id = vapply(rows, `[[`, "", "id"), grp = vapply(rows, `[[`, "", "grp"),
      seq = vapply(rows, `[[`, "", "seq"), ordinal = ordinal - occupied + seq_len(occupied),
      origin = I(lapply(rows, `[[`, "origin")), peptide = I(lapply(rows, `[[`, "peptide")),
      provenance = I(lapply(rows, `[[`, "provenance")))
    peptide_store_transaction(db, {
      peptide_store_append(db, "incoming", incoming)
      DBI::dbExecute(db, paste("INSERT OR IGNORE INTO origins",
        "SELECT id, grp, seq, ordinal, origin, peptide FROM incoming ORDER BY ordinal"))
      DBI::dbExecute(db, paste("INSERT INTO occurrences SELECT i.id, i.ordinal, i.provenance",
        "FROM incoming i JOIN origins o ON o.id=i.id WHERE i.ordinal<>o.ordinal"))
      DBI::dbExecute(db, "INSERT OR IGNORE INTO sequences SELECT seq FROM incoming WHERE seq IS NOT NULL")
      links <- lapply(rows, `[[`, "reconstructions")
      if (any(lengths(links))) {
        peptide_store_append(db, "incoming_reconstructions", data.frame(
          id = rep(incoming$id, lengths(links)), ordinal = rep(incoming$ordinal, lengths(links)),
          reconstruction = unlist(links, use.names = FALSE)))
        DBI::dbExecute(db, paste("INSERT OR IGNORE INTO occurrence_reconstructions",
          "SELECT i.id, i.reconstruction FROM incoming_reconstructions i JOIN origins o",
          "ON o.id=i.id WHERE i.ordinal<>o.ordinal"))
        DBI::dbExecute(db, "DELETE FROM incoming_reconstructions")
      }
      DBI::dbExecute(db, "DELETE FROM incoming")
    })
    batches <<- batches + 1
    max_batch_bytes <<- max(max_batch_bytes, bytes)
    buffer[seq_len(occupied)] <<- list(NULL)
    occupied <<- 0L; bytes <<- 0
  }
  status_flush <- function() {
    if (!statuses) return(invisible(NULL))
    peptide_store_transaction(db, peptide_store_append(db, "statuses",
      data.frame(payload = I(status_buffer[seq_len(statuses)]))))
    status_buffer[seq_len(statuses)] <<- list(NULL)
    statuses <<- 0L; status_bytes <<- 0
  }
  run_progress_stage(project, "peptide_store_ingest", {
    peptide_generate(project, contexts, events, germline_audit,
      function(o, p) {
        payload <- list(id = o$origin_id, grp = o$sample_peptide_id,
          seq = if (is.null(policy$classes) || o$peptide_length %in% active) o$ligand_sequence else NA_character_,
          origin = serialize(o, NULL), peptide = serialize(p, NULL),
          provenance = serialize(p$provenance_occurrences, NULL),
          reconstructions = vapply(p$provenance_occurrences, `[[`, "", "reconstruction_id"))
        bytes <<- bytes + sum(lengths(payload[c("origin", "peptide", "provenance")]))
        ordinal <<- ordinal + 1; occupied <<- occupied + 1L
        buffer[[occupied]] <<- payload
        if (occupied == batch || bytes >= byte_limit) flush()
      }, function(status) {
        payload <- serialize(status, NULL)
        statuses <<- statuses + 1L; status_bytes <<- status_bytes + length(payload)
        status_buffer[[statuses]] <<- payload
        if (statuses == batch || status_bytes >= byte_limit) status_flush()
      })
    flush()
    status_flush()
  }, detail = function(x) list(emitted = ordinal, batches = batches, batch_records = batch,
    batch_bytes_limit = byte_limit, max_batch_payload_bytes = max_batch_bytes))
  registry <- lapply(project$hla, peptide_presenters)
  resolved <- lapply(registry, function(x) {
    presenters <- Filter(function(p) p$status == "RESOLVED", x)
    presenters[!duplicated(vapply(presenters, `[[`, "", "mhc_key"))]
  })
  run_progress_stage(project, "peptide_self_search", {
    # Unique sequences are read in bounded groups. Each query is assessed
    # once and each group uses the existing native exact matcher.
    peptide_store_rows(db, "sequences", "seq", function(page) {
      self <- peptide_self_search(page$seq, self_path, self_identity, sec_encoding)
      peptide_store_transaction(db, peptide_store_append(db, "self",
        data.frame(seq = names(self), payload = peptide_store_blobs(self))))
      FALSE
    }, min(32768L, max(2048L, as.integer(budget$byte_batch / 1024))))
  })
  run_progress_stage(project, "peptide_candidate_and_request_grouping", {
    DBI::dbExecute(db, "CREATE INDEX origin_groups ON origins (grp, id)")
    pending_candidates <- list()
    flush_candidates <- function() {
      if (length(pending_candidates)) {
        peptide_store_transaction(db, peptide_store_append(db, "candidates", data.frame(
          id = vapply(pending_candidates, `[[`, "", "candidate_id"),
          payload = peptide_store_blobs(pending_candidates))))
        pending_candidates <<- list()
      }
    }
    tick <- run_progress_tick(project, "peptide_candidate_and_request_grouping")
    groups_processed <- 0
    group <- NULL
    finish_group <- function(group) {
      if (!length(group$presenters)) return(invisible(NULL))
      ids <- if (linked_candidates) character() else unlist(group$ids, use.names = FALSE)
      # The database already yields distinct Origin IDs in radix byte order.
      # Keep a byte of phase membership per Origin instead of another ID
      # or status vector, and project the two subsets only at serialization.
      flags <- if (linked_candidates) raw() else unlist(group$flags, use.names = FALSE)
      phase <- peptide_phase_summary(group$states, as.list(ids[flags == as.raw(1L)]),
        as.list(ids[flags == as.raw(2L)]),
        unique(unlist(group$conditions, recursive = FALSE, use.names = FALSE)))
      prepared <- peptide_candidate_group(list(group$first), group$self, contract)
      prepared$origin_ids <- as.list(ids)
      prepared$gene_symbols <- as.list(sort(group$genes, method = "radix"))
      for (presenter in group$presenters) {
        candidate <- peptide_candidate(list(group$first), presenter, project, group$self, contract, prepared)
        candidate[names(phase)] <- phase
        if (linked_candidates) {
          candidate$n_origins <- as.integer(group$count)
          attr(candidate, "neo_peptide_link_group") <- group$key
        }
        pending_candidates[[length(pending_candidates) + 1L]] <<- candidate
        # Preserve large legacy Candidate records without queueing several.
        if (length(pending_candidates) >= batch || length(ids) >= batch) flush_candidates()
      }
    }
    cursor <- NULL
    repeat {
      page <- DBI::dbGetQuery(db, paste("SELECT grp, id, seq, origin FROM origins",
        if (length(cursor)) "WHERE (grp, id) > (?, ?)" else "",
        "ORDER BY grp, id LIMIT ?"), params = c(cursor, list(batch)))
      n <- nrow(page)
      if (!n) break
      cursor <- list(page$grp[[n]], page$id[[n]])
      keys <- unique(page$grp)
      positions <- split(seq_len(n), factor(page$grp, levels = keys))
      exact <- peptide_store_get(db, "self_matches", unique(page$seq[!is.na(page$seq)]))
      payloads <- as.list(page$origin)
      for (key in keys) {
        part <- positions[[key]]
        if (is.null(group) || !identical(group$key, key)) {
          if (!is.null(group)) finish_group(group)
          first <- unserialize(payloads[[part[[1L]]]])
          ct <- peptide_binding(project, first$sample_id)
          presenters <- Filter(function(p) first$peptide_length %in% peptide_class_lengths(policy, p$hla_class),
            resolved[[ct$presenter_subject_id]])
          group <- list(key = key, first = first, presenters = presenters,
            self = exact[[first$ligand_sequence]], ids = list(), flags = list(),
            states = character(), genes = character(), conditions = list(), count = 0)
          groups_processed <- groups_processed + 1
          tick(groups_processed, list(sample_peptides = groups_processed))
        }
        if (!length(group$presenters)) next
        rows <- lapply(payloads[part], unserialize)
        states <- vapply(rows, function(o) if (is.null(o$peptide_phase_status))
          "not_applicable" else o$peptide_phase_status, "")
        group$states <- union(group$states, states)
        flags <- raw(length(rows))
        flags[peptide_phase_resolved(states)] <- as.raw(1L)
        flags[states %in% c("phase_dependent", "undetermined")] <- as.raw(2L)
        if (linked_candidates) {
          peptide_store_transaction(db, peptide_store_append(db, "candidate_origin_links", data.frame(grp = key,
            id = page$id[part], phase_flag = as.integer(flags))))
          group$count <- group$count + length(part)
        } else {
          group$ids[[length(group$ids) + 1L]] <- page$id[part]
          group$flags[[length(group$flags) + 1L]] <- flags
        }
        group$genes <- unique(c(group$genes, as.character(unlist(lapply(rows, `[[`, "gene_symbol")))))
        conditions <- unique(unlist(lapply(rows, `[[`, "phase_conditions"), recursive = FALSE))
        if (length(conditions)) group$conditions[[length(group$conditions) + 1L]] <- conditions
      }
    }
    if (!is.null(group)) finish_group(group)
    flush_candidates()
  })
  fields <- c("statuses", "peptides", "origins", "candidates", "self_matches", "predictor_inputs")
  counts <- stats::setNames(vapply(fields, function(field) {
    table <- peptide_store_field(field)$table
    as.double(DBI::dbGetQuery(db, paste("SELECT COUNT(*) AS n FROM", table))$n)
  }, 0), fields)
  if (linked_candidates) run_progress_stage(project, "peptide_candidate_link_validation", {
    tick <- run_progress_tick(project, "peptide_candidate_link_validation")
    peptide_validate_candidate_links(db, tick)
  })
  stopifnot(identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok"))
  DBI::dbDisconnect(db)
  relative <- file.path("intermediate", basename(pending))
  record <- event_checkpoint_record(project, relative)
  metadata <- c(list(schema_version = contract$peptide_version, policy = policy,
    presenter_registry = registry, task_vocabulary = as.list(peptide_prediction_tasks()),
    prediction_evidence = peptide_prediction_evidence()), metadata)
  index <- structure(list(record = record, counts = counts, batch = batch, metadata = metadata,
    order = c("schema_version", "policy", "statuses", "peptides", "origins", "candidates",
      "self_matches", "presenter_registry", "predictor_inputs", "task_vocabulary",
      "prediction_evidence", "translation_artifact", "self_proteome_checksum")),
    class = if (linked_candidates) "neo_peptide_sqlite_v3" else "neo_peptide_sqlite_v2")
  event_atomic_rds(index, peptide_stage_path(project))
  published <- TRUE
  c(list(peptide_stage_output(project)), list(record))
}
