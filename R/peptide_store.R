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

# Grouping needs only these fields for every Origin.  The complete Origin is
# still stored and validated; the first complete row is used to build each
# Candidate.  R serialization preserves NULL, NA and nested condition types.
peptide_group_projection <- function(origin) list(
  phase_status = if (is.null(origin$peptide_phase_status)) "not_applicable" else origin$peptide_phase_status,
  gene_symbol = origin$gene_symbol, phase_conditions = origin$phase_conditions)

peptide_group_flag <- function(states) {
  flags <- integer(length(states))
  flags[peptide_phase_resolved(states)] <- 1L
  flags[states %in% c("phase_dependent", "undetermined")] <- 2L
  flags
}

# Bound the combined writer caches; the memory budget is a plan, not an OS
# limit.  Reserve most headroom for R, predictor workers and file cache.
peptide_writer_cache_kib <- function(budget, rss_kib = .Call(neo_process_memory)[[1L]]) {
  plan <- budget$planning_mib
  if (is.null(plan) || length(plan) != 1L || !is.finite(plan) || plan <= 0)
    return(c(main = 32768L, temp = 8192L))
  remaining <- if (length(rss_kib) == 1L && is.finite(rss_kib)) plan - rss_kib / 1024 else plan
  headroom <- budget$cgroup_resident_headroom_mib
  if (length(headroom) == 1L && is.finite(headroom)) remaining <- min(remaining, headroom)
  total <- max(8, min(256, floor(plan / 128), floor(max(0, remaining) / 8)))
  main <- as.integer(floor(total / 2) * 1024)
  c(main = main, temp = as.integer(total * 1024 - main))
}

# SQLite may automatically roll a transaction back after a full-disk error.
# A second rollback must not replace the original diagnostic.
peptide_store_transaction <- function(db, code, on_timing = NULL) {
  started <- if (is.function(on_timing)) proc.time() else NULL
  DBI::dbBegin(db)
  if (!is.null(started)) on_timing("begin", proc.time() - started)
  tryCatch({
    value <- force(code)
    started <- if (is.function(on_timing)) proc.time() else NULL
    DBI::dbCommit(db)
    if (!is.null(started)) on_timing("commit", proc.time() - started)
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
  if (!whole && inherits(store$index, "neo_peptide_sqlite_v4")) {
    cursor <- NULL
    count <- 0
    repeat {
      page <- DBI::dbGetQuery(db, paste("SELECT k.id,k.grp,o.id AS origin_id,o.grp AS origin_grp,o.origin",
        "FROM origin_group_lookup k LEFT JOIN origins o ON o.id=k.id WHERE k.grp=?",
        if (!is.null(cursor)) "AND k.id>?" else "", "ORDER BY k.id LIMIT ?"),
        params = c(list(group), cursor, list(store$index$batch)))
      if (!nrow(page)) break
      if (anyNA(page$origin_id) || !identical(page$id, page$origin_id) ||
          anyNA(page$origin_grp) || !identical(page$grp, page$origin_grp))
        stop("Peptide Origin index identity mismatch")
      rows <- peptide_store_decode(page$origin)
      if (!identical(vapply(rows, `[[`, "", "origin_id"), page$id) ||
          !identical(vapply(rows, `[[`, "", "sample_peptide_id"), page$grp))
        stop("Peptide Origin index identity mismatch")
      visit(rows)
      count <- count + nrow(page)
      cursor <- list(page$id[[nrow(page)]])
    }
    return(invisible(count))
  }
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

# Validation does not require Origin ID order. Reading the rowid table in
# physical order avoids revisiting overflow pages in a random ID sequence.
peptide_store_origins_physical <- function(store, db, visit) {
  cursor <- 0
  count <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT rowid AS row_no, id, grp, origin FROM origins",
      "WHERE rowid > ? ORDER BY rowid LIMIT ?"), params = list(cursor, store$index$batch))
    if (!nrow(page)) break
    rows <- peptide_store_decode(page$origin)
    if (!identical(vapply(rows, `[[`, "", "origin_id"), page$id) ||
        !identical(vapply(rows, `[[`, "", "sample_peptide_id"), page$grp))
      stop("Peptide Origin index identity mismatch")
    visit(rows)
    count <- count + nrow(page)
    cursor <- page$row_no[[nrow(page)]]
  }
  if (count != store$index$counts[["origins"]]) stop("Peptide Origin inventory mismatch")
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
peptide_validate_candidate_links <- function(db, tick = NULL, compact = FALSE) {
  DBI::dbExecute(db, "CREATE TEMP TABLE IF NOT EXISTS validated_candidate_groups (grp TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "DELETE FROM validated_candidate_groups")
  if (compact) {
    # Validate every complete Origin once in physical table order, while
    # independently checking its compact projection.  Link-order validation
    # below must not turn the large BLOB table into random reads.
    last <- 0
    verified <- 0
    repeat {
      page <- DBI::dbGetQuery(db, paste("SELECT o.rowid AS row_no, o.id, o.grp, o.origin, p.id AS projected_id, p.projection",
        "FROM origins o LEFT JOIN grouping_projection p ON p.grp=o.grp AND p.id=o.id",
        "WHERE o.rowid > ? ORDER BY o.rowid LIMIT 256"), params = list(last))
      if (!nrow(page)) break
      records <- peptide_store_decode(page$origin)
      if (!identical(vapply(records, `[[`, "", "origin_id"), page$id) ||
          !identical(vapply(records, `[[`, "", "sample_peptide_id"), page$grp) ||
          anyNA(page$projected_id))
        stop("Peptide Origin projection identity mismatch")
      projected <- peptide_store_decode(page$projection)
      if (!identical(lapply(records, peptide_group_projection), projected))
        stop("Peptide Origin projection content mismatch")
      verified <- verified + nrow(page)
      if (!is.null(tick)) tick(verified, list(validation_part = "physical_origins",
        origin_records_verified = verified))
      last <- page$row_no[[nrow(page)]]
    }
    total <- DBI::dbGetQuery(db, "SELECT COUNT(*) AS n FROM grouping_projection")$n[[1L]]
    if (!identical(as.double(verified), as.double(total))) stop("Peptide Origin projection inventory mismatch")
  }
  cursor <- NULL
  inspected <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT l.grp, l.id, l.phase_flag, o.grp AS origin_grp,",
      if (compact) "o.projection AS origin FROM candidate_origin_links l LEFT JOIN grouping_projection o ON o.grp=l.grp AND o.id=l.id" else
        "o.origin FROM candidate_origin_links l LEFT JOIN origins o ON o.id = l.id",
      if (length(cursor)) "WHERE (l.grp, l.id) > (?, ?)" else "",
      "ORDER BY l.grp, l.id LIMIT 256"), params = cursor)
    if (!nrow(page)) break
    if (anyNA(page$origin_grp) || !identical(page$grp, page$origin_grp))
      stop("Peptide Candidate link points to the wrong Origin group")
    records <- peptide_store_decode(page$origin)
    if (!compact && (!identical(vapply(records, `[[`, "", "origin_id"), page$id) ||
        !identical(vapply(records, `[[`, "", "sample_peptide_id"), page$grp)))
      stop("Peptide Candidate link identity mismatch")
    states <- if (compact) vapply(records, `[[`, "", "phase_status") else
      vapply(records, function(o) if (is.null(o$peptide_phase_status))
        "not_applicable" else o$peptide_phase_status, "")
    flags <- peptide_group_flag(states)
    if (!identical(flags, page$phase_flag)) stop("Peptide Candidate link phase mismatch")
    inspected <- inspected + nrow(page)
    if (!is.null(tick)) tick(inspected, list(validation_part = "candidate_links", origin_links = inspected))
    cursor <- list(page$grp[[nrow(page)]], page$id[[nrow(page)]])
  }
  DBI::dbExecute(db, "CREATE TEMP TABLE IF NOT EXISTS candidate_group_counts (grp TEXT PRIMARY KEY, n INTEGER NOT NULL) WITHOUT ROWID")
  DBI::dbExecute(db, "DELETE FROM candidate_group_counts")
  DBI::dbExecute(db, paste("INSERT INTO candidate_group_counts",
    "SELECT grp, COUNT(*) FROM candidate_origin_links GROUP BY grp"))
  peptide_store_rows(db, "candidates", "id", function(page) {
    records <- peptide_store_decode(page$payload)
    if (!identical(vapply(records, `[[`, "", "candidate_id"), page$id))
      stop("Peptide Candidate index identity mismatch")
    groups <- vapply(records, function(candidate) {
      group <- attr(candidate, "neo_peptide_link_group", exact = TRUE)
      if (is.null(group) || !identical(group, candidate$sample_peptide_id) ||
          length(candidate$origin_ids) || length(candidate$phase_supporting_origin_ids) ||
          length(candidate$phase_conditional_origin_ids)) stop("Invalid linked Peptide Candidate")
      group
    }, "")
    ids <- unique(groups)
    marks <- paste(rep("?", length(ids)), collapse = ",")
    totals <- DBI::dbGetQuery(db, paste0("SELECT grp,n FROM candidate_group_counts WHERE grp IN (", marks, ")"),
      params = as.list(ids))
    counts <- stats::setNames(totals$n, totals$grp)
    for (candidate in records) {
      group <- attr(candidate, "neo_peptide_link_group", exact = TRUE)
      count <- counts[group]
      if (!length(count) || is.na(count)) count <- 0
      if (!is.numeric(candidate$n_origins) || length(candidate$n_origins) != 1L ||
          !is.finite(candidate$n_origins) || candidate$n_origins != count)
        stop("Candidate Origin inventory mismatch")
    }
    group_insert <- DBI::dbSendStatement(db, "INSERT OR IGNORE INTO validated_candidate_groups VALUES (?)")
    tryCatch(DBI::dbBind(group_insert, list(ids)),
      finally = try(DBI::dbClearResult(group_insert), silent = TRUE))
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

# The same grouping implementation is callable independently by the synthetic
# I/O benchmark. It mutates only the private writer connection supplied here.
peptide_store_group_candidates <- function(project, db, resolved, policy, contract, batch,
                                           byte_limit, linked_candidates, pending, cache,
                                           max_origin_bytes, group_lookup = FALSE,
                                           max_lookup_key_bytes = NULL) {
  run_progress_stage(project, "peptide_candidate_and_request_grouping", {
    # The compact temporary table is physically ordered by (group, Origin).
    # The large Origin BLOB is fetched once per group, for its representative.
    pending_links <- list()
    pending_link_count <- 0L
    pending_link_bytes <- 0
    link_batch <- min(4096L, max(batch, as.integer(floor(byte_limit / 512))))
    link_transactions <- 0
    profile <- run_progress_enabled()
    timings <- c(page_sql_sec = 0, projection_decode_sec = 0, representative_sql_sec = 0,
      representative_decode_sec = 0, self_lookup_sec = 0, phase_aggregate_sec = 0,
      candidate_build_sec = 0, candidate_write_sec = 0,
      link_write_sec = 0, index_build_sec = 0, transaction_begin_sec = 0, transaction_commit_sec = 0)
    cpu_timings <- timings
    measured <- function(name, code) {
      if (!profile) return(force(code))
      start <- proc.time()
      on.exit({
        delta <- proc.time() - start
        timings[[name]] <<- timings[[name]] + delta[["elapsed"]]
        cpu_timings[[name]] <<- cpu_timings[[name]] + sum(delta[c("user.self", "sys.self")])
      }, add = TRUE)
      force(code)
    }
    transaction_timing <- if (!profile) NULL else function(operation, delta) {
      name <- paste0("transaction_", operation, "_sec")
      timings[[name]] <<- timings[[name]] + delta[["elapsed"]]
      cpu_timings[[name]] <<- cpu_timings[[name]] + sum(delta[c("user.self", "sys.self")])
    }
    flush_links <- function() {
      if (!pending_link_count) return(invisible(NULL))
      values <- do.call(rbind, pending_links)
      measured("link_write_sec", peptide_store_transaction(db,
        peptide_store_append(db, "candidate_origin_links", values), on_timing = transaction_timing))
      link_transactions <<- link_transactions + 1
      pending_links <<- list()
      pending_link_count <<- 0L
      pending_link_bytes <<- 0
    }
    pending_candidates <- list()
    pending_candidate_bytes <- 0
    candidate_transactions <- 0
    flush_candidates <- function() {
      if (length(pending_candidates)) {
        measured("candidate_write_sec", peptide_store_transaction(db, peptide_store_append(db, "candidates", data.frame(
          id = vapply(pending_candidates, `[[`, "", "candidate_id"),
          payload = peptide_store_blobs(pending_candidates))), on_timing = transaction_timing))
        candidate_transactions <<- candidate_transactions + 1
        pending_candidates <<- list()
        pending_candidate_bytes <<- 0
      }
    }
    tick <- run_progress_tick(project, "peptide_candidate_and_request_grouping")
    groups_started <- groups_completed <- origins_processed <- candidate_count <- links_written <- 0
    query_count <- 0
    group_batch <- max(1L, min(batch, as.integer(floor(byte_limit / max(1, max_origin_bytes)))))
    started_at <- last_at <- proc.time()[["elapsed"]]
    last_groups <- last_origins <- 0
    io_now <- function() {
      if (!identical(Sys.info()[["sysname"]], "Linux")) return(NULL)
      lines <- tryCatch(readLines("/proc/self/io", warn = FALSE), error = function(e) character())
      values <- stats::setNames(suppressWarnings(as.numeric(sub("^[^:]+:[[:space:]]*", "", lines))),
        sub(":.*", "", lines))
      keys <- c("read_bytes", "write_bytes", "rchar", "wchar")
      if (!all(keys %in% names(values))) return(NULL)
      values[keys]
    }
    start_io <- io_now()
    groups_total <- DBI::dbGetQuery(db,
      "SELECT count(*) AS n FROM (SELECT grp FROM grouping_projection GROUP BY grp)")$n[[1L]]
    query_count <- query_count + 1
    temp_size <- function() {
      pages <- DBI::dbGetQuery(db, "PRAGMA temp.page_count")[[1L]][[1L]]
      page_size <- DBI::dbGetQuery(db, "PRAGMA temp.page_size")[[1L]][[1L]]
      as.double(pages) * as.double(page_size)
    }
    completed_group <- function() { groups_completed <<- groups_completed + 1; invisible(NULL) }
    grouping_progress <- function(lookup_records = NULL, lookup_batches = NULL) {
      if (!run_progress_enabled()) return(invisible(NULL))
      now <- proc.time()[["elapsed"]]
      window <- now - last_at
      if (window < 45) return(invisible(NULL))
      total <- now - started_at
      rate <- if (window > 0) (groups_completed - last_groups) / window else NA_real_
      origin_rate <- if (window > 0) (origins_processed - last_origins) / window else NA_real_
      io <- io_now()
      detail <- list(groups_total = groups_total, groups_started = groups_started,
        groups_completed = groups_completed, origins_processed = origins_processed,
        candidates_generated = candidate_count, links_generated = links_written,
        grouping_select_queries = query_count, grouping_batch_records = group_batch, link_batch_records = link_batch,
        max_origin_bytes = max_origin_bytes, link_transactions = link_transactions,
        candidate_transactions = candidate_transactions,
        group_lookup_records = lookup_records, group_lookup_batches = lookup_batches,
        groups_per_sec = if (total > 0) groups_completed / total else NULL,
        recent_groups_per_sec = if (is.finite(rate)) rate else NULL,
        recent_origins_per_sec = if (is.finite(origin_rate)) origin_rate else NULL,
        # This estimates the remaining groups, not the subsequent lookup
        # construction and verification. Do not imply the stage is finished.
        eta_sec_estimate = if (groups_completed < groups_total && is.finite(rate) && rate > 0)
          (groups_total - groups_completed) / rate else NULL,
        grouping_read_bytes = if (!is.null(io) && !is.null(start_io)) unname(io[["read_bytes"]] - start_io[["read_bytes"]]) else NULL,
        grouping_write_bytes = if (!is.null(io) && !is.null(start_io)) unname(io[["write_bytes"]] - start_io[["write_bytes"]]) else NULL,
        grouping_rchar_bytes = if (!is.null(io) && !is.null(start_io)) unname(io[["rchar"]] - start_io[["rchar"]]) else NULL,
        grouping_wchar_bytes = if (!is.null(io) && !is.null(start_io)) unname(io[["wchar"]] - start_io[["wchar"]]) else NULL,
        database_bytes = unname(file.info(pending)$size), sqlite_temp_logical_bytes = temp_size(),
        measured_wall_sec = as.list(timings),
        measured_cpu_sec = as.list(cpu_timings))
      # A huge single group can span many pages; the tick must not depend on
      # completing 128 groups before reporting processed Origin counts.
      tick(128L, detail)
      last_at <<- now; last_groups <<- groups_completed; last_origins <<- origins_processed
      invisible(NULL)
    }
    group <- NULL
    finish_group <- function(group) {
      if (!length(group$presenters)) return(invisible(NULL))
      ids <- if (linked_candidates) character() else unlist(group$ids, use.names = FALSE)
      # The database already yields distinct Origin IDs in radix byte order.
      # Keep a byte of phase membership per Origin instead of another ID
      # or status vector, and project the two subsets only at serialization.
      flags <- if (linked_candidates) raw() else unlist(group$flags, use.names = FALSE)
      phase <- measured("phase_aggregate_sec", peptide_phase_summary(group$states, as.list(ids[flags == as.raw(1L)]),
        as.list(ids[flags == as.raw(2L)]),
        group$conditions))
      prepared <- peptide_candidate_group(list(group$first), group$self, contract)
      prepared$origin_ids <- as.list(ids)
      prepared$gene_symbols <- as.list(sort(group$genes, method = "radix"))
      for (presenter in group$presenters) {
        candidate <- measured("candidate_build_sec",
          peptide_candidate(list(group$first), presenter, project, group$self, contract, prepared))
        candidate[names(phase)] <- phase
        if (linked_candidates) {
          candidate$n_origins <- as.integer(group$count)
          attr(candidate, "neo_peptide_link_group") <- group$key
        }
        pending_candidates[[length(pending_candidates) + 1L]] <<- candidate
        pending_candidate_bytes <<- pending_candidate_bytes + as.double(utils::object.size(candidate))
        candidate_count <<- candidate_count + 1
        # Preserve large legacy Candidate records without queueing several.
        if (length(pending_candidates) >= batch || pending_candidate_bytes >= byte_limit ||
            length(ids) >= batch) flush_candidates()
      }
    }
    cursor <- NULL
    repeat {
      page <- measured("page_sql_sec", DBI::dbGetQuery(db, paste("SELECT grp, id, seq, projection FROM grouping_projection",
        if (length(cursor)) "WHERE (grp, id) > (?, ?)" else "",
        "ORDER BY grp, id LIMIT ?"), params = c(cursor, list(group_batch))))
      query_count <- query_count + 1
      n <- nrow(page)
      if (!n) break
      cursor <- list(page$grp[[n]], page$id[[n]])
      keys <- unique(page$grp)
      positions <- split(seq_len(n), factor(page$grp, levels = keys))
      new_group <- if (is.null(group)) rep(TRUE, n) else page$grp != group$key
      exact <- measured("self_lookup_sec", peptide_store_get(db, "self_matches",
        unique(page$seq[new_group & !is.na(page$seq)])))
      if (any(new_group & !is.na(page$seq))) query_count <- query_count + 1
      first_at <- match(keys, page$grp)
      needed <- if (is.null(group)) first_at else first_at[page$grp[first_at] != group$key]
      representatives <- list()
      if (length(needed)) {
        ids <- page$id[needed]
        marks <- paste(rep("?", length(ids)), collapse = ",")
        reps <- measured("representative_sql_sec", DBI::dbGetQuery(db,
          paste0("SELECT id,origin FROM origins WHERE id IN (", marks, ")"), params = as.list(ids)))
        query_count <- query_count + 1
        if (nrow(reps) != length(ids) || anyDuplicated(reps$id) || !setequal(reps$id, ids))
          stop("Peptide representative Origin missing")
        if (any(lengths(as.list(reps$origin)) > max_origin_bytes))
          stop("Peptide representative Origin exceeds recorded size")
        representatives <- stats::setNames(as.list(reps$origin), reps$id)
      }
      payloads <- as.list(page$projection)
      for (key in keys) {
        part <- positions[[key]]
        if (is.null(group) || !identical(group$key, key)) {
          if (!is.null(group)) { finish_group(group); completed_group() }
          id <- page$id[[part[[1L]]]]
          first <- measured("representative_decode_sec", unserialize(representatives[[id]]))
          representatives[[id]] <- NULL
          ct <- peptide_binding(project, first$sample_id)
          presenters <- Filter(function(p) first$peptide_length %in% peptide_class_lengths(policy, p$hla_class),
            resolved[[ct$presenter_subject_id]])
          group <- list(key = key, first = first, presenters = presenters,
            self = exact[[first$ligand_sequence]], ids = list(), flags = list(),
            states = character(), genes = character(), conditions = list(), count = 0)
          groups_started <- groups_started + 1
        }
        origins_processed <- origins_processed + length(part)
        if (!length(group$presenters)) next
        rows <- measured("projection_decode_sec", lapply(payloads[part], unserialize))
        states <- vapply(rows, `[[`, "", "phase_status")
        measured("phase_aggregate_sec", { group$states <- union(group$states, states) })
        flags <- as.raw(peptide_group_flag(states))
        if (linked_candidates) {
          pending_links[[length(pending_links) + 1L]] <- data.frame(grp = key,
            id = page$id[part], phase_flag = as.integer(flags))
          pending_link_count <- pending_link_count + length(part)
          pending_link_bytes <- pending_link_bytes + sum(nchar(page$id[part], type = "bytes")) +
            length(part) * (nchar(key, type = "bytes") + 8) + 2048
          links_written <- links_written + length(part)
          if (pending_link_count >= link_batch || pending_link_bytes >= byte_limit) flush_links()
          group$count <- group$count + length(part)
        } else {
          group$ids[[length(group$ids) + 1L]] <- page$id[part]
          group$flags[[length(group$flags) + 1L]] <- flags
        }
        measured("phase_aggregate_sec", {
          group$genes <- unique(c(group$genes, as.character(unlist(lapply(rows, `[[`, "gene_symbol")))))
          conditions <- unique(unlist(lapply(rows, `[[`, "phase_conditions"), recursive = FALSE, use.names = FALSE))
          if (length(conditions)) group$conditions <- unname(unique(c(group$conditions, conditions)))
        })
      }
      grouping_progress()
    }
    if (!is.null(group)) { finish_group(group); completed_group() }
    if (groups_completed != groups_total) stop("Peptide group inventory mismatch")
    flush_links()
    flush_candidates()
    # v3 keeps its legacy index. v4 builds its versioned group lookup from
    # already ordered compact keys and validates both key sets before publish.
    measured("index_build_sec", if (group_lookup) peptide_build_group_lookup(db, byte_limit,
      max_key_bytes = max_lookup_key_bytes,
      tick = function(records, batches) grouping_progress(records, batches)) else
      DBI::dbExecute(db, "CREATE INDEX origin_groups ON origins (grp, id)"))
    end_io <- io_now()
    list(groups_total = groups_total, groups_started = groups_started,
      groups_completed = groups_completed, origins_processed = origins_processed,
      candidates_generated = candidate_count, links_generated = links_written,
      grouping_select_queries = query_count, grouping_batch_records = group_batch, link_batch_records = link_batch,
      max_origin_bytes = max_origin_bytes, link_transactions = link_transactions,
      candidate_transactions = candidate_transactions,
      grouping_read_bytes = if (!is.null(end_io) && !is.null(start_io)) unname(end_io[["read_bytes"]] - start_io[["read_bytes"]]) else NULL,
      grouping_write_bytes = if (!is.null(end_io) && !is.null(start_io)) unname(end_io[["write_bytes"]] - start_io[["write_bytes"]]) else NULL,
      grouping_rchar_bytes = if (!is.null(end_io) && !is.null(start_io)) unname(end_io[["rchar"]] - start_io[["rchar"]]) else NULL,
      grouping_wchar_bytes = if (!is.null(end_io) && !is.null(start_io)) unname(end_io[["wchar"]] - start_io[["wchar"]]) else NULL,
      database_bytes = unname(file.info(pending)$size), sqlite_temp_logical_bytes = temp_size(),
      sqlite_main_cache_kib = cache[["main"]],
      sqlite_temp_cache_kib = cache[["temp"]], measured_wall_sec = if (profile) as.list(timings) else NULL,
      measured_cpu_sec = if (profile) as.list(cpu_timings) else NULL)
  }, detail = function(result) result)
}

peptide_group_lookup_page_sql <- function(has_cursor) {
  size <- "length(CAST(grp AS BLOB))+length(CAST(id AS BLOB))"
  paste("SELECT CASE WHEN", size, "<=? THEN grp END AS grp,",
    "CASE WHEN", size, "<=? THEN id END AS id FROM grouping_projection",
    if (has_cursor) "WHERE (grp,id)>(?,?)" else "",
    # Qualify these columns: the CASE aliases otherwise cause SQLite to
    # build a temporary sort tree over all remaining rows on every page.
    "ORDER BY grouping_projection.grp,grouping_projection.id LIMIT 4096")
}

peptide_build_group_lookup <- function(db, byte_limit, max_key_bytes = NULL, tick = NULL) {
  if (length(byte_limit) != 1L || !is.finite(byte_limit) || byte_limit <= 0)
    stop("Invalid Peptide Origin group lookup budget")
  if (!is.null(max_key_bytes) && (length(max_key_bytes) != 1L || !is.finite(max_key_bytes) || max_key_bytes < 0))
    stop("Invalid Peptide Origin group lookup key size")
  # R's native string byte length and SQLite's UTF-8 representation can
  # differ. Use a conservative bound and check every key before returning it.
  guard <- if (is.null(max_key_bytes)) NULL else 4 * max_key_bytes + 16
  fast <- length(guard) == 1L && 4096 * (2 * guard + 512) <= byte_limit
  DBI::dbExecute(db, paste("CREATE TABLE origin_group_lookup",
    "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  cursor <- NULL
  written <- batches <- 0
  repeat {
    # Size the transferred keys as well as the transaction. The window is
    # evaluated by SQLite; R receives only a bounded prefix, except for one
    # indivisible oversized key. A single outlier cannot shrink later batches.
    if (fast) {
      page <- DBI::dbGetQuery(db, peptide_group_lookup_page_sql(length(cursor) > 0L),
        params = c(list(guard, guard), cursor))
      if (anyNA(page$grp) || anyNA(page$id)) stop("Peptide Origin group lookup key size mismatch")
    } else page <- DBI::dbGetQuery(db, paste("WITH windowed AS (SELECT grp,id,",
      "row_number() OVER (ORDER BY grp,id) AS rn,",
      "SUM(2*(length(CAST(grp AS BLOB))+length(CAST(id AS BLOB)))+512)",
      "OVER (ORDER BY grp,id) AS estimated FROM grouping_projection",
      if (length(cursor)) "WHERE (grp,id)>(?,?)" else "", "ORDER BY grp,id LIMIT 4096)",
      "SELECT grp,id FROM windowed WHERE estimated<=? OR rn=1 ORDER BY grp,id"),
      params = c(cursor, list(byte_limit)))
    if (!nrow(page)) break
    upper <- list(page$grp[[nrow(page)]], page$id[[nrow(page)]])
    inserted <- peptide_store_transaction(db, DBI::dbExecute(db, paste(
      "INSERT INTO origin_group_lookup SELECT grp,id FROM grouping_projection WHERE",
      if (length(cursor)) "(grp,id)>(?,?) AND" else "", "(grp,id)<=(?,?) ORDER BY grp,id"),
      params = c(cursor, upper)))
    if (inserted != nrow(page)) stop("Peptide Origin group lookup batch mismatch")
    written <- written + inserted
    batches <- batches + 1
    if (is.function(tick)) tick(written, batches)
    cursor <- upper
  }
  peptide_validate_group_lookup(db, written)
  invisible(written)
}

peptide_validate_group_lookup <- function(db, expected = NULL) {
  if (!DBI::dbExistsTable(db, "origin_group_lookup")) stop("Peptide Origin group lookup missing")
  # Equal counts plus one complete set difference prove equality only when
  # both key spaces really are unique under the same comparison rules. Check
  # the declared, non-null binary primary keys before relying on that fact.
  for (table in c("grouping_projection", "origin_group_lookup")) {
    info <- DBI::dbGetQuery(db, paste0("PRAGMA table_info(", DBI::dbQuoteIdentifier(db, table), ")"))
    primary <- info[info$pk > 0L, , drop = FALSE]
    primary <- primary[order(primary$pk), , drop = FALSE]
    if (nrow(primary) != 2L || !identical(as.character(primary$name), c("grp", "id")) ||
        !identical(as.integer(primary$pk), c(1L, 2L)) || any(primary$notnull != 1L))
      stop("Peptide Origin group lookup key schema mismatch")
    indexes <- DBI::dbGetQuery(db, paste0("PRAGMA index_list(", DBI::dbQuoteIdentifier(db, table), ")"))
    primary_indexes <- indexes[indexes$origin == "pk" & indexes$unique == 1L, , drop = FALSE]
    if (nrow(primary_indexes) != 1L) stop("Peptide Origin group lookup key schema mismatch")
    parts <- DBI::dbGetQuery(db, paste0("PRAGMA index_xinfo(",
      DBI::dbQuoteIdentifier(db, primary_indexes$name[[1L]]), ")"))
    parts <- parts[parts$key == 1L, , drop = FALSE]
    if (nrow(parts) != 2L || !identical(as.character(parts$name), c("grp", "id")) ||
        anyNA(parts$coll) || any(toupper(parts$coll) != "BINARY") || any(parts$desc != 0L))
      stop("Peptide Origin group lookup key schema mismatch")
  }
  totals <- DBI::dbGetQuery(db, paste("SELECT (SELECT COUNT(*) FROM grouping_projection) AS source,",
    "(SELECT COUNT(*) FROM origin_group_lookup) AS lookup"))
  if (totals$source[[1L]] != totals$lookup[[1L]] ||
      (!is.null(expected) && totals$lookup[[1L]] != expected))
    stop("Peptide Origin group lookup inventory mismatch")
  missing <- DBI::dbGetQuery(db, paste("SELECT grp,id FROM grouping_projection EXCEPT",
    "SELECT grp,id FROM origin_group_lookup ORDER BY grp,id LIMIT 1"))
  if (nrow(missing)) stop("Peptide Origin group lookup content mismatch")
  invisible(TRUE)
}

# The pending table is a subset of accepted Origins; a missing projection must
# abort before either v2 or v3 can publish a Candidate artifact.
peptide_validate_projection_source_inventory <- function(db) {
  inventory <- DBI::dbGetQuery(db, paste("SELECT",
    "(SELECT count(*) FROM origins) AS origins,",
    "(SELECT count(*) FROM grouping_pending) AS projections"))
  if (inventory$origins[[1L]] != inventory$projections[[1L]])
    stop("Peptide projection source inventory mismatch")
  invisible(NULL)
}

# Construct the group-ordered projection in bounded transactions.  The
# append-oriented pending table is private to the current writer.
peptide_finalize_grouping_projection <- function(db, project, byte_limit,
                                                  max_projection_bytes, max_projection_key_bytes) {
  run_progress_stage(project, "peptide_grouping_projection_finalize", {
    DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
      "(grp TEXT NOT NULL, id TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
      "PRIMARY KEY (grp,id)) WITHOUT ROWID"))
    DBI::dbExecute(db, paste("CREATE INDEX temp.grouping_pending_order",
      "ON grouping_pending (grp,id,payload_bytes)"))
    # Fetch only keys and recorded lengths through a covering index. Batch by
    # each row's estimated size, including sequence bytes, rather than letting
    # one large projection force every small row into its own transaction.
    per_key <- max(1, 2 * max_projection_key_bytes + 512)
    projection_batch <- as.integer(max(1, min(4096, floor(byte_limit / per_key))))
    tick_projection <- run_progress_tick(project, "peptide_grouping_projection_finalize")
    cursor <- NULL
    copied <- batches <- oversized <- max_batch_records <- max_batch_bytes <- 0
    repeat {
      page <- DBI::dbGetQuery(db, paste("SELECT grp,id,payload_bytes FROM grouping_pending",
        if (length(cursor)) "WHERE (grp,id)>(?,?)" else "",
        "ORDER BY grp,id LIMIT ?"), params = c(cursor, list(projection_batch)))
      if (!nrow(page)) break
      estimated <- as.double(page$payload_bytes) +
        2 * (nchar(page$grp, type = "bytes") + nchar(page$id, type = "bytes")) + 512
      if (any(!is.finite(estimated)) || any(estimated < 0)) stop("Invalid Peptide projection size")
      within <- which(cumsum(estimated) <= byte_limit)
      expected <- if (length(within)) max(within) else 1L
      batch_bytes <- sum(estimated[seq_len(expected)])
      if (batch_bytes > byte_limit) oversized <- oversized + 1
      max_batch_bytes <- max(max_batch_bytes, batch_bytes)
      max_batch_records <- max(max_batch_records, expected)
      upper <- list(page$grp[[expected]], page$id[[expected]])
      inserted <- peptide_store_transaction(db, {
        actual <- DBI::dbExecute(db, paste(
          "INSERT INTO grouping_projection SELECT grp,id,seq,projection FROM grouping_pending WHERE",
          if (length(cursor)) "(grp,id)>(?,?) AND" else "",
          "(grp,id)<=(?,?) AND payload_bytes=length(projection) +",
          "coalesce(length(CAST(seq AS BLOB)),0) ORDER BY grp,id"), params = c(cursor, upper))
        if (actual != expected) stop("Peptide projection batch inventory or size mismatch")
        actual
      })
      copied <- copied + inserted
      batches <- batches + 1
      cursor <- upper
      tick_projection(128L, list(projection_records = copied, projection_batches = batches,
        projection_batch_records = projection_batch, projection_max_batch_records = max_batch_records,
        projection_max_batch_estimated_bytes = max_batch_bytes,
        projection_oversized_records = oversized))
    }
    total <- DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_pending")$n[[1L]]
    if (copied != total) stop("Peptide projection inventory mismatch")
    DBI::dbExecute(db, "CREATE UNIQUE INDEX temp.grouping_projection_identity ON grouping_projection(id)")
    DBI::dbExecute(db, "DROP TABLE grouping_pending")
    list(projection_records = copied, projection_batches = batches,
      projection_batch_records = projection_batch, max_projection_bytes = max_projection_bytes,
      max_projection_key_bytes = max_projection_key_bytes, projection_byte_limit = byte_limit,
      projection_max_batch_records = max_batch_records, projection_max_batch_estimated_bytes = max_batch_bytes,
      projection_oversized_records = oversized)
  }, detail = function(result) result)
}

peptide_store_build <- function(project, contexts, events, self_path, self_identity,
                                sec_encoding, germline_audit, metadata, budget,
                                linked_candidates = FALSE, group_lookup = FALSE) {
  if (group_lookup && !linked_candidates) stop("Peptide group lookup requires linked Candidates")
  pending <- tempfile("peptide-store-", tmpdir = dirname(peptide_stage_path(project)), fileext = ".sqlite")
  published <- FALSE
  on.exit(if (!published) unlink(c(pending, paste0(pending, "-journal"))), add = TRUE)
  db <- DBI::dbConnect(RSQLite::SQLite(), pending)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db), add = TRUE)
  # The database is private to this writer until it is closed and hashed.
  # Rolling back transactions in-process does not require a disk journal.
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  cache <- peptide_writer_cache_kib(budget)
  statements <- c("PRAGMA temp_store=FILE", paste0("PRAGMA cache_size=-", cache[["main"]]),
    paste0("PRAGMA temp.cache_size=-", cache[["temp"]]),
    "CREATE TABLE origins (id TEXT PRIMARY KEY, grp TEXT, seq TEXT, ordinal INTEGER, origin BLOB, peptide BLOB)",
    "CREATE TABLE incoming (id TEXT, grp TEXT, seq TEXT, ordinal INTEGER, origin BLOB, peptide BLOB, provenance BLOB, projection BLOB)",
    "CREATE TEMP TABLE grouping_pending (id TEXT NOT NULL, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL, payload_bytes INTEGER NOT NULL CHECK(payload_bytes >= 0))",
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
  projection_bytes <- origin_bytes <- projection_insert_sec <- max_origin_bytes <- 0
  max_projection_bytes <- max_projection_key_bytes <- 0
  ingest_profile <- run_progress_enabled()
  flush <- function() {
    if (!occupied) return(invisible(NULL))
    rows <- buffer[seq_len(occupied)]
    incoming <- data.frame(id = vapply(rows, `[[`, "", "id"), grp = vapply(rows, `[[`, "", "grp"),
      seq = vapply(rows, `[[`, "", "seq"), ordinal = ordinal - occupied + seq_len(occupied),
      origin = I(lapply(rows, `[[`, "origin")), peptide = I(lapply(rows, `[[`, "peptide")),
      provenance = I(lapply(rows, `[[`, "provenance")), projection = I(lapply(rows, `[[`, "projection")))
    peptide_store_transaction(db, {
      peptide_store_append(db, "incoming", incoming)
      DBI::dbExecute(db, paste("INSERT OR IGNORE INTO origins",
        "SELECT id, grp, seq, ordinal, origin, peptide FROM incoming ORDER BY ordinal"))
      projection_started <- if (ingest_profile) proc.time()[["elapsed"]] else NULL
      DBI::dbExecute(db, paste("INSERT INTO grouping_pending",
        "SELECT i.id, i.grp, i.seq, i.projection, length(i.projection) +",
        "coalesce(length(CAST(i.seq AS BLOB)), 0) FROM incoming i JOIN origins o",
        "ON o.id=i.id AND o.ordinal=i.ordinal ORDER BY i.ordinal"))
      if (ingest_profile) projection_insert_sec <<- projection_insert_sec +
        proc.time()[["elapsed"]] - projection_started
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
          projection = serialize(peptide_group_projection(o), NULL),
          reconstructions = vapply(p$provenance_occurrences, `[[`, "", "reconstruction_id"))
        bytes <<- bytes + sum(lengths(payload[c("origin", "peptide", "provenance", "projection")]))
        projection_bytes <<- projection_bytes + length(payload$projection)
        max_projection_bytes <<- max(max_projection_bytes, length(payload$projection))
        max_projection_key_bytes <<- max(max_projection_key_bytes,
          nchar(payload$id, type = "bytes") + nchar(payload$grp, type = "bytes"))
        origin_bytes <<- origin_bytes + length(payload$origin)
        max_origin_bytes <<- max(max_origin_bytes, length(payload$origin))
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
    batch_bytes_limit = byte_limit, max_batch_payload_bytes = max_batch_bytes,
    emitted_origin_bytes = origin_bytes, emitted_projection_bytes = projection_bytes,
    max_origin_bytes = max_origin_bytes,
    projection_insert_wall_sec = if (ingest_profile) projection_insert_sec else NULL))
  # Append projections in first-Origin order while ingesting.  Only after
  # ingestion, sort the small records into their group-ordered table.  This
  # avoids repeatedly rewriting randomly placed projection B-tree pages while
  # the large Origin/Peptide records are being written. Joining against the
  # accepted Origin ordinal retains its exact first-occurrence rule without a
  # second randomly written ID index.
  peptide_validate_projection_source_inventory(db)
  peptide_finalize_grouping_projection(db, project, byte_limit,
    max_projection_bytes, max_projection_key_bytes)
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
  peptide_store_group_candidates(project, db, resolved, policy, contract, batch,
    byte_limit, linked_candidates, pending, cache, max_origin_bytes, group_lookup, max_projection_key_bytes)
  fields <- c("statuses", "peptides", "origins", "candidates", "self_matches", "predictor_inputs")
  counts <- stats::setNames(vapply(fields, function(field) {
    table <- peptide_store_field(field)$table
    as.double(DBI::dbGetQuery(db, paste("SELECT COUNT(*) AS n FROM", table))$n)
  }, 0), fields)
  if (linked_candidates) run_progress_stage(project, "peptide_candidate_link_validation", {
    tick <- run_progress_tick(project, "peptide_candidate_link_validation")
    peptide_validate_candidate_links(db, tick, compact = TRUE)
  })
  run_progress_stage(project, "peptide_store_quick_check",
    stopifnot(identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok")))
  DBI::dbDisconnect(db)
  relative <- file.path("intermediate", basename(pending))
  record <- run_progress_stage(project, "peptide_store_checksum", event_checkpoint_record(project, relative),
    detail = list(file_bytes = unname(file.info(pending)$size)))
  metadata <- c(list(schema_version = contract$peptide_version, policy = policy,
    presenter_registry = registry, task_vocabulary = as.list(peptide_prediction_tasks()),
    prediction_evidence = peptide_prediction_evidence()), metadata)
  index <- structure(list(record = record, counts = counts, batch = batch, metadata = metadata,
    order = c("schema_version", "policy", "statuses", "peptides", "origins", "candidates",
      "self_matches", "presenter_registry", "predictor_inputs", "task_vocabulary",
      "prediction_evidence", "translation_artifact", "self_proteome_checksum")),
    class = if (group_lookup) c("neo_peptide_sqlite_v4", "neo_peptide_sqlite_v3") else
      if (linked_candidates) "neo_peptide_sqlite_v3" else "neo_peptide_sqlite_v2")
  event_atomic_rds(index, peptide_stage_path(project))
  published <- TRUE
  c(list(peptide_stage_output(project)), list(record))
}
