# Physical storage for source evidence. Scientific schemas and IDs are unchanged.
evidence_storage_version <- function() "source-evidence-parts-1"
evidence_paged_storage_version <- function() "source-evidence-parts-2"
evidence_fields <- function() c("event_evidence", "evidence_rows", "candidate_links", "candidate_eligibility")
evidence_is_index <- function(x) inherits(x, "neo_evidence_parts")

evidence_writer <- function(root, prefix, progress, paged_links = FALSE) {
  relative <- paste0("intermediate/", basename(tempfile(prefix, tmpdir = file.path(root, "intermediate"))))
  directory <- file.path(root, relative)
  if (!dir.create(directory, mode = "0700")) stop("Cannot stage evidence storage")
  path_db <- NULL
  ready <- FALSE
  on.exit(if (!ready) {
    if (!is.null(path_db) && DBI::dbIsValid(path_db)) DBI::dbDisconnect(path_db)
    unlink(directory, recursive = TRUE)
  }, add = TRUE)
  parts <- stats::setNames(vector("list", length(evidence_fields())), evidence_fields())
  path_relative <- if (paged_links) file.path(relative, "candidate-paths.sqlite") else NULL
  path_db <- if (paged_links) predictor_store_db(file.path(root, path_relative), write = TRUE) else NULL
  if (paged_links) {
    DBI::dbExecute(path_db, "PRAGMA synchronous=OFF")
    DBI::dbExecute(path_db, paste("CREATE TABLE candidate_paths (candidate TEXT NOT NULL,",
      "ordinal INTEGER NOT NULL, payload BLOB NOT NULL, PRIMARY KEY(candidate, ordinal)) WITHOUT ROWID"))
    DBI::dbExecute(path_db, paste("CREATE TABLE candidates (candidate TEXT PRIMARY KEY,",
      "sample TEXT NOT NULL, n INTEGER NOT NULL) WITHOUT ROWID"))
  }
  path_candidate <- NULL
  path_count <- 0
  paths_total <- 0
  path_batches <- 0
  append_paths <- function(candidate, rows) {
    if (!paged_links || !is.character(candidate$candidate_id) || length(candidate$candidate_id) != 1L ||
        is.na(candidate$candidate_id) || !nzchar(candidate$candidate_id) || length(rows) > 128L)
      stop("Invalid Candidate evidence path batch")
    if (!length(rows)) return(invisible(NULL))
    if (is.null(path_candidate)) path_candidate <<- candidate$candidate_id
    if (!identical(path_candidate, candidate$candidate_id)) stop("Interleaved Candidate evidence paths")
    n <- length(rows)
    peptide_store_transaction(path_db, peptide_store_append(path_db, "candidate_paths",
      data.frame(candidate = rep(candidate$candidate_id, n), ordinal = path_count + seq_len(n),
        payload = peptide_store_blobs(rows))))
    path_count <<- path_count + n
    paths_total <<- paths_total + n
    path_batches <<- path_batches + 1
    progress("candidate_paths", list(rows = n, batch = path_batches,
      batch_bytes = as.numeric(utils::object.size(rows))))
    invisible(NULL)
  }
  finish_candidate <- function(row) {
    if (!paged_links || !inherits(row, "neo_paged_evidence_link") || length(row$origin_paths) ||
        !is.numeric(row$path_count) || length(row$path_count) != 1L ||
        !is.finite(row$path_count) || row$path_count < 0 || row$path_count != floor(row$path_count) ||
        (!is.null(path_candidate) && !identical(path_candidate, row$candidate_id)) ||
        row$path_count != path_count) stop("Candidate evidence path inventory mismatch")
    peptide_store_append(path_db, "candidates", data.frame(candidate = row$candidate_id,
      sample = row$sample_id, n = row$path_count))
    path_candidate <<- NULL
    path_count <<- 0
    invisible(NULL)
  }
  append <- function(field, rows, bytes) {
    if (!length(rows)) return(invisible(NULL))
    if (paged_links && identical(field, "candidate_links") &&
        any(!vapply(rows, inherits, TRUE, "neo_paged_evidence_link")))
      stop("Expected paged Candidate evidence header")
    seqno <- length(parts[[field]]) + 1L
    path <- file.path(relative, sprintf("%s-%06d.rds", field, seqno))
    output <- file.path(root, path)
    # Individual typed Event records allow an ordered report or an ID query
    # to seek directly to the Event without decompressing unrelated records.
    indexed <- field == "event_evidence"
    con <- if (indexed) file(output, "wb") else gzfile(output, "wb", compression = 1L)
    on.exit(if (isOpen(con)) close(con), add = TRUE)
    offsets <- if (indexed) vapply(rows, function(row) {
      offset <- seek(con)
      serialize(row, con, version = 3L)
      offset
    }, 0) else {
      saveRDS(rows, con, version = 3L)
      NULL
    }
    # isOpen() cannot inspect a connection after it has been closed.
    on.exit(NULL)
    close(con)
    fields <- switch(field, event_evidence = c("event_id", "sample_id", "evidence_id", "source_event_role"),
      candidate_links = c("candidate_id", "sample_id"), candidate_eligibility = "candidate_id", character())
    keys <- stats::setNames(lapply(fields, function(key) vapply(rows, `[[`, "", key)), fields)
    parts[[field]][[seqno]] <<- list(record = somatic_stage_output(output, path),
      rows = length(rows), offsets = offsets, keys = keys)
    progress(field, list(rows = length(rows), batch = seqno, batch_bytes = bytes))
    invisible(NULL)
  }
  close_paths <- function() {
    if (!is.null(path_db) && DBI::dbIsValid(path_db)) DBI::dbDisconnect(path_db)
    invisible(NULL)
  }
  finish <- function(meta) {
    meta <- force(meta)
    if (!is.null(path_candidate) || path_count) stop("Incomplete Candidate evidence paths")
    if (paged_links) {
      totals <- DBI::dbGetQuery(path_db, paste("SELECT (SELECT count(*) FROM candidates) AS candidates,",
        "(SELECT count(*) FROM candidate_paths) AS paths"))
      headers <- sum(vapply(parts$candidate_links, `[[`, 0L, "rows"))
      invalid <- DBI::dbGetQuery(path_db, paste("SELECT c.candidate FROM candidates c",
        "LEFT JOIN candidate_paths p ON p.candidate = c.candidate GROUP BY c.candidate",
        "HAVING count(p.ordinal) <> c.n OR (c.n > 0 AND",
        "(min(p.ordinal) <> 1 OR max(p.ordinal) <> c.n)) LIMIT 1"))
      orphan <- DBI::dbGetQuery(path_db, paste("SELECT p.candidate FROM candidate_paths p",
        "LEFT JOIN candidates c ON c.candidate = p.candidate WHERE c.candidate IS NULL LIMIT 1"))
      if (totals$candidates[[1L]] != headers || totals$paths[[1L]] != paths_total ||
          nrow(invalid) || nrow(orphan)) stop("Candidate evidence path inventory mismatch")
      if (!identical(DBI::dbGetQuery(path_db, "PRAGMA quick_check")[[1L]], "ok"))
        stop("Invalid Candidate evidence path database")
      close_paths()
      path_record <- somatic_stage_output(file.path(root, path_relative), path_relative)
    }
    structure(c(meta, list(storage_version = if (paged_links) evidence_paged_storage_version() else
      evidence_storage_version(), parts = parts), if (paged_links)
        list(candidate_paths = list(record = path_record, count = paths_total))), class = "neo_evidence_parts")
  }
  ready <- TRUE
  list(append = append, append_paths = append_paths, finish_candidate = finish_candidate,
    finish = finish, close = close_paths, directory = directory, paged_links = paged_links)
}

evidence_output_records <- function(raw) {
  records <- lapply(evidence_fields(), function(field) lapply(raw$parts[[field]], `[[`, "record"))
  c(do.call(c, records), if (!is.null(raw$candidate_paths)) list(raw$candidate_paths$record))
}

evidence_validate_path_database <- function(raw, root) {
  record <- raw$candidate_paths$record
  verify_checkpoint_outputs(list(output_records = list(record)), root)
  db <- predictor_store_db(file.path(root, record$path))
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  totals <- DBI::dbGetQuery(db, paste("SELECT (SELECT count(*) FROM candidates) AS candidates,",
    "(SELECT count(*) FROM candidate_paths) AS paths"))
  headers <- sum(vapply(raw$parts$candidate_links, `[[`, 0L, "rows"))
  invalid <- DBI::dbGetQuery(db, paste("SELECT c.candidate FROM candidates c",
    "LEFT JOIN candidate_paths p ON p.candidate = c.candidate GROUP BY c.candidate",
    "HAVING count(p.ordinal) <> c.n OR (c.n > 0 AND",
    "(min(p.ordinal) <> 1 OR max(p.ordinal) <> c.n)) LIMIT 1"))
  orphan <- DBI::dbGetQuery(db, paste("SELECT p.candidate FROM candidate_paths p",
    "LEFT JOIN candidates c ON c.candidate = p.candidate WHERE c.candidate IS NULL LIMIT 1"))
  if (totals$candidates[[1L]] != headers || totals$paths[[1L]] != raw$candidate_paths$count ||
      nrow(invalid) || nrow(orphan)) stop("Candidate evidence path inventory mismatch")
  DBI::dbExecute(db, "CREATE TEMP TABLE seen_evidence_headers (candidate TEXT PRIMARY KEY) WITHOUT ROWID")
  for (part in raw$parts$candidate_links) {
    ids <- part$keys$candidate_id
    samples <- part$keys$sample_id
    if (length(ids)) for (first in seq.int(1L, length(ids), by = 256L)) {
      at <- seq.int(first, min(first + 255L, length(ids)))
      marks <- paste(rep("?", length(at)), collapse = ",")
      found <- DBI::dbGetQuery(db, paste0("SELECT candidate, sample FROM candidates WHERE candidate IN (",
        marks, ")"), params = as.list(ids[at]))
      pos <- match(ids[at], found$candidate)
      if (anyNA(pos) || !identical(samples[at], found$sample[pos]))
        stop("Candidate evidence path identity mismatch")
      tryCatch(peptide_store_transaction(db,
          peptide_store_append(db, "seen_evidence_headers", data.frame(candidate = ids[at]))),
        error = function(e) stop("Duplicate Candidate evidence path header", call. = FALSE))
    }
  }
  invisible(TRUE)
}

evidence_validate_index <- function(raw, root, registered) {
  if (!is.character(raw$storage_version) || length(raw$storage_version) != 1L ||
      is.na(raw$storage_version) || !raw$storage_version %in% c(evidence_storage_version(), evidence_paged_storage_version()) ||
      !identical(names(raw$parts), evidence_fields())) stop("Unsupported evidence storage index")
  if (identical(raw$storage_version, evidence_storage_version()) && !is.null(raw$candidate_paths))
    stop("Unexpected Candidate evidence path index")
  if (identical(raw$storage_version, evidence_paged_storage_version()) &&
      (!is.list(raw$candidate_paths) || !is.list(raw$candidate_paths$record) ||
       length(raw$candidate_paths$count) != 1L || !is.numeric(raw$candidate_paths$count) ||
       !is.finite(raw$candidate_paths$count) || raw$candidate_paths$count < 0 ||
       raw$candidate_paths$count != floor(raw$candidate_paths$count))) stop("Invalid Candidate evidence path index")
  expected <- evidence_output_records(raw)
  index_files <- c("intermediate/input_evidence.rds", "intermediate/somatic_eligibility.rds")
  registered <- Filter(function(r) !r$path %in% index_files, registered)
  # Checkpoint output records parsed from JSON retain the same types and order.
  if (anyDuplicated(vapply(expected, `[[`, "", "path")) || !identical(expected, registered)) stop("Evidence parts do not match the checkpoint")
  for (field in evidence_fields()) for (part in raw$parts[[field]]) {
    if (length(part$rows) != 1L || part$rows < 1L ||
        any(lengths(part$keys) != part$rows) ||
        (identical(raw$storage_version, evidence_paged_storage_version()) && field == "candidate_links" &&
          !identical(names(part$keys), c("candidate_id", "sample_id"))) ||
        (field == "event_evidence" && (length(part$offsets) != part$rows ||
          any(!is.finite(part$offsets)) || part$offsets[[1L]] != 0 ||
          is.unsorted(part$offsets, strictly = TRUE))))
      stop("Invalid evidence part index")
  }
  if (identical(raw$storage_version, evidence_paged_storage_version()))
    evidence_validate_path_database(raw, root)
  attr(raw, "evidence_root") <- root
  raw
}

evidence_keys <- function(raw, field, key) {
  if (!evidence_is_index(raw)) return(vapply(raw[[field]], `[[`, "", key))
  as.character(unlist(lapply(raw$parts[[field]], function(part) part$keys[[key]]), use.names = FALSE))
}

evidence_layout <- function(raw, field) {
  parts <- raw$parts[[field]]
  sizes <- vapply(parts, `[[`, 0L, "rows")
  list(start = c(0, cumsum(sizes)), part = parts)
}

# One open Event connection or one decompressed non-Event part per accessor.
# Internal consumers explicitly close it on completion, including on error.
evidence_accessor <- function(raw, field) {
  if (!evidence_is_index(raw)) return(list(at = function(i) raw[[field]][[i]], close = function() NULL))
  layout <- evidence_layout(raw, field)
  root <- attr(raw, "evidence_root", exact = TRUE)
  current <- 0L
  verified <- rep(FALSE, length(layout$part))
  connection <- NULL
  rows <- NULL
  path_db <- NULL
  close_part <- function() {
    if (!is.null(connection)) close(connection)
    connection <<- NULL
    rows <<- NULL
    current <<- 0L
  }
  at <- function(i) {
    part <- findInterval(i - 1L, layout$start)
    spec <- layout$part[[part]]
    if (current != part) {
      close_part()
      if (!verified[[part]]) {
        verify_checkpoint_outputs(list(output_records = list(spec$record)), root)
        verified[[part]] <<- TRUE
      }
      path <- file.path(root, spec$record$path)
      if (field == "event_evidence") connection <<- file(path, "rb") else {
        rows <<- readRDS(path)
        if (length(rows) != spec$rows) stop("Evidence part row count mismatch")
        for (key in names(spec$keys))
          if (!identical(vapply(rows, `[[`, "", key), spec$keys[[key]])) stop("Evidence part key mismatch")
      }
      current <<- part
    }
    row <- i - layout$start[[part]]
    if (field == "event_evidence") {
      seek(connection, spec$offsets[[row]], origin = "start")
      value <- unserialize(connection)
      if (!identical(value$event_id, spec$keys$event_id[[row]]) ||
          !identical(value$evidence_id, spec$keys$evidence_id[[row]]) ||
          !identical(value$sample_id, spec$keys$sample_id[[row]]) ||
          !identical(value$source_event_role, spec$keys$source_event_role[[row]]))
        stop("Event evidence index mismatch")
      return(value)
    }
    value <- rows[[row]]
    if (field == "candidate_links" && identical(raw$storage_version, evidence_paged_storage_version())) {
      if (!inherits(value, "neo_paged_evidence_link") || length(value$origin_paths) ||
          !is.numeric(value$path_count) || length(value$path_count) != 1L ||
          !is.finite(value$path_count) || value$path_count < 0 || value$path_count != floor(value$path_count))
        stop("Invalid Candidate evidence path header")
      if (is.null(path_db)) {
        verify_checkpoint_outputs(list(output_records = list(raw$candidate_paths$record)), root)
        path_db <<- predictor_store_db(file.path(root, raw$candidate_paths$record$path))
      }
      found <- DBI::dbGetQuery(path_db, "SELECT sample, n FROM candidates WHERE candidate = ?",
        params = list(value$candidate_id))
      if (nrow(found) != 1L || !identical(found$sample[[1L]], value$sample_id) ||
          found$n[[1L]] != value$path_count) stop("Candidate evidence path inventory mismatch")
      paths <- vector("list", value$path_count)
      offset <- 0
      repeat {
        page <- DBI::dbGetQuery(path_db, paste("SELECT ordinal, payload FROM candidate_paths",
          "WHERE candidate = ? AND ordinal > ? ORDER BY ordinal LIMIT 128"),
          params = list(value$candidate_id, offset))
        if (!nrow(page)) break
        at <- offset + seq_len(nrow(page))
        if (tail(at, 1L) > value$path_count || !identical(as.numeric(page$ordinal), as.numeric(at)))
          stop("Candidate evidence path order mismatch")
        paths[at] <- peptide_store_decode(page$payload)
        offset <- offset + nrow(page)
      }
      if (offset != value$path_count) stop("Candidate evidence path count mismatch")
      value <- list(candidate_id = value$candidate_id, sample_id = value$sample_id, origin_paths = paths)
    }
    value
  }
  list(at = at, close = function() {
    close_part()
    if (!is.null(path_db) && DBI::dbIsValid(path_db)) DBI::dbDisconnect(path_db)
    path_db <<- NULL
    invisible(NULL)
  })
}

evidence_apply <- function(raw, field, consume) {
  if (!evidence_is_index(raw)) {
    if (length(raw[[field]])) consume(raw[[field]])
  } else {
    reader <- evidence_accessor(raw, field)
    on.exit(reader$close(), add = TRUE)
    layout <- evidence_layout(raw, field)
    for (part in seq_along(layout$part)) {
      rows <- lapply(seq.int(layout$start[[part]] + 1L, layout$start[[part + 1L]]), reader$at)
      consume(rows)
    }
  }
  invisible(NULL)
}

evidence_getter <- function(raw, field, key, projection = NULL, disk = NULL) {
  ids <- evidence_keys(raw, field, key)
  if (anyDuplicated(ids)) stop("Duplicate evidence index key")
  if (is.null(disk)) disk <- evidence_is_index(raw) && length(ids) > 100000L
  index_db <- NULL
  index_path <- NULL
  if (disk) {
    index_path <- tempfile("evidence-lookup-", fileext = ".sqlite")
    index_db <- DBI::dbConnect(RSQLite::SQLite(), index_path)
    ready <- FALSE
    on.exit(if (!ready) {
      if (DBI::dbIsValid(index_db)) DBI::dbDisconnect(index_db)
      unlink(c(index_path, paste0(index_path, "-journal")))
    }, add = TRUE)
    DBI::dbExecute(index_db, "PRAGMA cache_size=-8192")
    DBI::dbExecute(index_db, "PRAGMA synchronous=OFF")
    DBI::dbExecute(index_db, "CREATE TABLE members (id TEXT PRIMARY KEY, position INTEGER NOT NULL) WITHOUT ROWID")
    DBI::dbWithTransaction(index_db, {
      stmt <- DBI::dbSendStatement(index_db, "INSERT INTO members (id, position) VALUES (?, ?)")
      tryCatch({
        if (length(ids)) for (first in seq.int(1L, length(ids), by = 4096L)) {
          at <- seq.int(first, min(first + 4095L, length(ids)))
          DBI::dbBind(stmt, list(ids[at], at))
        }
      }, finally = DBI::dbClearResult(stmt))
    })
    index <- NULL
  } else index <- external_value_index(ids, as.list(seq_along(ids)))
  rm(ids)
  accessor <- evidence_accessor(raw, field)
  if (disk) ready <- TRUE
  # A small projected cache avoids repeated random reads for the same Event
  # across HLA candidates. The lifetime and selected fields are explicit.
  cache <- new.env(parent = emptyenv())
  size <- 0
  get <- function(id) {
    i <- if (disk) {
      if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) return(NULL)
      found <- DBI::dbGetQuery(index_db, "SELECT position FROM members WHERE id = ?", params = list(id))
      if (nrow(found)) found$position[[1L]] else NULL
    } else index[[id]]
    if (is.null(i)) return(NULL)
    value <- cache[[id]]
    if (!is.null(value)) return(value)
    value <- accessor$at(i)
    if (!is.null(projection)) value <- value[projection]
    if (!is.null(projection)) {
      bytes <- as.numeric(utils::object.size(value))
      if (size + bytes > 4 * 1024^2) {
        cache <<- new.env(parent = emptyenv())
        size <<- 0
      }
      if (bytes <= 4 * 1024^2) {
        cache[[id]] <- value
        size <<- size + bytes
      }
    }
    value
  }
  list(get = get, close = function() {
    accessor$close()
    if (!is.null(index_db) && DBI::dbIsValid(index_db)) DBI::dbDisconnect(index_db)
    if (!is.null(index_path)) unlink(c(index_path, paste0(index_path, "-journal")))
    invisible(NULL)
  })
}

evidence_subset <- function(raw, field, key, ids) {
  if (!evidence_is_index(raw)) return(Filter(function(r) r[[key]] %in% ids, raw[[field]]))
  if (!length(ids)) return(list())
  keys <- evidence_keys(raw, field, key)
  if (length(keys)) {
    reader <- evidence_accessor(raw, field)
    on.exit(reader$close(), add = TRUE)
    return(lapply(which(keys %in% ids), reader$at))
  }
  # Metric IDs remain searchable without keeping a 25x global identifier index.
  result <- list()
  evidence_apply(raw, field, function(batch) {
    result <<- c(result, Filter(function(r) r[[key]] %in% ids, batch))
  })
  result
}

evidence_materialize <- function(raw, fields = NULL) {
  if (!evidence_is_index(raw)) return(if (is.null(fields)) raw else raw[intersect(fields, names(raw))])
  meta <- raw[setdiff(names(raw), c("storage_version", "parts", "candidate_paths"))]
  available <- names(meta)
  # Keep legacy order and shape for explicit full-object access.
  available <- if ("policy" %in% available) c(available, "candidate_eligibility") else
    append(append(available, c("event_evidence", "evidence_rows"), after = 2L),
      "candidate_links", after = 6L)
  materialize <- function(field) {
    if (!field %in% evidence_fields()) return(meta[[field]])
    layout <- evidence_layout(raw, field)
    rows <- vector("list", utils::tail(layout$start, 1L))
    offset <- 0L
    evidence_apply(raw, field, function(batch) {
      rows[offset + seq_along(batch)] <<- batch
      offset <<- offset + length(batch)
    })
    rows
  }
  if (!is.null(fields)) available <- intersect(fields, available)
  stats::setNames(lapply(available, materialize), available)
}

# Generate one Event and its 25 measurements at a time. Both count and
# estimated object bytes bound the accumulated batch; a single large record
# is indivisible. Keep only the compact relation keys for candidate linking.
evidence_construct <- function(events, peptide, sources, run_id, writer, budget = wgs_memory_budget()) {
  somatic_validate_source_targets(sources, events)
  indexed_events <- inherits(events, "neo_export_event_store")
  if (!indexed_events) {
    ids <- vapply(events, `[[`, "", "event_id")
    if (anyDuplicated(ids)) stop("Duplicate Event identity")
  }
  cn_sources <- Filter(function(x) x$kind == "facets_cn", sources)
  segments <- stats::setNames(lapply(cn_sources, somatic_facets_segments),
    vapply(cn_sources, `[[`, "", "sample_id"))
  interval <- lapply(segments, somatic_cn_index)
  source_index <- somatic_index_sources(sources)
  expression <- somatic_expression_records(sources, peptide$origins, peptide$origin_visit)
  relation_path <- tempfile("evidence-relations-", fileext = ".sqlite")
  relations <- DBI::dbConnect(RSQLite::SQLite(), relation_path)
  on.exit({
    DBI::dbDisconnect(relations)
    unlink(c(relation_path, paste0(relation_path, "-journal")))
  }, add = TRUE)
  DBI::dbExecute(relations, "PRAGMA cache_size=-8192")
  DBI::dbExecute(relations, "PRAGMA synchronous=OFF")
  DBI::dbExecute(relations, paste("CREATE TABLE event_relations (",
    "event_id TEXT PRIMARY KEY, evidence_id TEXT NOT NULL,",
    "source_event_role TEXT NOT NULL, sample_id TEXT NOT NULL) WITHOUT ROWID"))
  size <- budget$record_batch
  batch_events <- batch_rows <- vector("list", size)
  count <- 0L
  bytes <- 0
  flush <- function() {
    if (!count) return(invisible(NULL))
    used <- seq_len(count)
    saved_events <- batch_events[used]
    writer$append("event_evidence", saved_events, bytes)
    writer$append("evidence_rows", do.call(c, batch_rows[used]), bytes)
    DBI::dbWithTransaction(relations, DBI::dbAppendTable(relations, "event_relations", data.frame(
      event_id = vapply(saved_events, `[[`, "", "event_id"),
      evidence_id = vapply(saved_events, `[[`, "", "evidence_id"),
      source_event_role = vapply(saved_events, `[[`, "", "source_event_role"),
      sample_id = vapply(saved_events, `[[`, "", "sample_id"))))
    batch_events <<- batch_rows <<- vector("list", size)
    count <<- 0L
    bytes <<- 0
  }
  generate <- function(page) for (event in page) {
    record <- somatic_event_record(event, source_index, interval)
    metrics <- somatic_event_metric_rows(event, record)
    if (length(metrics) != 25L || anyDuplicated(vapply(metrics, `[[`, "", "evidence_id")) ||
        any(vapply(metrics, function(row) !identical(row$target_id, record$event_id) ||
          !identical(row$sample_id, record$sample_id), TRUE)))
      stop("Invalid Event metric records")
    if (!is.null(run_id)) {
      record$run_id <- run_id
      metrics <- lapply(metrics, function(row) { row$run_id <- run_id; row })
    }
    weight <- as.numeric(utils::object.size(record)) + as.numeric(utils::object.size(metrics))
    if (count == size || (count && bytes + weight > budget$byte_batch)) flush()
    count <<- count + 1L
    bytes <<- bytes + weight
    batch_events[[count]] <<- record
    batch_rows[[count]] <<- metrics
  }
  if (indexed_events) events$visit_original(generate) else generate(events)
  flush()
  # Expression records follow all Event metric rows in the historical order.
  expression_batch <- list()
  expression_bytes <- 0
  write_expression <- function() {
    writer$append("evidence_rows", expression_batch, expression_bytes)
    expression_batch <<- list()
    expression_bytes <<- 0
  }
  for (item in expression) somatic_expression_metrics(item, function(row) {
    if (!is.null(run_id)) row$run_id <- run_id
    weight <- as.numeric(utils::object.size(row))
    if (length(expression_batch) == size ||
        (length(expression_batch) && expression_bytes + weight > budget$byte_batch)) write_expression()
    expression_batch[[length(expression_batch) + 1L]] <<- row
    expression_bytes <<- expression_bytes + weight
  })
  write_expression()
  find_relations <- function(ids) {
    values <- vector("list", length(ids))
    names(values) <- ids
    if (length(ids)) for (start in seq.int(1L, length(ids), by = 256L)) {
      page <- ids[seq.int(start, min(start + 255L, length(ids)))]
      marks <- paste(rep("?", length(page)), collapse = ",")
      rows <- DBI::dbGetQuery(relations, paste0(
        "SELECT event_id, evidence_id, source_event_role, sample_id FROM event_relations WHERE event_id IN (",
        marks, ")"), params = as.list(page))
      for (i in seq_len(nrow(rows))) values[[rows$event_id[[i]]]] <- list(
        evidence_id = rows$evidence_id[[i]], source_event_role = rows$source_event_role[[i]],
        sample_id = rows$sample_id[[i]])
    }
    values
  }
  compose <- somatic_link_projector(peptide$origins, peptide$peptides, find_relations, expression, sources)
  if (!is.function(peptide$candidates) && anyDuplicated(vapply(peptide$candidates, `[[`, "", "candidate_id")))
    stop("Duplicate candidate identity in evidence links")
  evidence_write_records(function(accept) {
    emit <- function(batch) for (candidate in batch) {
      if (isTRUE(writer$paged_links)) {
        header <- compose(list(candidate), candidate_links = peptide$candidate_links,
          path_sink = writer$append_paths)
        writer$finish_candidate(header[[1L]])
        accept(header)
      } else accept(compose(list(candidate)))
    }
    if (is.function(peptide$candidates)) peptide$candidates(emit) else emit(peptide$candidates)
  }, writer, "candidate_links", budget)
  list(schema_version = somatic_evidence_version(), run_id = run_id,
    expression_evidence = expression, cn_segments = do.call(c, unname(segments)),
    source_provenance = lapply(sources, somatic_source_provenance))
}

evidence_write_parallel <- function(n, get, writer, field, budget = wgs_memory_budget()) {
  evidence_write_records(function(accept) {
    for (i in seq_len(n)) accept(list(get(i)))
  }, writer, field, budget)
}

evidence_write_records <- function(visit, writer, field, budget) {
  rows <- list()
  bytes <- 0
  visit(function(batch) {
    for (record in batch) {
      weight <- as.numeric(utils::object.size(record))
      if (length(rows) >= budget$record_batch || (length(rows) && bytes + weight > budget$byte_batch)) {
        writer$append(field, rows, bytes)
        rows <<- list()
        bytes <<- 0
      }
      rows[[length(rows) + 1L]] <<- record
      bytes <<- bytes + weight
    }
  })
  writer$append(field, rows, bytes)
  invisible(NULL)
}
