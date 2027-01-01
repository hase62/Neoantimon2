# Physical storage for source evidence. Scientific schemas and IDs are unchanged.
evidence_storage_version <- function() "source-evidence-parts-1"
evidence_fields <- function() c("event_evidence", "evidence_rows", "candidate_links", "candidate_eligibility")
evidence_is_index <- function(x) inherits(x, "neo_evidence_parts")

evidence_writer <- function(root, prefix, progress) {
  relative <- paste0("intermediate/", basename(tempfile(prefix, tmpdir = file.path(root, "intermediate"))))
  directory <- file.path(root, relative)
  if (!dir.create(directory, mode = "0700")) stop("Cannot stage evidence storage")
  parts <- stats::setNames(vector("list", length(evidence_fields())), evidence_fields())
  append <- function(field, rows, bytes) {
    if (!length(rows)) return(invisible(NULL))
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
  finish <- function(meta) structure(c(meta, list(storage_version = evidence_storage_version(), parts = parts)),
    class = "neo_evidence_parts")
  list(append = append, finish = finish, directory = directory)
}

evidence_output_records <- function(raw) {
  records <- lapply(evidence_fields(), function(field) lapply(raw$parts[[field]], `[[`, "record"))
  do.call(c, records)
}

evidence_validate_index <- function(raw, root, registered) {
  if (!identical(raw$storage_version, evidence_storage_version()) ||
      !identical(names(raw$parts), evidence_fields())) stop("Unsupported evidence storage index")
  expected <- evidence_output_records(raw)
  index_files <- c("intermediate/input_evidence.rds", "intermediate/somatic_eligibility.rds")
  registered <- Filter(function(r) !r$path %in% index_files, registered)
  # Checkpoint output records parsed from JSON retain the same types and order.
  if (anyDuplicated(vapply(expected, `[[`, "", "path")) || !identical(expected, registered)) stop("Evidence parts do not match the checkpoint")
  for (field in evidence_fields()) for (part in raw$parts[[field]]) {
    if (length(part$rows) != 1L || part$rows < 1L ||
        any(lengths(part$keys) != part$rows) ||
        (field == "event_evidence" && (length(part$offsets) != part$rows ||
          any(!is.finite(part$offsets)) || part$offsets[[1L]] != 0 ||
          is.unsorted(part$offsets, strictly = TRUE))))
      stop("Invalid evidence part index")
  }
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
    rows[[row]]
  }
  list(at = at, close = close_part)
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
  meta <- raw[setdiff(names(raw), c("storage_version", "parts"))]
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
    emit <- function(batch) for (candidate in batch) accept(compose(list(candidate)))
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
