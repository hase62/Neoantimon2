# Reconstruction and translation retain their ordered, typed records in an
# immutable SQLite database when the output cannot fit in one bounded batch.
# The legacy RDS name holds either the old list or a checksum-bound index.
context_store_count <- function(value) {
  if (inherits(value, "neo_context_store")) value$index$count else length(value)
}

context_store_visit <- function(value, visit, by_id = FALSE) {
  if (!inherits(value, "neo_context_store")) {
    if (length(value)) visit(value)
    return(invisible(NULL))
  }
  with_peptide_store(value, function(db) {
    index <- value$index
    batch <- max(1L, min(256L, floor(wgs_memory_budget()$byte_batch / max(1, index$max_record_bytes))))
    order_by <- if (by_id || index$sort_records) "id, ordinal" else "ordinal"
    cursor <- DBI::dbSendQuery(db, paste("SELECT id, transcript, payload FROM contexts ORDER BY", order_by))
    on.exit(DBI::dbClearResult(cursor), add = TRUE)
    count <- 0
    repeat {
      page <- DBI::dbFetch(cursor, n = batch)
      if (!nrow(page)) break
      rows <- lapply(as.list(page$payload), function(blob) unserialize(memDecompress(blob, "gzip")))
      if (!identical(vapply(rows, `[[`, "", "reconstruction_id"), page$id) ||
          !identical(vapply(rows, `[[`, "", "transcript_id"), page$transcript))
        stop("Context index identity mismatch")
      visit(rows)
      count <- count + length(rows)
    }
    if (count != index$count) stop("Context checkpoint record count mismatch")
  })
}

context_transcript_ids <- function(value) {
  if (!inherits(value, "neo_context_store"))
    return(sort(unique(vapply(value, `[[`, "", "transcript_id")), method = "radix"))
  with_peptide_store(value, function(db) DBI::dbGetQuery(db,
    "SELECT DISTINCT transcript FROM contexts ORDER BY transcript")$transcript)
}

context_store_materialize <- function(value) {
  if (!inherits(value, "neo_context_store")) return(value)
  rows <- vector("list", context_store_count(value))
  offset <- 0
  context_store_visit(value, function(page) {
    rows[offset + seq_along(page)] <<- page
    offset <<- offset + length(page)
  })
  rows
}

context_peptide_profile <- function(contexts) {
  if (inherits(contexts, "neo_context_store")) return(contexts$index$profile)
  sec <- Filter(function(x) length(x$translation$spec$sec_aa_positions) > 0L, contexts)
  list(has_sec = length(sec) > 0L, literal_u = all(vapply(sec, context_literal_u, TRUE)),
    long_protein = any(vapply(contexts, function(x)
      isTRUE(nchar(x$translation$mutant_protein) > 4096L), TRUE)))
}

context_literal_u <- function(context) {
  spec <- context$translation$spec
  !is.null(spec$reference_protein_catalog) && all(substring(spec$reference_protein_catalog,
    spec$sec_aa_positions, spec$sec_aa_positions) == "U")
}

context_open_artifact <- function(root, relative, records, verified = FALSE) {
  marker <- Filter(function(record) identical(record$path, relative), records)
  if (length(marker) != 1L) stop("Unregistered context artifact")
  if (!verified) verify_checkpoint_outputs(list(output_records = records), root)
  index <- readRDS(file.path(root, relative))
  if (!inherits(index, "neo_context_sqlite_v1")) {
    if (length(records) != 1L) stop("Context checkpoint inventory differs from its representation")
    return(index)
  }
  natural <- function(value) is.numeric(value) && length(value) == 1L && is.finite(value) &&
    value >= 0 && value == floor(value)
  if (length(records) != 2L || !identical(index$record, records[[2L]]) ||
      !grepl("^intermediate/context-store-[a-zA-Z0-9]+[.]sqlite$", index$record$path) ||
      !identical(index$codec, "gzip-xdr") ||
      !natural(index$count) || !natural(index$max_record_bytes) ||
      !(identical(index$sort_records, TRUE) || identical(index$sort_records, FALSE)) ||
      (index$count > 0 && !index$max_record_bytes) ||
      !identical(names(index$profile), c("has_sec", "literal_u", "long_protein")) ||
      !all(vapply(index$profile, function(x) identical(x, TRUE) || identical(x, FALSE), TRUE)))
    stop("Invalid SQLite context inventory")
  structure(list(index = index, path = file.path(root, index$record$path)), class = "neo_context_store")
}

context_read_stage <- function(project, step, relative, manifest = read_manifest(project$path)) {
  cp <- Filter(function(x) identical(x$step_id, step), manifest$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED") stop("Context checkpoint missing: ", step)
  context_open_artifact(project$path, relative, cp[[1L]]$output_records)
}

context_write_stage <- function(project, relative, produce, translated = FALSE, sort_records = FALSE,
                                budget = wgs_memory_budget()) {
  mode <- Sys.getenv("NEO_CONTEXT_STORAGE", "auto")
  if (!mode %in% c("auto", "sqlite", "legacy")) stop("Invalid NEO_CONTEXT_STORAGE")
  target <- file.path(project$path, relative)
  pending <- tempfile("context-store-", tmpdir = dirname(target), fileext = ".sqlite")
  db <- NULL
  published <- FALSE
  on.exit({
    if (!is.null(db) && DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    if (!published) unlink(c(pending, paste0(pending, "-journal")))
  }, add = TRUE)
  buffer <- list()
  count <- 0
  bytes <- 0
  batches <- 0L
  max_payload <- 0
  max_buffer <- 0
  max_page_payload <- 0
  profile <- list(has_sec = FALSE, literal_u = TRUE, long_protein = FALSE)
  flush <- function() {
    if (!length(buffer)) return(invisible(NULL))
    if (is.null(db)) {
      db <<- DBI::dbConnect(RSQLite::SQLite(), pending)
      DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
      DBI::dbExecute(db, "PRAGMA temp_store=FILE")
      DBI::dbExecute(db, "PRAGMA cache_size=-32768")
      DBI::dbExecute(db, paste("CREATE TABLE contexts (ordinal INTEGER PRIMARY KEY,",
        "id TEXT NOT NULL, transcript TEXT NOT NULL, payload BLOB NOT NULL)"))
    }
    sizes <- numeric(length(buffer))
    payload <- I(lapply(seq_along(buffer), function(i) {
      serialized <- serialize(buffer[[i]], NULL)
      sizes[[i]] <<- length(serialized)
      memCompress(serialized, "gzip")
    }))
    max_payload <<- max(max_payload, sizes)
    max_page_payload <<- max(max_page_payload, sum(lengths(payload)))
    batches <<- batches + 1L
    data <- data.frame(ordinal = count - length(buffer) + seq_along(buffer),
      id = vapply(buffer, `[[`, "", "reconstruction_id"),
      transcript = vapply(buffer, `[[`, "", "transcript_id"), payload = payload)
    DBI::dbWithTransaction(db, DBI::dbAppendTable(db, "contexts", data))
    buffer <<- list()
    bytes <<- 0
  }
  tick <- run_progress_tick(project, if (translated) "translation_context_batch" else "reconstruction_context_batch")
  produce(function(row) {
    count <<- count + 1
    buffer[[length(buffer) + 1L]] <<- row
    if (translated) {
      if (length(row$translation$spec$sec_aa_positions)) {
        profile$has_sec <<- TRUE
        profile$literal_u <<- profile$literal_u && context_literal_u(row)
      }
      if (isTRUE(nchar(row$translation$mutant_protein) > 4096L)) profile$long_protein <<- TRUE
    }
    if (mode != "legacy") {
      bytes <<- bytes + as.numeric(utils::object.size(row))
      max_buffer <<- max(max_buffer, bytes)
      if (length(buffer) >= min(256L, budget$record_batch) || bytes >= budget$byte_batch / 4) flush()
    }
    tick(count, list(contexts = count, batches = batches,
      buffered_records = length(buffer), max_buffer_bytes = max_buffer))
  })
  if ((is.null(db) && mode != "sqlite") || !count) {
    if (sort_records) buffer <- buffer[order(vapply(buffer, `[[`, "", "reconstruction_id"), method = "radix")]
    event_atomic_rds(buffer, target)
    return(list(value = buffer, records = list(event_checkpoint_record(project, relative)), batches = 0L,
      max_buffer_bytes = max_buffer, max_batch_payload_bytes = max_page_payload))
  }
  flush()
  # Keep the stable order of repeated reconstruction IDs.
  DBI::dbExecute(db, "CREATE INDEX context_order ON contexts (id, ordinal)")
  DBI::dbExecute(db, "CREATE INDEX context_transcripts ON contexts (transcript)")
  if (!identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok")) stop("Invalid context database")
  DBI::dbDisconnect(db)
  record <- event_checkpoint_record(project, file.path("intermediate", basename(pending)))
  index <- structure(list(record = record, codec = "gzip-xdr", count = count, max_record_bytes = max_payload,
    sort_records = sort_records, profile = profile), class = "neo_context_sqlite_v1")
  event_atomic_rds(index, target)
  published <- TRUE
  records <- list(event_checkpoint_record(project, relative), record)
  list(value = context_open_artifact(project$path, relative, records, verified = TRUE),
    records = records, batches = batches, max_buffer_bytes = max_buffer, max_batch_payload_bytes = max_page_payload)
}
