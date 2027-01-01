external_export_page_size <- function(maximum, count = 256L) {
  if (is.na(maximum)) maximum <- 1
  max(1L, min(256L, count, floor(wgs_memory_budget()$byte_batch / (4 * max(1, maximum)))))
}

# This is a private index of an already validated runtime snapshot. It is
# discarded with the worker and never registered as a scientific checkpoint.
external_event_store <- function(report = FALSE) {
  path <- tempfile("export-events-", fileext = ".sqlite")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  close <- function() {
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    unlink(c(path, paste0(path, "-journal")))
    invisible(NULL)
  }
  ready <- FALSE
  on.exit(if (!ready) close())
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  # A failed private index is discarded and rebuilt from verified inputs.
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  definition <- if (report)
    paste(", ordinal INTEGER NOT NULL, report_ref TEXT NOT NULL, sample_id TEXT,",
      "event_role TEXT NOT NULL, summary BLOB NOT NULL") else ", ordinal INTEGER NOT NULL"
  DBI::dbExecute(db, paste0("CREATE TABLE events (id TEXT PRIMARY KEY",
    definition, ", canonical_id TEXT, payload BLOB NOT NULL) WITHOUT ROWID"))
  DBI::dbExecute(db, "CREATE UNIQUE INDEX events_by_ordinal ON events(ordinal)")
  required <- c("event_id", "sample_id")
  payload <- count <- maximum <- 0
  check_primary <- FALSE
  enforce_primary <- function() {
    if (count) stop("Cannot enable Event primary-key validation after insertion")
    if (!check_primary) {
      DBI::dbExecute(db, "CREATE UNIQUE INDEX events_by_canonical_id ON events(canonical_id)")
      check_primary <<- TRUE
    }
    invisible(NULL)
  }
  append <- function(rows) {
    blobs <- peptide_store_blobs(rows)
    page <- data.frame(id = vapply(rows, `[[`, "", "event_id"), payload = blobs)
    page$ordinal <- count + seq_along(rows)
    if (check_primary) {
      page$canonical_id <- stringi::stri_trans_nfc(enc2utf8(page$id))
      if (anyNA(page$canonical_id)) stop("Invalid UTF-8")
    }
    if (report) {
      page$report_ref <- vapply(page$id, function(id) report_event_ref("core", id), "")
      page$sample_id <- vapply(rows, function(row) report_scalar(row$sample_id), "")
      page$event_role <- vapply(rows, function(row) report_scalar(row$event_role, "unknown"), "")
      summary <- unname(Map(function(row, ref) {
        node <- report_event_node("core", row$event_id, row, ref)
        node$raw <- NULL
        node
      }, rows, page$report_ref))
      page$summary <- peptide_store_blobs(summary)
    }
    DBI::dbAppendTable(db, "events", page)
    maximum <<- max(maximum, lengths(blobs))
    required <<- external_fields(rows, required)
    payload <<- payload + external_array_payload_bytes(rows)
    count <<- count + length(rows)
    invisible(NULL)
  }
  visit <- function(consume, report_refs = FALSE) {
    if (report_refs && !report) stop("Event report index is unavailable")
    n <- peptide_store_rows(db, "events", "id",
      function(page) {
        rows <- peptide_store_decode(page$payload)
        if (report_refs) consume(rows, page$report_ref) else consume(rows)
        FALSE
      }, external_export_page_size(maximum))
    if (n != count) stop("Export Event inventory size mismatch")
    invisible(NULL)
  }
  visit_original <- function(consume) {
    n <- peptide_store_rows(db, "events", "ordinal", function(page) {
      consume(peptide_store_decode(page$payload))
      FALSE
    }, external_export_page_size(maximum))
    if (n != count) stop("Event inventory size mismatch")
    invisible(NULL)
  }
  visit_summary <- function(consume) {
    if (!report) stop("Event report index is unavailable")
    n <- peptide_store_rows(db, "events", "id", function(page) {
      consume(peptide_store_decode(page$summary))
      FALSE
    }, external_export_page_size(maximum), "id, summary")
    if (n != count) stop("Report Event summary inventory size mismatch")
    invisible(NULL)
  }
  lookup <- function(ids, detail = FALSE) {
    if (!report && !detail) stop("Event report index is unavailable")
    ids <- unique(ids)
    pages <- vector("list", ceiling(length(ids) / 256L))
    columns <- if (detail && report) "ordinal, payload" else if (detail) "id, payload" else "id, report_ref, sample_id, event_role"
    for (i in seq_along(pages)) {
      start <- (i - 1L) * 256L + 1L
      page <- ids[seq.int(start, min(start + 255L, length(ids)))]
      marks <- paste(rep("?", length(page)), collapse = ",")
      pages[[i]] <- DBI::dbGetQuery(db, paste0("SELECT ", columns,
        " FROM events WHERE id IN (", marks, ")"), params = as.list(page))
    }
    values <- do.call(rbind, pages)
    if (is.null(values) || !nrow(values)) return(list())
    if (detail) return(peptide_store_decode(values$payload[if (report) order(values$ordinal) else match(ids, values$id, nomatch = 0L)]))
    stats::setNames(Map(function(ref, sample, role) list(event_ref = ref,
      sample_id = sample, event_role = role, record_status = "PRESERVED_SOURCE_RECORD"),
      values$report_ref, values$sample_id, values$event_role), values$id)
  }
  ready <- TRUE
  structure(list(append = append, fields = function() required, visit = visit,
    visit_original = visit_original, close = close,
    count = function() if (count <= .Machine$integer.max) as.integer(count) else count,
    enforce_primary = enforce_primary,
    lookup = lookup, visit_summary = visit_summary,
    charge = function() external_record_charge(payload, count),
    stream = function() payload > 64 * 1024^2 && count > 16L),
    class = "neo_export_event_store")
}

runtime_event_count <- function(events)
  if (inherits(events, "neo_export_event_store")) events$count() else length(events)

external_write_indexed_events <- function(store, path, project) {
  if (store$stream()) {
    external_write_tsv_visit(store$visit, store$fields(), path, project)
    return(list(rows = NULL, fragment = function(emit, encode, leaf_bytes)
      json_write_array_batches(store$visit, emit, encode, leaf_bytes)))
  }
  rows <- list()
  external_write_tsv_visit(function(emit) store$visit(function(batch) {
    rows <<- c(rows, batch)
    emit(batch)
  }), store$fields(), path, project)
  list(rows = rows, fragment = NULL)
}
