external_export_page_size <- function(maximum, count = 256L) {
  if (is.na(maximum)) maximum <- 1
  max(1L, min(256L, count, floor(wgs_memory_budget()$byte_batch / (4 * max(1, maximum)))))
}

# This is a private index of an already validated runtime snapshot. It is
# discarded with the worker and never registered as a scientific checkpoint.
external_event_store <- function() {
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
  DBI::dbExecute(db, "CREATE TABLE events (id TEXT PRIMARY KEY, payload BLOB NOT NULL) WITHOUT ROWID")
  required <- c("event_id", "sample_id")
  payload <- count <- maximum <- 0
  append <- function(rows) {
    blobs <- peptide_store_blobs(rows)
    DBI::dbAppendTable(db, "events", data.frame(id = vapply(rows, `[[`, "", "event_id"),
      payload = blobs))
    maximum <<- max(maximum, lengths(blobs))
    required <<- external_fields(rows, required)
    payload <<- payload + external_array_payload_bytes(rows)
    count <<- count + length(rows)
    invisible(NULL)
  }
  visit <- function(consume) {
    n <- peptide_store_rows(db, "events", "id",
      function(page) { consume(peptide_store_decode(page$payload)); FALSE },
      external_export_page_size(maximum))
    if (n != count) stop("Export Event inventory size mismatch")
    invisible(NULL)
  }
  ready <- TRUE
  structure(list(append = append, fields = function() required, visit = visit, close = close,
    charge = function() external_record_charge(payload, count),
    stream = function() payload > 64 * 1024^2 && count > 16L),
    class = "neo_export_event_store")
}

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
