source_hypothesis_file <- function() "intermediate/source_hypotheses.sqlite"

source_hypothesis_writer <- function(path, budget = wgs_memory_budget()) {
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  ready <- FALSE
  on.exit(if (!ready) DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, paste("CREATE TABLE hypotheses (ordinal INTEGER PRIMARY KEY,",
    "event TEXT NOT NULL, structure TEXT UNIQUE, payload BLOB NOT NULL)"))
  DBI::dbExecute(db, "CREATE INDEX hypotheses_event ON hypotheses(event, ordinal)")
  limit <- min(256L, budget$record_batch)
  buffer <- vector("list", limit)
  used <- 0L
  count <- bytes <- maximum <- 0
  flush <- function() {
    if (!used) return(invisible(NULL))
    rows <- buffer[seq_len(used)]
    data <- data.frame(ordinal = count + seq_len(used),
      event = vapply(rows, `[[`, "", "source_event_id"),
      structure = vapply(rows, function(row) {
        id <- row$transcript_structure_id
        if (is.null(id)) NA_character_ else id
      }, ""),
      payload = I(lapply(rows, function(row) memCompress(serialize(row, NULL), "gzip"))))
    DBI::dbWithTransaction(db, DBI::dbAppendTable(db, "hypotheses", data))
    count <<- count + used
    buffer <<- vector("list", limit)
    used <<- 0L
    bytes <<- 0
    invisible(NULL)
  }
  add <- function(record) {
    size <- as.numeric(utils::object.size(record))
    if (bytes + size > budget$byte_batch / 4) flush()
    maximum <<- max(maximum, size)
    used <<- used + 1L
    buffer[[used]] <<- record
    bytes <<- bytes + size
    if (used == limit) flush()
  }
  close <- function() if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
  finish <- function() {
    flush()
    close()
    structure(list(version = 1L, count = count, max_record_bytes = maximum),
      class = "neo_source_hypothesis_store")
  }
  ready <- TRUE
  list(add = add, finish = finish, close = close)
}

source_hypothesis_open <- function(store, project, pending = NULL) {
  if (!inherits(store, "neo_source_hypothesis_store") ||
      !identical(store$version, 1L) || length(store$count) != 1L ||
      !is.finite(store$count) || store$count < 0 || store$count != floor(store$count) ||
      length(store$max_record_bytes) != 1L || !is.finite(store$max_record_bytes) ||
      store$max_record_bytes < 0) stop("Invalid source hypothesis inventory")
  store$path <- if (is.null(pending)) file.path(project$path, source_hypothesis_file()) else pending
  store
}

source_hypothesis_connection <- function(store, code) {
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  code(db)
}

source_hypothesis_decode <- function(page) {
  rows <- lapply(as.list(page$payload), function(blob)
    unserialize(memDecompress(blob, "gzip")))
  events <- vapply(rows, `[[`, "", "source_event_id")
  structures <- vapply(rows, function(row) if (is.null(row$transcript_structure_id))
    NA_character_ else row$transcript_structure_id, "")
  if (!identical(page$event, events) || !identical(page$structure, structures))
    stop("Source hypothesis index mismatch")
  rows
}

source_hypothesis_visit <- function(store, visit) {
  if (!inherits(store, "neo_source_hypothesis_store")) {
    if (length(store)) visit(store)
    return(invisible(NULL))
  }
  batch <- external_export_page_size(store$max_record_bytes)
  n <- 0
  source_hypothesis_connection(store, function(db) peptide_store_rows(
    db, "hypotheses", "ordinal", function(page) {
      rows <- source_hypothesis_decode(page)
      if (any(page$ordinal != n + seq_along(rows))) stop("Source hypothesis ordinal mismatch")
      n <<- n + length(rows)
      visit(rows)
    }, batch))
  invisible(n)
}

source_hypothesis_get <- function(db, ordinal) {
  if (!length(ordinal)) return(list())
  marks <- paste(rep("?", length(ordinal)), collapse = ",")
  page <- DBI::dbGetQuery(db, paste0("SELECT * FROM hypotheses WHERE ordinal IN (",
    marks, ") ORDER BY ordinal"), params = as.list(ordinal))
  order <- match(ordinal, page$ordinal)
  if (anyNA(order)) stop("Source hypothesis ordinal missing")
  source_hypothesis_decode(page)[order]
}

source_hypothesis_validate <- function(store, events, payload) {
  source_hypothesis_connection(store, function(db) {
    totals <- DBI::dbGetQuery(db, paste(
      "SELECT count(*) AS n, min(ordinal) AS first, max(ordinal) AS last FROM hypotheses"))
    if (totals$n != store$count || (store$count &&
        (totals$first != 1 || totals$last != store$count)))
      stop("Source hypothesis inventory mismatch")
    keys <- DBI::dbGetQuery(db, "SELECT DISTINCT event FROM hypotheses")
    if (any(!keys$event %in% events)) stop("Unresolved source hypothesis event")
  })
  if (payload && source_hypothesis_visit(store, function(rows) FALSE) != store$count)
    stop("Source hypothesis inventory mismatch")
  invisible(TRUE)
}

source_hypothesis_collect <- function(store) {
  if (!inherits(store, "neo_source_hypothesis_store")) return(store)
  rows <- vector("list", store$count)
  n <- 0
  source_hypothesis_visit(store, function(page) {
    rows[n + seq_along(page)] <<- page
    n <<- n + length(page)
    FALSE
  })
  if (n != store$count) stop("Source hypothesis inventory mismatch")
  rows
}

source_hypothesis_export <- function(store) {
  if (!inherits(store, "neo_source_hypothesis_store")) return(NULL)
  limit <- 64 * 1024^2
  rows <- list()
  bytes <- 0
  size <- source_hypothesis_visit(store, function(page) {
    plain <- lapply(page, external_plain)
    bytes <<- bytes + external_array_payload_bytes(plain)
    if (bytes > limit) return(TRUE)
    rows <<- c(rows, plain)
    FALSE
  })
  if (size == store$count && bytes <= limit)
    return(list(rows = rows, charge = 0, fragment = NULL))
  rows <- NULL
  visit <- function(emit) {
    n <- source_hypothesis_visit(store, function(page) {
      emit(lapply(page, external_plain))
      FALSE
    })
    if (n != store$count) stop("Source hypothesis inventory mismatch")
  }
  # The normal large-array writer retains the existing 512-record boundaries.
  fragment <- structure(list(count = store$count, visit = visit),
    class = "neo_json_array_fragment")
  list(rows = list(), charge = max(bytes, store$max_record_bytes), fragment = fragment)
}
