# A WT comparison plan is transient, independently of the durable native
# output and prediction checkpoint. Its ordinal is the old Candidate/Origin
# iteration order, also used by the canonical predictor identity.
snv_plan_spool <- function(origins) {
  mode <- Sys.getenv("NEO_PREDICTION_PLAN_STORAGE", "auto")
  if (!mode %in% c("auto", "legacy", "sqlite")) stop("Invalid NEO_PREDICTION_PLAN_STORAGE")
  if (mode == "sqlite" || (mode == "auto" && is.function(origins)))
    tempfile("snv-pair-plan-", fileext = ".sqlite")
}

snv_plan_writer <- function(path, budget) {
  if (file.exists(path)) stop("SNV plan spool already exists")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  ready <- FALSE
  on.exit(if (!ready) DBI::dbDisconnect(db))
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "CREATE TABLE pairs (ordinal INTEGER PRIMARY KEY, payload BLOB NOT NULL)")
  batch <- min(256L, budget$record_batch)
  byte_limit <- budget$byte_batch / 4
  rows <- vector("list", batch)
  count <- bytes <- largest <- pages <- peak <- 0
  used <- 0L
  flush <- function() {
    if (!used) return(invisible(NULL))
    DBI::dbWithTransaction(db, DBI::dbAppendTable(db, "pairs",
      data.frame(ordinal = count - used + seq_len(used), payload = I(rows[seq_len(used)]))))
    peak <<- max(peak, bytes)
    pages <<- pages + 1
    rows[seq_len(used)] <<- list(NULL)
    used <<- 0L
    bytes <<- 0
    invisible(NULL)
  }
  put <- function(pair) {
    payload <- serialize(pair, NULL)
    size <- length(payload)
    if (used == batch || bytes + size > byte_limit) flush()
    count <<- count + 1
    used <<- used + 1L
    rows[[used]] <<- payload
    bytes <<- bytes + size
    largest <<- max(largest, size)
    invisible(NULL)
  }
  close <- function() if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
  finish <- function() {
    flush()
    if (!identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok"))
      stop("Invalid SQLite SNV comparison plan")
    close()
    structure(list(path = path, count = count, pages = pages, max_buffer_bytes = peak,
      page_rows = max(1L, min(batch, floor(byte_limit / max(1, largest))))), class = "neo_snv_plan_spool")
  }
  ready <- TRUE
  list(put = put, close = close, finish = finish)
}

snv_plan_count <- function(pairs) {
  if (inherits(pairs, "neo_snv_plan_spool")) pairs$count else length(pairs)
}

snv_plan_visit <- function(pairs, visit) {
  if (!inherits(pairs, "neo_snv_plan_spool")) {
    for (pair in pairs) visit(pair)
    return(invisible(NULL))
  }
  db <- DBI::dbConnect(RSQLite::SQLite(), pairs$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  cursor <- DBI::dbSendQuery(db, "SELECT ordinal, payload FROM pairs ORDER BY ordinal")
  on.exit(DBI::dbClearResult(cursor), add = TRUE, after = FALSE)
  count <- 0
  repeat {
    page <- DBI::dbFetch(cursor, n = pairs$page_rows)
    if (!nrow(page)) break
    if (!all(page$ordinal == count + seq_len(nrow(page))))
      stop("SNV comparison plan ordinal mismatch")
    for (payload in as.list(page$payload)) visit(unserialize(payload))
    count <- count + nrow(page)
  }
  if (count != pairs$count) stop("SNV comparison plan count mismatch")
  invisible(NULL)
}

snv_plan_canonical <- function(pairs) {
  if (!inherits(pairs, "neo_snv_plan_spool")) return(pairs)
  canonical_array_stream(function(visit) snv_plan_visit(pairs, visit))
}
