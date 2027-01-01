# Report-only scratch index. The authoritative records remain in the
# checksummed project and the published report still has one row per link.
report_link_store <- function(directory) {
  path <- tempfile(".report-links-", tmpdir = directory, fileext = ".sqlite")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  close <- function() {
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    unlink(c(path, paste0(path, "-journal")))
  }
  ready <- FALSE
  on.exit(if (!ready) close())
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbExecute(db, paste("CREATE TABLE links (event_ref TEXT, origin_id TEXT,",
    "is_source INTEGER NOT NULL, compound_source_context INTEGER NOT NULL, payload BLOB NOT NULL)"))
  DBI::dbBegin(db)
  pending <- vector("list", 256L)
  used <- 0L
  bytes <- count <- 0
  budget <- min(8 * 1024^2, wgs_memory_budget()$byte_batch)
  flush <- function() {
    if (!used) return(invisible(NULL))
    rows <- unlist(pending[seq_len(used)], recursive = FALSE)
    DBI::dbAppendTable(db, "links", data.frame(
      event_ref = vapply(rows, `[[`, "", "event_ref"),
      origin_id = vapply(rows, `[[`, "", "origin_id"),
      is_source = vapply(rows, `[[`, TRUE, "is_source"),
      compound_source_context = vapply(rows, `[[`, TRUE, "compound_source_context"),
      payload = peptide_store_blobs(rows)))
    count <<- count + length(rows)
    pending <<- vector("list", length(pending))
    used <<- 0L
    bytes <<- 0
  }
  append <- function(rows) {
    if (length(rows)) {
      used <<- used + 1L
      pending[[used]] <<- rows
      bytes <<- bytes + as.numeric(utils::object.size(rows))
      if (used == length(pending) || bytes >= budget) flush()
    }
  }
  seal <- function() {
    flush()
    DBI::dbExecute(db, "CREATE INDEX by_event ON links (event_ref)")
    DBI::dbExecute(db, "CREATE INDEX by_origin ON links (origin_id)")
    DBI::dbCommit(db)
    if (DBI::dbGetQuery(db, "SELECT count(*) FROM links")[[1L]] != count)
      stop("Report Event/Origin link inventory mismatch")
  }
  visit <- function(emit) {
    query <- DBI::dbSendQuery(db, "SELECT payload FROM links ORDER BY rowid")
    on.exit(DBI::dbClearResult(query), add = TRUE)
    seen <- 0
    repeat {
      page <- DBI::dbFetch(query, n = 256L)
      if (!nrow(page)) break
      for (row in peptide_store_decode(page$payload)) emit(row)
      seen <- seen + nrow(page)
    }
    if (seen != count) stop("Incomplete Event/Origin link replay")
  }
  replay <- function(indices) {
    rows <- vector("list", length(indices))
    if (length(indices)) for (start in seq.int(1L, length(indices), by = 256L)) {
      at <- seq.int(start, min(start + 255L, length(indices)))
      page <- indices[at]
      marks <- paste(rep("?", length(page)), collapse = ",")
      result <- DBI::dbGetQuery(db, paste0(
        "SELECT rowid AS ordinal, payload FROM links WHERE rowid IN (", marks, ")"),
        params = as.list(page))
      order <- match(page, result$ordinal)
      if (anyNA(order)) stop("Missing Event/Origin link ordinal")
      rows[at] <- peptide_store_decode(result$payload[order])
    }
    rows
  }
  index <- function(field, full = TRUE) {
    stopifnot(field %in% c("event_ref", "origin_id"))
    columns <- if (full) "payload" else "event_ref, origin_id, is_source, compound_source_context"
    function(keys) {
      buckets <- vector("list", length(keys))
      if (!length(keys)) return(buckets)
      unique_keys <- unique(keys)
      values <- vector("list", length(unique_keys))
      for (first in seq.int(1L, length(unique_keys), by = 256L)) {
        at <- seq.int(first, min(first + 255L, length(unique_keys)))
        page <- unique_keys[at]
        marks <- paste(rep("?", length(page)), collapse = ",")
        result <- DBI::dbGetQuery(db, paste0("SELECT ", field, " AS id, ", columns,
          " FROM links WHERE ", field, " IN (", marks, ") ORDER BY rowid"),
          params = as.list(page))
        rows <- if (full) peptide_store_decode(result$payload) else unname(Map(function(event, origin, source, compound)
          list(event_ref = event, origin_id = origin, is_source = as.logical(source),
            compound_source_context = as.logical(compound)), result$event_ref, result$origin_id,
          result$is_source, result$compound_source_context))
        groups <- split(rows, result$id)
        values[at] <- unname(groups[page])
      }
      values[match(keys, unique_keys)]
    }
  }
  source_refs <- function() DBI::dbGetQuery(db,
    "SELECT DISTINCT event_ref FROM links WHERE is_source = 1 ORDER BY event_ref")$event_ref
  ready <- TRUE
  list(append = append, seal = seal, visit = visit, replay = replay, index = index,
    source_refs = source_refs, close = close)
}
