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
  DBI::dbExecute(db, paste("CREATE TABLE mappings (origin_id TEXT NOT NULL, domain TEXT NOT NULL,",
    "event_id TEXT NOT NULL, source_field TEXT NOT NULL)"))
  DBI::dbBegin(db)
  mapping_pending <- vector("list", 256L)
  mapping_used <- 0L
  mapping_count <- mapping_bytes <- 0
  mapping_flush <- function() {
    if (!mapping_used) return(invisible(NULL))
    rows <- mapping_pending[seq_len(mapping_used)]
    DBI::dbAppendTable(db, "mappings", data.frame(
      origin_id = vapply(rows, `[[`, "", "origin_id"),
      domain = vapply(rows, `[[`, "", "domain"),
      event_id = vapply(rows, `[[`, "", "id"),
      source_field = vapply(rows, `[[`, "", "field")))
    mapping_count <<- mapping_count + length(rows)
    mapping_pending <<- vector("list", 256L)
    mapping_used <<- 0L
    mapping_bytes <<- 0
    invisible(NULL)
  }
  mapping_append <- function(row) {
    charge <- as.numeric(utils::object.size(row))
    if (mapping_used && mapping_bytes + charge > budget) mapping_flush()
    mapping_used <<- mapping_used + 1L
    mapping_pending[[mapping_used]] <<- row
    mapping_bytes <<- mapping_bytes + charge
    if (mapping_used == length(mapping_pending) || mapping_bytes >= budget) mapping_flush()
    invisible(NULL)
  }
  mapping_seal <- function() {
    mapping_flush()
    DBI::dbExecute(db, "CREATE INDEX mappings_by_origin ON mappings (origin_id)")
    if (DBI::dbGetQuery(db, "SELECT count(*) FROM mappings")[[1L]] != mapping_count)
      stop("Report peptide/Origin mapping inventory mismatch")
    invisible(NULL)
  }
  mapping_visit <- function(origin_id, visit) {
    if (!mapping_count) return(invisible(NULL))
    cursor <- 0
    repeat {
      sizes <- DBI::dbGetQuery(db, paste("SELECT rowid AS ordinal,",
        "length(CAST(domain AS BLOB)) + length(CAST(event_id AS BLOB)) +",
        "length(CAST(source_field AS BLOB)) AS bytes FROM mappings",
        "WHERE origin_id = ? AND rowid > ? ORDER BY rowid LIMIT 256"),
        params = list(origin_id, cursor))
      if (!nrow(sizes)) break
      if (anyNA(sizes$bytes)) stop("Invalid report mapping inventory")
      last <- 1L
      bytes <- sizes$bytes[[1L]]
      while (last < nrow(sizes) && bytes + sizes$bytes[[last + 1L]] <= budget) {
        last <- last + 1L
        bytes <- bytes + sizes$bytes[[last]]
      }
      page <- DBI::dbGetQuery(db, paste("SELECT rowid AS ordinal, domain, event_id, source_field",
        "FROM mappings WHERE origin_id = ? AND rowid > ? AND rowid <= ? ORDER BY rowid"),
        params = list(origin_id, cursor, sizes$ordinal[[last]]))
      actual_bytes <- nchar(page$domain, type = "bytes") + nchar(page$event_id, type = "bytes") +
        nchar(page$source_field, type = "bytes")
      if (!identical(as.double(page$ordinal), as.double(sizes$ordinal[seq_len(last)])) ||
          !identical(as.double(actual_bytes), as.double(sizes$bytes[seq_len(last)])))
        stop("Invalid report mapping page")
      for (i in seq_len(nrow(page))) visit(list(origin_id = origin_id,
        domain = page$domain[[i]], id = page$event_id[[i]], field = page$source_field[[i]]))
      cursor <- page$ordinal[[nrow(page)]]
    }
    invisible(NULL)
  }
  # Most Origins have only a few mappings. Fetch a small complete page in one
  # query; if a group or its contents are large, retain only its keys and use
  # mapping_visit() to stream each Origin without expanding the whole group.
  mapping_prefetch <- function(ids) {
    if (!mapping_count || !length(ids)) return(list(present = character(), rows = list()))
    ids <- unique(ids)
    if (length(ids) > 128L || anyNA(ids)) stop("Invalid report mapping presence page")
    marks <- paste(rep("?", length(ids)), collapse = ",")
    condition <- paste0(" origin_id IN (", marks, ")")
    summary <- DBI::dbGetQuery(db, paste0("SELECT origin_id, count(*) AS n, ",
      "sum(length(CAST(origin_id AS BLOB)) + length(CAST(domain AS BLOB)) + length(CAST(event_id AS BLOB)) + ",
      "length(CAST(source_field AS BLOB))) AS bytes FROM mappings WHERE", condition,
      " GROUP BY origin_id"), params = as.list(ids))
    if (!nrow(summary)) return(list(present = character(), rows = list()))
    if (anyNA(summary$bytes)) stop("Invalid report mapping inventory")
    if (sum(summary$n) > 256L || sum(summary$bytes) > min(budget, 1024^2))
      return(list(present = summary$origin_id, rows = NULL))
    page <- DBI::dbGetQuery(db, paste0("SELECT origin_id, domain, event_id, source_field ",
      "FROM mappings WHERE", condition, " ORDER BY rowid"), params = as.list(ids))
    if (nrow(page) != sum(summary$n) ||
        sum(nchar(page$origin_id, type = "bytes") + nchar(page$domain, type = "bytes") + nchar(page$event_id, type = "bytes") +
          nchar(page$source_field, type = "bytes")) != sum(summary$bytes))
      stop("Invalid report mapping page")
    rows <- lapply(seq_len(nrow(page)), function(i) list(origin_id = page$origin_id[[i]],
      domain = page$domain[[i]], id = page$event_id[[i]], field = page$source_field[[i]]))
    list(present = summary$origin_id, rows = split(rows, page$origin_id))
  }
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
    mapping_append = mapping_append, mapping_seal = mapping_seal,
    mapping_visit = mapping_visit, mapping_prefetch = mapping_prefetch,
    source_refs = source_refs, close = close)
}
