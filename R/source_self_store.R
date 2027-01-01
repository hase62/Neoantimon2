# Private staging for Source exact-self results. It reuses the existing exact
# search and preserves its result records, including every reference hit.
source_self_build <- function(origins, path, reference_path = NULL, reference_identity = NULL,
                              prior = NULL, sec_encoding = "LITERAL_U") {
  link <- Sys.readlink(path)
  if (file.exists(path) || dir.exists(path) || (!is.na(link) && nzchar(link)))
    stop("Source self staging path already exists")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  DBI::dbExecute(db, "CREATE TABLE sequences (seq TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "CREATE TABLE self (seq TEXT PRIMARY KEY, payload BLOB NOT NULL) WITHOUT ROWID")
  DBI::dbExecute(db, "CREATE TEMP TABLE incoming (seq TEXT NOT NULL)")
  available <- !is.null(reference_path) && file.exists(reference_path)
  checksum <- if (available) digest::digest(file = reference_path, algo = "sha256", serialize = FALSE) else NULL
  pending <- character()
  current <- NULL
  flush <- function() {
    if (!length(pending)) return(invisible(NULL))
    DBI::dbWithTransaction(db, {
      DBI::dbAppendTable(db, "incoming", data.frame(seq = pending))
      DBI::dbExecute(db, "INSERT OR IGNORE INTO sequences SELECT seq FROM incoming")
      DBI::dbExecute(db, "DELETE FROM incoming")
    })
    pending <<- character()
    invisible(NULL)
  }
  source_record_visit_groups(origins, function(key, rows, peptides, ordinals, first, last) {
    sequences <- vapply(rows, `[[`, "", "ligand_sequence")
    if (first) {
      if (!is.null(current)) stop("Source self group order mismatch")
      current <<- sequences[[1L]]
      pending <<- c(pending, current)
      if (length(pending) >= 256L) flush()
    }
    if (is.null(current) || any(sequences != current)) stop("Source self group sequence mismatch")
    if (last) current <<- NULL
  })
  if (!is.null(current)) stop("Incomplete Source self group")
  flush()
  budget <- wgs_memory_budget()
  batch <- min(32768L, max(2048L, as.integer(budget$byte_batch / 1024)))
  cursor <- NULL
  count <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT seq FROM sequences",
      if (!is.null(cursor)) "WHERE seq > ?" else "", "ORDER BY seq LIMIT ?"),
      params = c(if (!is.null(cursor)) list(cursor) else list(), list(batch)))
    if (!nrow(page)) break
    result <- peptide_self_search(page$seq, reference_path, reference_identity,
      sec_encoding = sec_encoding, prior = prior)
    if (!identical(names(result), page$seq) ||
        any(!vapply(result, function(x) identical(x$reference_checksum, checksum), TRUE)))
      stop("Source self reference or sequence mismatch")
    DBI::dbAppendTable(db, "self", data.frame(seq = names(result),
      payload = I(lapply(result, serialize, connection = NULL, version = 3L))))
    count <- count + nrow(page)
    cursor <- page$seq[[nrow(page)]]
  }
  final_available <- !is.null(reference_path) && file.exists(reference_path)
  final_checksum <- if (final_available) digest::digest(file = reference_path,
    algo = "sha256", serialize = FALSE) else NULL
  if (!identical(available, final_available) || !identical(checksum, final_checksum))
    stop("Source self reference changed during search")
  DBI::dbDisconnect(db)
  structure(list(version = 1L, count = count, checksum = external_sha(path), path = path,
    reference_checksum = checksum), class = "neo_source_self_staging")
}

source_self_with <- function(store, code) {
  if (!inherits(store, "neo_source_self_staging") || !identical(store$version, 1L) ||
      !is.function(code) || !file.exists(store$path) ||
      !identical(external_sha(store$path), store$checksum))
    stop("Source self staging checksum or inventory mismatch")
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  totals <- DBI::dbGetQuery(db, paste("SELECT (SELECT COUNT(*) FROM sequences) AS sequences,",
    "(SELECT COUNT(*) FROM self) AS assessed"))
  if (totals$sequences[[1L]] != store$count || totals$assessed[[1L]] != store$count)
    stop("Source self inventory mismatch")
  code(db)
}

source_self_get <- function(db, sequence) {
  scalar_text(sequence, "Source self sequence")
  page <- DBI::dbGetQuery(db, "SELECT payload FROM self WHERE seq = ?", params = list(sequence))
  if (nrow(page) != 1L) stop("Source self sequence is missing")
  unserialize(page$payload[[1L]])
}
