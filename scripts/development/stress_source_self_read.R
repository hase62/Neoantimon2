#!/usr/bin/env Rscript
# Synthetic self-result storage stress; this is not a proteome or WGS run.
args <- commandArgs(TRUE)
if (length(args) != 4L || !args[[1L]] %in% c("setup", "full", "paged"))
  stop("Usage: stress_source_self_read.R setup|full|paged DATABASE COUNT HASH_FILE")
library(Neoantimon2)
n <- asNamespace("Neoantimon2")
mode <- args[[1L]]; path <- args[[2L]]; target <- as.integer(args[[3L]])
if (is.na(target) || target < 1L || target > 10000000L) stop("Invalid synthetic record count")
if (mode == "setup") {
  if (file.exists(path)) stop("Refusing an existing database")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, "CREATE TABLE sequences (seq TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbExecute(db, "CREATE TABLE self (seq TEXT PRIMARY KEY, payload BLOB NOT NULL) WITHOUT ROWID")
  alphabet <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1L]]
  sequence <- function(i) {
    x <- i - 1L
    chars <- rep("A", 9L)
    for (j in 9:1) { chars[[j]] <- alphabet[[(x %% 20L) + 1L]]; x <- x %/% 20L }
    paste(chars, collapse = "")
  }
  value <- list(status = "EVALUATED", exact_match = FALSE, matches = list(),
    reference_identity = list(), comparator = "BOUND_REFERENCE_PROTEOME_ALL_ISOFORMS",
    reference_checksum = NULL, sec_encoding = "LITERAL_U")
  payload <- serialize(value, NULL, version = 3L)
  DBI::dbWithTransaction(db, for (first in seq.int(1L, target, by = 512L)) {
    ids <- vapply(seq.int(first, min(first + 511L, target)), sequence, "")
    DBI::dbAppendTable(db, "sequences", data.frame(seq = ids))
    DBI::dbAppendTable(db, "self", data.frame(seq = ids, payload = I(rep(list(payload), length(ids)))))
  })
  DBI::dbDisconnect(db)
  cat("synthetic_self_records=", target, " database_bytes=", file.size(path), "\n", sep = "")
  quit(status = 0L)
}
path <- normalizePath(path, mustWork = TRUE)
store <- structure(list(version = 1L, count = as.double(target), checksum = n$external_sha(path),
  path = path, reference_checksum = NULL), class = "neo_source_self_staging")
if (mode == "paged") n$source_self_validate(store)
output <- tempfile("source-self-typed-")
on.exit(unlink(output), add = TRUE)
stream <- file(output, "wb")
on.exit(try(close(stream), silent = TRUE), add = TRUE)
n$source_self_with(store, function(db) {
  if (mode == "full") {
    page <- DBI::dbGetQuery(db, "SELECT seq, payload FROM self ORDER BY seq")
    rows <- lapply(as.list(page$payload), unserialize)
    if (nrow(page) != target) stop("Self result count mismatch")
    for (i in seq_len(nrow(page))) { serialize(page$seq[[i]], stream, version = 3L); serialize(rows[[i]], stream, version = 3L) }
  } else {
    cursor <- DBI::dbSendQuery(db, "SELECT seq, payload FROM self ORDER BY seq")
    on.exit(DBI::dbClearResult(cursor))
    count <- 0
    repeat {
      page <- DBI::dbFetch(cursor, n = 1L)
      if (!nrow(page)) break
      serialize(page$seq[[1L]], stream, version = 3L)
      serialize(unserialize(page$payload[[1L]]), stream, version = 3L)
      count <- count + 1L
    }
    if (count != target) stop("Self result count mismatch")
  }
})
close(stream)
checksum <- n$external_sha(output)
writeLines(checksum, args[[4L]])
unlink(output)
cat("mode=", mode, " synthetic_self_records=", target, " typed_sha256=", checksum, "\n", sep = "")
