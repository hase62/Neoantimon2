#!/usr/bin/env Rscript
# Compare full-object and paged Source validation using existing synthetic
# Source stores. Synthetic IDs are not a biological or full-WGS fixture.
args <- commandArgs(TRUE)
if (length(args) != 5L || !args[[1L]] %in% c("full", "paged"))
  stop("Usage: stress_source_checkpoint_read.R full|paged ORIGINS_DB CANDIDATES_DB SELF_DB HASH_FILE")
library(Neoantimon2)
n <- asNamespace("Neoantimon2")
paths <- normalizePath(args[2:4], mustWork = TRUE)
db <- DBI::dbConnect(RSQLite::SQLite(), paths[[1L]], flags = RSQLite::SQLITE_RO)
info <- DBI::dbGetQuery(db, "SELECT count(*) AS n, max(ordinal) AS emitted FROM origins")
first <- DBI::dbGetQuery(db, "SELECT origin, peptide FROM origins ORDER BY ordinal LIMIT 1")
DBI::dbDisconnect(db)
stopifnot(info$n[[1L]] > 0, nrow(first) == 1L)
decode <- function(x) unserialize(memDecompress(x, "gzip"))
maximum <- as.numeric(object.size(decode(first$origin[[1L]]))) +
  as.numeric(object.size(decode(first$peptide[[1L]])))
origins <- structure(list(version = 1L, count = as.double(info$n[[1L]]),
  emitted = as.double(info$emitted[[1L]]), max_record_bytes = maximum,
  checksum = n$external_sha(paths[[1L]])), class = "neo_source_record_store")
origins <- n$source_record_open(origins, pending = paths[[1L]])
db <- DBI::dbConnect(RSQLite::SQLite(), paths[[2L]], flags = RSQLite::SQLITE_RO)
totals <- DBI::dbGetQuery(db, paste("SELECT (SELECT count(*) FROM candidates) AS candidates,",
  "(SELECT count(*) FROM links) AS links"))
DBI::dbDisconnect(db)
candidates <- structure(list(version = 1L, count = as.double(totals$candidates[[1L]]),
  links = as.double(totals$links[[1L]]), checksum = n$external_sha(paths[[2L]]),
  path = paths[[2L]]), class = "neo_source_candidate_staging")
db <- DBI::dbConnect(RSQLite::SQLite(), paths[[3L]], flags = RSQLite::SQLITE_RO)
count <- DBI::dbGetQuery(db, "SELECT count(*) AS n FROM self")$n[[1L]]
DBI::dbDisconnect(db)
self <- structure(list(version = 1L, count = as.double(count), checksum = n$external_sha(paths[[3L]]),
  path = paths[[3L]], reference_checksum = NULL), class = "neo_source_self_staging")
staged <- structure(list(metadata = list(hypotheses = list()), origins = origins,
  self = self, candidates = candidates), class = "neo_source_staged_extension")
stopifnot(n$source_record_validate(origins), n$source_self_validate(self),
  n$source_candidate_validate(candidates, origins))
all <- if (args[[1L]] == "full") n$source_staged_materialize(staged, FALSE) else NULL
output <- tempfile("source-typed-stream-")
on.exit(unlink(output), add = TRUE)
stream <- file(output, "wb")
on.exit(try(close(stream), silent = TRUE), add = TRUE)
emit <- function(value) serialize(value, stream, version = 3L)
emit_candidate <- function(row, visit) {
  row$origin_ids <- list()
  emit(row)
  seen <- 0
  visit(function(ids) { for (id in ids) emit(id); seen <<- seen + length(ids) })
  if (seen != row$n_origins) stop("Candidate Origin count mismatch")
}
if (is.null(all)) {
  n$source_record_visit(origins, function(os, ps, ordinal) {
    for (i in seq_along(os)) { emit(os[[i]]); emit(ps[[i]]) }
  })
  n$source_candidate_with(candidates, function(db) n$source_candidate_visit(db, function(rows, ordinals) {
    for (i in seq_along(rows)) {
      row <- rows[[i]]; ordinal <- ordinals[[i]]
      emit_candidate(row, function(visit) n$source_candidate_visit_links(db, ordinal,
        row$n_origins, visit, candidate_id = row$candidate_id))
    }
  }))
  n$source_self_with(self, function(db) {
    cursor <- DBI::dbSendQuery(db, "SELECT seq, payload FROM self ORDER BY seq")
    on.exit(DBI::dbClearResult(cursor))
    repeat {
      page <- DBI::dbFetch(cursor, n = 1L)
      if (!nrow(page)) break
      emit(page$seq[[1L]]); emit(unserialize(page$payload[[1L]]))
    }
  })
} else {
  stopifnot(length(all$origins) == origins$count, length(all$peptides) == origins$count,
    length(all$candidates) == candidates$count, length(all$self_matches) == self$count)
  for (i in seq_along(all$origins)) { emit(all$origins[[i]]); emit(all$peptides[[i]]) }
  for (row in all$candidates) {
    ids <- unlist(row$origin_ids, use.names = FALSE)
    emit_candidate(row, function(visit) if (length(ids))
      for (first in seq.int(1L, length(ids), by = 256L))
        visit(ids[seq.int(first, min(first + 255L, length(ids)))]) )
  }
  for (key in names(all$self_matches)) { emit(key); emit(all$self_matches[[key]]) }
}
close(stream)
checksum <- n$external_sha(output)
writeLines(checksum, args[[5L]])
cat("mode=", args[[1L]], " origins=", origins$count, " candidates=", candidates$count,
  " links=", candidates$links, " self=", self$count, " typed_sha256=", checksum, "\n", sep = "")
unlink(output)
