#!/usr/bin/env Rscript
# Compare per-Candidate versus per-page Source metadata connections on an
# existing synthetic Source Origin store. No result/project is modified.
# Usage: STORE.sqlite per-candidate|shared COUNT OUTPUT_SHA256
args <- commandArgs(TRUE)
if (length(args) != 4L || !args[[2L]] %in% c("per-candidate", "shared"))
  stop("Expected STORE.sqlite per-candidate|shared COUNT OUTPUT_SHA256")
library(Neoantimon2)
ns <- asNamespace("Neoantimon2")
path <- normalizePath(args[[1L]], mustWork = TRUE)
count <- as.integer(args[[3L]])
if (length(count) != 1L || is.na(count) || count < 1L) stop("Invalid count")
db <- DBI::dbConnect(RSQLite::SQLite(), path, flags = RSQLite::SQLITE_RO)
on.exit(try(DBI::dbDisconnect(db), silent = TRUE), add = TRUE)
totals <- DBI::dbGetQuery(db, "SELECT count(*) AS n,max(ordinal) AS emitted FROM origins")
ids <- DBI::dbGetQuery(db, "SELECT id FROM origins ORDER BY id LIMIT ?", params = list(count))$id
if (length(ids) != count) stop("Not enough synthetic records")
view <- structure(list(store = structure(list(path = path, count = totals$n[[1L]],
  emitted = totals$emitted[[1L]], max_record_bytes = 65536), class = "neo_source_record_store")),
  class = "neo_source_peptide_view")
output <- tempfile("source-metadata-hash-"); stream <- file(output, "wb")
on.exit({ try(close(stream), silent = TRUE); unlink(output) }, add = TRUE)
started <- proc.time()
for (i in seq_along(ids)) {
  value <- ns$source_peptide_metadata(view, ids[[i]], if (args[[2L]] == "shared") db else NULL)
  serialize(value, stream, version = 3L)
}
close(stream)
elapsed <- proc.time() - started
digest <- ns$external_sha(output)
writeLines(digest, args[[4L]])
cat("mode", args[[2L]], "candidates", count, "metadata_connections",
  if (args[[2L]] == "shared") 1 else count, "wall", elapsed[["elapsed"]],
  "cpu", sum(elapsed[c("user.self", "sys.self")]), "typed_sha256", digest, "\n")
