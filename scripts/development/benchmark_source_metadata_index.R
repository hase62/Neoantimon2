#!/usr/bin/env Rscript
# Synthetic Source-event lookup component test, not a complete WGS report.
# Usage: Rscript benchmark_source_metadata_index.R baseline|indexed OUTPUT.bin
args <- commandArgs(TRUE)
if (length(args) != 2L || !args[[1L]] %in% c("baseline", "indexed"))
  stop("Expected baseline|indexed OUTPUT.bin")
if (file.exists(args[[2L]])) stop("Refusing to replace output")
library(Neoantimon2)
ns <- asNamespace("Neoantimon2")
n <- 20000L; queries <- 1000L
observations <- lapply(seq_len(n), function(i)
  list(source_event_id = sprintf("event-%06d", i), value = i))
extension <- list(observations = observations, canonical_events = rev(observations))
ids <- lapply(seq_len(queries), function(i) c(sprintf("event-%06d", ((i * 7919L) %% n) + 1L),
  sprintf("event-%06d", ((i * 113L) %% n) + 1L), "absent"))
stream <- file(args[[2L]], "wb")
on.exit(close(stream), add = TRUE)
started <- proc.time()
index <- if (args[[1L]] == "indexed")
  ns$source_metadata_index(extension, list(byte_batch = 64 * 1024^2)) else FALSE
if (args[[1L]] == "indexed" && !is.list(index)) stop("Synthetic index was not built")
index_time <- proc.time() - started
lookup <- proc.time()
for (keys in ids) {
  result <- lapply(names(extension), function(field) ns$source_metadata_matching(extension[[field]],
    keys, if (is.list(index)) index[[field]] else NULL))
  serialize(result, stream, version = 3L)
}
elapsed <- proc.time() - lookup
cat("mode", args[[1L]], "events_per_table", n, "lookups", queries,
  "index_wall", index_time[["elapsed"]], "lookup_wall", elapsed[["elapsed"]],
  "lookup_cpu", sum(elapsed[c("user.self", "sys.self")]), "\n")
