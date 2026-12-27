#!/usr/bin/env Rscript
# Benchmark the original JSON round trip and the current export normalization
# on a bounded prefix of an independently generated synthetic CLI sidecar.
# Set ACTION=compare for a typed equality check or ACTION=fast for a full-size
# measurement after the comparison. RDS input is loaded outside the timer.
args <- commandArgs(TRUE)
if (length(args) != 3L || !args[[1L]] %in% c("compare", "fast"))
  stop("Usage: benchmark_export_peptides.R compare|fast PEPTIDE_RDS MAX_ROWS")
count <- as.integer(args[[3L]])
stopifnot(length(count) == 1L, !is.na(count), count > 0L)
ns <- asNamespace("Neoantimon2")
input <- readRDS(args[[2L]])$peptides
stopifnot(is.list(input), length(input) > 0L)
input <- input[seq_len(min(count, length(input)))]
measure <- function(label, code) {
  gc()
  t <- system.time(output <- force(code), gcFirst = FALSE)
  cat(label, length(input), unname(t[1:3]), "\n")
  output
}
if (args[[1L]] == "compare") before <- measure("legacy_json_round_trip", ns$external_plain(input))
after <- measure("typed_record_normalization", ns$external_plain_peptides(input))
stopifnot(length(after) == length(input))
if (args[[1L]] == "compare") {
  stopifnot(identical(before, after))
  cat("STRUCTURALLY_IDENTICAL\n")
}
