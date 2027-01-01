#!/usr/bin/env Rscript
# Standalone typed-output comparison; this is not an end-to-end WGS test.
# Run with the candidate package installed and compare old/new files by SHA-256.
main <- function() {
  args <- commandArgs(TRUE)
  if (length(args) != 3L || !args[[1L]] %in% c("sequence", "orf") ||
      !args[[2L]] %in% c("old", "new"))
    stop("Usage: stress_source_windows.R sequence|orf old|new NEW_OUTPUT")
  lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
  if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
  ns <- asNamespace("Neoantimon2")
  if (file.exists(args[[3L]])) stop("Use a new output file")
  old <- new.env(parent = ns)
  if (args[[2L]] == "old") {
    name <- if (args[[1L]] == "sequence") "source_sequence.R" else "source_reconstruction.R"
    baseline <- "6801d0a25ee5b2e3a674effb130cb3b069f91098"
    tmp <- tempfile(fileext = ".R")
    on.exit(unlink(tmp), add = TRUE)
    status <- system2("git", c("show", paste0(baseline, ":R/", name)), stdout = tmp)
    if (!identical(status, 0L)) stop("Cannot read fixed baseline: ", name)
    sys.source(tmp, old)
  }
  pattern <- "ACDEFGHIKLMNPQRSTVWY"
  n <- if (args[[1L]] == "sequence") 100000L else 12000L
  protein <- paste(rep(pattern, n / nchar(pattern)), collapse = "")
  output <- file(args[[3L]], "wb")
  open <- TRUE
  on.exit(if (open) close(output), add = TRUE)
  count <- 0
  emit <- function(row) { serialize(row, output, version = 3L); count <<- count + 1 }
  if (args[[1L]] == "sequence") {
    orf <- list(protein = protein)
    sequence <- list(comparison = "REFERENCE_SCAN", differences = integer(), reference = NULL)
    policy <- list(class_ii_lengths = 15L)
    if (args[[2L]] == "old") {
      for (row in old$source_sequence_windows(orf, sequence, policy)) emit(row)
    } else ns$source_visit_sequence_windows(orf, sequence, policy, emit)
  } else {
    orf <- list(status = "TRANSLATED", protein = protein, novel_aa = as.list(seq_len(n)),
      inserted_sequence_aa = as.list(seq_len(100L)), junction_aa = list(6000L),
      frame_state = "out_of_frame")
    policy <- list(class_i_lengths = 8L, class_ii_lengths = integer())
    if (args[[2L]] == "old") {
      for (row in old$source_peptide_windows(orf, policy)) emit(row)
    } else ns$source_visit_peptide_windows(orf, policy, emit)
  }
  close(output)
  open <- FALSE
  cat("windows", count, "sha256", digest::digest(file = args[[3L]], algo = "sha256",
    serialize = FALSE), "\n")
}
main()
