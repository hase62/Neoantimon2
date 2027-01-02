#!/usr/bin/env Rscript
# Synthetic storage stress, not a WGS or biological-identity validation.
# From the repository root: Rscript scripts/development/stress_peptide_candidate_links.R
#   setup|v2|v3|compare ABSOLUTE_SCRATCH [FANOUT] [V2_BASELINE_SCRATCH]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 4L || !args[[1L]] %in% c("setup", "v2", "v3", "compare") ||
    !grepl("^/", args[[2L]]) || (length(args) == 4L &&
      (!identical(args[[1L]], "compare") || !grepl("^/", args[[4L]]))))
  stop("Expected setup|v2|v3|compare ABSOLUTE_SCRATCH [FANOUT] [V2_BASELINE_SCRATCH]")
mode <- args[[1L]]
root <- args[[2L]]
n <- if (length(args) >= 3L) suppressWarnings(as.integer(args[[3L]])) else 50000L
if (length(n) != 1L || is.na(n) || n < 2L || n > 999999L) stop("Invalid synthetic Origin fanout")
pkgload::load_all(".", quiet = TRUE)
library(Neoantimon2)
source("tests/testthat/helper-reconstruction.R")
source("tests/testthat/helper-peptide.R")
ns <- asNamespace("Neoantimon2")

main <- function() {
  if (mode == "setup") {
    link <- Sys.readlink(root)
    if (file.exists(root) || dir.exists(root) || (!is.na(link) && nzchar(link))) stop("Scratch path exists")
    if (!dir.create(root, recursive = FALSE)) stop("Cannot create scratch directory")
    testthat::local_test_directory("tests/testthat")
    project <- peptide_test_run()
    artifact <- ns$peptide_read(project)
    snapshot <- ns$read_runtime_snapshot(project)
    contexts <- readRDS(ns$translation_stage_path(project))
    resource <- Filter(function(x) identical(x$logical_name, "reference.protein_fasta"), project$resources)
    fixture <- list(project = project, events = snapshot$events, contexts = contexts,
      self_path = resource[[1L]]$resolved_path, identity = ns$identity_records(resource),
      germline = ns$germline_stage_read(project),
      metadata = list(translation_artifact = ns$translation_stage_output(project),
        self_proteome_checksum = ns$peptide_reference_checksum(project)),
      origin = artifact$origins[[1L]], peptide = artifact$peptides[[1L]], n = n)
    saveRDS(fixture, file.path(root, "fixture.rds"), version = 3L)
    cat("SETUP synthetic_fanout=", n, "\n", sep = "")
    return(invisible(NULL))
  }
  fixture <- readRDS(file.path(root, "fixture.rds"))
  if (!identical(fixture$n, n)) stop("Synthetic fixture fanout mismatch")
  if (mode %in% c("v2", "v3")) {
    output <- file.path(root, mode)
    if (file.exists(output) || dir.exists(output)) stop("Output already exists")
    dir.create(file.path(output, "intermediate"), recursive = TRUE)
    output <- normalizePath(output, mustWork = TRUE)
    project <- fixture$project
    project$path <- output
    testthat::local_mocked_bindings(peptide_generate = function(project, contexts, events,
        germline_audit, append_pair, append_status) {
      for (i in seq_len(n)) {
        origin <- fixture$origin
        peptide <- fixture$peptide
        origin$origin_id <- sprintf("origin:synthetic-%06d", i)
        peptide$peptide_id <- origin$origin_id
        origin$peptide_phase_status <- c("resolved", "undetermined", "not_applicable")[[1L + (i %% 3L)]]
        append_pair(origin, peptide)
        if (i == 1L) {
          peptide$provenance_occurrences[[1L]]$reconstruction_id <- "reconstruction:extra"
          append_pair(origin, peptide)
        }
      }
    }, .package = "Neoantimon2")
    outputs <- ns$peptide_store_build(project, fixture$contexts, fixture$events,
      fixture$self_path, fixture$identity, "UNDECLARED", fixture$germline, fixture$metadata,
      list(record_batch = 256L, byte_batch = 16 * 1024^2), linked_candidates = mode == "v3")
    saveRDS(outputs, file.path(output, "outputs.rds"), version = 3L)
    store <- ns$peptide_open_artifact(output, "intermediate/peptide_candidates.rds", outputs)
    cat("BUILT mode=", mode, " origins=", store$index$counts[["origins"]],
      " candidates=", store$index$counts[["candidates"]], " database_bytes=", file.size(store$path), "\n", sep = "")
    return(invisible(NULL))
  }
  open <- function(mode) {
    directory <- file.path(if (mode == "v2" && length(args) == 4L) args[[4L]] else root, mode)
    ns$peptide_open_artifact(directory, "intermediate/peptide_candidates.rds",
      readRDS(file.path(directory, "outputs.rds")))
  }
  left <- open("v2"); right <- open("v3")
  if (!identical(left$index$counts, right$index$counts) ||
      !identical(left$index$metadata, right$index$metadata)) stop("Peptide inventory differs")
  ns$with_peptide_store(left, function(a) ns$with_peptide_store(right, function(b) {
    for (field in c("origins", "peptides", "statuses", "candidates", "self_matches", "predictor_inputs")) {
      info <- ns$peptide_store_field(field)
      cursor <- NULL
      total <- 0
      repeat {
        sql <- paste("SELECT", info$columns, "FROM", info$table,
          if (length(cursor)) paste("WHERE", info$key, "> ?") else "",
          "ORDER BY", info$key, "LIMIT 128")
        x <- DBI::dbGetQuery(a, sql, params = cursor)
        y <- DBI::dbGetQuery(b, sql, params = cursor)
        if (!identical(x[[info$key]], y[[info$key]]) ||
            !identical(ns$peptide_store_page(a, field, x), ns$peptide_store_page(b, field, y)))
          stop("Typed Peptide mismatch in ", field)
        if (!nrow(x)) break
        total <- total + nrow(x)
        cursor <- list(x[[info$key]][[nrow(x)]])
      }
      cat("MATCH ", field, " rows=", total, "\n", sep = "")
    }
  }))
  cat("MATCH synthetic storage; no biological identity or WGS E2E claim\n")
}
main()
