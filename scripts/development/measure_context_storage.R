#!/usr/bin/env Rscript
# Measure reconstruction and translation independently of Peptide and report
# generation. A positive count repeats bound reconstruction records to stress
# the context boundary; it is not a whole-workflow synthetic WGS run.
args <- commandArgs(TRUE)
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
ns <- asNamespace("Neoantimon2")

if (length(args) == 3L && identical(args[[1L]], "compare")) {
  results <- lapply(args[2:3], function(path) {
    list(path = path, manifest = readRDS(file.path(path, "context-benchmark.rds")))
  })
  if (!identical(results[[1L]]$manifest$fixture, results[[2L]]$manifest$fixture))
    stop("Context benchmark fixtures differ")
  signatures <- function(result, field) {
    records <- result$manifest$artifacts[[field]]
    rows <- ns$context_open_artifact(result$path, records[[1L]]$path, records)
    hashes <- list()
    pending <- list()
    count <- 0
    flush <- function(n) {
      hashes[[length(hashes) + 1L]] <<- digest::digest(pending[seq_len(n)], algo = "sha256")
      pending <<- pending[-seq_len(n)]
    }
    ns$context_store_visit(rows, function(page) {
      count <<- count + length(page)
      pending <<- c(pending, page)
      while (length(pending) >= 256L) flush(256L)
    })
    if (length(pending)) flush(length(pending))
    list(records = count, sha256_by_batch = hashes)
  }
  checks <- lapply(c("reconstruction", "translation"), function(field) {
    a <- signatures(results[[1L]], field)
    b <- signatures(results[[2L]], field)
    stopifnot(identical(a, b))
    list(stage = field, records = a$records, checked_batches = length(a$sha256_by_batch))
  })
  cat(jsonlite::toJSON(list(science = "MATCH", checks = checks), auto_unbox = TRUE, pretty = TRUE), "\n")
  quit(status = 0)
}

if (length(args) != 4L || !args[[3L]] %in% c("legacy", "sqlite"))
  stop("Usage: measure_context_storage.R SYNTHETIC_CONFIG CONTEXTS(0=actual) legacy|sqlite NEW_OUTPUT")
config <- jsonlite::read_json(args[[1L]])
if (!isTRUE(config$synthetic) || !all(vapply(config$inputs, function(x)
    identical(x$binding_reason, "Deterministic synthetic fixture"), TRUE)))
  stop("Use the checked-in synthetic fixture generator")
n <- suppressWarnings(as.integer(args[[2L]]))
if (is.na(n) || n < 0L) stop("Nonnegative context count required")
mode <- args[[3L]]
project <- ns$neo_project(path = file.path(config$work_dir, "project"))
manifest <- ns$read_manifest(project$path)
checkpoint <- function(step) {
  cp <- Filter(function(x) x$step_id == step, manifest$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED") stop("Missing fixture checkpoint: ", step)
  ns$verify_checkpoint_outputs(cp[[1L]], project$path)
  cp[[1L]]$output_records
}
phase <- checkpoint("phase_resolution")
events <- ns$json_read_records(ns$phase_stage_path(project))
seed <- if (n) {
  records <- checkpoint("sequence_reconstruction")
  # Both benchmark modes can start from the same original, monolithic fixture.
  if (length(records) != 1L) stop("Expected the original reconstruction fixture")
  readRDS(file.path(project$path, records[[1L]]$path))
}
bundle <- ns$reference_bundle(project)
fixture <- list(analysis_id = project$analysis_id, phase = phase, stress_contexts = n)
if (n) {
  if (!length(seed)) stop("The stress fixture has no seed records")
  fixture$seed <- records
}
if (!dir.create(args[[4L]])) stop("Expected a new output directory")
project$path <- normalizePath(args[[4L]], mustWork = TRUE)
dir.create(file.path(project$path, "intermediate"))

make_seed <- function(i) {
  row <- seed[[(i - 1L) %% length(seed) + 1L]]
  row$reconstruction_id <- paste0(row$reconstruction_id, "-stress-", sprintf("%010d", i))
  row
}
write_legacy <- function(rows, relative) {
  ns$event_atomic_rds(rows, file.path(project$path, relative))
  list(value = rows, records = list(ns$event_checkpoint_record(project, relative)))
}
reconstruction <- "intermediate/sequence_reconstruction.rds"
translation <- "intermediate/translation_resolution.rds"
r <- ns$run_progress_stage(project, "benchmark_reconstruction", if (mode == "legacy") {
  rows <- if (!n) ns$reconstruction_contexts(project, bundle, events) else {
    records <- lapply(seq_len(n), make_seed)
    records[order(vapply(records, `[[`, "", "reconstruction_id"), method = "radix")]
  }
  write_legacy(rows, reconstruction)
} else {
  Sys.setenv(NEO_CONTEXT_STORAGE = "sqlite")
  ns$context_write_stage(project, reconstruction, function(emit) {
    if (!n) ns$reconstruction_contexts(project, bundle, events, emit)
    else for (i in seq_len(n)) emit(make_seed(i))
  }, sort_records = TRUE)
})
# Release the top-level alias to the legacy reconstruction records.
if (exists("rows", inherits = FALSE)) rm(rows)
t <- ns$run_progress_stage(project, "benchmark_translation", if (mode == "legacy") {
  write_legacy(ns$translation_contexts(project, bundle, events, r$value), translation)
} else {
  ns$context_write_stage(project, translation,
    function(emit) ns$translation_contexts(project, bundle, events, r$value, emit), translated = TRUE)
})

saveRDS(list(fixture = fixture, artifacts = list(reconstruction = r$records, translation = t$records)),
  file.path(project$path, "context-benchmark.rds"), version = 3L)
summary <- function(value) {
  indexed <- inherits(value$value, "neo_context_store")
  list(records = if (indexed) value$value$index$count else length(value$value),
    bytes = sum(file.size(file.path(project$path, vapply(value$records, `[[`, "", "path")))),
    batches = value$batches, max_buffer_bytes = value$max_buffer_bytes,
    max_batch_payload_bytes = value$max_batch_payload_bytes)
}
jsonlite::write_json(list(scope = if (n) "REPEATED_CONTEXT_TRANSLATION_STRESS" else "SAVED_PHASE_CONTEXTS",
  seed_events = length(events), reconstruction = summary(r), translation = summary(t)),
  file.path(project$path, "summary.json"), auto_unbox = TRUE, pretty = TRUE)
