#!/usr/bin/env Rscript
# Storage-stage stress test. Repeated contexts concentrate provenance under
# real Origin IDs. The result is deliberately not a workflow checkpoint.
args <- commandArgs(TRUE)
if (length(args) != 4L || !args[[3L]] %in% c("legacy", "sqlite"))
  stop("Usage: measure_peptide_storage.R SYNTHETIC_CONFIG CONTEXT_COUNT legacy|sqlite NEW_OUTPUT")
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
ns <- asNamespace("Neoantimon2")
config <- jsonlite::read_json(args[[1L]])
if (!isTRUE(config$synthetic) || !all(vapply(config$inputs, function(x)
    identical(x$binding_reason, "Deterministic synthetic fixture"), TRUE)))
  stop("Use the checked-in synthetic fixture generator")
project <- ns$neo_project(path = file.path(config$work_dir, "project"))
manifest <- ns$read_manifest(project$path)
for (step in c("phase_resolution", "translation_resolution")) {
  cp <- Filter(function(row) identical(row$step_id, step), manifest$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED") stop("Missing fixture checkpoint: ", step)
  ns$verify_checkpoint_outputs(cp[[1L]], project$path)
}
events <- ns$phase_read_validated(project)
original <- ns$context_store_materialize(ns$context_read_stage(project, "translation_resolution",
  "intermediate/translation_resolution.rds", manifest))
germline <- ns$germline_stage_read(project)
n <- suppressWarnings(as.integer(args[[2L]]))
if (is.na(n) || n < 1L || !length(original)) stop("Positive context count and a nonempty fixture required")
contexts <- lapply(seq_len(n), function(i) {
  ct <- original[[(i - 1L) %% length(original) + 1L]]
  ct$reconstruction_id <- sprintf("%s-%010d", ct$reconstruction_id, i)
  ct
})
resource <- Filter(function(x) identical(x$logical_name, "reference.protein_fasta"), project$resources)
path <- resource[[1L]]$resolved_path
identity <- ns$identity_records(resource)
metadata <- list(translation_artifact = ns$translation_stage_output(project),
  self_proteome_checksum = ns$peptide_reference_checksum(project))
if (!dir.create(args[[4L]])) stop("Expected a new output directory")
project$path <- normalizePath(args[[4L]], mustWork = TRUE)
dir.create(file.path(project$path, "intermediate"))
Sys.setenv(NEO_WORKFLOW_PROGRESS = "1")
clock <- proc.time()
if (args[[3L]] == "legacy") {
  value <- ns$peptide_construct(project, contexts, events, path, identity, germline_audit = germline)
  ns$event_atomic_rds(c(value, metadata), ns$peptide_stage_path(project))
  counts <- lengths(value[c("peptides", "origins", "statuses", "candidates", "self_matches")])
  bytes <- file.size(ns$peptide_stage_path(project))
} else {
  records <- ns$peptide_store_build(project, contexts, events, path, identity,
    "UNDECLARED", germline, metadata, ns$wgs_memory_budget())
  store <- ns$peptide_open_artifact(project$path, "intermediate/peptide_candidates.rds", records)
  counts <- store$index$counts[c("peptides", "origins", "statuses", "candidates", "self_matches")]
  for (field in names(counts)) {
    rows <- ns$peptide_store_visit(store, field, function(rows) FALSE)
    if (rows != counts[[field]]) stop("Incorrect stored record count: ", field)
  }
  bytes <- sum(file.size(file.path(project$path, vapply(records, `[[`, "", "path"))))
}
timing <- proc.time() - clock
cat(jsonlite::toJSON(list(scope = "PEPTIDE_STORAGE_ONLY", contexts = length(contexts),
  seed_contexts = length(original), seed_events = length(events), store = args[[3L]],
  counts = as.list(counts), bytes = bytes, seconds = timing[["elapsed"]],
  cpu_seconds = sum(timing[1:2])), auto_unbox = TRUE, pretty = TRUE), "\n")
