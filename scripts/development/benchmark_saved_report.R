#!/usr/bin/env Rscript
# Replay the standard report from a saved synthetic CLI work directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !args[[1L]] %in% c("generate", "reopen"))
  stop("Usage: benchmark_saved_report.R generate|reopen WORK_DIRECTORY NEW_REPORT STAGE_LOG")
action <- args[[1L]]
work <- normalizePath(args[[2L]], mustWork = TRUE)
target <- args[[3L]]
progress <- args[[4L]]
if (file.exists(progress)) stop("Use a fresh stage log")
options(Neoantimon2.report_progress = progress)
measure <- getFromNamespace("report_measure", "Neoantimon2")
file_sha <- getFromNamespace("external_sha", "Neoantimon2")
read_manifest <- function(root) jsonlite::read_json(file.path(root, "manifest.json"))

status <- jsonlite::read_json(file.path(work, "status-run.json"))
if (!isTRUE(status$environment$synthetic)) stop("The replay benchmark requires a synthetic run")
if (!identical(status$status, "SUCCESS")) stop("The saved run did not succeed")
old <- read_manifest(file.path(work, "report"))
project <- measure("benchmark_open_project", Neoantimon2::neo_project(path = file.path(work, "project")))
if (!identical(old$project_run_id, project$run_id)) stop("Saved report belongs to another run")

if (action == "generate") {
  bundle <- measure("benchmark_generate_report", Neoantimon2::neo_report_bundle(project, dir = target))
  observed <- bundle$manifest
} else {
  observed <- read_manifest(target)
  measure("benchmark_reopen_report_hashes", {
    for (table in observed$tables) {
      if (!identical(file_sha(file.path(target, table$file)), table$sha256))
        stop("Reopened report does not match its manifest: ", table$file)
    }
  })
  results <- measure("benchmark_reopen_candidates", Neoantimon2::neo_results(project))
  origins <- measure("benchmark_reopen_origins", Neoantimon2::neo_origins(project))
  if (nrow(results) != status$candidates || nrow(origins) != status$origins)
    stop("Candidate or Origin counts differ after reopen")
}

if (!identical(file_sha(file.path(work, "report", "manifest.json")),
    file_sha(file.path(target, "manifest.json"))))
  stop("Regenerated report differs from the previous report")
if (!identical(observed$project_run_id, project$run_id)) stop("Regenerated report belongs to another run")
cat(jsonlite::toJSON(list(action = action, report_id = observed$report_id,
  candidates = status$candidates, origins = status$origins,
  tables = length(observed$tables), bytes = sum(vapply(observed$tables, `[[`, 0, "bytes"))),
  auto_unbox = TRUE, pretty = TRUE), "\n")
