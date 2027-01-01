#!/usr/bin/env Rscript
# Replay one provider on the saved scientific inputs of the synthetic fixture.
args <- commandArgs(TRUE)
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
ns <- asNamespace("Neoantimon2")
if (length(args) == 2L && args[[1L]] == "projection") {
  root <- args[[2L]]
  ids <- sort(list.dirs(root, recursive = FALSE, full.names = FALSE), method = "radix")
  if (!length(ids)) stop("Missing prediction runs")
  projected <- lapply(ids, function(id) {
    run <- ns$predictor_read_run(root, id, indexed = TRUE)
    data <- list(evidence = ns$prediction_columns(run, "evidence", c("candidate_id", "metric")),
      statuses = ns$prediction_columns(run, "statuses", c("candidate_id", "status", "reason")),
      pairs = ns$prediction_columns(run, "snv_pairs", "status"))
    list(run_id = id, observations = length(data$evidence$candidate_id), pairs = length(data$pairs$status),
      projection_sha256 = digest::digest(data, algo = "sha256"))
  })
  cat(jsonlite::toJSON(projected, auto_unbox = TRUE, pretty = TRUE), "\n")
  quit(status = 0L)
}
if (length(args) == 3L && args[[1L]] == "compare") {
  roots <- args[2:3]
  if (identical(normalizePath(roots[[1L]], mustWork = TRUE), normalizePath(roots[[2L]], mustWork = TRUE)))
    stop("Use distinct prediction artifact directories")
  ids <- lapply(roots, function(root) sort(list.dirs(root, recursive = FALSE, full.names = FALSE), method = "radix"))
  if (!length(ids[[1L]]) || !identical(ids[[1L]], ids[[2L]])) stop("Prediction run identities differ")
  signatures <- function(run, field) {
    buffer <- list()
    output <- character()
    count <- 0
    flush <- function() {
      n <- min(512L, length(buffer))
      output <<- c(output, digest::digest(buffer[seq_len(n)], algo = "sha256"))
      buffer <<- buffer[-seq_len(n)]
    }
    ns$prediction_visit(run, field, function(rows) {
      count <<- count + length(rows)
      buffer <<- c(buffer, rows)
      while (length(buffer) >= 512L) flush()
    })
    if (length(buffer)) flush()
    list(count = count, hashes = output, present = ns$prediction_has(run, field))
  }
  compare <- function(root, id) {
    run <- ns$predictor_read_run(root, id, indexed = TRUE)
    fields <- ns$predictor_store_fields()
    header <- unclass(run)[setdiff(names(run), c(fields, "store"))]
    list(header = digest::digest(header, algo = "sha256"),
      data = lapply(stats::setNames(fields, fields), function(field) signatures(run, field)))
  }
  matches <- lapply(ids[[1L]], function(id) {
    left <- compare(roots[[1L]], id)
    right <- compare(roots[[2L]], id)
    if (!identical(left, right)) stop("Typed prediction records, command or raw-artifact identities differ: ", id)
    list(run_id = id, records = lapply(left$data, `[[`, "count"))
  })
  cat(jsonlite::toJSON(list(science = "MATCH", runs = matches), auto_unbox = TRUE, pretty = TRUE), "\n")
  quit(status = 0L)
}
if (length(args) != 4L || !args[[2L]] %in% c("legacy", "sqlite"))
  stop("Usage: measure_prediction_storage.R SYNTHETIC_CONFIG legacy|sqlite PROVIDER NEW_OUTPUT, compare PREDICTIONS PREDICTIONS, or projection PREDICTIONS")
config <- jsonlite::read_json(args[[1L]])
if (!isTRUE(config$synthetic) || !length(config$inputs) || !all(vapply(config$inputs, function(x)
    identical(x$binding_reason, "Deterministic synthetic fixture"), TRUE)))
  stop("Use the checked-in synthetic fixture generator")
# Bind to a completed, immutable fixture on a read-only mount. Validate the
# original declarations and each consumed checkpoint without a writer lock.
saved <- normalizePath(file.path(config$work_dir, "project"), mustWork = TRUE)
m <- ns$read_manifest(saved)
if (!identical(m$status, "COMPLETED")) stop("Expected a completed synthetic project")
core <- do.call(Neoantimon2::neo_config, c(ns$native_allo_restore_pinned_config(m$config), list(env = character())))
inputs <- lapply(m$input_records, function(r) c(list(input_id = r$input_id, input_role = r$input_role,
  sample_id = r$sample_id, path = r$declared_path, checksum = r$integrity$declared, version = r$version),
  r[intersect(c("vcf_sample_id", "binding_reason"), names(r))]))
project <- Neoantimon2::neo_project(samples = m$samples, hla = lapply(m$hla, unlist), config = core,
  project_id = m$project_id, analysis_context = m$run_manifest$analysis_contexts, inputs = inputs,
  fixture_kind = m$run_manifest$fixture_kind)
if (!identical(project$analysis_id, m$run_manifest$analysis_id) ||
    !identical(project$config_fingerprint, m$config_fingerprint) ||
    !identical(project$input_fingerprint, m$input_fingerprint) ||
    !identical(ns$infra_hash(project$inputs), ns$infra_hash(m$input_records)) ||
    !identical(ns$infra_hash(project$resources), ns$infra_hash(m$resource_records)))
  stop("Fixture identity mismatch")
project$path <- saved
project$run_id <- m$run_id
root <- ns$resolve_path(args[[4L]])
if (ns$within_path(root, saved) || !dir.create(root)) stop("Expected a new independent output directory")
progress <- function(stage, code, detail = list()) ns$run_progress_stage(NULL, stage, code,
  path = file.path(root, "progress.jsonl"), detail = detail)
Sys.setenv(NEO_PREDICTION_STORAGE = args[[2L]])
store <- ns$peptide_runtime_store(project)
if (!inherits(store, "neo_peptide_store")) stop("Expected indexed Peptide fixture")
db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
DBI::dbExecute(db, "PRAGMA cache_size=-16384")
query_spool <- if (ns$predictor_query_indexed(TRUE)) tempfile("predictor-query-plan-", fileext = ".sqlite")
peptide <- list(candidates = if (length(query_spool)) ns$predictor_peptide_candidate_pages(store) else
  ns$peptide_store_read(store, "candidates")$candidates,
  origins = function(ids) ns$peptide_store_get(db, "origins", ids))
input <- ns$prediction_inputs(peptide, ns$source_read(project), ns$long_read_read(project))
rm(peptide)
phase <- Filter(function(cp) cp$step_id == "phase_resolution" && cp$status == "COMPLETED", m$checkpoints)
if (length(phase) != 1L) stop("Expected completed Phase fixture")
ns$verify_checkpoint_outputs(phase[[1L]], saved)
events <- ns$predictor_somatic_snv_ids(ns$json_read_records(ns$phase_stage_path(project)))
requests <- Filter(function(request) request$provider == args[[3L]], ns$predictor_policy(project$config$predictors))
if (length(requests) != 1L) stop("Expected one declared request for this provider")
request <- requests[[1L]]
pair_spool <- if (isTRUE(request$options$snv_pairs)) ns$snv_plan_spool(input$origins)
prepared <- ns$predictor_prepare_request(request, input, events, progress = progress, pair_spool = pair_spool,
  query_spool = query_spool)
rm(input, events)
DBI::dbDisconnect(db)
run <- ns$predictor_run(prepared, file.path(root, "predictions"), request$options,
  progress = progress, indexed = TRUE)
jsonlite::write_json(list(run_id = run$run_id, task = run$task,
  logical_queries = ns$predictor_plan_counts(prepared)$queries, evidence = ns$prediction_count(run, "evidence"),
  statuses = ns$prediction_count(run, "statuses"), wild_type_pairs = ns$prediction_count(run, "snv_pairs"),
  candidates = length(run$candidate_ids)), file.path(root, "summary.json"), auto_unbox = TRUE, pretty = TRUE)
