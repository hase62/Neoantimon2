predictor_required_metrics <- function(provider, task) {
  if (provider != "mhcflurry") return(c("BA_nM", "BA_rank", "EL_score", "EL_rank"))
  if (task == "mhc1_binding") c("BA_nM", "BA_rank") else
    c("BA_nM", "BA_rank", "presentation_score", "presentation_percentile")
}

predictor_reusable_batch <- function(prepared, previous, batch_id) {
  command <- previous$result$commands[[batch_id]]
  if (is.null(command) || !identical(command$exit_status, 0L)) return(NULL)
  artifacts <- Filter(function(row)
    identical(if (is.null(row$physical_batch)) row$allele else row$physical_batch, batch_id), previous$result$raw_artifacts)
  raw <- Filter(function(row) identical(row$kind, "raw_output"), artifacts)
  if (length(raw) != 1L) return(NULL)
  path <- file.path(previous$path, raw[[1L]]$file)
  batch <- prepared
  batch$statuses <- list()
  batch$batches <- prepared$batches[batch_id]
  keys <- vapply(batch$batches[[batch_id]], `[[`, "", "pair_key")
  batch$reverse_map <- prepared$reverse_map[keys]
  normalized <- predictor_normalize(batch, stats::setNames(list(path), batch_id),
    previous$result$run_id, stats::setNames(list(raw[[1L]]$file), batch_id),
    prepared$capability$model_version, raw_paths = TRUE)
  if (length(normalized$statuses)) return(NULL)
  ids <- unique(vapply(unlist(batch$reverse_map, recursive = FALSE), `[[`, "", "candidate_id"))
  by_candidate <- split(vapply(normalized$evidence, `[[`, "", "metric"),
    vapply(normalized$evidence, `[[`, "", "candidate_id"))
  by_candidate <- list2env(by_candidate, parent = emptyenv())
  required <- predictor_required_metrics(prepared$provider, prepared$task)
  if (!all(vapply(ids, function(id) all(required %in% by_candidate[[id]]), TRUE))) return(NULL)
  list(artifacts = artifacts, command = command)
}

prediction_retry_token <- function(token) {
  scalar_text(token, "retry attempt")
  if (!grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}$", token))
    stop("Retry attempt must be a safe 1\u201364 character identifier")
  token
}

prediction_retry <- function(project, token, from = NULL) {
  token <- prediction_retry_token(token)
  if (!is.null(from)) {
    from <- prediction_retry_token(from)
    if (identical(token, from)) stop("Retry attempt cannot reference itself")
  }
  with_pipeline_writer(project, function() {
    if (read_manifest(project$path)$status != "COMPLETED")
      stop("Retry requires a completed biological run")
    snapshot <- read_runtime_snapshot(project)
    requests <- predictor_policy(project$config$predictors)
    if (!length(requests)) stop("No saved prediction requests")
    inputs <- prediction_inputs(peptide_read(project, c("candidates", "origins")), source_read(project),
      long_read_read(project))
    relative_root <- function(attempt) file.path("intermediate", "prediction-retries",
      attempt, "prediction_runs")
    target_rel <- relative_root(token)
    target <- file.path(project$path, target_rel)
    retry_dir <- dirname(target)
    if (!identical(resolve_path(target), target)) stop("Unsafe prediction retry path")
    identity <- list(source_attempt = from, token = token)
    receipt <- file.path(retry_dir, "attempt.json")
    source_root <- if (is.null(from)) predictor_artifact_root(project) else
      file.path(project$path, relative_root(from))
    pending <- lapply(requests, function(request) {
      prepared <- predictor_prepare_request(request, inputs, snapshot$events)
      options <- request$options
      if (!is.null(from)) options$retry_token <- from
      old_id <- predictor_run_identity(prepared, options)
      if (!file.exists(file.path(source_root, old_id, "result.rds")))
        stop("Matching prior prediction not found; inputs, provider, model and options must agree: ",
          request$provider, " / ", request$task)
      previous <- list(root = source_root, run_id = old_id, options = options)
      options$retry_token <- token
      list(prepared = prepared, options = options, previous = previous)
    })
    dir.create(retry_dir, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(receipt)) {
      if (!identical(jsonlite::read_json(receipt), identity))
        stop("Retry token is already bound to another source attempt")
    } else atomic_json(identity, receipt)
    out <- list()
    for (request in pending) {
      result <- predictor_run(request$prepared, target, request$options, previous = request$previous,
        evidence_root = target_rel)
      out[[result$run_id]] <- result
    }
    out
  })
}
