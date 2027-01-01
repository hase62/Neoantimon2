# Report recovery binds to the saved project and validates the original model
# and executable bytes. It never invokes the executable, even for a version probe.
verify_report_recovery <- function(project, expected_versions) {
  manifest <- read_manifest(project$path)
  if (!identical(project$config$checksum, "sha256"))
    stop("Report recovery requires the original SHA-256 input/reference policy")
  cps <- manifest$checkpoints
  names(cps) <- vapply(cps, `[[`, "", "step_id")
  required <- c("event_import", "phase_resolution", "sequence_reconstruction",
    "translation_resolution", "peptide_candidates", "source_input_evidence",
    if (length(source_inputs(project))) "source_event_extension",
    if (length(long_read_inputs(project))) "long_read_extension",
    if (isTRUE(project$config$patient_snp_self)) "patient_snp_self",
    if (!is.null(project$config$somatic_evidence))
      c("somatic_evidence_raw", "somatic_eligibility", "somatic_priority"))
  if (is.null(cps$pipeline) || !all(required %in% names(cps)) ||
      any(vapply(cps[setdiff(names(cps), "pipeline")], function(cp) cp$status != "COMPLETED", TRUE)))
    stop("Missing or incomplete scientific checkpoints; report recovery cannot rerun them")
  fields <- names(runtime_fingerprints(project))
  if (!identical(cps$pipeline[fields], runtime_fingerprints(project)))
    stop("Report recovery pipeline fingerprint mismatch")
  # Source implementation may be from an earlier checkout. Input/index and
  # reference dependency fingerprints must still match exactly.
  binding <- c("input_fingerprint", "dependency_fingerprint")
  if (!identical(cps$event_import[binding], event_stage_fingerprints(project)[binding]))
    stop("Report recovery input, index or reference fingerprint mismatch")
  source_files <- somatic_source_files(project)
  evidence_fingerprint <- cps$source_input_evidence[fields]
  accepted_evidence <- list(input_evidence_fingerprints(project, source_files, legacy = TRUE),
    input_evidence_fingerprints(project, source_files),
    input_evidence_fingerprints(project, source_files, paged_links = TRUE))
  if (!any(vapply(accepted_evidence, function(expected) identical(evidence_fingerprint, expected), TRUE)))
    stop("Report recovery source evidence fingerprint mismatch")
  for (cp in cps[setdiff(names(cps), "pipeline")]) verify_checkpoint_outputs(cp, project$path)
  requests <- project$config$predictors
  pred <- cps[startsWith(names(cps), "prediction_")]
  if (length(pred) != length(requests)) stop("Incomplete or ambiguous prediction checkpoints")
  ids <- sub("^prediction_", "predictor-run-", names(pred))
  observed <- integer()
  for (id in ids) {
    run <- predictor_read_run(predictor_artifact_root(project), id, indexed = TRUE)
    matched <- which(vapply(requests, function(request) identical(run$provider, request$provider) &&
      identical(run$task, request$task) && identical(infra_hash(run$options), infra_hash(request$options)), TRUE))
    if (length(matched) != 1L || matched %in% observed) stop("Saved prediction request mismatch")
    observed <- c(observed, matched)
    request <- requests[[matched]]
    cap <- run$capability
    executable <- request$executable
    if (!identical(run$predictor_version, expected_versions[[matched]]) ||
        is.null(executable) || !file.exists(executable) ||
        !identical(resolve_path(executable), cap$executable_path) ||
        !identical(external_sha(executable), cap$executable_checksum) ||
        !identical(predictor_model_identity(request$model_path), cap$model_identity))
      stop("Saved prediction executable, version or model mismatch")
    rm(run)
  }
  list(manifest = manifest, run_ids = ids)
}

resume_report_pipeline <- function(project, expected_versions, finish, project_run = identity, indexed = FALSE) {
  with_pipeline_writer(project, function() {
    verified <- run_progress_stage(project, "report_recovery_checkpoint_validation",
      verify_report_recovery(project, expected_versions))
    # Recover the snapshot before opening the verified prediction views.
    load_runs <- function() {
      if (!length(verified$run_ids)) return(list())
      stats::setNames(lapply(verified$run_ids, function(id)
        project_run(predictor_read_run(predictor_artifact_root(project), id, indexed = indexed))), verified$run_ids)
    }
    manifest <- verified$manifest
    cp <- Filter(function(cp) cp$step_id == "pipeline", manifest$checkpoints)[[1L]]
    if (manifest$status == "COMPLETED" && cp$status != "COMPLETED")
      stop("Completed run has no committed runtime snapshot")
    completed <- manifest$status == "COMPLETED"
    if (completed) snapshot <- read_runtime_snapshot(project, manifest, run_progress_path(project),
      indexed = indexed, stream_report = indexed)
    else {
      adapter <- function(project) {
        if (cp$status == "COMPLETED") stop("Report recovery must reuse the committed snapshot")
        snapshot <- empty_runtime_snapshot(project)
        snapshot$events <- run_progress_stage(project, "report_recovery_phase_load",
          json_read_records(phase_stage_path(project)))
        peptide <- run_progress_stage(project, "report_recovery_peptide_load",
          peptide_runtime_store(project, fields = c("origins", "candidates")))
        indexed <- inherits(peptide, "neo_peptide_store")
        snapshot$peptide_origins <- if (indexed) peptide else peptide$origins
        snapshot$neoantigen_results <- if (indexed) peptide else peptide$candidates
        mutate_manifest(project, function(m) {
          m$run_manifest$output_schema_versions <- phase_window_contract()$output_schema_versions
          m
        })
        snapshot$run_manifest <- read_manifest(project$path)$run_manifest
        snapshot
      }
      return(run_locked_pipeline(project, adapter,
        function(project, snapshot) finish(project, snapshot, load_runs()),
        export = FALSE, indexed = indexed))
    }
    runtime_postrun(project, snapshot, check_priority = TRUE)
    finish(project, snapshot, load_runs())
  })
}
