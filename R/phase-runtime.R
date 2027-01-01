phase_stage_path <- function(project) file.path(project$path, "intermediate", "phase_resolution.json")

phase_stage_fingerprints <- function(project) checkpoint_fingerprints(
  inputs = list(input_fingerprint = project$input_fingerprint,
    event_output = event_stage_output(project)),
  config = list(config_fingerprint = project$config_fingerprint,
    interpretation = "t007-relative-phase-v1"),
  dependencies = list(inputs = sorted_records(identity_records(project$inputs))))

phase_stage_output <- function(project) list(path = "intermediate/phase_resolution.json",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = phase_stage_path(project), algo = "sha256", serialize = FALSE)))

phase_read_validated <- function(project) {
  rows <- run_progress_stage(project, "phase_json_read", json_read_records(phase_stage_path(project)))
  run_progress_stage(project, "phase_validation", validate_table(rows, "events"),
    detail = list(events = length(rows)))
  rows
}

phase_read_checkpoint <- function(project) {
  if (!checkpoint_reusable(project, "phase_resolution", phase_stage_fingerprints(project)))
    stop("Phase checkpoint missing, changed or incomplete after prediction")
  phase_read_validated(project)
}

phase_stage_run <- function(project, event_rows, separate_reload = FALSE) {
  fp <- phase_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "phase_resolution"),
    read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "phase_resolution", fp))
    return(if (separate_reload) NULL else phase_read_validated(project))
  if (!length(cp)) checkpoint_update(project, "phase_resolution", fingerprints = fp)
  checkpoint_update(project, "phase_resolution", "RUNNING", fp)
  tryCatch({
    projected <- separate_reload && length(event_rows) > 16L &&
      as.numeric(utils::object.size(event_rows)) > 64 * 1024^2
    if (projected) {
      run_progress_stage(project, "phase_json_write", phase_write_projected(event_rows,
        phase_stage_path(project), project), detail = list(events = length(event_rows),
          validation = "per-record with global primary-key check"))
      rows <- NULL
    } else {
      rows <- phase_resolve_events(event_rows, project)
      run_progress_stage(project, "phase_json_write", atomic_json(rows, phase_stage_path(project)),
        detail = list(events = length(rows)))
    }
    output <- run_progress_stage(project, "phase_checksum", phase_stage_output(project),
      detail = list(bytes = file.size(phase_stage_path(project))))
    checkpoint_update(project, "phase_resolution", "COMPLETED", fp,
      output_records = list(output))
    rows
  }, error = function(e) {
    checkpoint_update(project, "phase_resolution", "FAILED", fp,
      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}
