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

phase_read_indexed <- function(project, store) {
  if (!checkpoint_reusable(project, "phase_resolution", phase_stage_fingerprints(project)))
    stop("Phase checkpoint missing, changed or incomplete after prediction")
  contract <- schema_contract()
  definition <- contract$tables$events
  if (!identical(unlist(definition$primary_key, use.names = FALSE), "event_id"))
    stop("Unsupported Event identity for indexed Phase checkpoint")
  store$enforce_primary()
  fields <- vapply(definition$fields, `[[`, "", "name")
  seen <- 0
  run_progress_stage(project, "phase_validation", json_read_records(phase_stage_path(project),
    project_records = function(field, rows) {
      for (i in seq_along(rows))
        validate_record(rows[[i]], definition, contract, paste0("events[", seen + i, "]"), fields)
      store$append(rows)
      seen <<- seen + length(rows)
      NULL
    }), detail = function(result) list(events = seen))
  store
}

phase_stage_run <- function(project, input) {
  fp <- phase_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "phase_resolution"),
    read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "phase_resolution", fp)) {
    input$events <- NULL
    return(phase_read_validated(project))
  }
  if (!length(cp)) checkpoint_update(project, "phase_resolution", fingerprints = fp)
  checkpoint_update(project, "phase_resolution", "RUNNING", fp)
  projected <- length(input$events) > 16L &&
    as.numeric(utils::object.size(input$events)) > 64 * 1024^2
  output_value <- NULL
  value <- tryCatch({
    if (projected) {
      output_value <- run_progress_stage(project, "phase_json_write", phase_write_projected(
        input$events, phase_stage_path(project), project), detail = list(
          events = length(input$events), validation = "per-record with global primary-key check"))
    } else {
      output_value <- phase_resolve_events(input$events, project)
      run_progress_stage(project, "phase_json_write", atomic_json(output_value, phase_stage_path(project)),
        detail = list(events = length(output_value)))
    }
    output <- run_progress_stage(project, "phase_checksum", phase_stage_output(project),
      detail = list(bytes = file.size(phase_stage_path(project))))
    checkpoint_update(project, "phase_resolution", "COMPLETED", fp,
      output_records = list(output))
    output_value
  }, error = function(e) {
    if (projected && !is.null(output_value)) phase_assertion_close(output_value$assertions)
    checkpoint_update(project, "phase_resolution", "FAILED", fp,
      error = list(code = runtime_error_code(e)))
    stop(e)
  })
  if (projected)
    run_progress_stage(project, "phase_typed_handoff", phase_apply_projection(input, value),
      detail = function(rows) list(events = length(rows)))
  else value
}
