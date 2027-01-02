translation_stage_path <- function(project)
  file.path(project$path, "intermediate", "translation_resolution.rds")

translation_stage_fingerprints <- function(project) checkpoint_fingerprints(
  inputs = list(reconstruction_output = reconstruction_stage_output(project),
                phase_output = phase_stage_output(project)),
  config = list(policy = translation_policy(), extension_reach = "reference-coordinates-v1",
    analysis_id = project$analysis_id),
  dependencies = list(reference = sorted_records(identity_records(project$resources))))

translation_stage_output <- function(project) list(
  path = "intermediate/translation_resolution.rds",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = translation_stage_path(project), algo = "sha256",
                           serialize = FALSE)))

translation_stage_run <- function(project, phase_rows, contexts, bundle = reference_bundle(project),
                                  retain = TRUE) {
  relative <- "intermediate/translation_resolution.rds"
  fp <- translation_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "translation_resolution"),
               read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "translation_resolution", fp)) {
    value <- context_open_artifact(project$path, relative, cp[[1L]]$output_records, verified = TRUE)
    return(if (retain) context_store_materialize(value) else value)
  }
  if (!length(cp)) checkpoint_update(project, "translation_resolution", fingerprints = fp)
  checkpoint_update(project, "translation_resolution", "RUNNING", fp)
  tryCatch({
    written <- run_progress_stage(project, "translation_context_storage",
      context_write_stage(project, relative,
        function(emit) translation_contexts(project, bundle, phase_rows, contexts, emit), translated = TRUE),
      detail = function(x) list(contexts = context_store_count(x$value), batches = x$batches,
        max_buffer_bytes = x$max_buffer_bytes, max_batch_payload_bytes = x$max_batch_payload_bytes))
    checkpoint_update(project, "translation_resolution", "COMPLETED", fp, output_records = written$records)
    if (retain) context_store_materialize(written$value) else written$value
  }, error = function(e) {
    checkpoint_update(project, "translation_resolution", "FAILED", fp,
                      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}
