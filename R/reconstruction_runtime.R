reconstruction_stage_path <- function(project)
  file.path(project$path, "intermediate", "sequence_reconstruction.rds")

reconstruction_stage_fingerprints <- function(project) checkpoint_fingerprints(
  inputs = list(phase_output = phase_stage_output(project)),
  config = list(policy = reconstruction_policy(), phase_hypotheses = peptide_phase_version(),
    stoploss_extension = "mapped-reachable-normal-and-tumor-v3",
    annotation_projection = "gene-name-v1", analysis_id = project$analysis_id),
  dependencies = list(reference = sorted_records(identity_records(project$resources))))

reconstruction_stage_output <- function(project) list(
  path = "intermediate/sequence_reconstruction.rds",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = reconstruction_stage_path(project), algo = "sha256",
                           serialize = FALSE)))

reconstruction_stage_run <- function(project, phase_rows, bundle = reference_bundle(project), retain = TRUE) {
  relative <- "intermediate/sequence_reconstruction.rds"
  fp <- reconstruction_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "sequence_reconstruction"),
               read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "sequence_reconstruction", fp)) {
    value <- context_open_artifact(project$path, relative, cp[[1L]]$output_records, verified = TRUE)
    return(if (retain) context_store_materialize(value) else value)
  }
  if (!length(cp)) checkpoint_update(project, "sequence_reconstruction", fingerprints = fp)
  checkpoint_update(project, "sequence_reconstruction", "RUNNING", fp)
  tryCatch({
    # A valid zero-event run does not need to reopen the large reference.
    small <- any(vapply(phase_rows, function(x)
      !is.null(x$contig) && x$event_type %in% c("SNV", "MNV", "INS", "DEL", "INDEL"), TRUE))
    written <- run_progress_stage(project, "reconstruction_context_storage",
      context_write_stage(project, relative, function(emit) {
        if (small) reconstruction_contexts(project, bundle, phase_rows, emit)
      }, sort_records = TRUE),
      detail = function(x) list(contexts = context_store_count(x$value), batches = x$batches,
        max_buffer_bytes = x$max_buffer_bytes, max_batch_payload_bytes = x$max_batch_payload_bytes))
    checkpoint_update(project, "sequence_reconstruction", "COMPLETED", fp, output_records = written$records)
    if (retain) context_store_materialize(written$value) else written$value
  }, error = function(e) {
    checkpoint_update(project, "sequence_reconstruction", "FAILED", fp,
                      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}
