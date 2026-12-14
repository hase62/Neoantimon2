event_stage_path <- function(project) file.path(project$path, "intermediate", "event_import.json")

event_stage_output <- function(project) list(path = "intermediate/event_import.json",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = event_stage_path(project), algo = "sha256", serialize = FALSE)))

germline_stage_enabled <- function(project)
  any(vapply(project$inputs, function(input) input$input_role == "germline_vcf", TRUE))

germline_stage_path <- function(project)
  file.path(project$path, "intermediate", "germline_import.rds")

germline_stage_output <- function(project) list(path = "intermediate/germline_import.rds",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = germline_stage_path(project), algo = "sha256", serialize = FALSE)))

germline_stage_read <- function(project) {
  if (!germline_stage_enabled(project)) return(list())
  checkpoints <- Filter(function(x) x$step_id == "event_import" && x$status == "COMPLETED",
    read_manifest(project$path)$checkpoints)
  if (!length(checkpoints)) return(list())
  records <- Filter(function(x) x$path == "intermediate/germline_import.rds",
    checkpoints[[1L]]$output_records)
  if (!length(records)) return(list())  # Projects saved before germline audit.
  verify_checkpoint_outputs(list(output_records = records), project$path)
  readRDS(germline_stage_path(project))
}

germline_stage_write <- function(project, audit) {
  target <- germline_stage_path(project)
  tmp <- tempfile("germline-", tmpdir = dirname(target))
  on.exit(if (file.exists(tmp)) unlink(tmp))
  saveRDS(as.list(audit, sorted = TRUE), tmp, version = 3L)
  if (!file.rename(tmp, target)) stop("Could not atomically store germline import audit")
  germline_stage_output(project)
}

event_stage_fingerprints <- function(project) {
  config <- list(config_fingerprint = project$config_fingerprint,
    assembly = project$config$scientific$genome_assembly,
    normalization = "t006-primary-small-variant-v1")
  if (germline_stage_enabled(project)) config$germline_vcf <- germline_vcf_import_version()
  if (any(vapply(project$inputs, function(x) identical(x$input_role, "somatic_vcf"), TRUE)))
    config$somatic_vcf <- "deferred-alleles-v1"
  if (any(vapply(project$inputs, function(x) identical(x$input_role, "germline_snp_table"), TRUE)))
    config$germline_snp_table <- "normalized-somatic-scope-v1"
  if (length(source_bnd_inputs(project))) config$bnd_import <- source_bnd_import_version()
  inputs <- list(input_fingerprint = project$input_fingerprint)
  indexes <- germline_index_identity(project)
  if (length(indexes)) inputs$germline_indexes <- indexes
  checkpoint_fingerprints(
    inputs = inputs,
    config = config,
    dependencies = list(reference = sorted_records(identity_records(project$resources))))
}

event_stage_run <- function(project) {
  fp <- event_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "event_import"),
               read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "event_import", fp)) {
    rows <- jsonlite::read_json(event_stage_path(project), simplifyVector = FALSE)
    validate_table(rows, "events")
    return(rows)
  }
  if (!length(cp)) checkpoint_update(project, "event_import", fingerprints = fp)
  checkpoint_update(project, "event_import", "RUNNING", fp)
  tryCatch({
    audit <- if (germline_stage_enabled(project)) new.env(parent = emptyenv())
    bnd <- if (!is.null(audit)) unlist(source_bnd_stage_run(project), recursive = FALSE) else list()
    rows <- event_import_project(project, audit, scoped = TRUE, bnd = bnd)
    validate_table(rows, "events")
    atomic_json(rows, event_stage_path(project))
    outputs <- list(event_stage_output(project))
    if (!is.null(audit)) outputs[[2L]] <- germline_stage_write(project, audit)
    checkpoint_update(project, "event_import", "COMPLETED", fp, output_records = outputs)
    rows
  }, error = function(e) {
    checkpoint_update(project, "event_import", "FAILED", fp,
                      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}

preflight_event_scope <- function(project) {
  with_pipeline_writer(project, function() {
    completed <- identical(read_manifest(project$path)$status, "COMPLETED")
    if (completed) {
      events <- read_runtime_snapshot(project)$events
      bnd <- Filter(function(row) row$provider %in%
        c("Severus", "SAVANA", "paired_breakend_vcf"), source_read(project)$observations)
    } else {
      events <- run_progress_stage(project, "preflight_event_import", event_stage_run(project))
      bnd <- unlist(source_bnd_stage_run(project), recursive = FALSE)
    }
    list(events = events, bnd = bnd,
      germline_import = germline_vcf_audit_summary(germline_stage_read(project)))
  })
}
