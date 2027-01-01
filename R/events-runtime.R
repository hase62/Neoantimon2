event_stage_path <- function(project) file.path(project$path, "intermediate", "event_import.json")

event_stage_output <- function(project) {
  checkpoints <- Filter(function(x) x$step_id == "event_import" && x$status == "COMPLETED",
    read_manifest(project$path)$checkpoints)
  if (length(checkpoints) != 1L) stop("Completed event import is required")
  checkpoints[[1L]]$output_records[[1L]]
}

event_checkpoint_record <- function(project, relative) {
  list(path = relative, checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = file.path(project$path, relative), algo = "sha256", serialize = FALSE)))
}

event_atomic_rds <- function(value, path) {
  tmp <- tempfile(".event-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(value, tmp, compress = "gzip", version = 3L)
  if (!file.rename(tmp, path)) stop("Could not atomically store event checkpoint")
}

event_cache_step <- function(project, fingerprint, key, build, trace = FALSE) {
  scratch <- "intermediate/event-sources"
  if (!dir.exists(file.path(project$path, scratch)))
    dir.create(file.path(project$path, scratch), mode = "0700")
  # Separate generations so an interrupted rebuild cannot invalidate a
  # previously committed receipt. All callers hold the project writer lock.
  stem <- file.path(scratch, infra_hash(list(fingerprint, key)))
  payload <- paste0(stem, ".rds")
  trace_path <- if (trace) paste0(stem, ".tsv.gz")
  receipt_path <- file.path(project$path, paste0(stem, ".json"))
  progress <- run_progress_path(project)
  started <- proc.time()
  if (!within_path(resolve_path(file.path(project$path, scratch)), file.path(project$path, "intermediate")) ||
      !within_path(resolve_path(receipt_path), file.path(project$path, "intermediate")))
    stop("Unsafe event checkpoint path")
  if (file.exists(receipt_path)) {
    receipt <- jsonlite::read_json(receipt_path)
    if (!identical(receipt$key, key) || !identical(receipt$fingerprint, fingerprint) ||
        !identical(vapply(receipt$output_records, `[[`, "", "path"), c(payload, trace_path)))
      stop("Invalid event source checkpoint receipt")
    verify_checkpoint_outputs(receipt, project$path)
    value <- readRDS(file.path(project$path, payload))
    run_progress(progress, key$stage, "REUSED", started, list(source_id = key$id))
    return(value)
  }
  tmp <- if (trace) tempfile(".source-trace-", tmpdir = dirname(receipt_path))
  if (trace) {
    on.exit(unlink(tmp), add = TRUE)
    con <- gzfile(tmp, "wt")
    value <- tryCatch(build(con), finally = close(con))
    if (!file.rename(tmp, file.path(project$path, trace_path))) stop("Could not publish somatic VCF trace")
    value$audit$summary$source_trace <- trace_path
  } else value <- build(NULL)
  event_atomic_rds(value, file.path(project$path, payload))
  outputs <- lapply(c(payload, trace_path), function(path) event_checkpoint_record(project, path))
  atomic_json(list(key = key, fingerprint = fingerprint, output_records = outputs), receipt_path)
  value
}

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
  event_atomic_rds(as.list(audit, sorted = TRUE), germline_stage_path(project))
  germline_stage_output(project)
}

somatic_vcf_stage_read <- function(project) {
  stages <- Filter(function(x) x$step_id == "event_import" && x$status == "COMPLETED",
    read_manifest(project$path)$checkpoints)
  path <- "intermediate/somatic_vcf_import.rds"
  if (!length(stages)) return(list())
  records <- Filter(function(x) x$path == path, stages[[1L]]$output_records)
  if (!length(records))
    return(list())
  verify_checkpoint_outputs(list(output_records = records), project$path)
  readRDS(file.path(project$path, path))
}

event_stage_fingerprints <- function(project, checkout = Sys.getenv("NEO_WORKFLOW_CHECKOUT")) {
  config <- list(config_fingerprint = project$config_fingerprint,
    assembly = project$config$scientific$genome_assembly,
    normalization = "t006-primary-small-variant-v1", event_cache = "wgs-event-sources-v1",
    package = as.character(utils::packageVersion("Neoantimon2")))
  if (nzchar(checkout)) config$checkout <- checkout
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

event_stage_run <- function(project, bundle = NULL) {
  fp <- event_stage_fingerprints(project)
  cp <- Filter(function(x) identical(x$step_id, "event_import"),
               read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "event_import", fp)) {
    run_progress(run_progress_path(project), "event_import_checkpoint", "REUSED", proc.time())
    relative <- cp[[1L]]$output_records[[1L]]$path
    target <- file.path(project$path, relative)
    return(if (relative == "intermediate/event_import.rds") readRDS(target)
      else jsonlite::read_json(target, simplifyVector = FALSE))
  }
  if (!length(cp)) checkpoint_update(project, "event_import", fingerprints = fp)
  checkpoint_update(project, "event_import", "RUNNING", fp)
  tryCatch({
    audit <- if (germline_stage_enabled(project)) new.env(parent = emptyenv())
    somatic <- new.env(parent = emptyenv())
    bnd <- if (!is.null(audit)) unlist(source_bnd_stage_run(project, bundle), recursive = FALSE) else list()
    rows <- event_import_project(project, audit, scoped = TRUE, bnd = bnd,
      somatic_audit = somatic, fingerprint = fp, bundle = bundle)
    run_progress_stage(project, "event_schema_validation", validate_table(rows, "events"))
    relative <- if (length(rows) >= 10000L) "intermediate/event_import.rds" else "intermediate/event_import.json"
    run_progress_stage(project, "event_serialize_write", {
      target <- file.path(project$path, relative)
      if (endsWith(relative, ".rds")) event_atomic_rds(rows, target) else atomic_json(rows, target)
    })
    outputs <- list(run_progress_stage(project, "event_output_checksum", event_checkpoint_record(project, relative)))
    if (!is.null(audit)) outputs <- c(outputs, list(run_progress_stage(project, "germline_audit_write",
      germline_stage_write(project, audit))))
    if (length(somatic)) {
      path <- "intermediate/somatic_vcf_import.rds"
      summaries <- germline_vcf_audit_summary(as.list(somatic, sorted = TRUE))
      event_atomic_rds(summaries, file.path(project$path, path))
      traces <- lapply(summaries, function(x) event_checkpoint_record(project, x$source_trace))
      outputs <- c(outputs, list(event_checkpoint_record(project, path)), traces)
    }
    checkpoint_update(project, "event_import", "COMPLETED", fp, output_records = outputs)
    rows
  }, error = function(e) {
    checkpoint_update(project, "event_import", "FAILED", fp,
                      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}

preflight_event_scope <- function(project, bundle = NULL) {
  with_pipeline_writer(project, function() {
    completed <- identical(read_manifest(project$path)$status, "COMPLETED")
    if (completed) {
      events <- read_runtime_snapshot(project)$events
      bnd <- Filter(function(row) row$provider %in%
        c("Severus", "SAVANA", "paired_breakend_vcf"), source_read(project, materialize_hypotheses = FALSE)$observations)
    } else {
      events <- run_progress_stage(project, "preflight_event_import", event_stage_run(project, bundle))
      bnd <- unlist(source_bnd_stage_run(project, bundle), recursive = FALSE)
    }
    list(events = events, bnd = bnd, somatic_vcf_import = somatic_vcf_stage_read(project),
      germline_import = germline_vcf_audit_summary(germline_stage_read(project)))
  })
}
