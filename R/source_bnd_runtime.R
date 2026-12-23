source_bnd_inputs <- function(project)
  Filter(function(input) input$input_role == "somatic_sv_vcf", project$inputs)

source_bnd_import_version <- function() "source-bnd-v5-savana-classification"

source_bnd_stage_run <- function(project, bundle = NULL) {
  inputs <- source_bnd_inputs(project)
  if (!length(inputs)) return(list())
  step <- "source_bnd_import"
  path <- file.path(project$path, "intermediate", "source_bnd_import.rds")
  fp <- checkpoint_fingerprints(inputs = list(callsets = inputs),
    config = list(parser = source_bnd_import_version()), dependencies = identity_records(project$resources))
  cp <- Filter(function(x) x$step_id == step, read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, step, fp)) return(readRDS(path))
  if (!length(cp)) checkpoint_update(project, step, fingerprints = fp)
  checkpoint_update(project, step, "RUNNING", fp)
  tryCatch({
    if (is.null(bundle)) bundle <- reference_bundle(project)
    reference <- event_reference_open(bundle)
    on.exit(event_reference_close(reference), add = TRUE)
    rows <- stats::setNames(lapply(inputs, function(input) {
      if (!identical(integrity_record(input$resolved_path, input$integrity$mode,
          input$integrity$declared), input$integrity))
        stop("SV input changed since project binding: ", input$input_id)
      source_bnd_rows(input, reference)
    }), vapply(inputs, `[[`, "", "input_id"))
    tmp <- tempfile("source-bnd-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(rows, tmp, version = 3L)
    if (!file.rename(tmp, path)) stop("Cannot publish BND import")
    checkpoint_update(project, step, "COMPLETED", fp, output_records = list(list(
      path = "intermediate/source_bnd_import.rds", checksum = list(algorithm = "sha256",
        scope = "file", value = digest::digest(file = path, algo = "sha256", serialize = FALSE)))))
    rows
  }, error = function(e) {
    checkpoint_update(project, step, "FAILED", fp, error = list(code = "SOURCE_BND_IMPORT_FAILED"))
    stop(e)
  })
}
