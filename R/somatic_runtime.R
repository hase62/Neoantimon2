somatic_raw_path <- function(project)
  file.path(project$path,"intermediate","somatic_evidence_raw.rds")

somatic_eligibility_path <- function(project)
  file.path(project$path,"intermediate","somatic_eligibility.rds")

somatic_stage_output <- function(path,relative) list(path=relative,
  checksum=list(algorithm="sha256",scope="file",value=digest::digest(
    file=path,algo="sha256",serialize=FALSE)))

somatic_raw_fingerprints <- function(project,sources) checkpoint_fingerprints(
  inputs=list(input_evidence=if(file.exists(input_evidence_path(project)))
      somatic_stage_output(input_evidence_path(project),"intermediate/input_evidence.rds") else NULL,
    events=phase_stage_output(project),peptides=peptide_stage_output(project),
    sources=lapply(sources,function(s) list(kind=s$kind,sample_id=s$sample_id,
      source=s$source,version=s$source_version,reference_build=s$reference_build,
      sha256=s$sha256))),
  config=list(schema_version=somatic_evidence_version(),
    ccf_model_version=somatic_ccf_model_version(),facets_adapter="facets-cncf-v1"),
  dependencies=list())

somatic_eligibility_fingerprints <- function(project,policy) checkpoint_fingerprints(
  inputs=list(raw=somatic_stage_output(somatic_raw_path(project),
    "intermediate/somatic_evidence_raw.rds")),
  config=list(policy=policy,policy_version=somatic_eligibility_version()),
  dependencies=list())

somatic_stage_run <- function(project,events,peptide) {
  automatic <- input_evidence_stage_run(project,events,peptide)
  policy <- project$config$somatic_evidence
  if (is.null(policy)) return(NULL)
  sources <- automatic$bound_source_files
  raw_fp <- somatic_raw_fingerprints(project,sources)
  raw_cp <- Filter(function(x) x$step_id=="somatic_evidence_raw",
    read_manifest(project$path)$checkpoints)
  if (!(length(raw_cp) && raw_cp[[1L]]$status=="COMPLETED" &&
      checkpoint_reusable(project,"somatic_evidence_raw",raw_fp))) {
    if (!length(raw_cp)) checkpoint_update(project,"somatic_evidence_raw",fingerprints=raw_fp)
    checkpoint_update(project,"somatic_evidence_raw","RUNNING",raw_fp)
    tryCatch({
      reference <- list(storage_version = evidence_storage_version(), run_id = project$run_id,
        input_evidence = somatic_stage_output(input_evidence_path(project), "intermediate/input_evidence.rds"))
      outputs <- evidence_commit_index(project, somatic_raw_path(project), reference)
      checkpoint_update(project, "somatic_evidence_raw", "COMPLETED", raw_fp, output_records = outputs)
    }, error=function(e) {
      checkpoint_update(project,"somatic_evidence_raw","FAILED",raw_fp,
        error=list(code="SOMATIC_EVIDENCE_FAILED"))
      stop(e)
    })
  }
  raw <- automatic
  eligibility_fp <- somatic_eligibility_fingerprints(project,policy$eligibility)
  eligibility_cp <- Filter(function(x) x$step_id=="somatic_eligibility",
    read_manifest(project$path)$checkpoints)
  if (length(eligibility_cp) && eligibility_cp[[1L]]$status=="COMPLETED" &&
      checkpoint_reusable(project,"somatic_eligibility",eligibility_fp)) {
    eligibility <- somatic_open_eligibility(project, eligibility_cp[[1L]])
  } else {
    if (!length(eligibility_cp)) checkpoint_update(project,"somatic_eligibility",fingerprints=eligibility_fp)
    checkpoint_update(project,"somatic_eligibility","RUNNING",eligibility_fp)
    tryCatch({
      writer <- evidence_writer(project$path, "eligibility-parts-", function(...) NULL)
      committed <- FALSE
      on.exit(if (!committed) unlink(writer$directory, recursive = TRUE), add = TRUE)
      events <- evidence_getter(raw, "event_evidence", "event_id", c("tumor", "normal", "rna"))
      on.exit(events$close(), add = TRUE)
      links <- evidence_accessor(raw, "candidate_links")
      on.exit(links$close(), add = TRUE)
      n <- length(evidence_keys(raw, "candidate_links", "candidate_id"))
      evidence_write_parallel(n, function(i) {
        record <- somatic_candidate_eligibility(links$at(i), events$get, policy$eligibility)
        somatic_validate_eligibility_record(record, somatic_eligibility_version())
        record
      }, writer, "candidate_eligibility")
      eligibility <- writer$finish(list(schema_version = somatic_evidence_version(),
        policy_version = somatic_eligibility_version(), policy = policy$eligibility))
      outputs <- evidence_commit_index(project, somatic_eligibility_path(project), eligibility)
      checkpoint_update(project,"somatic_eligibility","COMPLETED",eligibility_fp,output_records=outputs)
      committed <- TRUE
      eligibility <- evidence_validate_index(eligibility, project$path, outputs)
    },error=function(e) {
      if (!exists("committed") || !committed)
        checkpoint_update(project,"somatic_eligibility","FAILED",eligibility_fp,
          error=list(code="SOMATIC_ELIGIBILITY_FAILED"))
      stop(e)
    })
  }
  list(raw=raw,eligibility=eligibility)
}

somatic_open_eligibility <- function(project, cp) {
  result <- readRDS(somatic_eligibility_path(project))
  if (evidence_is_index(result)) evidence_validate_index(result, project$path, cp$output_records) else result
}

somatic_read_sidecar <- function(project,snapshot=NULL, materialize = TRUE) {
  if (is.null(project$config$somatic_evidence)) return(NULL)
  manifest <- read_manifest(project$path)
  for (step in c("somatic_evidence_raw","somatic_eligibility")) {
    cp <- Filter(function(x) x$step_id==step,manifest$checkpoints)
    if (length(cp)!=1L || cp[[1L]]$status!="COMPLETED")
      stop("Somatic evidence checkpoint missing or incomplete")
    verify_checkpoint_outputs(cp[[1L]],project$path)
  }
  raw <- readRDS(somatic_raw_path(project))
  if (identical(raw$storage_version, evidence_storage_version())) {
    if (!identical(raw$input_evidence,
        somatic_stage_output(input_evidence_path(project), "intermediate/input_evidence.rds")) ||
        !identical(raw$run_id, project$run_id)) stop("Somatic evidence source reference mismatch")
    raw <- input_evidence_open(project, manifest)
  }
  eligibility <- somatic_open_eligibility(project, cp[[1L]])
  if (!identical(raw$schema_version,somatic_evidence_version()) ||
      !identical(raw$run_id,project$run_id)) stop("Somatic evidence identity mismatch")
  if (!is.null(snapshot) && (!setequal(
      evidence_keys(raw, "event_evidence", "event_id"),
      vapply(snapshot$events,`[[`,"","event_id")) ||
      !setequal(evidence_keys(raw, "candidate_links", "candidate_id"),
        vapply(snapshot$neoantigen_results,`[[`,"","candidate_id"))))
    stop("Somatic evidence snapshot identity mismatch")
  policy_version <- if (identical(manifest$run_manifest$output_schema_versions,
    phase_window_contract()$output_schema_versions)) somatic_eligibility_version() else "somatic-technical-v1"
  somatic_validate_eligibility(eligibility, raw, policy_version)
  if (materialize) {
    raw <- evidence_materialize(raw)
    eligibility <- evidence_materialize(eligibility)
  }
  list(raw=raw,eligibility=eligibility)
}
