predictor_model_identity <- function(path) {
  if (is.null(path) || !dir.exists(path)) return(NULL)
  path <- normalizePath(path, mustWork = TRUE)
  files <- predictor_check_measure("predictor_model_inventory",
    sort(list.files(path, recursive = TRUE, full.names = TRUE,
      all.files = TRUE, no.. = TRUE, include.dirs = FALSE), method = "radix"))
  list(path = path, files = predictor_check_measure("predictor_model_file_sha256", lapply(files, function(f)
    list(relative_path = substring(f,nchar(path)+2L), sha256 = digest::digest(
      file=f,algo="sha256",serialize=FALSE)))))
}

predictor_run_identity <- function(prepared, options = list()) {
  predictor_options_validate(prepared$provider,prepared$task,options)
  cap <- prepared$capability
  inputs <- predictor_candidate_canonical(prepared, function(x) list(candidate_id=x$candidate_id,
    peptide_id=x$sample_peptide_id, sequence=x$ligand_sequence, presenter=x$mhc_key,
    analysis_context=x$analysis_context, sample_id=x$sample_id))
  identity <- list(candidates=inputs, provider=prepared$provider,
    requested_task=prepared$task, predictor_version=cap$predictor_version,
    model_version=cap$model_version, model_identity=cap$model_identity,
    executable_checksum=cap$executable_checksum, availability=cap$availability_status,
    adapter_version=predictor_adapter_version(),
    evidence_schema_version=predictor_evidence_schema_version(), options=options)
  if (!is.null(prepared$snv_pairs)) identity$snv_pairs <- snv_plan_canonical(prepared$snv_pairs)
  paste0("predictor-run-", infra_stream_hash(identity))
}

predictor_options_validate <- function(provider, task, options) {
  if (!is.list(options)) stop("predictor options must be a record")
  strict_keys(options,c("affinity_only","timeout_seconds","retry_token","snv_pairs"),"predictor options")
  if (!is.null(options$snv_pairs)) setup_flag(options$snv_pairs, "snv_pairs")
  if (!is.null(options$affinity_only)) {
    if (!is.logical(options$affinity_only) || length(options$affinity_only)!=1L ||
        is.na(options$affinity_only)) stop("Invalid affinity_only")
    if (provider!="mhcflurry") stop("affinity_only is supported only for MHCflurry")
    if (isTRUE(options$affinity_only) && task!="mhc1_binding")
      stop("affinity_only requires an MHCflurry binding task")
  }
  if (!is.null(options$timeout_seconds) && (!is.numeric(options$timeout_seconds) ||
      length(options$timeout_seconds)!=1L || !is.finite(options$timeout_seconds) ||
      options$timeout_seconds < 1)) stop("Invalid timeout_seconds")
  if (!is.null(options$retry_token)) scalar_text(options$retry_token,"retry_token")
  invisible(TRUE)
}

predictor_policy <- function(x) {
  if (is.null(x)) return(NULL)
  if (!is.list(x) || !is.null(names(x))) stop("predictors must be a record array")
  for (i in seq_along(x)) {
    p <- x[[i]]
    strict_keys(p,c("provider","task","executable","model_path","options"),"predictor request")
    if (!p$provider %in% names(predictor_registry())) stop("Unknown predictor")
    if (!p$task %in% peptide_prediction_tasks()) stop("Unknown predictor task")
    if (p$provider == "fixture") stop("Fixture predictor cannot be configured for production")
    for (k in c("executable","model_path")) if (!is.null(p[[k]])) scalar_text(p[[k]],k)
    if (is.null(p$options)) p$options <- list()
    predictor_options_validate(p$provider,p$task,p$options)
    x[[i]] <- p
  }
  x
}

predictor_artifact_root <- function(project) file.path(project$path,"intermediate","prediction_runs")

predictor_result_path <- function(project, run_id)
  file.path(predictor_artifact_root(project),run_id,"result.rds")

predictor_output_records <- function(project, run) {
  directory <- file.path("intermediate", "prediction_runs", run$run_id)
  records <- list(event_checkpoint_record(project, file.path(directory, "result.rds")))
  if (inherits(run, "neo_prediction_store")) records[[2L]] <- list(
    path = file.path(directory, predictor_store_file()),
    checksum = list(algorithm = "sha256", scope = "file", value = run$store$sha256))
  records
}

predictor_fingerprints <- function(project, prepared, options,
                                   peptide_artifact = peptide_stage_output(project)) checkpoint_fingerprints(
  inputs=c(list(peptide_artifact=peptide_artifact,
    candidates=predictor_candidate_canonical(prepared,function(x) x[c("candidate_id","ligand_sequence","mhc_key","sample_peptide_id")])),
    if (!is.null(prepared$snv_pairs)) list(snv_pairs=snv_plan_canonical(prepared$snv_pairs))),
  config=list(provider=prepared$provider, task=prepared$task, options=options,
    adapter_version=predictor_adapter_version(),
    evidence_schema_version=predictor_evidence_schema_version()),
  dependencies=list(capability=prepared$capability[c("availability_status","predictor_version",
    "model_version","model_identity","executable_checksum")]),
  hash = infra_stream_hash)

predictor_read_run <- function(artifact_root, run_id, indexed = FALSE) {
  target <- file.path(artifact_root,run_id)
  stored <- file.path(target,"result.rds")
  checksum_path <- file.path(target,"result.sha256")
  if (!file.exists(stored) || !file.exists(checksum_path) ||
      !identical(readLines(checksum_path,warn=FALSE),
        digest::digest(file=stored,algo="sha256",serialize=FALSE)))
    stop("Predictor result cache integrity failure")
  old <- predictor_store_open(readRDS(stored), target)
  if (!identical(old$run_id,run_id)) stop("Predictor cache identity mismatch")
  predictor_validate_result(old)
  for (record in old$raw_artifacts) {
    path <- file.path(target,record$file)
    if (!file.exists(path) || !identical(digest::digest(file=path,
        algo="sha256",serialize=FALSE),record$sha256))
      stop("Predictor raw cache integrity failure")
  }
  for (command in old$commands) {
    path <- file.path(target,command$input_file)
    if (!file.exists(path) || !identical(digest::digest(file=path,
        algo="sha256",serialize=FALSE),command$input_sha256))
      stop("Predictor input cache integrity failure")
  }
  if (indexed) old else prediction_materialize(old)
}

predictor_run <- function(prepared, artifact_root, options = list(), fixture_raw = NULL,
                          previous = NULL, evidence_root = file.path("intermediate", "prediction_runs"),
                          run_id = predictor_run_identity(prepared, options),
                          progress = function(stage, code, detail = list()) force(code),
                          resume_batches = FALSE, indexed = FALSE) {
  predictor_options_validate(prepared$provider,prepared$task,options)
  if (!is.null(previous)) {
    same_options <- function(x) {
      x$retry_token <- NULL
      if (length(x)) x else list()
    }
    if (!identical(previous$run_id, predictor_run_identity(prepared, previous$options)) ||
        !identical(same_options(options), same_options(previous$options)))
      stop("Prediction retry identity mismatch")
    previous$result <- predictor_read_run(previous$root, previous$run_id, indexed = TRUE)
    previous$path <- file.path(previous$root, previous$run_id)
  }
  target <- file.path(artifact_root,run_id)
  stored <- file.path(target,"result.rds")
  if (file.exists(stored)) return(predictor_read_run(artifact_root, run_id, indexed = indexed))
  store_result <- predictor_store_selected(prepared)
  dir.create(artifact_root,recursive=TRUE,showWarnings=FALSE)
  artifact_root <- normalizePath(artifact_root, winslash = "/", mustWork = TRUE)
  limit <- if (!is.null(previous)) previous$result$physical_batch_limit else
    predictor_batch_limit(prepared, fixture_raw)
  # Only the standard pipeline writer lock can own a resumable directory.
  pending <- file.path(dirname(artifact_root), paste0(".", run_id, ".batches"))
  resume <- resume_batches && (dir.exists(pending) ||
    (!is.null(limit) && any(predictor_batch_counts(prepared) > limit)))
  temp <- if (resume) pending else tempfile("predictor-", tmpdir = artifact_root)
  if (resume && !identical(resolve_path(temp), temp)) stop("Unsafe pending prediction path")
  if (!dir.exists(temp) && !dir.create(temp, mode = "0700")) stop("Cannot create predictor staging directory")
  if (!resume) on.exit(if (dir.exists(temp)) unlink(temp,recursive=TRUE),add=TRUE)
  if (resume) {
    layout <- file.path(temp, "physical-layout.rds")
    if (file.exists(layout)) {
      saved <- readRDS(layout)
      if (!identical(saved$run_id, run_id) || length(saved$limit) != 1L ||
          !is.integer(saved$limit) || is.na(saved$limit) || saved$limit < 1L)
        stop("Invalid pending predictor layout")
      limit <- saved$limit
    } else event_atomic_rds(list(run_id = run_id, limit = limit), layout)
  }
  raw_files <- list(); raw_refs <- list(); artifacts <- list(); commands <- list()
  dtu_scratch <- NULL
  if (is.null(fixture_raw) && isTRUE(prepared$capability$available) &&
      prepared$provider %in% c("netmhcpan", "netmhciipan") && length(prepared$batches)) {
    # Vendor csh launchers and native binaries can split or truncate long
    # paths. Bind the project input bytes through a private short directory.
    dtu_scratch <- tempfile("neo-dtu-", tmpdir = "/tmp")
    if (!dir.create(dtu_scratch, mode = "0700")) stop("Cannot create DTU scratch directory")
    on.exit(unlink(dtu_scratch, recursive = TRUE), add = TRUE)
  }
  prepared <- predictor_physical_plan(prepared, limit)
  physical_counts <- predictor_batch_counts(prepared)
  total_queries <- sum(physical_counts)
  logical_queries <- physical_counts
  if (!is.null(prepared$logical_alleles)) logical_queries <- tapply(logical_queries,
    prepared$logical_alleles, sum)
  counts <- list(provider = prepared$provider, task = prepared$task, logical_batches = length(logical_queries), max_logical_queries = max(c(0, logical_queries)),
    physical_batches = length(prepared$batches), unique_queries = total_queries,
    physical_query_limit = limit, memory_plan = wgs_memory_budget())
  progress("prediction_physical_plan", TRUE, counts)
  processed <- 0
  for (batch in names(prepared$batches)) {
    allele <- predictor_batch_allele(prepared, batch)
    tag <- digest::digest(batch,algo="sha256",serialize=FALSE)
    batch_detail <- list(provider = prepared$provider, task = prepared$task, batch = tag,
      unique_queries = physical_counts[[batch]],
      queries_processed_before_batch = processed, queries_total = total_queries)
    processed <- processed + batch_detail$unique_queries
    input_name <- paste0("input-",tag,if (prepared$provider=="mhcflurry") ".csv" else ".txt")
    raw_name <- paste0("raw-",tag,if (prepared$provider=="mhcflurry") ".csv" else ".txt")
    input_path <- file.path(temp,input_name); output_path <- file.path(temp,raw_name)
    progress("prediction_input_write", predictor_write_input(prepared,batch,input_path), batch_detail)
    execute_input <- if (is.null(dtu_scratch)) input_path else file.path(dtu_scratch, "peptides.txt")
    command <- predictor_command(prepared,allele,execute_input,output_path)
    # Only relative artifact names and a digest are stored; temp paths are
    # excluded from deterministic run identity and persisted command evidence.
    commands[[batch]] <- list(executable=command$executable,
      arguments=if (prepared$provider=="fixture") character() else
        if (prepared$provider=="mhcflurry") c("INPUT.csv","--out","OUTPUT.csv",
        if (isTRUE(options$affinity_only)) "--affinity-only" else character()) else
        c(if (prepared$provider=="netmhcpan") "-p" else "-f", "INPUT.txt",
          if (prepared$provider=="netmhciipan") c("-inptype","1") else character(),
          "-a",allele,"-BA"),
      input_file=input_name,input_sha256=digest::digest(file=input_path,algo="sha256",serialize=FALSE))
    if (!identical(batch, allele)) commands[[batch]]$logical_allele <- allele
    receipt <- file.path(temp, paste0("verified-", tag, ".rds"))
    if (resume && file.exists(receipt)) {
      saved <- readRDS(receipt)
      if (!identical(saved$run_id, run_id) || !identical(saved$batch, batch) ||
          !identical(saved$command$input_sha256, commands[[batch]]$input_sha256))
        stop("Pending prediction batch identity mismatch")
      checked <- list(path = temp, run_id = run_id,
        result = list(commands = stats::setNames(list(saved$command), batch),
          raw_artifacts = saved$artifacts))
      for (item in saved$artifacts) {
        file <- file.path(temp, item$file)
        if (!identical(basename(item$file), item$file) || !file.exists(file) ||
            !identical(digest::digest(file=file,algo="sha256",serialize=FALSE), item$sha256))
          stop("Pending prediction batch artifact integrity failure")
      }
      restored <- !is.null(predictor_reusable_batch(prepared, checked, batch))
      if (restored) {
        artifacts <- c(artifacts, saved$artifacts)
        commands[[batch]]$exit_status <- 0L
        commands[[batch]]$reused_after_interruption <- TRUE
        raw_files[[batch]] <- raw_name
        raw_refs[[batch]] <- file.path(evidence_root, run_id, raw_name)
        next
      }
      unlink(receipt)
    }
    reused <- if (!is.null(previous)) predictor_reusable_batch(prepared, previous, batch)
    if (!is.null(reused)) {
      if (!identical(commands[[batch]]$input_sha256, reused$command$input_sha256))
        stop("Prediction retry batch input digest changed")
      for (item in reused$artifacts) {
        if (!file.copy(file.path(previous$path, item$file), file.path(temp, item$file)))
          stop("Cannot copy verified prediction batch artifact")
      }
      artifacts <- c(artifacts, reused$artifacts)
      commands[[batch]]$exit_status <- 0L
      commands[[batch]]$reused_from_run_id <- previous$run_id
      raw_files[[batch]] <- raw_name
      raw_refs[[batch]] <- file.path(evidence_root, run_id, raw_name)
      next
    }
    if (!is.null(dtu_scratch) && !file.copy(input_path, execute_input, overwrite = TRUE))
      stop("Cannot stage DTU peptide input")
    has_output <- FALSE
    artifact_start <- length(artifacts)
    record_artifact <- function(name, kind) {
      record <- list(allele=allele, file=name, kind=kind,
        sha256=digest::digest(file=file.path(temp,name),algo="sha256",serialize=FALSE))
      if (!identical(batch, allele)) record$physical_batch <- batch
      artifacts[[length(artifacts)+1L]] <<- record
    }
    if (!is.null(fixture_raw)) {
      output <- fixture_raw[[allele]]
      if (!is.null(output)) {
        writeLines(output,output_path,useBytes=TRUE)
        has_output <- TRUE
      }
    } else if (prepared$provider != "fixture" && prepared$capability$available) {
      args <- command$args
      flurry <- prepared$provider == "mhcflurry"
      if (flurry) {
        if (isTRUE(options$affinity_only)) args <- c(args,"--affinity-only")
        if (!is.null(prepared$capability$model_identity))
          args <- c(args,"--models",shQuote(prepared$capability$model_identity$path))
      }
      log_name <- paste0("execution-",tag,".txt")
      log_path <- file.path(temp,log_name)
      file.create(log_path)
      exit_status <- progress("prediction_batch_execution", tryCatch({
        environment <- if (is.null(dtu_scratch)) character() else paste0("TMPDIR=", dtu_scratch)
        as.integer(suppressWarnings(system2(command$executable,args,
          stdout=if (flurry) log_path else output_path, stderr=log_path,
          env=environment,timeout=if (is.null(options$timeout_seconds)) 600 else options$timeout_seconds)))
      },error=function(e) {
        cat(conditionMessage(e), "\n", file=log_path, append=TRUE)
        1L
      }), batch_detail)
      record_artifact(log_name, "execution_log")
      commands[[batch]]$exit_status <- exit_status
      has_output <- exit_status == 0L && file.exists(output_path)
      if (!has_output && isTRUE(file.size(output_path) > 0))
        record_artifact(raw_name, "partial_raw_output")
    }
    if (has_output) {
      raw_files[[batch]] <- raw_name
      record_artifact(raw_name, "raw_output")
      raw_refs[[batch]] <- file.path(evidence_root, run_id, raw_name)
      if (resume) event_atomic_rds(list(run_id = run_id, batch = batch, command = commands[[batch]],
        artifacts = artifacts[seq.int(artifact_start + 1L, length(artifacts))]), receipt)
    }
  }
  read_batch <- function(batch) {
    file <- raw_files[[batch]]
    if (!is.null(file)) file.path(temp, file)
  }
  result <- list(run_id=run_id, provider=prepared$provider, task=prepared$task,
    predictor_version=prepared$capability$predictor_version,
    model_version=prepared$capability$model_version,
    capability=prepared$capability, candidate_ids=predictor_candidate_ids(prepared),
    commands=commands, raw_artifacts=artifacts, adapter_version=predictor_adapter_version(),
    evidence_schema_version=predictor_evidence_schema_version(), options=options)
  if (store_result) {
    if (!is.null(limit)) result$physical_batch_limit <- limit
    result <- predictor_store_normalize(prepared, read_batch, raw_refs, result, temp, progress)
    verified <- predictor_store_open(result, temp)
  } else {
    normalized <- progress("prediction_normalize",
      predictor_normalize(prepared, read_batch, run_id, raw_refs, result$model_version, raw_paths = TRUE),
      function(x) list(evidence = length(x$evidence), statuses = length(x$statuses)))
    result <- c(result, normalized)
    if (!is.null(limit)) result$physical_batch_limit <- limit
    if (!is.null(prepared$snv_pairs)) {
      result$snv_pairs <- progress("prediction_pair_evidence", snv_pair_evidence(prepared$snv_pairs, result))
      native <- function(id) is.null(id) || !startsWith(id, "snv-wt:")
      result$candidate_ids <- Filter(native, result$candidate_ids)
      for (field in c("evidence", "core_evidence", "statuses"))
        result[[field]] <- Filter(function(row) native(row$candidate_id), result[[field]])
    }
    verified <- result
  }
  progress("prediction_validate_result", predictor_validate_result(verified),
    list(evidence = prediction_count(verified, "evidence"), core_evidence = prediction_count(verified, "core_evidence"),
      statuses = prediction_count(verified, "statuses"), candidates = length(verified$candidate_ids),
      wild_type_pairs = prediction_count(verified, "snv_pairs")))
  progress("prediction_store_result", {
    saveRDS(result,file.path(temp,"result.rds"),version=3L)
    writeLines(digest::digest(file=file.path(temp,"result.rds"),algo="sha256",
      serialize=FALSE),file.path(temp,"result.sha256"))
    if (!file.rename(temp,target)) stop("Could not atomically store predictor run")
  })
  if (inherits(verified, "neo_prediction_store")) verified$store$path <- file.path(target, predictor_store_file())
  if (indexed) verified else prediction_materialize(verified)
}

predictor_prepare_request <- function(request, peptide_result, events,
    cap = predictor_capability(request$provider, request$executable, request$model_path),
    progress = function(stage, code, detail = list()) force(code), pair_spool = NULL, pair_tick = NULL, query_spool = NULL, query_tick = NULL) {
  candidates <- peptide_result$candidates
  candidate_links <- peptide_result$candidate_links
  if (!is.null(candidate_links) && is.null(query_spool))
    stop("Linked Candidates require SQLite prediction planning")
  plan <- if (isTRUE(request$options$snv_pairs))
    progress("prediction_snv_pair_plan",
      snv_pair_plan(candidates, peptide_result$origins, events, request$task, spool = pair_spool,
        tick = pair_tick, stream_queries = length(query_spool) > 0L && length(pair_spool) > 0L,
        candidate_links = candidate_links),
      function(x) c(list(pairs = snv_plan_count(x$pairs), wild_type_queries =
        if (is.function(x$queries)) x$pairs$template_count else length(x$queries)),
        if (inherits(x$pairs, "neo_snv_plan_spool")) list(storage = "sqlite", written_pages = x$pairs$pages,
          max_buffer_bytes = x$pairs$max_buffer_bytes, spool_bytes = file.size(x$pairs$path))))
  prepared <- progress("prediction_prepare_queries", {
    if (is.null(query_spool)) {
      if (is.function(candidates)) stop("A paged Candidate inventory requires SQLite prediction planning")
      predictor_prepare(c(candidates, plan$queries), request$provider, request$task, cap)
    } else {
      predictor_prepare_disk(function(visit) {
        predictor_visit_candidate_input(candidates, visit)
        predictor_visit_candidate_input(plan$queries, visit)
      }, request$provider, request$task, cap, query_spool, query_tick, candidate_links = candidate_links)
    }
  }, predictor_plan_measurement)
  if (!is.null(plan)) prepared$snv_pairs <- plan$pairs
  prepared
}

predictor_report_view <- function(project, run) {
  # Checkpoint integrity and provider identity are checked before projection.
  # Reporting requires original measurements and statuses, including raw values.
  keys <- c("run_id", "provider", "task", "predictor_version", "model_version", "model_identity",
    "capability", "evidence", "statuses", "snv_pairs",
    if (!is.null(project$config$somatic_evidence)) "core_evidence")
  if (inherits(run, "neo_prediction_store"))
    return(structure(run[intersect(names(run), c(keys, "store"))], class = class(run)))
  run[intersect(names(run), keys)]
}

prediction_stage_run <- function(project, peptide_result, events = list(), retain = TRUE) {
  policy <- predictor_policy(project$config$predictors)
  if (is.null(policy) || !length(policy)) return(list())
  path <- run_progress_path(project)
  old_options <- options(Neoantimon2.predictor_progress = path)
  on.exit(options(old_options), add = TRUE)
  progress <- function(stage, code, detail = list())
    run_progress_stage(project, stage, code, path, detail)
  capabilities <- new.env(hash = TRUE, parent = emptyenv())
  peptide_artifact <- progress("prediction_peptide_artifact_checksum", peptide_stage_output(project))
  out <- list()
  pair_spool <- query_spool <- NULL
  on.exit(unlink(c(pair_spool, query_spool)), add = TRUE)
  for (request in policy) {
    unlink(c(pair_spool, query_spool))
    pair_spool <- if (isTRUE(request$options$snv_pairs)) snv_plan_spool(peptide_result$origins)
    query_spool <- if (predictor_query_indexed(is.function(peptide_result$candidates)))
      tempfile("predictor-query-plan-", fileext = ".sqlite")
    key <- infra_hash(list(provider = request$provider, executable = request$executable,
      model_path = request$model_path))
    cap <- capabilities[[key]]
    if (is.null(cap)) {
      cap <- progress("prediction_capability",
        predictor_capability(request$provider, request$executable, request$model_path),
        list(provider = request$provider))
      capabilities[[key]] <- cap
    }
    prepared <- predictor_prepare_request(request, peptide_result, events, cap, progress, pair_spool,
      if (!is.null(path)) run_progress_tick(project, "prediction_snv_pair_plan"), query_spool,
      if (!is.null(path)) run_progress_tick(project, "prediction_prepare_queries"))
    options <- request$options
    run_id <- progress("prediction_run_identity", predictor_run_identity(prepared,options))
    step <- paste0("prediction_",sub("^predictor-run-","",run_id))
    fp <- progress("prediction_fingerprints",
      predictor_fingerprints(project,prepared,options,peptide_artifact))
    cp <- Filter(function(x) x$step_id==step,read_manifest(project$path)$checkpoints)
    if (length(cp) && cp[[1L]]$status=="COMPLETED" &&
        checkpoint_reusable(project,step,fp)) {
      saved <- progress("prediction_reuse_verified",
        predictor_read_run(predictor_artifact_root(project), run_id, indexed = !retain))
      if (retain) out[[run_id]] <- saved
      rm(saved, prepared)
      next
    }
    if (!length(cp)) checkpoint_update(project,step,fingerprints=fp)
    checkpoint_update(project,step,"RUNNING",fp)
    tryCatch({
      result <- predictor_run(prepared,predictor_artifact_root(project),options,
        run_id = run_id, progress = progress, resume_batches = TRUE, indexed = TRUE)
      progress("prediction_finalize", checkpoint_update(project,step,"COMPLETED",fp,
        output_records = predictor_output_records(project, result)),
        list(run_id = run_id, measurements = prediction_count(result, "evidence"), statuses = prediction_count(result, "statuses")))
      if (retain) out[[run_id]] <- prediction_materialize(result)
      rm(result)
    },error=function(e) {
      checkpoint_update(project,step,"FAILED",fp,error=list(code="PREDICTOR_ADAPTER_FAILED"))
      stop(e)
    })
    rm(prepared)
  }
  out
}

# Completed biological runs are immutable. A later installation or model
# update may create a new, separately fingerprinted prediction sidecar without
# changing the frozen peptide artifact or reopening the run manifest.
prediction_postrun <- function(project, requests) {
  if (!inherits(project,"neo_project") || is.null(project$path))
    stop("Initialized project required")
  read_runtime_snapshot(project)
  policy <- predictor_policy(requests)
  peptide <- peptide_read(project, "candidates")
  out <- list()
  for (request in policy) {
    cap <- predictor_capability(request$provider,request$executable,request$model_path)
    prepared <- predictor_prepare(peptide$candidates,request$provider,request$task,cap)
    result <- predictor_run(prepared,predictor_artifact_root(project),request$options)
    out[[result$run_id]] <- result
  }
  out
}
