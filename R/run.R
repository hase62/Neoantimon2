# Temporary T004 bootstrap transport, not a public/frozen result-file contract.
runtime_snapshot_path <- function(project) {
  if (!inherits(project, "neo_project")) stop("project must be a neo_project", call. = FALSE)
  if (is.null(project$path)) return(NULL)
  file.path(project$path, "intermediate", "t004_runtime_snapshot.json")
}

empty_runtime_snapshot <- function(project) {
  manifest <- read_manifest(project$path)$run_manifest
  list(run_manifest = manifest, events = list(), peptide_origins = list(),
       neoantigen_results = list(), multisample_summary = list())
}

prediction_inputs <- function(peptide, extension, long_read) {
  prediction_input <- peptide
  if (is.function(peptide$candidates)) {
    prediction_input$candidates <- predictor_merge_candidate_pages(peptide$candidates,
      c(extension$candidates, long_read$candidates))
    return(prediction_input)
  }
  candidates <- c(peptide$candidates, extension$candidates, long_read$candidates)
  if (length(candidates) > length(peptide$candidates)) {
    ids <- vapply(candidates, `[[`, "", "candidate_id")
    shared <- split(which(duplicated(ids) | duplicated(ids, fromLast = TRUE)),
      ids[duplicated(ids) | duplicated(ids, fromLast = TRUE)])
    for (indices in shared) {
      origin_ids <- unlist(lapply(candidates[indices], `[[`, "origin_ids"))
      candidates[[indices[[1L]]]]$origin_ids <- as.list(sort(unique(origin_ids), method = "radix"))
    }
    prediction_input$candidates <- candidates[!duplicated(ids)]
  }
  prediction_input
}

default_runtime_adapter <- function(project, stream_candidates = FALSE) {
  snapshot <- empty_runtime_snapshot(project)
  phase_owner <- NULL
  on.exit(if (!is.null(phase_owner)) phase_owner$close(), add = TRUE)
  if (longitudinal_aggregate(project)) return(snapshot)
  if (project$fixture_kind == "real") {
    reference <- run_reference_bundle(project)
    snapshot$events <- local({
      input <- new.env(parent = emptyenv())
      input$events <- run_progress_stage(project, "event_import",
        event_stage_run(project, reference(TRUE)))
      run_progress_stage(project, "phase", phase_stage_run(project, input))
    })
    # Scope each input to its last scientific consumer. Staged records remain
    # recoverable even as translation and reconstruction are released.
    core_peptide <- local({
      translated <- local({
        contexts <- run_progress_stage(project, "reconstruction",
          reconstruction_stage_run(project, snapshot$events, reference(), retain = FALSE),
          detail = function(x) list(contexts = context_store_count(x)))
        run_progress_stage(project, "translation",
          translation_stage_run(project, snapshot$events, contexts, reference(), retain = FALSE),
          detail = function(x) list(translations = context_store_count(x)))
      })
      full <- run_progress_stage(project, "peptide",
        peptide_stage_run(project, translated, snapshot$events, retain = FALSE),
        detail = function(x) if (inherits(x, "neo_peptide_store"))
          as.list(x$index$counts[c("candidates", "origins")]) else
          list(candidates = length(x$candidates), origins = length(x$origins)))
      if (inherits(full, "neo_peptide_store")) full else {
        # Retain the two projections needed by Source and Evidence for old artifacts.
        list(schema_version = full$schema_version, candidates = full$candidates,
          origins = full$origins, self_matches = full$self_matches,
          peptides = lapply(full$peptides, function(p)
            p[c("peptide_id", "provenance", "provenance_occurrences")]))
      }
    })
    indexed <- inherits(core_peptide, "neo_peptide_store")
    if (indexed) {
      db <- DBI::dbConnect(RSQLite::SQLite(), core_peptide$path, flags = RSQLite::SQLITE_RO)
      on.exit(DBI::dbDisconnect(db), add = TRUE)
      DBI::dbExecute(db, "PRAGMA cache_size=-32768")
      lookup <- function(field) function(ids) {
        if (!length(ids)) return(list())
        starts <- seq.int(1L, length(ids), by = 256L)
        pages <- lapply(starts, function(first) peptide_store_get(db, field,
          ids[seq.int(first, min(first + 255L, length(ids)))]))
        do.call(c, pages)
      }
      prior_self <- lookup("self_matches")
      peptide <- list(schema_version = core_peptide$index$metadata$schema_version,
        origin_count = unname(core_peptide$index$counts[["origins"]]),
        origins = lookup("origins"), peptides = function(ids) peptide_store_evidence(db, ids),
        origin_visit = function(visit) peptide_store_visit(core_peptide, "origins", visit))
    } else {
      peptide <- core_peptide
      prior_self <- peptide$self_matches
      peptide$self_matches <- NULL
      rm(core_peptide)
    }
    index_queries <- indexed && !isTRUE(project$config$patient_snp_self) && predictor_query_indexed(TRUE)
    prediction_input <- local({
      source_mode <- source_staging_mode()
      has_source <- length(source_inputs(project)) > 0L
      source_ready <- index_queries && inherits(core_peptide$index, "neo_peptide_sqlite_v3") &&
        !length(long_read_inputs(project))
      if (has_source && identical(source_mode, "sqlite-v1") && !source_ready)
        stop("NEO_SOURCE_STORAGE=sqlite-v1 requires indexed Peptide v3 and prediction, with patient SNP self-search off and no long-read input")
      staged_source <- has_source && source_ready && identical(source_mode, "sqlite-v1")
      extension <- run_progress_stage(project, "source_extension",
        source_stage_run(project, snapshot$events, prior_self, reference(TRUE),
          staged = staged_source, return_staged = staged_source))
      if (staged_source)
        return(structure(list(store = core_peptide, source = extension),
          class = "neo_linked_source_prediction_input"))
      long_prior <- function(ids) {
        local <- extension$self_matches[intersect(ids, names(extension$self_matches))]
        missing <- setdiff(ids, names(local))
        c(local, if (is.function(prior_self)) prior_self(missing) else
          prior_self[intersect(missing, names(prior_self))])
      }
      long_read <- run_progress_stage(project, "long_read",
        long_read_stage_run(project, long_prior, reference(TRUE)))
      # With no extension merge, prediction can consume the v3 Candidate
      # skeleton and its Origin links directly from the verified checkpoint.
      # Other paths retain the existing full Candidate compatibility reader.
      if (index_queries && inherits(core_peptide$index, "neo_peptide_sqlite_v3") &&
          is.null(extension) && is.null(long_read))
        return(structure(list(store = core_peptide), class = "neo_linked_prediction_input"))
      candidates <- if (index_queries) peptide_candidate_pages(core_peptide) else if (indexed)
        peptide_store_read(core_peptide, "candidates")$candidates else peptide$candidates
      prediction_input <- prediction_inputs(list(candidates = candidates, origins = peptide$origins),
        extension, long_read)
      if (isTRUE(project$config$patient_snp_self))
        run_progress_stage(project, "patient_snp_self",
          patient_snp_self_run(project, prediction_input$candidates))
      prediction_input
    })
    rm(reference, prior_self)
    policy <- predictor_policy(project$config$predictors)
    budget <- wgs_memory_budget()
    event_bytes <- if (length(policy)) as.numeric(utils::object.size(snapshot$events)) else 0
    separate_events <- event_bytes > budget$byte_batch
    if (separate_events) {
      prediction_events <- run_progress_stage(project, "prediction_event_projection", {
        ids <- if (any(vapply(policy, function(p) isTRUE(p$options$snv_pairs), TRUE)))
          predictor_somatic_snv_ids(snapshot$events) else character()
        snapshot$events <- NULL
        # Return R heap pages at the object lifetime boundary where possible.
        invisible(gc())
        ids
      }, detail = list(event_object_bytes_estimated = event_bytes, memory_plan = budget))
    } else prediction_events <- snapshot$events
    run_progress_stage(project, "prediction",
      if (inherits(prediction_input, "neo_linked_source_prediction_input"))
        peptide_linked_candidate_provider(prediction_input$store, function(core)
          source_candidate_provider(prediction_input$source$candidates,
            prediction_input$source$origins, function(source)
              predictor_candidate_union(core$candidates, source$candidates, source$candidate_links,
                function(union) {
                  union$origins <- function(ids) {
                    found <- core$origins(ids)
                    missing <- setdiff(ids, names(found))
                    c(found, if (length(missing)) source$origins(missing) else list())
                  }
                  prediction_stage_run(project, union, prediction_events, retain = FALSE)
                }, core_links = core$candidate_links))) else
      if (inherits(prediction_input, "neo_linked_prediction_input"))
        peptide_linked_candidate_provider(prediction_input$store, function(provider)
          prediction_stage_run(project, provider, prediction_events, retain = FALSE)) else
        prediction_stage_run(project, prediction_input, prediction_events, retain = FALSE))
    rm(prediction_input, prediction_events)
    if (separate_events) {
      page_events <- indexed && stream_candidates && is.null(project$config$somatic_evidence) &&
        !length(somatic_source_files(project))
      if (page_events) {
        phase_owner <- external_event_store()
        snapshot$events <- run_progress_stage(project, "prediction_phase_checkpoint_reload",
          phase_read_indexed(project, phase_owner))
      } else snapshot$events <- run_progress_stage(project, "prediction_phase_checkpoint_reload",
        phase_read_checkpoint(project))
    }
    if (indexed) peptide$candidates <- peptide_candidate_pages(core_peptide)
    somatic <- run_progress_stage(project, "postprediction_source_evidence", {
      if (indexed && stream_candidates && is.null(project$config$somatic_evidence) &&
          inherits(core_peptide$index, "neo_peptide_sqlite_v3"))
        peptide_linked_candidate_provider(core_peptide, function(provider) {
          evidence_peptide <- peptide
          evidence_peptide$candidates <- provider$candidates
          evidence_peptide$candidate_links <- provider$candidate_links
          somatic_stage_run(project, snapshot$events, evidence_peptide)
        }) else somatic_stage_run(project, snapshot$events, peptide)
    })
    if (indexed && (!stream_candidates || !is.null(somatic)))
      peptide$candidates <- run_progress_stage(project, "postprediction_candidates",
        peptide_store_read(core_peptide, "candidates")$candidates)
    if (!is.null(somatic)) somatic_priority_stage_run(project, snapshot$events, peptide, somatic)
    mutate_manifest(project, function(m) {
      m$run_manifest$output_schema_versions <- phase_window_contract()$output_schema_versions
      m
    })
    snapshot$run_manifest <- read_manifest(project$path)$run_manifest
    snapshot$peptide_origins <- if (indexed) core_peptide else peptide$origins
    snapshot$neoantigen_results <- if (is.function(peptide$candidates)) core_peptide else peptide$candidates
    phase_owner <- NULL
  }
  else if (length(project$inputs)) stop("Fixture inputs require an injected internal adapter", call. = FALSE)
  snapshot
}

runtime_fingerprints <- function(project) {
  config <- list(config_fingerprint = project$config_fingerprint,
    schema_version = project$schema_version,
    peptide_phase = if (project$fixture_kind == "real") peptide_phase_version() else NULL,
    peptide_policy = if (project$fixture_kind == "real")
      peptide_policy(project$config$peptides) else NULL,
    somatic_evidence = if (project$fixture_kind == "real") project$config$somatic_evidence else NULL,
    somatic_priority = if (project$fixture_kind == "real") project$config$somatic_priority else NULL)
  if (project$fixture_kind == "real" && germline_stage_enabled(project))
    config$germline_vcf <- germline_vcf_import_version()
  checkpoint_fingerprints(inputs = list(input_fingerprint = project$input_fingerprint),
    config = config, dependencies = list())
}

runtime_output_record <- function(project) {
  path <- runtime_snapshot_path(project)
  list(path = "intermediate/t004_runtime_snapshot.json",
       checksum = list(algorithm = "sha256", scope = "file",
                       value = digest::digest(file = path, algo = "sha256", serialize = FALSE)))
}

write_runtime_snapshot <- function(project, value) {
  event_store <- value$events
  fragments <- NULL
  if (inherits(event_store, "neo_export_event_store")) {
    value$events <- list()
    if (event_store$count() > 0)
      fragments$events <- function(emit, encode, leaf_bytes)
        json_write_array_batches(event_store$visit_original, emit, encode, leaf_bytes)
  }
  store <- value$peptide_origins
  if (inherits(store, "neo_peptide_store")) {
    value$peptide_origins <- list()
    if (store$index$counts[["origins"]] > 0) {
      fragments$peptide_origins <- function(emit, encode, leaf_bytes) {
        json_write_array_batches(function(accept) with_peptide_store(store, function(db)
          peptide_store_origins(store, db, accept)), emit, encode, leaf_bytes)
      }
    }
  }
  candidates <- value$neoantigen_results
  if (inherits(candidates, "neo_peptide_store")) {
    value$neoantigen_results <- list()
    if (candidates$index$counts[["candidates"]] > 0)
      fragments$neoantigen_results <- function(emit, encode, leaf_bytes)
        json_write_array_batches(peptide_candidate_pages(candidates), emit, encode, leaf_bytes)
  }
  atomic_json(value, runtime_snapshot_path(project), fast = TRUE, fragments = fragments)
}

validate_runtime_manifest <- function(snapshot, project, manifest = read_manifest(project$path)) {
  if (!identical(manifest$run_id, project$run_id) ||
      !identical(manifest$run_manifest$analysis_id, project$analysis_id))
    stop("Run output analysis identity mismatch", call. = FALSE)
  if (!identical(snapshot$run_manifest, manifest$run_manifest))
    stop("Runtime snapshot run_manifest differs from authoritative manifest", call. = FALSE)
  invisible(TRUE)
}

runtime_indexed_origins_allowed <- function(project) {
  is.null(project$config$somatic_evidence) && is.null(project$config$hla_loh) &&
    !vaccine_enabled(project) && !length(recognition_inputs(project)) &&
    !length(presentation_inputs(project)) && is.null(longitudinal_settings(project)) &&
    !allo_enabled(project)
}

runtime_snapshot_origin_index <- function(project, manifest) {
  cp <- Filter(function(x) identical(x$step_id, "peptide_candidates"), manifest$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED") return(NULL)
  records <- cp[[1L]]$output_records
  if (!any(grepl("^intermediate/peptide-store-.*[.]sqlite$",
    vapply(records, `[[`, "", "path")))) return(NULL)
  value <- peptide_open_artifact(project$path, "intermediate/peptide_candidates.rds", records)
  if (!inherits(value, "neo_peptide_store")) stop("Expected a verified SQLite peptide checkpoint")
  value
}

read_runtime_snapshot <- function(project, manifest = read_manifest(project$path),
                                  progress_path = NULL, compact = FALSE, indexed = FALSE, validated_sha256 = NULL,
                                  stream_candidates = FALSE, export_events = NULL, stream_report = FALSE,
                                  validation_events = NULL) {
  path <- runtime_snapshot_path(project)
  if (is.null(path) || !file.exists(path))
    stop("Results are not available: runtime output is missing", call. = FALSE)
  if (!within_path(resolve_path(path), file.path(project$path, "intermediate")))
    stop("Unsafe run output path", call. = FALSE)
  cp <- Filter(function(x) identical(x$step_id, "pipeline"),
    manifest$checkpoints)
  if (!length(cp) || cp[[1L]]$status != "COMPLETED" ||
      !identical(lapply(cp[[1L]]$output_records, `[[`, "path"),
        list("intermediate/t004_runtime_snapshot.json")))
    stop("Runtime snapshot checkpoint integrity failure", call. = FALSE)
  if (compact && !identical(manifest$status, "COMPLETED"))
    stop("Compact reopen requires a completed snapshot")
  if (!is.null(validated_sha256) && (!identical(manifest$status, "COMPLETED") ||
      !identical(validated_sha256, cp[[1L]]$output_records[[1L]]$checksum$value)))
    stop("Previously validated runtime snapshot differs from the current checkpoint")
  projection <- if (compact) function(field, rows) switch(field,
    neoantigen_results = lapply(rows, function(row) row[c("candidate_id", "hla_class")]),
    peptide_origins = list(length(rows)), NULL)
  store <- if (indexed && !compact && runtime_indexed_origins_allowed(project))
    runtime_snapshot_origin_index(project, manifest)
  if (stream_report && !is.null(store)) stream_candidates <- stream_candidates ||
    report_native_view_allowed(project, list(neoantigen_results = store, peptide_origins = store,
      run_manifest = manifest$run_manifest))
  if (stream_report && !stream_candidates) export_events <- NULL
  if (!is.null(validation_events) && (!stream_candidates || compact || is.null(store) ||
      !is.null(export_events) || !is.null(validated_sha256)))
    stop("Indexed Event validation requires indexed Candidates and Origins")
  if (!is.null(export_events) && (!stream_candidates || is.null(validated_sha256) || compact))
    stop("Indexed Event projection requires an already validated snapshot")
  started <- proc.time()
  parse_snapshot <- function(project_records)
    json_read_records(path, c("events", "peptide_origins", "neoantigen_results", "multisample_summary"),
      function(table, rows) run_progress(progress_path, "result_materialization", "UPDATE",
        started, list(table = table, rows = rows)),
      function(value) validate_runtime_manifest(list(run_manifest = value), project, manifest), project_records)
  read_projected <- function() {
    if (is.null(store)) return(parse_snapshot(projection))
    with_peptide_store(store, function(db) {
      tables <- c(peptide_origins = "origins", neoantigen_results = "candidates")
      if (!stream_candidates) tables <- tables["peptide_origins"]
      seen <- stats::setNames(numeric(length(tables)), names(tables))
      last <- stats::setNames(vector("list", length(tables)), names(tables))
      value <- parse_snapshot(function(field, rows) {
        if (field == "events" && (!is.null(export_events) || !is.null(validation_events))) {
          event_store <- if (!is.null(validation_events)) validation_events else export_events
          event_store$append(rows)
          return(NULL)
        }
        table <- tables[field]
        if (is.na(table)) return(rows)
        # Compare the persisted JSON and typed checkpoint in the same radix
        # order; matching individual IDs would miss duplicates and omissions.
        payload <- if (table == "origins") "origin" else "payload"
        cursor <- last[[field]]
        page <- DBI::dbGetQuery(db, paste("SELECT id,", payload, "FROM", table,
          if (length(cursor)) "WHERE id > ?" else "", "ORDER BY id LIMIT ?"),
          params = c(cursor, list(length(rows))))
        expected <- external_plain_peptides(if (table == "candidates")
          peptide_store_page(db, "candidates", page) else peptide_store_decode(page[[payload]]))
        if (!identical(rows, expected))
          stop("Runtime snapshot ", if (field == "peptide_origins") "Origins" else "Candidates",
            " differ from verified peptide checkpoint")
        seen[[field]] <<- seen[[field]] + length(rows)
        last[field] <<- list(page$id[[nrow(page)]])
        NULL
      })
      for (field in names(tables)) {
        if (!field %in% names(value) || seen[[field]] != store$index$counts[[tables[[field]]]])
          stop("Runtime snapshot ", field, " inventory differs from verified peptide checkpoint")
        value[[field]] <- store
      }
      if (!is.null(export_events)) value$events <- export_events
      if (!is.null(validation_events)) value$events <- validation_events
      value
    })
  }
  snapshot <- run_progress_stage(project, if (compact) "result_reopen_projection"
      else if (!is.null(store)) "result_indexed_origin_projection" else "result_materialization",
    read_projected(), path = progress_path, detail = list(bytes = unname(file.info(path)$size)))
  run_progress_stage(project, "result_checkpoint_validation",
    verify_checkpoint_outputs(cp[[1L]], project$path), path = progress_path)
  started <- proc.time()
  run_progress_stage(project, "result_validation", {
    # The committed snapshot was validated before serialization. Compact CLI
    # reopen verifies its bytes against that immutable checkpoint, then retains
    # only the fields needed by the CLI status. A split CLI worker can reuse
    # the full validation of this exact committed snapshot by its predecessor.
    if (!compact && is.null(validated_sha256)) validate_snapshot(snapshot, runtime_contract(snapshot), progress = if (!is.null(progress_path))
      function(table, rows) run_progress(progress_path, "result_validation", "UPDATE",
        started, list(table = table, rows = rows)))
    validate_runtime_manifest(snapshot, project, manifest)
    evidence_cp <- input_evidence_checkpoint(manifest)
    if (!is.null(evidence_cp)) verify_checkpoint_outputs(evidence_cp, project$path)
    event_cp <- Filter(function(x) identical(x$step_id, "event_import"),
      manifest$checkpoints)
    if (length(event_cp)) {
      if (length(event_cp) != 1L || event_cp[[1L]]$status != "COMPLETED")
        stop("Event import checkpoint integrity failure", call. = FALSE)
      verify_checkpoint_outputs(event_cp[[1L]], project$path)
    }
    phase_cp <- Filter(function(x) identical(x$step_id, "phase_resolution"),
      manifest$checkpoints)
    if (length(phase_cp)) {
      if (length(phase_cp) != 1L || phase_cp[[1L]]$status != "COMPLETED")
        stop("Phase resolution checkpoint integrity failure", call. = FALSE)
      verify_checkpoint_outputs(phase_cp[[1L]], project$path)
    }
    reconstruction_cp <- Filter(function(x) identical(x$step_id, "sequence_reconstruction"),
      manifest$checkpoints)
    if (project$fixture_kind == "real" && length(event_cp) && !length(reconstruction_cp))
      stop("Sequence reconstruction checkpoint missing from completed real run", call. = FALSE)
    if (length(reconstruction_cp)) {
      if (length(reconstruction_cp) != 1L || reconstruction_cp[[1L]]$status != "COMPLETED")
        stop("Sequence reconstruction checkpoint integrity failure", call. = FALSE)
      verify_checkpoint_outputs(reconstruction_cp[[1L]], project$path)
    }
    translation_cp <- Filter(function(x) identical(x$step_id, "translation_resolution"),
      manifest$checkpoints)
    if (project$fixture_kind == "real" && length(event_cp) && !length(translation_cp))
      stop("Translation resolution checkpoint missing from completed real run", call. = FALSE)
    if (length(translation_cp)) {
      if (length(translation_cp) != 1L || translation_cp[[1L]]$status != "COMPLETED")
        stop("Translation resolution checkpoint integrity failure", call. = FALSE)
      verify_checkpoint_outputs(translation_cp[[1L]], project$path)
    }
    peptide_cp <- Filter(function(x) x$step_id == "peptide_candidates",
      manifest$checkpoints)
    if (project$fixture_kind == "real" && !is.null(runtime_contract(snapshot)$peptide_version) &&
        (!length(peptide_cp) || peptide_cp[[1L]]$status != "COMPLETED"))
      stop("Peptide candidate checkpoint integrity failure", call. = FALSE)
    if (length(peptide_cp) && is.null(store)) verify_checkpoint_outputs(peptide_cp[[1L]], project$path)
    bnd_cp <- Filter(function(x) x$step_id == "source_bnd_import",
      manifest$checkpoints)
    if (length(bnd_cp)) {
      if (bnd_cp[[1L]]$status != "COMPLETED") stop("BND import checkpoint is incomplete")
      verify_checkpoint_outputs(bnd_cp[[1L]], project$path)
    }
    if (isTRUE(project$config$patient_snp_self)) {
      cp <- patient_snp_self_checkpoint(project)
      if (is.null(cp) || cp$status != "COMPLETED") stop("Patient SNP self comparison is incomplete")
      verify_checkpoint_outputs(cp, project$path)
    }
    if (length(source_inputs(project))) source_read(project, materialize_hypotheses = FALSE)
    if (length(long_read_inputs(project))) long_read_read(project)
    prediction_cps <- Filter(function(x) startsWith(x$step_id, "prediction_"),
      manifest$checkpoints)
    for (prediction_cp in prediction_cps) {
      if (prediction_cp$status != "COMPLETED")
        stop("Prediction checkpoint integrity failure", call. = FALSE)
      verify_checkpoint_outputs(prediction_cp, project$path)
    }
    if (project$fixture_kind=="real" && !is.null(project$config$somatic_evidence))
      somatic_read_sidecar(project,snapshot, materialize = FALSE)
    if (project$fixture_kind=="real" && !is.null(project$config$somatic_evidence))
      somatic_priority_read(project,snapshot,allow_original=TRUE)
  }, path = progress_path)
  snapshot
}

runtime_error_code <- function(condition) {
  code <- attr(condition, "neo_error_code", exact = TRUE)
  if (is.character(code) && length(code) == 1L && grepl("^[A-Z][A-Z0-9_]*$", code)) code
  else "PIPELINE_FAILED"
}

neo_run <- function(project) run_runtime(project)

# Adapter injection is internal and restricted to synthetic/mock fixtures.
run_runtime <- function(project, adapter = NULL, finish = function(project, snapshot) project,
                        indexed = FALSE, finish_science = NULL) {
  if (!inherits(project, "neo_project")) stop("project must be a neo_project", call. = FALSE)
  peptide_fasta_verify(project)
  if (!is.null(adapter)) {
    if (!is.function(adapter)) stop("adapter must be a function", call. = FALSE)
    if (!project$fixture_kind %in% c("synthetic", "mock"))
      stop("Injected adapters are restricted to synthetic/mock projects", call. = FALSE)
  } else adapter <- function(project) default_runtime_adapter(project,
    stream_candidates = indexed && !is.null(finish_science) && runtime_indexed_origins_allowed(project))
  if (is.null(project$path)) project <- initialize_run(project)
  with_pipeline_writer(project, function() run_locked_pipeline(project, adapter, finish,
    indexed = indexed, finish_science = finish_science))
}

runtime_postrun <- function(project, snapshot, check_priority) {
  if (check_priority) somatic_priority_postrun(project, snapshot)
  hla_loh_postrun(project, snapshot)
  recognition_postrun(project, snapshot)
  presentation_postrun(project, snapshot)
  longitudinal_postrun(project, snapshot)
  vaccine_postrun(project)
  invisible(NULL)
}

run_locked_pipeline <- function(project, adapter, finish, export = TRUE, indexed = FALSE,
                                finish_science = NULL) {
  manifest <- read_manifest(project$path)
  completed <- manifest$status == "COMPLETED"
  stream_candidates <- indexed && !is.null(finish_science)
  load_snapshot <- function(manifest) {
    if (stream_candidates && runtime_indexed_origins_allowed(project) &&
        !is.null(runtime_snapshot_origin_index(project, manifest))) {
      events <- external_event_store()
      on.exit(events$close())
      read_runtime_snapshot(project, manifest, run_progress_path(project),
        indexed = TRUE, stream_candidates = TRUE, validation_events = events)
      return(NULL)
    }
    read_runtime_snapshot(project, manifest, run_progress_path(project),
      indexed = indexed, stream_candidates = stream_candidates)
  }
  if (completed) snapshot <- load_snapshot(manifest)
  else {
    update_run_status(project, "RUNNING")
    snapshot <- tryCatch({
      fp <- runtime_fingerprints(project)
      cp <- Filter(function(x) identical(x$step_id, "pipeline"),
        read_manifest(project$path)$checkpoints)
      reusable <- length(cp) && cp[[1L]]$status == "COMPLETED" &&
        checkpoint_reusable(project, "pipeline", fp)
      if (!reusable) {
        if (!length(cp)) checkpoint_update(project, "pipeline", fingerprints = fp)
        checkpoint_update(project, "pipeline", "RUNNING", fp)
        snapshot <- adapter(project)
        if (inherits(snapshot$events, "neo_export_event_store")) {
          close_events <- snapshot$events$close
          on.exit(close_events(), add = TRUE)
        }
        if (!is.list(snapshot) || !identical(sort(names(snapshot)),
          sort(c("run_manifest", "events", "peptide_origins", "neoantigen_results",
                 "multisample_summary"))))
          stop("Adapter must return one complete runtime snapshot")
        run_progress_stage(project, "result_validate_before_store", {
          validate_snapshot(snapshot, runtime_contract(snapshot))
          validate_runtime_manifest(snapshot, project)
        })
        run_progress_stage(project, "result_serialization",
          write_runtime_snapshot(project, snapshot))
        rm(snapshot)
        checkpoint_update(project, "pipeline", "COMPLETED", fp,
          output_records = list(runtime_output_record(project)))
      }
      value <- load_snapshot(read_manifest(project$path))
      update_run_status(project, "COMPLETED")
      value
    }, error = function(e) {
      # Mark execution failed first, even if checkpoint cleanup itself fails.
      update_run_status(project, "FAILED")
      cp <- Filter(function(x) identical(x$step_id, "pipeline"),
        read_manifest(project$path)$checkpoints)
      if (length(cp) && cp[[1L]]$status == "RUNNING")
        checkpoint_update(project, "pipeline", "FAILED",
          cp[[1L]][c("input_fingerprint", "config_fingerprint", "dependency_fingerprint")],
          error = list(code = runtime_error_code(e)))
      stop(conditionMessage(e), call. = FALSE)
    })
  }
  if (!is.null(finish_science)) return(finish_science(project, completed))
  run_progress_stage(project, "result_optional_postrun", runtime_postrun(project, snapshot, completed))
  if (export) run_progress_stage(project, "result_interoperability_export",
    export_bundle(project, snapshot = snapshot, return_graph = FALSE))
  finish(project, snapshot)
}
