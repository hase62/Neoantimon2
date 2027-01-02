source_input_roles <- function() c("star_fusion", "arriba", "splice_structure",
  "spliceai_vcf", "star_junction", "somatic_sv_vcf",
  "nucleic_acid_fragment", "transcript_scan")
source_inputs <- function(project) Filter(function(x) x$input_role %in% source_input_roles(),
  project$inputs)
source_artifacts <- function(project) lapply(source_inputs(project), function(input) {
  if (is.null(input$version))
    stop("Source provider version declaration required: ", input$input_id)
  observed <- integrity_record(input$resolved_path, project$config$checksum,
    input$integrity$declared)
  if (!identical(observed, input$integrity))
    stop("Source input changed since project binding: ", input$input_id)
  list(input_id = input$input_id, sample_id = input$sample_id,
    input_role = input$input_role, version = input$version,
    sha256 = digest::digest(file = input$resolved_path, algo = "sha256",
      serialize = FALSE))
})
source_stage_path <- function(project)
  file.path(project$path, "intermediate", "source_event_extension.rds")
source_stage_output <- function(project) {
  paths <- c("intermediate/source_event_extension.rds", source_hypothesis_file())
  lapply(paths, function(path) list(path = path,
    checksum = list(algorithm = "sha256", scope = "file",
      value = external_sha(file.path(project$path, path)))))
}

source_origin_context <- function(project, event, altered, orf) {
  contract <- peptide_contract()
  list(binding = peptide_binding(project, event$structure$sample_id), contract = contract,
    transcript_sha = peptide_digest(altered$sequence), protein_sha = peptide_digest(orf$protein),
    template = peptide_blank("peptide_origins", contract), protein_length = nchar(orf$protein))
}

source_origin <- function(project, event, hypothesis, altered, orf, peptide,
                          prepared = source_origin_context(project, event, altered, orf)) {
  ct <- prepared$binding
  contract <- prepared$contract
  sequence <- peptide$sequence
  key <- biological_id("peptide_key", list(ligand_sequence = sequence), contract)
  sample_key <- biological_id("sample_peptide_id", list(context_id = ct$context_id,
    patient_id = ct$self_subject_id, sample_id = event$structure$sample_id,
    peptide_key = key), contract)
  sequence_source <- event$source_type %in% c("nucleic_acid_fragment", "transcript_scan")
  tx <- if (sequence_source) altered$transcript_id else if (event$source_type == "fusion")
    paste0(altered$source_models$left$model$transcript_id, "~",
      altered$source_models$right$model$transcript_id) else
    altered$source_models$reference$model$transcript_id
  identity <- list(transcript_id = tx, transcript_version = NULL,
    reconstructed_sequence_checksum = prepared$transcript_sha,
    peptide_start_aa = peptide$start_aa, peptide_end_aa = peptide$end_aa,
    source_event_keys = list(event$source_event_id), phase_namespace = NULL,
    phase_set = NULL,
    haplotype_id = hypothesis, source_subject_id = ct$source_subject_id,
    source_antigen_key = event$source_event_id, scenario_id = ct$scenario_id)
  id <- biological_id("origin_id", list(sample_peptide_id = sample_key,
    origin_identity = identity), contract)
  ref <- paste0("intermediate/source_event_extension.rds#", orf$protein_origin_id)
  values <- list(schema_version = contract$peptide_version,
    analysis_id = project$analysis_id, patient_id = ct$self_subject_id,
    sample_id = event$structure$sample_id, origin_id = id,
    sample_peptide_id = sample_key, peptide_key = key,
    peptide_sequence = sequence, ligand_sequence = sequence,
    origin_type = if (event$source_type == "fusion") "fusion" else "sequence",
    sequence_id = paste0("protein-sha256:", prepared$protein_sha),
    sequence_context_id = orf$orf_hypothesis_id,
    peptide_length = as.integer(nchar(sequence)),
    peptide_start_aa = peptide$start_aa, peptide_end_aa = peptide$end_aa,
    transcript_id = tx, transcript_version = NULL,
    protein_id = orf$protein_origin_id, consequence = orf$frame_state,
    source_event_ids = list(), germline_context_ids = as.list(altered$germline_event_ids),
    mutation_positions_json = as.list(orf$novel_aa),
    junction_positions_json = as.list(orf$junction_aa),
    wt_peptide_sequence = peptide$wt_sequence,
    wt_definition = orf$reference_comparison,
    wt_comparison_status = peptide$reference_comparison,
    normal_comparison_status = if (sequence_source) "NOT_EVALUATED" else "NO_SINGLE_COUNTERPART",
    upstream_flank = if (peptide$start_aa > 1L) substring(orf$protein,
      max(1L, peptide$start_aa - 5L), peptide$start_aa - 1L) else NULL,
    downstream_flank = if (peptide$end_aa < prepared$protein_length)
      substring(orf$protein, peptide$end_aa + 1L,
        min(prepared$protein_length, peptide$end_aa + 5L)) else NULL,
    mutant_sequence_ref = ref, normal_sequence_ref = NULL,
    haplotype_id = hypothesis, phase_status = "NOT_APPLICABLE",
    sequence_certainty = if (identical(event$structure$evidence_type, "STRUCTURAL_HYPOTHESIS"))
      "STRUCTURAL_HYPOTHESIS" else "SOURCE_STRUCTURE_DETERMINISTIC",
    translation_status = orf$termination, isoform_source = "BOUND_REFERENCE",
    origin_validity = "VALID", origin_evidence_status = "NOT_EVALUATED",
    origin_evaluation_ref = paste0("intermediate/source_event_extension.rds#", id),
    analysis_context = ct$context_id,
    source_protein_id = orf$protein_origin_id,
    source_antigen_key = event$source_event_id, source_sequence_ref = ref,
    origin_identity = identity)
  for (role in c("source", "self", "presenter"))
    for (suffix in c("subject_id", "subject_role")) {
      name <- paste(role, suffix, sep = "_")
      values[name] <- ct[name]
    }
  out <- prepared$template
  out[names(values)] <- values
  out
}

source_extension_construct <- function(project, bundle = reference_bundle(project,
  retain_indexes = TRUE), bnd = NULL, germline_rows = list(), germline_audit = list(),
  prior_self = NULL, put_hypothesis = NULL, .record_sink = NULL) {
  if (!is.null(.record_sink) && !is.function(.record_sink))
    stop("Source record sink must be a function")
  inputs <- source_inputs(project)
  policy <- peptide_policy(project$config$peptides)
  reference <- event_reference_open(bundle)
  on.exit(event_reference_close(reference))
  events <- unlist(lapply(inputs, function(input) switch(input$input_role,
    star_fusion = source_fusion_rows(input, bundle$profile$assembly_release),
    arriba = source_fusion_rows(input, bundle$profile$assembly_release),
    splice_structure = source_splice_rows(input, bundle$profile$assembly_release),
    spliceai_vcf = list(), star_junction = list(),
    somatic_sv_vcf = if (is.null(bnd)) source_bnd_rows(input, reference) else bnd[[input$input_id]],
    transcript_scan = source_sequence_rows(input, bundle),
    nucleic_acid_fragment = source_sequence_rows(input, bundle))), recursive = FALSE)
  predictions <- unlist(lapply(Filter(function(x) x$input_role == "spliceai_vcf", inputs),
    source_spliceai_rows), recursive = FALSE)
  junctions <- unlist(lapply(Filter(function(x) x$input_role == "star_junction", inputs),
    source_star_junction_rows), recursive = FALSE)
  groups <- split(events, vapply(events, `[[`, "", "source_event_id"))
  models <- run_progress_stage(project, "source_transcript_catalog",
    source_model_catalog(bundle, events), detail = function(result) list(models = length(result)))
  resolve_sequence <- source_sequence_resolver(events, bundle)
  model_seq <- run_progress_stage(project, "source_transcript_sequences", {
    transcripts <- reconstruction_fasta_select(
      bundle$resources$transcript_fasta$resolved_path, names(models))
    Filter(Negate(is.null), lapply(models, source_model_sequence, bundle = bundle,
      reference = reference, transcript_catalog = transcripts))
  }, detail = function(result) list(models = length(result)))
  models_index <- run_progress_stage(project, "source_model_index",
    source_interval_index(vapply(model_seq, function(model)
      source_interval_key(model$model$contig, model$model$strand), ""),
      vapply(model_seq, function(model) min(model$coordinates), 0),
      vapply(model_seq, function(model) max(model$coordinates), 0)),
    detail = list(models = length(model_seq)))
  eligible <- function(bp) model_seq[source_interval_query(models_index,
    source_interval_key(bp$contig, bp$strand), bp$position, bp$position)]
  background_index <- NULL
  measure <- NULL
  if (!is.null(run_progress_path(project))) {
    measure <- list2env(list(interval_queries = 0, fragment_hits = 0, unique_hits = 0,
      background_apply = 0, proposals = 0, modeled = 0, translated = 0, windows = 0))
  }
  work_counts <- function() as.list(measure)
  tick <- run_progress_tick(project, "source_hypotheses")
  timings <- function(field, code) force(code)
  if (!is.null(measure)) timings <- function(field, code) {
    start <- proc.time()
    result <- force(code)
    elapsed <- proc.time() - start
    measure[[field]] <- sum(c(measure[[field]], elapsed[["elapsed"]]))
    measure[[paste0(field, "_cpu")]] <- sum(c(measure[[paste0(field, "_cpu")]],
      elapsed[c("user.self", "sys.self")]))
    result
  }
  # The biological grouping already distinguishes reciprocal observations
  # from their canonical events. Other source types also have event IDs.
  groups_seen <- pairs_seen <- structures_seen <- 0L
  report_work <- function(i) tick(i, c(list(events_started = groups_seen,
    pairs_examined = pairs_seen, structures_started = structures_seen,
    hypotheses = hypothesis_count, origins = origin_count), work_counts()))
  observation_ids <- lapply(groups, function(g)
    as.list(sort(vapply(g, `[[`, "", "observation_id"))))
  present_structural <- any(vapply(events, function(e)
    identical(e$structure$evidence_type, "STRUCTURAL_HYPOTHESIS"), TRUE))
  if (present_structural) background_index <- run_progress_stage(project, "source_germline_index",
    source_background_index(germline_rows, germline_audit),
    detail = function(result) list(germline_events = result$event_count))
  splice_models <- external_group_index(vapply(model_seq, function(model)
    paste(model$model$gene_id, model$model$contig, model$model$strand, sep = "\037"), ""))
  structural_groups <- vapply(groups, function(g) identical(g[[1L]]$structure$evidence_type,
    "STRUCTURAL_HYPOTHESIS"), TRUE)
  bnd_groups <- sum(structural_groups)
  physical_junctions <- function() length(unique(vapply(groups[structural_groups], function(g) {
    structure <- g[[1L]]$structure
    reversed <- structure
    flip <- function(bp) {
      bp$strand <- if (bp$strand == "+") "-" else "+"
      bp
    }
    reversed$left <- flip(structure$right)
    reversed$right <- flip(structure$left)
    reversed$insertion <- reconstruction_reverse_complement(structure$insertion)
    sort(c(canonical_bytes(structure), canonical_bytes(reversed)), method = "radix")[[1L]]
  }, "")))
  bnd_observations <- sum(vapply(events, function(e)
    identical(e$structure$evidence_type, "STRUCTURAL_HYPOTHESIS"), TRUE))
  hypotheses <- list(); origins <- list(); peptide_records <- list()
  origin_count <- 0
  hypothesis_count <- 0
  summaries <- vector("list", length(groups))
  record_hypothesis <- function(record) {
    if (is.null(put_hypothesis)) hypotheses[[length(hypotheses) + 1L]] <<- record
    else put_hypothesis(record)
    hypothesis_count <<- hypothesis_count + 1
    if (is.null(summaries[[groups_seen]])) summaries[[groups_seen]] <<- list(
      count = 1L, has_structure = !is.null(record$transcript_structure_id),
      status = record$status)
    else summaries[[groups_seen]]$count <<- summaries[[groups_seen]]$count + 1L
  }
  run_progress_stage(project, "source_hypotheses", {
    for (group in groups) {
      groups_seen <- groups_seen + 1L
      report_work(groups_seen)
      event <- group[[1L]]
      sorted_ids <- observation_ids[[event$source_event_id]]
      if (event$source_type == "breakend") next
      supplied <- event$source_type %in% c("nucleic_acid_fragment", "transcript_scan")
      each_structure <- if (supplied) {
        supplied_structure <- resolve_sequence(event)
        if (is.null(supplied_structure$protein)) {
          record_hypothesis(list(source_event_id = event$source_event_id,
            status = supplied_structure$status, observation_ids = as.list(vapply(group, `[[`, "", "observation_id"))))
          next
        }
        local({
          pending <- supplied_structure
          function() {
            value <- pending
            pending <<- NULL
            value
          }
        })
      } else if (event$source_type == "fusion") {
        left_models <- eligible(event$structure$left)
        right_models <- eligible(event$structure$right)
        if (!is.null(measure)) measure$proposals <- measure$proposals +
          as.double(length(left_models)) * length(right_models)
        source_next_fusion(event, left_models, right_models, bundle, function() {
          if (!is.null(measure)) {
            pairs_seen <<- pairs_seen + 1
            if (pairs_seen %% 128L == 0L) report_work(pairs_seen)
          }
        })
      } else {
        splice_key <- with(event$structure, paste(gene_id, contig, strand, sep = "\037"))
        source_next_structure(model_seq[external_index_get(splice_models, splice_key)],
          function(model) source_splice_structure(event, model, reference))
      }
      repeat {
        altered <- each_structure()
        if (is.null(altered)) break
        if (!is.null(measure)) measure$modeled <- measure$modeled + 1
        if (!is.null(measure)) {
          structures_seen <- structures_seen + 1
          if (structures_seen %% 128L == 0L) report_work(structures_seen)
        }
        ids <- if (supplied) altered$transcript_id else if (event$source_type == "fusion") c(
          altered$source_models$left$model$transcript_id,
          altered$source_models$right$model$transcript_id) else
          altered$source_models$reference$model$transcript_id
        hypothesis <- source_id("transcript_structure_id", list(
          event = event$source_event_id, transcripts = as.list(ids),
          reference = bundle$resource_identity,
          policy = "source-reconstruction-v1"))
        if (identical(event$structure$evidence_type, "STRUCTURAL_HYPOTHESIS")) {
          altered <- timings("background_wall_sec", source_fusion_background(event, altered,
            germline_rows, germline_audit, index = background_index, measure = measure))
          if (!is.null(altered$reason)) {
            record_hypothesis(list(source_event_id = event$source_event_id,
              transcript_structure_id = hypothesis, transcript_ids = as.list(ids),
              status = altered$reason, observation_ids = sorted_ids,
              germline_unresolved = altered$germline_unresolved))
            next
          }
        }
        orf <- if (supplied) list(status = altered$status,
          protein_origin_id = source_id("protein_origin_id", list(hypothesis = hypothesis,
            protein = altered$protein)), orf_hypothesis_id = hypothesis,
          protein = altered$protein, frame_state = event$source_type,
          termination = altered$termination, novel_aa = as.list(altered$differences),
          junction_aa = list(), reference_comparison = altered$comparison) else
          timings("orf_wall_sec", source_orf(event, altered, hypothesis))
        if (!is.null(measure)) measure$translated <- measure$translated + !is.null(orf$protein)
        record <- list(source_event_id = event$source_event_id,
          transcript_structure_id = hypothesis,
          altered_transcript_id = if (is.null(altered$sequence)) NULL else
            source_id("altered_transcript_id", list(
              hypothesis = hypothesis, sequence = altered$sequence)),
          transcript_ids = as.list(ids), status = orf$status,
          observation_ids = sorted_ids,
          altered_transcript = c(altered[c("sequence", "coordinates", "contigs",
            "coding_start", "junction_nt", "source_resume_nt", "blocks", "junction_basis",
            "novel_nt_intervals", "skipped_reference_coordinates", "retained_start", "status",
            "germline_edits", "germline_event_ids",
            if (supplied) c("transcript_id", "reference", "comparison") else character())],
            list(reference_identity = bundle$resource_identity,
              reconstruction_policy = "source-reconstruction-v1",
              translation_policy = "fusion-splice-orf-v1")),
          orf = orf)
        record_hypothesis(record)
        prepared <- NULL
        prior_origin_time <- if (is.null(measure)) 0 else sum(c(measure$origins_wall_sec, 0))
        prior_origin_cpu <- if (is.null(measure)) 0 else sum(c(measure$origins_wall_sec_cpu, 0))
        timings("windows_wall_sec", {
          emit_window <- function(p) timings("origins_wall_sec", {
            if (is.null(prepared)) prepared <<- source_origin_context(project, event, altered, orf)
            if (!is.null(measure)) measure$windows <- measure$windows + 1
            origin <- source_origin(project, event, hypothesis, altered, orf, p, prepared)
            peptide_record <- list(
              origin_id = origin$origin_id, peptide_key = origin$peptide_key,
              source_event_id = event$source_event_id,
              transcript_structure_id = hypothesis,
              orf_hypothesis_id = orf$orf_hypothesis_id,
              source_type = event$source_type,
              peptide = p)
            origin_count <<- origin_count + 1
            if (is.null(.record_sink)) {
              origins[[length(origins) + 1L]] <<- origin
              peptide_records[[length(peptide_records) + 1L]] <<- peptide_record
            } else .record_sink(origin, peptide_record)
            if (origin_count %% 128L == 0L) report_work(origin_count)
          })
          if (supplied) source_visit_sequence_windows(orf, altered, policy, emit_window) else
            source_visit_peptide_windows(orf, policy, emit_window)
          invisible(NULL)
        })
        if (!is.null(measure)) {
          measure$windows_wall_sec <- max(0,
            measure$windows_wall_sec - (sum(c(measure$origins_wall_sec, 0)) - prior_origin_time))
          measure$windows_wall_sec_cpu <- max(0,
            measure$windows_wall_sec_cpu - (sum(c(measure$origins_wall_sec_cpu, 0)) - prior_origin_cpu))
        }
      }
      if (is.null(summaries[[groups_seen]])) {
        unsupported_mito <- if (event$source_type == "fusion")
          any(c(event$structure$left$contig, event$structure$right$contig) == "chrM") else
          event$structure$contig == "chrM"
        record_hypothesis(list(source_event_id = event$source_event_id,
          status = if (unsupported_mito) "UNSUPPORTED_MITOCHONDRIAL" else
            if (identical(event$structure$evidence_type, "STRUCTURAL_HYPOTHESIS"))
              "NO_SUPPORTED_BND_TRANSCRIPT_PAIR" else "NO_COMPATIBLE_TRANSCRIPT",
          observation_ids = as.list(vapply(group, `[[`, "", "observation_id"))))
      }
    }
    invisible(NULL)
  }, detail = function(result) c(list(observations = length(events),
    canonical_events = length(groups), bnd_observations = bnd_observations,
    canonical_bnd_events = bnd_groups, reciprocal_bnd_junctions = physical_junctions(),
    hypotheses = hypothesis_count,
    origins = origin_count), work_counts()))
  metadata <- function() {
    names(summaries) <- names(groups)
    list(schema_version = source_extension_version(),
      identity_schema_version = source_identity_schema_version(),
      source_artifacts = source_artifacts(project),
      observations = events, splice_predictions = predictions,
      junction_observations = junctions,
      canonical_events = lapply(groups, function(g) {
        id <- g[[1L]]$source_event_id
        mapped <- summaries[[id]]
        list(source_event_id = id, structure = g[[1L]]$structure,
          mapping_status = if (g[[1L]]$source_type == "breakend") g[[1L]]$mapping_status else
            if (!is.null(mapped) && !mapped$has_structure)
            mapped$status else "MAPPED",
          transcript_hypothesis_status = if (!is.null(mapped) && mapped$count > 1L) "AMBIGUOUS" else
            if (!is.null(mapped) && mapped$has_structure)
              "RESOLVED" else "ABSENT",
          observation_ids = observation_ids[[id]])
      }), hypotheses = hypotheses)
  }
  # Internal ingestion is deliberately not a Source extension result: its
  # candidate assembly, self matching, and downstream validation have not run.
  # The normal runtime never supplies a sink until those consumers can page.
  if (!is.null(.record_sink)) return(structure(c(metadata(), list(origin_count = origin_count,
    hypothesis_count = hypothesis_count)), class = "neo_source_ingestion"))
  if (length(origins)) {
    keep <- !duplicated(vapply(origins, `[[`, "", "origin_id"))
    origins <- origins[keep]
    peptide_records <- peptide_records[keep]
  }
  self_resource <- Filter(function(x) x$logical_name == "reference.protein_fasta",
    project$resources)
  self_path <- if (length(self_resource)) self_resource[[1L]]$resolved_path else NULL
  self <- peptide_self_search(vapply(origins, `[[`, "", "ligand_sequence"),
    self_path, identity_records(self_resource), sec_encoding = "LITERAL_U", prior = prior_self,
    progress = function(stage, code) run_progress_stage(project, paste0("source_", stage), code))
  registry <- lapply(project$hla, function(x) Filter(function(p) p$status == "RESOLVED",
    peptide_presenters(x)))
  run_progress_stage(project, "source_candidate_assembly", {
    candidates <- list()
    for (group in split(origins, vapply(origins, `[[`, "", "sample_peptide_id"))) {
      ct <- peptide_binding(project, group[[1L]]$sample_id)
      presenters <- registry[[ct$presenter_subject_id]]
      for (presenter in presenters) {
        if (!group[[1L]]$peptide_length %in% peptide_class_lengths(policy, presenter$hla_class)) next
        candidate <- peptide_candidate(group, presenter, project,
          self[[group[[1L]]$ligand_sequence]])
        candidate$not_evaluated_codes <- list("NOT_APPLICABLE")
        candidates[[length(candidates) + 1L]] <- candidate
      }
    }
    invisible(NULL)
  }, detail = function(result) list(candidates = length(candidates), origins = length(origins)))
  c(metadata(), list(origins = origins, peptides = peptide_records,
    candidates = candidates, self_matches = self))
}

source_validate_extension <- function(x, project, validate_hypothesis_payload = TRUE) {
  if (!identical(x$schema_version, source_extension_version()))
    stop("Source extension version mismatch")
  if (!identical(x$source_artifacts, source_artifacts(project)))
    stop("Source extension input artifact changed")
  contract <- jsonlite::read_json(system.file("schema", "source-event-2.0.0.json",
    package = "Neoantimon2"))
  if (!identical(contract$version, x$schema_version) ||
      !identical(contract$extends, peptide_contract()$peptide_version))
    stop("Source extension overlay mismatch")
  if (!identical(x$identity_schema_version, source_identity_schema_version()) ||
      !identical(contract$identity_schema_version, x$identity_schema_version))
    stop("Source biological identity schema mismatch")
  unique_field <- function(rows, field) {
    ids <- vapply(rows, `[[`, "", field)
    if (anyDuplicated(ids)) stop("Duplicate source extension identity: ", field)
    ids
  }
  observations <- unique_field(x$observations, "observation_id")
  events <- unique_field(x$canonical_events, "source_event_id")
  if (inherits(x$hypotheses, "neo_source_hypothesis_store")) {
    source_hypothesis_validate(x$hypotheses, events, validate_hypothesis_payload)
  } else {
    hypotheses <- vapply(Filter(function(h) !is.null(h$transcript_structure_id),
      x$hypotheses), `[[`, "", "transcript_structure_id")
    if (anyDuplicated(hypotheses)) stop("Duplicate transcript hypothesis")
  }
  if (any(!unlist(lapply(x$canonical_events, `[[`, "observation_ids"),
      use.names = FALSE) %in% observations))
    stop("Unresolved source observation")
  if (any(!vapply(x$observations, `[[`, "", "source_event_id") %in% events))
    stop("Unresolved canonical source event")
  validate_table(x$origins, "peptide_origins", peptide_contract())
  validate_table(x$candidates, "neoantigen_results", peptide_contract())
  ids <- vapply(x$origins, `[[`, "", "origin_id")
  origin_links <- unlist(lapply(x$candidates, `[[`, "origin_ids"), use.names = FALSE)
  if (any(!origin_links %in% ids) ||
      any(vapply(x$candidates, `[[`, "", "final_grade") != "NOT_GRADED"))
    stop("Invalid source candidate origin or grade")
  invisible(TRUE)
}

source_stage_run <- function(project, phase_rows = list(), prior_self = NULL,
                             bundle = reference_bundle(project, retain_indexes = TRUE),
                             staged = FALSE, return_staged = FALSE) {
  if (!is.logical(staged) || length(staged) != 1L || is.na(staged) ||
      !is.logical(return_staged) || length(return_staged) != 1L || is.na(return_staged) ||
      (return_staged && !staged)) stop("Invalid Source staging mode")
  if (!length(source_inputs(project))) return(NULL)
  bnd <- source_bnd_stage_run(project, bundle)
  background <- length(bnd) && any(vapply(project$inputs, function(x)
    startsWith(x$input_role, "germline_") || x$input_role == "canonical_events", TRUE))
  dependencies <- list(reference = sorted_records(identity_records(project$resources)))
  if (background) dependencies$background <- list(phase = phase_stage_output(project),
    audit = if (germline_stage_enabled(project)) germline_stage_output(project) else NULL)
  fp <- checkpoint_fingerprints(inputs = list(sources = sorted_records(
    source_artifacts(project))),
    config = c(list(version = source_extension_version(),
      parser = "source-provider-adapters-v1",
      bnd_parser = if (length(source_bnd_inputs(project))) source_bnd_import_version() else NULL,
      bnd_background = if (background) "diploid-retained-fragment-v3" else NULL,
      reconstruction = "source-reconstruction-v1", orf = "fusion-splice-orf-v1",
      peptides = peptide_policy(project$config$peptides), hla = project$hla),
      if (staged) list(storage = "neo_source_staged_v1")),
    dependencies = dependencies)
  cp <- Filter(function(x) x$step_id == "source_event_extension",
    read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "source_event_extension", fp))
    return(source_read_stage(project, cp[[1L]], materialize_hypotheses = FALSE,
      validate = FALSE, return_staged = return_staged))
  if (!length(cp)) checkpoint_update(project, "source_event_extension", fingerprints = fp)
  checkpoint_update(project, "source_event_extension", "RUNNING", fp)
  tryCatch({
    if (staged) {
      intermediate <- dirname(source_stage_path(project))
      pending <- tempfile("source-pending-", tmpdir = intermediate)
      destination <- tempfile("source-store-", tmpdir = intermediate)
      result <- source_extension_stage_internal(project, pending, bundle = bundle, bnd = bnd,
        germline_rows = phase_rows,
        germline_audit = if (background) germline_stage_read(project) else list(),
        prior_self = prior_self)
      published <- source_staged_publish(result, destination)
      opened <- run_progress_stage(project, "source_validation",
        source_staged_open(project, destination, published$inventory_sha256),
        detail = function(x) list(candidates = x$candidates$count, origins = x$origins$count))
      relative <- file.path("intermediate", basename(destination))
      descriptor <- structure(list(schema_version = source_extension_version(),
        directory = relative, inventory_sha256 = published$inventory_sha256),
        class = "neo_source_staged_checkpoint")
      tmp <- tempfile("source-extension-", tmpdir = intermediate)
      on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
      saveRDS(descriptor, tmp, version = 3L)
      if (!file.rename(tmp, source_stage_path(project))) stop("Could not store Source checkpoint descriptor")
      paths <- c("intermediate/source_event_extension.rds", file.path(relative,
        c("inventory.rds", "hypotheses.sqlite", "origins.sqlite", "self.sqlite", "candidates.sqlite")))
      output <- lapply(paths, function(path) list(path = path,
        checksum = list(algorithm = "sha256", scope = "file",
          value = external_sha(file.path(project$path, path)))))
      ready <- if (return_staged) opened else source_staged_materialize(opened, FALSE)
      checkpoint_update(project, "source_event_extension", "COMPLETED", fp, output_records = output)
      return(ready)
    }
    rows <- tempfile("source-hypotheses-", tmpdir = dirname(source_stage_path(project)), fileext = ".sqlite")
    writer <- source_hypothesis_writer(rows)
    on.exit({
      writer$close()
      unlink(c(rows, paste0(rows, "-journal")))
    }, add = TRUE)
    result <- source_extension_construct(project, bundle = bundle, bnd = bnd, germline_rows = phase_rows,
      germline_audit = if (background) germline_stage_read(project) else list(), prior_self = prior_self,
      put_hypothesis = writer$add)
    inventory <- writer$finish()
    result$hypotheses <- source_hypothesis_open(inventory, project, pending = rows)
    run_progress_stage(project, "source_validation", source_validate_extension(result, project),
      detail = list(candidates = length(result$candidates), origins = length(result$origins)))
    tmp <- tempfile("source-extension-", tmpdir = dirname(source_stage_path(project)))
    on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
    run_progress_stage(project, "source_save_rds", {
      result$hypotheses <- inventory
      saveRDS(result, tmp, version = 3L)
      if (!file.rename(rows, file.path(project$path, source_hypothesis_file())))
        stop("Could not store source hypotheses")
      if (!file.rename(tmp, source_stage_path(project))) stop("Could not store source extension")
    }, detail = function(ignored) list(bytes = file.size(source_stage_path(project))))
    output <- run_progress_stage(project, "source_checksum", source_stage_output(project),
      detail = list(bytes = file.size(source_stage_path(project))))
    checkpoint_update(project, "source_event_extension", "COMPLETED", fp,
      output_records = output)
    result$hypotheses <- source_hypothesis_open(inventory, project)
    result
  }, error = function(e) {
    checkpoint_update(project, "source_event_extension", "FAILED", fp,
      error = list(code = "SOURCE_EXTENSION_FAILED"))
    stop(e)
  })
}

source_read <- function(project, materialize_hypotheses = TRUE, report_projection = FALSE) {
  if (!length(source_inputs(project))) return(NULL)
  cp <- Filter(function(x) x$step_id == "source_event_extension",
    read_manifest(project$path)$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED")
    stop("Source extension checkpoint missing")
  verify_checkpoint_outputs(cp[[1L]], project$path)
  source_read_stage(project, cp[[1L]], materialize_hypotheses, report_projection = report_projection)
}

# Verify the persisted Source checkpoint without constructing the public
# all-record result. Legacy RDS checkpoints retain their compatibility path.
source_verify_checkpoint <- function(project) {
  if (!length(source_inputs(project))) return(invisible(NULL))
  cp <- Filter(function(x) x$step_id == "source_event_extension",
    read_manifest(project$path)$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED")
    stop("Source extension checkpoint missing")
  verify_checkpoint_outputs(cp[[1L]], project$path)
  descriptor <- readRDS(source_stage_path(project))
  staged <- inherits(descriptor, "neo_source_staged_checkpoint")
  source_read_stage(project, cp[[1L]], materialize_hypotheses = FALSE,
    return_staged = staged, preloaded = descriptor)
  invisible(TRUE)
}

source_read_stage <- function(project, checkpoint, materialize_hypotheses, validate = TRUE,
                              return_staged = FALSE, preloaded = NULL, report_projection = FALSE) {
  x <- if (is.null(preloaded)) readRDS(source_stage_path(project)) else preloaded
  if (inherits(x, "neo_source_staged_checkpoint")) {
    if (!identical(x$schema_version, source_extension_version()) ||
        !is.character(x$directory) || length(x$directory) != 1L || is.na(x$directory) ||
        !grepl("^intermediate/source-store-[A-Za-z0-9._-]+$", x$directory))
      stop("Invalid Source staged checkpoint descriptor")
    expected <- c("intermediate/source_event_extension.rds", file.path(x$directory,
      c("inventory.rds", "hypotheses.sqlite", "origins.sqlite", "self.sqlite", "candidates.sqlite")))
    actual <- vapply(checkpoint$output_records, `[[`, "", "path")
    if (length(actual) != length(expected) || anyDuplicated(actual) || !setequal(actual, expected))
      stop("Source extension checkpoint inventory mismatch")
    verify_checkpoint_outputs(checkpoint, project$path)
    opened <- source_staged_open(project, file.path(project$path, x$directory), x$inventory_sha256)
    return(if (return_staged) opened else source_staged_materialize(opened, materialize_hypotheses,
      report_projection = report_projection))
  }
  if (return_staged) stop("Source checkpoint does not contain staged stores")
  if (!identical(x$schema_version, source_extension_version()))
    stop("Source extension schema mismatch")
  indexed <- inherits(x$hypotheses, "neo_source_hypothesis_store")
  expected <- c("intermediate/source_event_extension.rds",
    if (indexed) source_hypothesis_file())
  if (!setequal(vapply(checkpoint$output_records, `[[`, "", "path"), expected))
    stop("Source extension checkpoint inventory mismatch")
  if (indexed) x$hypotheses <- source_hypothesis_open(x$hypotheses, project)
  if (validate) source_validate_extension(x, project, validate_hypothesis_payload = FALSE)
  if (indexed && materialize_hypotheses) x$hypotheses <- source_hypothesis_collect(x$hypotheses)
  x
}

# The report can query the same Source events for many Candidates. Build only
# a bounded positional index, preserving the original record order and all
# duplicate observations. If the estimate exceeds the plan, keep the existing
# scan rather than allocating an unbounded additional object.
source_metadata_index <- function(extension, budget = wgs_memory_budget()) {
  fields <- c("observations", "canonical_events")
  counts <- vapply(fields, function(field) length(extension[[field]]), 0)
  limit <- min(16 * 1024^2, budget$byte_batch / 4)
  headroom <- budget$cgroup_resident_headroom_mib
  if (length(headroom) == 1L && is.finite(headroom))
    limit <- min(limit, max(0, headroom) * 1024^2 / 8)
  if (sum(counts) * 256 > limit) return(FALSE)
  keys_by_field <- lapply(fields, function(field) {
    rows <- extension[[field]]
    valid <- vapply(rows, function(x) is.character(x$source_event_id) &&
      length(x$source_event_id) == 1L, TRUE)
    if (!all(valid)) return(NULL)
    vapply(rows, `[[`, "", "source_event_id")
  })
  if (any(vapply(keys_by_field, is.null, TRUE))) return(FALSE)
  key_bytes <- sum(vapply(keys_by_field, function(keys)
    sum(nchar(keys, type = "bytes"), na.rm = TRUE), 0))
  if (key_bytes + sum(counts) * 256 > limit) return(FALSE)
  indices <- lapply(keys_by_field, function(keys) {
    # Prefix missing values separately: NA is distinct from the string "NA".
    encoded <- ifelse(is.na(keys), "n", paste0("v", enc2utf8(keys)))
    external_group_index(encoded)
  })
  stats::setNames(indices, fields)
}

source_metadata_matching <- function(rows, ids, index = NULL) {
  if (is.null(index)) return(Filter(function(x) x$source_event_id %in% ids, rows))
  if (!length(ids) || !length(rows)) return(rows[FALSE])
  encoded <- ifelse(is.na(ids), "n", paste0("v", enc2utf8(ids)))
  positions <- unlist(lapply(unique(encoded), function(key) external_index_get(index, key)),
    use.names = FALSE)
  rows[sort(unique(positions), method = "radix")]
}

source_result_metadata <- function(extension, candidate, include_hypotheses = TRUE, peptide_db = NULL,
                                   metadata_index = FALSE) {
  origin_ids <- unlist(candidate$origin_ids)
  if (inherits(extension$peptides, "neo_source_peptide_view")) {
    summary <- source_peptide_metadata(extension$peptides, origin_ids, peptide_db)
  } else {
    records <- Filter(function(x) x$origin_id %in% origin_ids, extension$peptides)
    fields <- c("source_event_id", "source_type", "transcript_structure_id", "orf_hypothesis_id")
    summary <- stats::setNames(lapply(fields, function(field)
      unique(vapply(records, `[[`, "", field))), fields)
  }
  ids <- summary$source_event_id
  events <- source_metadata_matching(extension$observations, ids,
    if (is.list(metadata_index)) metadata_index$observations else NULL)
  canonical <- source_metadata_matching(extension$canonical_events, ids,
    if (is.list(metadata_index)) metadata_index$canonical_events else NULL)
  structures <- if (include_hypotheses) Filter(function(x) x$source_event_id %in% ids,
    extension$hypotheses)
  fusion <- Filter(function(x) x$structure$source_type == "fusion", canonical)
  splice <- Filter(function(x) x$structure$source_type %in% c("exon_skip",
    "alternative_donor", "alternative_acceptor", "retained_intron", "novel_junction"), canonical)
  bp <- function(x) paste(x$contig, x$position, x$strand, sep = ":")
  list(source_type = paste(sort(summary$source_type),
    collapse = ";"), source_event_id = paste(sort(ids), collapse = ";"),
    transcript_structure_id = paste(sort(summary$transcript_structure_id), collapse = ";"),
    orf_hypothesis_id = paste(sort(summary$orf_hypothesis_id), collapse = ";"),
    fusion_partners = paste(vapply(fusion, function(x) paste(vapply(
      x$structure$genes, `[[`, "", "name"), collapse = "--"), ""),
      collapse = ";"),
    fusion_breakpoints = paste(vapply(fusion, function(x) paste(
      bp(x$structure$left), bp(x$structure$right), sep = "--"), ""),
      collapse = ";"),
    splice_event_type = paste(vapply(splice, function(x)
      x$structure$source_type, ""), collapse = ";"),
    splice_donor = paste(vapply(splice, function(x)
      as.character(x$structure$donor), ""), collapse = ";"),
    splice_acceptor = paste(vapply(splice, function(x)
      as.character(x$structure$acceptor), ""), collapse = ";"),
    junction_support = paste(vapply(events, function(x) if (is.null(
      x$support$junction_reads)) "" else as.character(x$support$junction_reads),
      ""), collapse = ";"),
    provider_observations = events, transcript_hypotheses = structures,
    canonical_events = canonical,
    grade_reason = "SOURCE_PRIORITY_POLICY_NOT_IMPLEMENTED")
}

source_prediction_evidence <- function(project, candidate_id, runs = NULL) {
  if (is.null(runs)) runs <- somatic_prediction_runs(project)
  list(evidence = unlist(lapply(runs, prediction_subset, field = "evidence", candidate = candidate_id),
    recursive = FALSE), statuses = unlist(lapply(runs, prediction_subset, field = "statuses",
      candidate = candidate_id), recursive = FALSE))
}

source_candidates_with_prediction <- function(project, extension, runs = somatic_prediction_runs(project)) {
  if (!length(extension$candidates)) return(extension$candidates)
  ids <- vapply(extension$candidates, `[[`, "", "candidate_id")
  completed <- failed <- rep(FALSE, length(ids))
  for (run in runs) {
    completed <- completed | prediction_presence(run, "evidence", ids, "evaluated")
    failed <- failed | prediction_presence(run, "statuses", ids, "failed")
  }
  state <- ifelse(completed, "SUCCESS", ifelse(failed, "FAILED", NA_character_))
  rows <- extension$candidates
  for (i in which(!is.na(state))) rows[[i]]$prediction_status <- state[[i]]
  rows
}

source_results_append <- function(out, project, filters, runs = somatic_prediction_runs(project)) {
  extension <- source_read(project, materialize_hypotheses = FALSE)
  if (is.null(extension)) return(out)
  all_source <- filter_records(source_candidates_with_prediction(project, extension, runs),
    filters$values, filters$reason)
  source_results_merge(out, extension, all_source)
}

source_results_merge <- function(out, extension, all_source, metadata_index = NULL) {
  if (is.null(metadata_index)) metadata_index <- if (length(all_source) > 1L)
    source_metadata_index(extension) else FALSE
  peptide_db <- if (length(all_source) && inherits(extension$peptides, "neo_source_peptide_view"))
    DBI::dbConnect(RSQLite::SQLite(), extension$peptides$store$path, flags = RSQLite::SQLITE_RO) else NULL
  if (!is.null(peptide_db)) on.exit(DBI::dbDisconnect(peptide_db), add = TRUE)
  rows <- Filter(function(x) !x$candidate_id %in% out$candidate_id, all_source)
  added <- schema_table_frame(rows, "neoantigen_results", peptide_contract())
  for (name in setdiff(names(out), names(added)))
    added[[name]] <- out[[name]][rep(NA_integer_, nrow(added))]
  for (name in setdiff(names(added), names(out)))
    out[[name]] <- added[[name]][rep(NA_integer_, nrow(out))]
  added <- added[names(out)]
  merged <- rbind(out, added)
  source_by_candidate <- stats::setNames(all_source, vapply(all_source, `[[`, "", "candidate_id"))
  all_rows <- c(lapply(seq_len(nrow(out)), function(i) {
    hit <- source_by_candidate[[out$candidate_id[[i]]]]
    if (is.null(hit)) return(NULL)
    merged$origin_ids[[i]] <<- as.list(sort(unique(c(unlist(out$origin_ids[[i]]),
      unlist(hit$origin_ids))), method = "radix"))
    meta <- source_result_metadata(extension, hit, include_hypotheses = FALSE,
      peptide_db = peptide_db, metadata_index = metadata_index)
    # A coincident somatic origin keeps the Core's grade and grade reason.
    meta$grade_reason <- if ("grade_reason" %in% names(out)) out$grade_reason[[i]] else NA_character_
    meta
  }), lapply(rows,
    function(row) source_result_metadata(extension, row, include_hypotheses = FALSE,
      peptide_db = peptide_db, metadata_index = metadata_index)))
  for (field in c("source_type", "source_event_id", "transcript_structure_id",
    "orf_hypothesis_id", "fusion_partners", "fusion_breakpoints",
    "splice_event_type", "splice_donor", "splice_acceptor",
    "junction_support", "grade_reason"))
    merged[[field]] <- vapply(all_rows, function(x) if (is.null(x)) NA_character_
      else x[[field]], "")
  merged
}
