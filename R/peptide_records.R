peptide_blank <- function(table, contract = peptide_contract()) {
  fields <- contract$tables[[table]]$fields
  stats::setNames(lapply(fields, function(f) if (f$type == "array") list() else
    if (f$type == "object") structure(list(), names = character()) else NULL),
    vapply(fields, `[[`, "", "name"))
}

peptide_binding <- function(project, sample_id) {
  ct <- Filter(function(x) sample_id %in% unlist(x$sample_bindings), project$analysis_context)
  if (length(ct) != 1L) stop("Ambiguous peptide analysis context")
  ct[[1L]]
}

peptide_event_keys <- function(events) {
  keys <- vapply(events, `[[`, "", "event_key")
  names(keys) <- vapply(events, `[[`, "", "event_id")
  list2env(as.list(keys), hash = TRUE, parent = emptyenv())
}

peptide_origin_context <- function(context, project, event_keys, contract = phase_window_contract()) {
  ct <- peptide_binding(project, context$sample_id)
  keys <- function(ids) {
    ids <- as.character(ids)
    found <- mget(ids, event_keys, ifnotfound = list(NA_character_), inherits = FALSE)
    if (anyNA(unlist(found))) stop("Peptide contributing event is missing")
    as.list(sort(unique(as.character(unlist(found, use.names = FALSE))), method = "radix"))
  }
  somatic <- keys(context$somatic_event_ids); germline <- keys(context$germline_event_ids)
  phase <- lapply(context$phase_context, function(x) list(event_key = event_keys[[x$event_id]],
    relation = x$relation))
  haplotype <- paste0("haplotype:", infra_hash(list(somatic = somatic, germline = germline,
    phase = sorted_records(phase), phase_state = context$phase_state,
    normal_protein = peptide_digest(context$translation$patient_normal_protein))))
  tx <- context$transcript_id
  version <- if (grepl("\\.[0-9]+$", tx)) sub(".*\\.", "", tx) else NULL
  identity <- list(transcript_id = sub("\\.[0-9]+$", "", tx), transcript_version = version,
    reconstructed_sequence_checksum = peptide_digest(context$tumor_transcript),
    peptide_start_aa = NULL, peptide_end_aa = NULL,
    source_event_keys = somatic, phase_namespace = NULL, phase_set = NULL,
    haplotype_id = haplotype, source_subject_id = ct$source_subject_id,
    source_antigen_key = NULL, scenario_id = ct$scenario_id)
  list(binding = ct, identity = identity, template = peptide_blank("peptide_origins", contract),
    source = context$translation$mutant_protein,
    source_length = nchar(context$translation$mutant_protein),
    sequence_ref = paste0("intermediate/translation_resolution.rds#", context$translation$translation_id),
    genes = if (is.null(context$gene_id)) list() else list(list(
      gene_id = context$gene_id, gene_symbol = context$gene_symbol,
      annotation_source = "BOUND_TRANSCRIPT_ANNOTATION",
      reference_identity = Filter(function(r) identical(r$id, "reference.annotation_gtf"),
        context$reference_resources))),
    mane = if (length(context$mane_status))
      paste(sort(unique(context$mane_status), method = "radix"), collapse = ";") else NULL,
    somatic_ids = as.list(sort(context$somatic_event_ids, method = "radix")),
    germline_ids = as.list(sort(context$germline_event_ids, method = "radix")),
    conditional_phase = identical(peptide_phase_condition(context)$status, "CONDITIONAL"))
}

peptide_origin <- function(p, context, project, events, contract = phase_window_contract(),
                           prepared = peptide_origin_context(context, project, peptide_event_keys(events), contract)) {
  ct <- prepared$binding
  identity <- prepared$identity
  identity$peptide_start_aa <- p$peptide_start_aa
  identity$peptide_end_aa <- p$peptide_end_aa
  key <- biological_id("peptide_key", list(ligand_sequence = p$peptide_sequence), contract)
  sample_key <- biological_id("sample_peptide_id", list(context_id = ct$context_id,
    patient_id = ct$self_subject_id, sample_id = context$sample_id, peptide_key = key), contract)
  id <- biological_id("origin_id", list(sample_peptide_id = sample_key, origin_identity = identity), contract)
  source <- prepared$source
  wt <- p$normal_correspondence
  sequence_ref <- prepared$sequence_ref
  phase <- p$provenance$peptide_phase
  no_call <- isTRUE(wt$status %in% c("GERMLINE_CALLABILITY_GAP", "GERMLINE_ALLELE_UNRESOLVED"))
  unresolved_somatic <- identical(phase$reason, "SOMATIC_ALLELE_UNRESOLVED")
  values <- list(schema_version = contract$peptide_version, analysis_id = project$analysis_id,
    patient_id = ct$self_subject_id, sample_id = context$sample_id, origin_id = id,
    sample_peptide_id = sample_key, peptide_key = key, peptide_sequence = p$peptide_sequence,
    ligand_sequence = p$peptide_sequence, origin_type = ct$mode,
    sequence_id = paste0("protein-sha256:", p$protein_checksum),
    sequence_context_id = context$translation$translation_id,
    peptide_length = p$peptide_length, peptide_start_aa = p$peptide_start_aa,
    peptide_end_aa = p$peptide_end_aa, transcript_id = identity$transcript_id,
    transcript_version = identity$transcript_version, protein_id = context$protein_id,
    gene_symbol = context$gene_symbol,
    genes_json = prepared$genes,
    mane_status = prepared$mane,
    consequence = context$translation$protein_effect,
    source_event_ids = prepared$somatic_ids,
    germline_context_ids = prepared$germline_ids,
    mutation_positions_json = p$altered_intervals, junction_positions_json = p$junction_positions,
    wt_peptide_sequence = wt$sequence, wt_definition = if (no_call) NULL else "PATIENT_NORMAL_T009_MAPPING",
    wt_comparison_status = wt$status, normal_comparison_status = wt$sequence_comparison,
    upstream_flank = if (p$peptide_start_aa > 1L) substring(source,
      max(1L, p$peptide_start_aa - 5L), p$peptide_start_aa - 1L) else NULL,
    downstream_flank = if (p$peptide_end_aa < prepared$source_length) substring(source,
      p$peptide_end_aa + 1L, min(prepared$source_length, p$peptide_end_aa + 5L)) else NULL,
    mutant_sequence_ref = sequence_ref, normal_sequence_ref = if (no_call) NULL else sequence_ref,
    haplotype_id = identity$haplotype_id, phase_status = context$phase_state,
    sequence_certainty = if (unresolved_somatic) phase$reason else if (no_call) wt$status else
      "T009_DETERMINISTIC",
    translation_status = context$translation$status,
    peptide_phase_status = phase$status, peptide_phase_reason = phase$reason,
    phase_causal_event_ids = phase$causal_event_ids,
    phase_unresolved_event_ids = phase$unresolved_event_ids, phase_conditions = phase$conditions,
    phase_context = context$phase_context,
    isoform_source = "BOUND_REFERENCE", origin_validity = "VALID",
    origin_evidence_status = "NOT_EVALUATED",
    origin_warning_codes = if (no_call || unresolved_somatic ||
      prepared$conditional_phase) list("PHASE_UNCERTAIN") else list(),
    origin_evaluation_ref = paste0("intermediate/peptide_candidates.rds#", id),
    analysis_context = ct$context_id, source_protein_id = context$protein_id,
    origin_identity = identity)
  for (role in c("source", "self", "presenter")) for (suffix in c("subject_id", "subject_role")) {
    name <- paste(role, suffix, sep = "_"); values[name] <- ct[name]
  }
  out <- prepared$template; out[names(values)] <- values
  out
}

peptide_candidate_group <- function(origins, self, contract) list(
  template = peptide_blank("neoantigen_results", contract),
  gene_symbols = as.list(sort(unique(as.character(unlist(lapply(origins, `[[`, "gene_symbol")))), method = "radix")),
  origin_ids = as.list(sort(vapply(origins, `[[`, "", "origin_id"), method = "radix")),
  self_protein_count = if (self$status == "EVALUATED")
    as.integer(length(unique(vapply(self$matches, `[[`, "", "protein_id")))) else NULL)

peptide_candidate <- function(origins, presenter, project, self, contract = peptide_contract(),
                              prepared = peptide_candidate_group(origins, self, contract)) {
  first <- origins[[1L]]
  key <- biological_id("candidate_key", list(species = project$config$scientific$species,
    hla_class = presenter$hla_class, ligand_sequence = first$ligand_sequence,
    mhc_key = presenter$mhc_key), contract)
  id <- biological_id("candidate_id", list(context_id = first$analysis_context,
    sample_id = first$sample_id, candidate_key = key), contract)
  values <- list(schema_version = contract$peptide_version, analysis_id = project$analysis_id,
    patient_id = first$patient_id, sample_id = first$sample_id, candidate_id = id,
    candidate_key = key, sample_peptide_id = first$sample_peptide_id,
    peptide_key = first$peptide_key, peptide_sequence = first$peptide_sequence,
    ligand_sequence = first$ligand_sequence, peptide_length = first$peptide_length,
    gene_symbols = prepared$gene_symbols,
    n_origins = as.integer(length(prepared$origin_ids)),
    origin_ids = prepared$origin_ids,
    mhc_key = presenter$mhc_key, hla_class = presenter$hla_class,
    hla_allele = presenter$hla_allele, hla_alpha = presenter$hla_alpha,
    hla_beta = presenter$hla_beta, hla_raw_input = presenter$raw_input,
    hla_pairing_status = presenter$pairing_status, species = project$config$scientific$species,
    prediction_status = "NOT_RUN", grading_status = "NOT_GRADED", final_grade = "NOT_GRADED",
    grade_before_warnings = "NOT_GRADED", not_evaluated_codes = list("NOT_RUN"),
    default_include = FALSE, analysis_context = first$analysis_context,
    self_status = if (self$status == "EVALUATED") "EVALUATED" else "NOT_EVALUABLE",
    self_exact_match = self$exact_match,
    self_match_protein_count = prepared$self_protein_count,
    self_match_details_ref = paste0("intermediate/peptide_candidates.rds#", first$peptide_key))
  for (role in c("source", "self", "presenter")) for (suffix in c("subject_id", "subject_role")) {
    name <- paste(role, suffix, sep = "_"); values[name] <- first[name]
  }
  out <- prepared$template; out[names(values)] <- values
  out$evidence_records_json <- list(peptide_self_evidence(out, project, self))
  out
}

peptide_self_evidence <- function(candidate, project, self) {
  resource <- Filter(function(x) x$logical_name == "reference.protein_fasta", project$resources)
  evaluated <- self$status == "EVALUATED"
  detail <- if (evaluated) list(self_scope = "HUMAN_REFERENCE_PROTEOME",
    self_subject_id = candidate$self_subject_id, query_identity = candidate$peptide_key,
    query_sequence = candidate$ligand_sequence, self_policy_id = "literal-exact-all-isoforms-v1",
    reference_release = if (length(resource) && !is.null(resource[[1L]]$version))
      resource[[1L]]$version else "DECLARED_REFERENCE_SEE_ARTIFACT",
    reference_checksum = self$reference_checksum, presenter_scope = "INDEPENDENT_OF_PRESENTER",
    binding_filter = list(applied = FALSE), search_coverage = list(all_supplied_isoforms = TRUE),
    matches = self$matches) else NULL
  list(evidence_id = paste0("self-evidence:", infra_hash(list(candidate = candidate$candidate_id,
      checksum = self$reference_checksum, status = self$status))),
    analysis_context = candidate$analysis_context, target_type = "candidate",
    target_id = candidate$candidate_id, evidence_type = "whole_proteome_self_match",
    assessment_status = if (evaluated) "EVALUATED" else "NOT_EVALUABLE",
    finding = if (!evaluated) NULL else if (self$exact_match) "POSITIVE" else "NEGATIVE",
    value = self$exact_match, unit = if (evaluated) "boolean" else NULL,
    metric_id = if (evaluated) "literal_exact_sequence_match" else NULL,
    reason = if (evaluated) NULL else self$status, method = "LITERAL_EXACT_ALL_ISOFORMS",
    source_ref = candidate$self_match_details_ref, source_checksum = self$reference_checksum,
    model_version = NULL, assay = NULL, tissue = NULL, timepoint = NULL,
    applicability = "APPLICABLE", uncertainty = list("REFERENCE_NOT_PERSONALIZED"),
    details = list(scope = "bound human reference protein catalog; no tolerance inference",
      self_match = detail))
}

peptide_deferred_index <- function(rows) {
  grouped <- split(rows, vapply(rows, `[[`, "", "sample_id"))
  lapply(grouped, function(own) {
    intervals <- lapply(seq_along(own), function(i) {
      row <- own[[i]]
      left <- if (!is.null(row$contig) && !is.null(row$pos) && !is.null(row$end))
        list(list(row = i, contig = row$contig, start = row$pos, end = row$end))
      right <- if (!is.null(row$mate_contig) && !is.null(row$mate_pos))
        list(list(row = i, contig = row$mate_contig, start = row$mate_pos, end = row$mate_pos))
      c(left, right)
    })
    intervals <- unlist(intervals, recursive = FALSE)
    by_contig <- split(seq_along(intervals), vapply(intervals, `[[`, "", "contig"))
    list(rows = own, contigs = lapply(by_contig, function(i) {
      records <- intervals[i]
      starts <- vapply(records, `[[`, 0, "start")
      order_i <- order(starts, method = "radix")
      list(starts = starts[order_i], right = cummax(vapply(records[order_i], `[[`, 0, "end")),
        rows = vapply(records[order_i], `[[`, 0L, "row"))
    }))
  })
}

peptide_deferred_rows <- function(index, sample, contig, starts, ends) {
  if (is.null(contig) || !length(starts)) return(list())
  own <- index[[sample]]
  scope <- own$contigs[[contig]]
  if (is.null(scope)) return(list())
  from <- findInterval(as.numeric(starts) - 1, scope$right) + 1L
  through <- findInterval(ends, scope$starts)
  keep <- from <= through
  indices <- unlist(Map(seq.int, from[keep], through[keep]), use.names = FALSE)
  own$rows[sort(unique(as.integer(scope$rows[indices])), method = "radix")]
}

peptide_generate <- function(project, contexts, events, germline_audit, append_pair, append_status) {
  contract <- phase_window_contract()
  policy <- peptide_policy(project$config$peptides)
  progress_path <- run_progress_path(project)
  timed <- function(stage, code, detail = list())
    run_progress_stage(project, stage, code, progress_path, detail)
  n_context <- context_store_count(contexts)
  counts <- c(class_i_windows = 0L, class_ii_windows = 0L)
  phases <- list(windows = c(0, 0), callability = c(0, 0))
  section_start <- proc.time()
  next_update <- 30
  event_index <- external_value_index(vapply(events, `[[`, "", "event_id"), events)
  event_keys <- peptide_event_keys(events)
  deferred_somatic <- Filter(function(row) identical(row$event_role, "somatic") &&
      identical(row$reconstruction_status, "UNSUPPORTED") &&
      any(vapply(row$event_details_json$source_records, function(record)
        !is.null(record$interpretation) && !isTRUE(record$genotype_excludes_allele), TRUE)), events)
  relations <- if (length(deferred_somatic)) phase_relation_index(events)
  deferred_somatic <- peptide_deferred_index(deferred_somatic)
  origin_count <- 0
  if (!inherits(contexts, "neo_context_store"))
    contexts <- contexts[order(vapply(contexts, `[[`, "", "reconstruction_id"), method = "radix")]
  context_no <- 0
  generate <- function(context) {
    context_no <<- context_no + 1
    mark <- proc.time()
    gaps <- germline_vcf_transcript_gaps(germline_audit, context)
    exons <- context$translation$spec$exon_segments
    has_exons <- !is.null(exons) && nrow(exons) > 0L
    boundaries <- if (has_exons) phase_window_splice_boundaries(exons)
    starts <- c(exons$start, boundaries - 1L)
    ends <- c(exons$end, boundaries + 2L)
    unresolved <- if (length(germline_audit) && has_exons)
      germline_vcf_unresolved(germline_audit, context$sample_id, context$contig,
        starts, ends)
    reason <- if (length(unresolved)) "GERMLINE_ALLELE_UNRESOLVED" else
      if (length(gaps)) "GERMLINE_CALLABILITY_GAP" else NULL
    unresolved_rows <- peptide_deferred_rows(deferred_somatic, context$sample_id, context$contig, starts, ends)
    uncertain <- Filter(function(row) {
      local <- identical(row$contig, context$contig) && any(starts <= row$end & ends >= row$pos)
      remote <- identical(row$mate_contig, context$contig) &&
        any(starts <= row$mate_pos & ends >= row$mate_pos)
      if (!local && !remote) return(FALSE)
      relations <- vapply(context$somatic_event_ids, function(id)
        phase_relative_events(relations, row$event_id, id)$relation, "")
      !length(relations) || any(relations != "OPPOSITE_HAPLOTYPE")
    }, unresolved_rows)
    ids <- if (length(uncertain)) as.list(vapply(uncertain, `[[`, "", "event_id"))
    delta <- proc.time() - mark
    phases$callability <<- phases$callability + c(delta[["elapsed"]], sum(delta[1:2]))
    mark <- proc.time()
    prepared <- NULL
    emit <- function(p) {
      if (!is.null(reason)) {
        p$normal_correspondence <- list(status = reason, sequence = NULL, sequence_comparison = "UNRESOLVED")
        p$provenance$germline_callability <- gaps
        p$provenance$germline_unresolved <- unresolved
        p$provenance$peptide_phase$status <- "undetermined"
        p$provenance$peptide_phase$reason <- reason
        if (length(unresolved)) p$provenance$peptide_phase$unresolved_event_ids <- as.list(
          sort(unique(c(unlist(p$provenance$peptide_phase$unresolved_event_ids),
            vapply(unresolved, `[[`, "", "event_id"))), method = "radix"))
      }
      if (length(ids)) {
        p$provenance$somatic_unresolved <- ids
        p$provenance$peptide_phase$status <- "undetermined"
        p$provenance$peptide_phase$reason <- "SOMATIC_ALLELE_UNRESOLVED"
        p$provenance$peptide_phase$unresolved_event_ids <- as.list(sort(unique(c(
          unlist(p$provenance$peptide_phase$unresolved_event_ids), unlist(ids))), method = "radix"))
      }
      if (is.null(prepared)) prepared <<- peptide_origin_context(context, project, event_keys, contract)
      origin <- peptide_origin(p, context, project, events, contract, prepared)
      p$peptide_id <- origin$origin_id; p$sequence_key <- origin$peptide_key
      p$provenance_occurrences <- list(p$provenance)
      p$sample_peptide_id <- origin$sample_peptide_id
      p$sample_id <- origin$sample_id; p$analysis_context <- origin$analysis_context
      p$context_type <- prepared$binding$mode
      p$transcript_id <- context$transcript_id; p$source_protein_id <- context$protein_id
      p$source_event_ids <- origin$source_event_ids; p$germline_context_ids <- origin$germline_context_ids
      for (role in c("source", "self", "presenter")) for (suffix in c("subject_id", "subject_role")) {
        name <- paste(role, suffix, sep = "_"); p[name] <- origin[name]
      }
      append_pair(origin, p)
      origin_count <<- origin_count + 1
      if (!is.null(progress_path)) counts <<- counts + c("I" %in% p$classes, "II" %in% p$classes)
    }
    generated <- peptide_enumerate(context, policy, event_index, emit)
    if (!is.null(reason)) {
      generated$provenance$germline_callability <- gaps
      generated$provenance$germline_unresolved <- unresolved
    }
    if (length(ids)) generated$provenance$somatic_unresolved <- ids
    append_status(generated[setdiff(names(generated), "peptides")])
    if (!is.null(progress_path)) {
      delta <- proc.time() - mark
      phases$windows <<- phases$windows + c(delta[["elapsed"]], sum(delta[1:2]))
      elapsed <- (proc.time() - section_start)[["elapsed"]]
      if (elapsed >= next_update || context_no == n_context) {
        run_progress(progress_path, "peptide_context_work",
          if (context_no == n_context) "COMPLETED" else "UPDATE", section_start,
          c(list(contexts = context_no, contexts_total = n_context, origins_before_grouping = origin_count,
            sections = lapply(phases[c("windows", "callability")], function(t) list(wall_sec = t[[1L]], cpu_sec = t[[2L]]))),
            as.list(counts)))
        next_update <<- elapsed + 30
      }
    }
  }
  context_store_visit(contexts, function(page) for (context in page) generate(context), by_id = TRUE)
  if (length(peptide_fasta_inputs(project))) {
    timed("peptide_supplied_fasta", peptide_fasta_construct(project, contract,
      append_pair, append_status))
  }
  invisible(NULL)
}

peptide_request <- function(candidate, contract)
  list(candidate_id = candidate$candidate_id,
    sample_peptide_id = candidate$sample_peptide_id, biological_peptide_ids = candidate$origin_ids,
    peptide_sequence = candidate$ligand_sequence, presenter = candidate$mhc_key,
    hla_class = candidate$hla_class, supported_residue_check = "ADAPTER_PENDING",
    task = NULL, predictor = NULL, binding_core = NULL, binding_core_start = NULL,
    epitope_key = NULL, schema_version = contract$peptide_version)

peptide_construct <- function(project, contexts, events, self_path = NULL,
                              self_identity = NULL, sec_encoding = "UNDECLARED",
                              germline_audit = list()) {
  contract <- phase_window_contract()
  policy <- peptide_policy(project$config$peptides)
  progress_path <- run_progress_path(project)
  timed <- function(stage, code, detail = list())
    run_progress_stage(project, stage, code, progress_path, detail)
  origins <- list(); peptides <- list(); statuses <- list()
  peptide_generate(project, contexts, events, germline_audit,
    function(origin, p) {
      origins[[length(origins) + 1L]] <<- origin
      peptides[[length(peptides) + 1L]] <<- p
    }, function(status) statuses[[length(statuses) + 1L]] <<- status)
  group_started <- proc.time()
  if (length(origins)) {
    ids <- vapply(origins, `[[`, "", "origin_id")
    repeated <- which(duplicated(ids) | duplicated(ids, fromLast = TRUE))
    for (indices in split(repeated, ids[repeated])) {
      first <- indices[[1L]]
      peptides[[first]]$provenance_occurrences <- unlist(lapply(peptides[indices],
        `[[`, "provenance_occurrences"), recursive = FALSE)
    }
    keep <- !duplicated(ids)
    origins <- origins[keep]; peptides <- peptides[keep]
    ordering <- order(ids[keep], method = "radix")
    origins <- origins[ordering]; peptides <- peptides[ordering]
  }
  run_progress(progress_path, "peptide_origin_grouping", "COMPLETED", group_started,
    list(origins = length(origins)))
  active_lengths <- peptide_active_lengths(policy)
  self_origins <- if (is.null(policy$classes)) origins else
    Filter(function(o) o$peptide_length %in% active_lengths, origins)
  self <- timed("peptide_self_search", peptide_self_search(
    vapply(self_origins, `[[`, "", "ligand_sequence"), self_path, self_identity, sec_encoding,
    progress = function(stage, code) timed(paste0("peptide_", stage), code)),
    function(x) list(queries = length(x), hits = sum(vapply(x, function(row) length(row$matches), 0))))
  grouping_started <- proc.time()
  registry <- lapply(project$hla, peptide_presenters)
  resolved <- lapply(registry, function(x) {
    presenters <- Filter(function(p) p$status == "RESOLVED", x)
    presenters[!duplicated(vapply(presenters, `[[`, "", "mhc_key"))]
  })
  candidates <- list(); requests <- list()
  groups <- split(origins, vapply(origins, `[[`, "", "sample_peptide_id"))
  samples <- unique(vapply(origins, `[[`, "", "sample_id"))
  bindings <- external_value_index(samples, lapply(samples, function(id) peptide_binding(project, id)))
  for (group in groups) {
    ct <- bindings[[group[[1L]]$sample_id]]
    presenters <- Filter(function(p) group[[1L]]$peptide_length %in%
      peptide_class_lengths(policy, p$hla_class), resolved[[ct$presenter_subject_id]])
    if (!length(presenters)) next
    phase <- peptide_phase_candidate(group)
    exact <- self[[group[[1L]]$ligand_sequence]]
    prepared <- peptide_candidate_group(group, exact, contract)
    for (presenter in presenters) {
      candidate <- peptide_candidate(group, presenter, project, exact, contract, prepared)
      candidate[names(phase)] <- phase
      candidates[[length(candidates) + 1L]] <- candidate
      requests[[length(requests) + 1L]] <- peptide_request(candidate, contract)
    }
  }
  if (length(candidates)) {
    ordering <- order(vapply(candidates, `[[`, "", "candidate_id"), method = "radix")
    candidates <- candidates[ordering]; requests <- requests[ordering]
  }
  run_progress(progress_path, "peptide_candidate_and_request_grouping", "COMPLETED", grouping_started,
    list(sample_peptides = length(groups), candidates = length(candidates), requests = length(requests)))
  list(schema_version = contract$peptide_version, policy = policy,
    statuses = statuses, peptides = peptides, origins = origins, candidates = candidates,
    self_matches = self, presenter_registry = registry, predictor_inputs = requests,
    task_vocabulary = as.list(peptide_prediction_tasks()), prediction_evidence = peptide_prediction_evidence())
}
