# Window certainty is separate from the observed/background phase in T008.
peptide_phase_version <- function() "peptide-window-phase-1.0.0"

peptide_phase_ids <- function(ids)
  as.list(sort(unique(as.character(unlist(ids, use.names = FALSE))), method = "radix"))

peptide_phase_event_rows <- function(events, ids) {
  ids <- as.character(ids)
  if (is.environment(events)) mget(ids, events, ifnotfound = list(NULL), inherits = FALSE)
  else events[ids]
}

phase_window_heterozygous <- function(event) {
  if (is.null(event) || identical(event$phase_status, "NOT_EVALUABLE") ||
      "PHASE_UNCERTAIN" %in% unlist(event$event_warning_codes)) return(FALSE)
  calls <- event$event_details_json$phase_assertions
  length(calls) > 0L && all(vapply(calls, function(a)
    a$status %in% c("INTERPRETABLE", "UNPHASED") &&
      a$genotype_state %in% c("LEFT", "RIGHT") &&
      isTRUE(a$selected_alt_index == 1L) && !is.null(a$raw_gt) &&
      grepl("^(0[|/]1|1[|/]0)$", a$raw_gt), TRUE)) &&
    # Do not treat alternative alleles at a multiallelic site as independent.
    all(vapply(event$event_details_json$source_records, function(s)
      s$format != "VCF" || length(s$original$alts) == 1L, TRUE))
}

phase_window_splice_boundaries <- function(exons) {
  n <- nrow(exons)
  if (n < 2L) return(integer())
  c(utils::head(exons$end, -1L), utils::tail(exons$start, -1L) - 1L)
}

phase_window_touches_splice <- function(edit, boundaries) {
  if (is.null(edit)) return(FALSE)
  any(edit$start <= boundaries + 2L & max(edit$start, edit$end) >= boundaries - 1L)
}

phase_window_snv <- function(event, cds, coordinates, strand, boundaries) {
  if (is.null(event) || !identical(event$event_type, "SNV")) return(NULL)
  edit <- reconstruction_edit_core(event)
  if (is.null(edit) || nchar(edit$old) != 1L || nchar(edit$new) != 1L ||
      phase_window_touches_splice(edit, boundaries)) return(NULL)
  position <- match(edit$start, coordinates)
  if (is.na(position) || position <= 3L) return(NULL)
  start <- ((position - 1L) %/% 3L) * 3L + 1L
  codon <- substring(cds, start, start + 2L)
  old <- edit$old; new <- edit$new
  if (strand == "-") {
    old <- reconstruction_reverse_complement(old)
    new <- reconstruction_reverse_complement(new)
  }
  offset <- position - start + 1L
  if (nchar(codon) != 3L || substring(codon, offset, offset) != old) return(NULL)
  list(position = position, aa = (start + 2L) %/% 3L, codon = codon,
    offset = offset, alt = new)
}

phase_window_codon <- function(codon, snvs) {
  for (snv in snvs) substr(codon, snv$offset, snv$offset) <- snv$alt
  unname(reconstruction_codons[[codon]])
}

# The first bounded enumeration covers just two biallelic somatic SNVs
# in one internal coding codon. The existing translation pipeline evaluates
# each compatible event group, including hypotheses with no emitted peptide.
reconstruction_phase_pair <- function(relevant, model, ref, rows, splice_peers) {
  if (length(relevant) != 2L || length(splice_peers) || !is.null(ref$reason) ||
      !all(vapply(relevant, function(e) identical(e$event_role, "somatic") &&
        phase_window_heterozygous(e), TRUE))) return(NULL)
  ids <- unlist(peptide_phase_ids(lapply(relevant, `[[`, "event_id")), use.names = FALSE)
  if (phase_relative_events(rows, ids[[1L]], ids[[2L]])$relation != "UNKNOWN")
    return(NULL)
  relevant <- relevant[match(ids, vapply(relevant, `[[`, "", "event_id"))]
  coordinates <- translation_coordinates(model$segments, model$strand)
  sites <- lapply(relevant, phase_window_snv, cds = ref$cds, coordinates = coordinates,
    strand = model$strand, boundaries = phase_window_splice_boundaries(model$exons))
  if (any(vapply(sites, is.null, TRUE)) ||
      sites[[1L]]$position == sites[[2L]]$position ||
      sites[[1L]]$aa != sites[[2L]]$aa) return(NULL)
  codon <- sites[[1L]]$codon
  normal <- phase_window_codon(codon, list())
  singles <- vapply(sites, function(site) phase_window_codon(codon, list(site)), "")
  cis <- phase_window_codon(codon, sites)
  # If one ALT is neutral in both placements and the other changes the codon
  # in both, only the latter is needed for the identical window.
  invariant <- ids[singles == cis & singles != normal & rev(singles) == normal]
  list(ids = ids, events = relevant, aa = sites[[1L]]$aa,
    invariant_id = if (length(invariant)) invariant[[1L]] else NULL)
}

peptide_phase_window_context <- function(context, events) {
  conditions <- peptide_phase_condition(context)
  unlinked <- conditions$phase_context
  unknown <- peptide_phase_ids(c(lapply(Filter(function(x) identical(x$relation, "UNKNOWN"),
    unlinked), `[[`, "event_id"), as.list(context$phase_splice_peer_ids),
    as.list(context$translation$extension_event_ids)))
  hypothesis <- context$phase_hypothesis
  window <- list(version = peptide_phase_version(), status = "resolved",
    reason = "NO_UNRESOLVED_PLACEMENT_IN_MODEL",
    causal_event_ids = peptide_phase_ids(context$somatic_event_ids),
    unresolved_event_ids = unknown, conditions = list(), proof = NULL)
  if (!is.null(hypothesis)) {
    window$status <- "phase_dependent"
    window$reason <- "BOUNDED_TWO_SNV_CODON_HYPOTHESIS"
    window$unresolved_event_ids <- peptide_phase_ids(hypothesis$event_ids)
    window$conditions <- list(hypothesis[c("relation", "event_ids")])
    return(window)
  }
  applied <- peptide_phase_event_rows(events, unlist(window$causal_event_ids, use.names = FALSE))
  if (any(vapply(applied, function(e) identical(e$phase_status, "NOT_EVALUABLE"), TRUE))) {
    window$status <- "undetermined"
    window$reason <- "CONFLICTING_CAUSAL_GENOTYPE"
    return(window)
  }
  if (conditions$status == "RESOLVED" && !length(unknown)) return(window)
  window$status <- "undetermined"
  if (identical(context$phase_state, "BACKGROUND_UNKNOWN")) {
    window$reason <- "PATIENT_NORMAL_PHASE_UNRESOLVED"
    return(window)
  }
  if (length(context$phase_splice_peer_ids)) {
    window$reason <- "POSSIBLE_SPLICE_BOUNDARY_EFFECT"
    return(window)
  }
  t <- context$translation
  spec <- t$spec
  if (!identical(t$status, "EVALUABLE") || !identical(t$reference_oracle, "EXACT") ||
      !identical(t$translation_system, "nuclear_standard") || length(spec$sec_aa_positions) ||
      !identical(t$start_effect, "intact") || !identical(t$frame_effect, "unchanged") ||
      !identical(t$termination_effect, "unchanged") || length(context$germline_event_ids)) {
    window$reason <- "START_FRAME_STOP_OR_NORMAL_MAPPING_NOT_PROVEN"
    return(window)
  }
  if (!is.null(context$phase_invariant_codon)) {
    window$proof <- list(type = "neutral_codon_peer", cause_aa = context$phase_invariant_codon)
    return(window)
  }
  # No partial scan is allowed to establish invariance.
  if (length(unknown) > 16L) {
    window$reason <- "DOWNSTREAM_SNV_PROOF_LIMIT_EXCEEDED"
    return(window)
  }
  rows <- peptide_phase_event_rows(events, unlist(c(window$causal_event_ids, unknown), use.names = FALSE))
  if (length(window$causal_event_ids) != 1L || !length(unknown) ||
      !all(vapply(rows, function(r) !is.null(r) && r$event_role == "somatic" &&
        phase_window_heterozygous(r), TRUE))) {
    window$reason <- "UNSUPPORTED_OR_CONFLICTING_PHASE_INPUT"
    return(window)
  }
  coding <- seq.int(spec$coding_start_tx, spec$coding_end_tx)
  sites <- lapply(rows, phase_window_snv,
    cds = substring(spec$reference_transcript, spec$coding_start_tx, spec$coding_end_tx),
    coordinates = spec$exon_coordinates[coding], strand = spec$strand,
    boundaries = phase_window_splice_boundaries(spec$exon_segments))
  if (any(vapply(sites, is.null, TRUE))) {
    window$reason <- "NON_SNV_OR_CODING_BOUNDARY_EFFECT_UNRESOLVED"
    return(window)
  }
  amino <- vapply(sites, `[[`, 0L, "aa")
  if (anyDuplicated(amino) || any(vapply(sites[-1L], function(s)
      phase_window_codon(s$codon, list(s)) == "*", TRUE))) {
    window$reason <- "INTERACTING_CODON_OR_STOP_EFFECT_UNRESOLVED"
    return(window)
  }
  window$proof <- list(type = "downstream_disjoint_snvs", cause_aa = amino[[1L]],
    peer_aa = unname(amino[-1L]))
  window
}

peptide_phase_window <- function(context_result, peptide) {
  p <- context_result
  proof <- p$proof
  p$proof <- NULL
  if (is.null(proof)) return(p)
  normal <- peptide$normal_correspondence
  same_window <- identical(normal$status, "COORDINATE_ALIGNED") &&
    identical(normal$sequence_comparison, "DIFFERENT") &&
    identical(normal$reference_start_aa, peptide$peptide_start_aa) &&
    identical(normal$reference_end_aa, peptide$peptide_end_aa) &&
    proof$cause_aa %in% unlist(peptide$altered_positions)
  if (same_window && (proof$type == "neutral_codon_peer" ||
      all(proof$peer_aa > peptide$peptide_end_aa))) {
    p$status <- "phase_invariant"
    p$reason <- if (proof$type == "neutral_codon_peer") "PEER_NEUTRAL_IN_BOTH_CODON_PLACEMENTS" else
      "DOWNSTREAM_NON_STOP_SNVS_BEYOND_MAPPED_WINDOW"
  } else p$reason <- "UNRESOLVED_PEER_NOT_PROVEN_DOWNSTREAM_OF_WINDOW"
  p
}

peptide_phase_resolved <- function(status) status %in% c("resolved", "phase_invariant")

peptide_phase_candidate <- function(origins) {
  states <- vapply(origins, function(o) if (is.null(o$peptide_phase_status))
    "not_applicable" else o$peptide_phase_status, "")
  peptide_phase_group_summary(states, vapply(origins, `[[`, "", "origin_id"),
    unique(unlist(lapply(origins, `[[`, "phase_conditions"), recursive = FALSE)))
}

peptide_phase_group_summary <- function(states, ids, conditions) {
  confirming <- peptide_phase_resolved(states)
  pending <- states %in% c("phase_dependent", "undetermined")
  peptide_phase_summary(states, peptide_phase_ids(ids[confirming]),
    peptide_phase_ids(ids[pending]), conditions)
}

peptide_phase_summary <- function(states, supporting, conditional, conditions) {
  list(peptide_phase_status = intersect(c("resolved", "phase_invariant", "undetermined",
    "phase_dependent", "not_applicable"), states)[[1L]],
    phase_supporting_origin_ids = supporting,
    phase_conditional_origin_ids = conditional,
    phase_conditions = sorted_records(conditions))
}
