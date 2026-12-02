test_that("window proof considers only aligned altered codons and disjoint downstream SNVs", {
  phase_event <- function(id, pos, ref, alt, type = "SNV") list(
    event_id = id, event_type = type, contig = "chrW", pos = as.integer(pos),
    ref = ref, alt = alt, event_role = "somatic", phase_status = "NOT_PROVIDED",
    event_details_json = list(phase_assertions = list(list(status = "UNPHASED",
      genotype_state = "RIGHT", selected_alt_index = 1L, raw_gt = "0/1"))))
  context <- list(somatic_event_ids = "cause", phase_state = "RESOLVED_OR_UNAMBIGUOUS",
    phase_context = list(list(event_id = "peer", relation = "UNKNOWN")),
    translation = list(status = "EVALUABLE", reference_oracle = "EXACT",
      translation_system = "nuclear_standard", start_effect = "intact",
      frame_effect = "unchanged", termination_effect = "unchanged",
      spec = list(coding_start_tx = 1L, coding_end_tx = 15L, strand = "+",
        reference_transcript = "ATGGAAGCTGCTGCTTAA", exon_coordinates = 1:18,
        exon_segments = data.frame(start = 1L, end = 18L))))
  events <- list(cause = phase_event("cause", 4, "G", "A"),
    peer = phase_event("peer", 13, "G", "A"))
  peptide <- list(peptide_start_aa = 1L, peptide_end_aa = 3L,
    altered_positions = list(2L), normal_correspondence = list(
      status = "COORDINATE_ALIGNED", sequence_comparison = "DIFFERENT",
      reference_start_aa = 1L, reference_end_aa = 3L))
  assess <- function(ctx = context, rows = events, window = peptide)
    peptide_phase_window(peptide_phase_window_context(ctx, rows), window)
  good <- assess()
  expect_identical(good$status, "phase_invariant")
  expect_identical(good$causal_event_ids, list("cause"))
  expect_identical(good$unresolved_event_ids, list("peer"))
  shifted <- peptide
  shifted$normal_correspondence$reference_start_aa <- 2L
  expect_identical(assess(window = shifted)$status, "undetermined")
  wrong <- peptide
  wrong$altered_positions <- list(3L)
  expect_identical(assess(window = wrong)$status, "undetermined")
  for (bad in list(phase_event("peer", 2, "T", "A"),
      phase_event("peer", 2, "T", "TA", "INS"), phase_event("peer", 16, "T", "C"),
      phase_event("peer", 5, "A", "C"), phase_event("peer", 7, "G", "A"))) {
    check <- assess(rows = list(cause = events$cause, peer = bad))
    expect_identical(check$status, "undetermined")
    expect_true(nzchar(check$reason))
  }
  too_many <- context
  too_many$phase_context <- lapply(as.character(1:17), function(id)
    list(event_id = id, relation = "UNKNOWN"))
  expect_identical(assess(too_many)$reason, "DOWNSTREAM_SNV_PROOF_LIMIT_EXCEEDED")
  normal <- context
  normal$phase_state <- "BACKGROUND_UNKNOWN"
  expect_identical(assess(normal)$reason, "PATIENT_NORMAL_PHASE_UNRESOLVED")
  isolated <- context
  isolated$phase_context <- list()
  expect_identical(assess(isolated)$status, "resolved")
  events$cause$phase_status <- "NOT_EVALUABLE"
  expect_identical(assess(isolated)$reason, "CONFLICTING_CAUSAL_GENOTYPE")
})

test_that("phase window eligibility preserves hard DNA failure and independent support", {
  ok <- somatic_test_event()
  raw <- somatic_raw_construct(list(ok), somatic_test_peptide(),
    list(somatic_test_source("dna_reads", list(somatic_test_row()))))
  link <- raw$candidate_links[[1L]]
  p <- link$origin_paths[[1L]]
  p$phase_condition <- list(status = "CONDITIONAL")
  p$peptide_phase <- list(status = "phase_invariant")
  second <- p; second$origin_id <- "origin:second"
  second$peptide_phase$status <- "phase_dependent"
  raw$candidate_links[[1L]]$origin_paths <- list(p, second)
  policy <- somatic_evidence_policy(list())$eligibility
  evaluate <- function(raw) somatic_eligibility_construct(raw, policy)$candidate_eligibility[[1L]]
  result <- evaluate(raw)
  expect_silent(infra_hash(result))
  expect_identical(result$eligibility_status, "eligible")
  expect_identical(vapply(result$origin_results, `[[`, "", "status"),
    c("eligible", "not_evaluated"))
  # Compound Origins must continue to meet the DNA criteria for each cause.
  second$somatic_event_ids <- c(second$somatic_event_ids, "event:b")
  failed <- raw$event_evidence[[1L]]
  failed$event_id <- "event:b"
  failed$tumor$alt_reads <- 0L
  raw$event_evidence[[2L]] <- failed
  raw$candidate_links[[1L]]$origin_paths[[2L]] <- second
  expect_identical(vapply(evaluate(raw)$origin_results, `[[`, "", "status"),
    c("eligible", "ineligible"))
})
