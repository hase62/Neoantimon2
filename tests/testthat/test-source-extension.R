source_fixture_input <- function(name, role) list(input_id = name,
  input_role = role, sample_id = "sample-1",
  path = normalizePath(testthat::test_path("..", "fixtures", "source", name),
    winslash = "/"), checksum = NULL, version = "fixture-v1")

source_fixture_project <- function(inputs, short = FALSE, hla = NULL) {
  base <- reconstruction_test_project()
  cfg <- base$config
  if (short) {
    values <- unclass(cfg)
    values$peptides <- list(class_i_lengths = list(6L),
      class_ii_lengths = list(13L))
    cfg <- do.call(neo_config, c(values, list(env = character())))
  }
  neo_project(samples = data.frame(sample_id = "sample-1",
    patient_id = "patient-1"), inputs = inputs, config = cfg, hla = hla)
}

test_that("STAR-Fusion and Arriba preserve observations and share breakpoint identity", {
  inputs <- list(source_fixture_input("star-fusion.tsv", "star_fusion"),
    source_fixture_input("arriba.tsv", "arriba"))
  p <- source_fixture_project(inputs)
  x <- Neoantimon2:::source_extension_construct(p)
  expect_length(x$observations, 2L)
  expect_length(x$canonical_events, 1L)
  expect_identical(x$observations[[1L]]$source_event_id,
    x$observations[[2L]]$source_event_id)
  expect_length(x$canonical_events[[1L]]$observation_ids, 2L)
  expect_true(all(vapply(x$observations, function(z) length(z$raw_fields) > 10L, TRUE)))
  expect_true(length(x$hypotheses) >= 1L)
  reversed <- source_fixture_project(rev(inputs))
  y <- Neoantimon2:::source_extension_construct(reversed)
  expect_identical(x$canonical_events, y$canonical_events)
  expect_identical(vapply(x$hypotheses, `[[`, "", "transcript_structure_id"),
    vapply(y$hypotheses, `[[`, "", "transcript_structure_id"))
  alias_path <- tempfile("arriba-alias-", fileext = ".tsv")
  alias_lines <- readLines(inputs[[2L]]$path)
  alias_lines[[2L]] <- sub("^G1\\t", "G1_ALIAS\t", alias_lines[[2L]])
  writeLines(alias_lines, alias_path)
  alias <- inputs[[2L]]
  alias$input_id <- "arriba-alias"
  alias$path <- alias_path
  z <- Neoantimon2:::source_extension_construct(source_fixture_project(
    list(inputs[[1L]], alias)))
  expect_length(z$canonical_events, 1L)
})

test_that("fusion adapters fail unknown required headers", {
  path <- tempfile("unsupported-fusion-", fileext = ".tsv")
  writeLines(c("FusionName\tGene1\tGene2", "X--Y\tX\tY"), path)
  input <- list(input_id = "bad", input_role = "star_fusion",
    sample_id = "sample-1", resolved_path = path, version = "fixture")
  expect_error(Neoantimon2:::source_fusion_rows(input, "GRCh38.p14"),
    "Unsupported STAR-Fusion header")
})

test_that("fusion and explicit splice structures reach candidate results", {
  hla <- list("patient-1" = "HLA-A*02:01")
  fusion <- source_fixture_project(list(source_fixture_input("star-fusion.tsv",
    "star_fusion")), hla = hla)
  fusion <- neo_project(samples = fusion$samples, hla = hla, config = fusion$config,
    inputs = list(source_fixture_input("star-fusion.tsv", "star_fusion")),
    path = file.path(fusion$config$paths$run_root, "fusion-source-e2e"))
  fusion <- neo_run(fusion)
  rows <- neo_results(fusion)
  expect_gt(nrow(rows), 0L)
  expect_true(all(rows$source_type == "fusion"))
  expect_true(all(rows$fusion_partners == "G1--GS"))
  expect_true(all(grepl("chr1:8", rows$fusion_breakpoints, fixed = TRUE)))
  expect_true(all(rows$grading_status == "NOT_GRADED"))
  expect_true(length(neo_explain(fusion, candidate_id = rows$candidate_id[[1L]])$
    candidates[[1L]]$source_extension$provider_observations) >= 1L)
  source <- Neoantimon2:::source_read(fusion)
  prepared <- Neoantimon2:::predictor_prepare(source$candidates,
    "fixture", "mhc1_binding", predictor_test_capability("fixture"))
  peptide <- source$candidates[[1L]]$ligand_sequence
  allele <- names(prepared$batches)[[1L]]
  raw <- paste("Pos MHC Peptide Of Core Score_EL %Rank_EL Score_BA Affinity(nM) %Rank_BA",
    paste("1", allele, peptide, "1", peptide, "0.5", "1.2", "0.4", "123", "2.0"),
    sep = "\n")
  prediction <- Neoantimon2:::predictor_run(prepared,
    Neoantimon2:::predictor_artifact_root(fusion),
    fixture_raw = stats::setNames(list(raw), allele))
  expect_true(length(prediction$evidence) > 0L)
  expect_true(any(neo_results(fusion)$prediction_status == "SUCCESS"))
  explained <- neo_explain(fusion, candidate_id = prediction$evidence[[1L]]$candidate_id)
  expect_true(length(explained$candidates[[1L]]$source_extension$
    prediction_evidence$evidence) > 0L)

  splice <- source_fixture_project(list(source_fixture_input("splice-structure.tsv",
    "splice_structure")), short = TRUE, hla = hla)
  splice <- neo_project(samples = splice$samples, hla = hla, config = splice$config,
    inputs = list(source_fixture_input("splice-structure.tsv", "splice_structure")),
    path = file.path(splice$config$paths$run_root, "splice-source-e2e"))
  splice <- neo_run(splice)
  result <- neo_results(splice)
  expect_gt(nrow(result), 0L)
  expect_true(all(result$source_type == "novel_junction"))
  expect_true(all(result$splice_donor == "7"))
  expect_true(all(result$grading_status == "NOT_GRADED"))
  splice_source <- Neoantimon2:::source_read(splice)
  splice_prepared <- Neoantimon2:::predictor_prepare(splice_source$candidates,
    "fixture", "mhc1_binding", predictor_test_capability("fixture"))
  splice_allele <- names(splice_prepared$batches)[[1L]]
  splice_peptide <- splice_source$candidates[[1L]]$ligand_sequence
  splice_raw <- paste("Pos MHC Peptide Of Core Score_EL %Rank_EL Score_BA Affinity(nM) %Rank_BA",
    paste("1", splice_allele, splice_peptide, "1", splice_peptide,
      "0.5", "1.2", "0.4", "123", "2.0"), sep = "\n")
  splice_prediction <- Neoantimon2:::predictor_run(splice_prepared,
    Neoantimon2:::predictor_artifact_root(splice),
    fixture_raw = stats::setNames(list(splice_raw), splice_allele))
  expect_true(length(splice_prediction$evidence) > 0L)
  expect_identical(neo_results(splice)$prediction_status[[1L]], "SUCCESS")
  expect_true(length(neo_explain(splice, candidate_id = result$candidate_id[[1L]])$
    candidates[[1L]]$source_extension$prediction_evidence$evidence) > 0L)
})

test_that("SpliceAI prediction alone never reconstructs sequence", {
  p <- source_fixture_project(list(source_fixture_input("spliceai.vcf",
    "spliceai_vcf")))
  x <- Neoantimon2:::source_extension_construct(p)
  expect_length(x$splice_predictions, 1L)
  expect_false(x$splice_predictions[[1L]]$sequence_generating)
  expect_length(x$hypotheses, 0L)
  expect_length(x$origins, 0L)
  expect_length(x$candidates, 0L)
  bound <- neo_project(samples = p$samples, config = p$config,
    inputs = list(source_fixture_input("spliceai.vcf", "spliceai_vcf")),
    path = file.path(p$config$paths$run_root, "spliceai-evidence-only"))
  bound <- neo_run(bound)
  expect_equal(nrow(neo_results(bound)), 0L)
  expect_length(Neoantimon2:::source_read(bound)$splice_predictions, 1L)
})

test_that("STAR junction observations remain evidence only", {
  p <- source_fixture_project(list(source_fixture_input("SJ.out.tab",
    "star_junction")))
  x <- Neoantimon2:::source_extension_construct(p)
  expect_length(x$junction_observations, 1L)
  expect_identical(x$junction_observations[[1L]]$intron_first_base, 9L)
  expect_false(x$junction_observations[[1L]]$sequence_generating)
  expect_length(x$candidates, 0L)
})

test_that("fusion mapping follows coordinates and sequence, not caller frame", {
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv",
    "star_fusion")))
  x <- Neoantimon2:::source_extension_construct(p)
  expect_length(x$observations, 6L)
  no_model <- Filter(function(e) e$structure$genes[[2L]]$id == "GU.9",
    x$canonical_events)
  expect_identical(no_model[[1L]]$mapping_status, "NO_COMPATIBLE_TRANSCRIPT")
  inside <- Filter(function(e) e$structure$left$position == 7L &&
      e$structure$right$contig == "chrS",
    x$canonical_events)[[1L]]
  hypothesis <- Filter(function(h) h$source_event_id == inside$source_event_id,
    x$hypotheses)[[1L]]
  expect_identical(hypothesis$orf$frame_state, "out_of_frame")
  provider <- Filter(function(o) o$source_event_id == inside$source_event_id,
    x$observations)[[1L]]
  expect_identical(provider$provider_frame, "INFRAME")
  expect_true(length(hypothesis$orf$novel_aa) > 0L)
  expect_true(length(x$peptides) > 0L)
  intra <- Filter(function(e) e$structure$left$contig ==
    e$structure$right$contig, x$canonical_events)
  expect_true(any(vapply(intra, function(e) e$mapping_status == "MAPPED", TRUE)))
  ambiguous <- Filter(function(e) e$structure$left$position == 5L,
    x$canonical_events)[[1L]]
  expect_identical(ambiguous$transcript_hypothesis_status, "AMBIGUOUS")
  hypotheses <- Filter(function(h) h$source_event_id == ambiguous$source_event_id,
    x$hypotheses)
  expect_length(hypotheses, 2L)
  expect_false(identical(hypotheses[[1L]]$transcript_structure_id,
    hypotheses[[2L]]$transcript_structure_id))
  expect_false(identical(hypotheses[[1L]]$altered_transcript_id,
    hypotheses[[2L]]$altered_transcript_id))
  for (field in c("orf_hypothesis_id", "protein_origin_id"))
    expect_false(identical(hypotheses[[1L]]$orf[[field]], hypotheses[[2L]]$orf[[field]]))
  shared <- Filter(function(p) p$source_event_id == ambiguous$source_event_id,
    x$peptides)
  expect_gte(length(shared), 2L)
  expect_identical(shared[[1L]]$peptide_key, shared[[2L]]$peptide_key)
  expect_false(identical(shared[[1L]]$origin_id, shared[[2L]]$origin_id))
})

test_that("fusion without retained annotated start has no ORF or peptide", {
  p <- source_fixture_project(list(source_fixture_input("star-fusion.tsv",
    "star_fusion")))
  bundle <- Neoantimon2:::reference_bundle(p, retain_indexes = TRUE)
  reference <- Neoantimon2:::event_reference_open(bundle)
  on.exit(Neoantimon2:::event_reference_close(reference), add = TRUE)
  models <- Neoantimon2:::source_model_catalog(bundle,
    Neoantimon2:::source_fusion_rows(p$inputs[[1L]], "GRCh38.p14"))
  sequences <- lapply(models, Neoantimon2:::source_model_sequence,
    bundle = bundle, reference = reference)
  left <- sequences[["TA.1"]]
  right <- sequences[["TD.1"]]
  left$coding_start <- 5L
  left$coding_start_coordinate <- left$coordinates[[5L]]
  event <- Neoantimon2:::source_fusion_rows(p$inputs[[1L]],
    "GRCh38.p14")[[1L]]
  event$structure$left$position <- 3L
  altered <- Neoantimon2:::source_fusion_structure(event, left, right, bundle)
  expect_true(nzchar(altered$sequence))
  expect_identical(altered$status, "ORF_UNAVAILABLE_START_LOST")
  orf <- Neoantimon2:::source_orf(event, altered, "lost-start")
  expect_identical(orf$status, "UNAVAILABLE")
  expect_length(Neoantimon2:::source_peptide_windows(orf,
    Neoantimon2:::peptide_policy()), 0L)
})

test_that("explicit splice coordinates control donor, acceptor and intron", {
  p <- source_fixture_project(list(source_fixture_input("splice-cases.tsv",
    "splice_structure")))
  x <- Neoantimon2:::source_extension_construct(p)
  by_type <- function(type) {
    e <- Filter(function(z) z$source_type == type, x$observations)[[1L]]
    Filter(function(z) z$source_event_id == e$source_event_id,
      x$hypotheses)[[1L]]
  }
  expect_identical(by_type("alternative_donor")$orf$frame_state, "out_of_frame")
  expect_identical(by_type("alternative_acceptor")$orf$frame_state, "out_of_frame")
  expect_identical(by_type("retained_intron")$orf$frame_state, "in_frame")
  retained <- Filter(function(z) z$structure$source_type == "retained_intron" &&
    z$structure$strand == "-", x$canonical_events)[[1L]]
  retained_orf <- Filter(function(z) z$source_event_id == retained$source_event_id,
    x$hypotheses)[[1L]]$orf
  expect_identical(retained_orf$frame_state, "out_of_frame")
  minus <- Filter(function(z) z$structure$strand == "-", x$canonical_events)
  expect_identical(minus[[1L]]$mapping_status, "MAPPED")
  absent <- Filter(function(z) z$structure$gene_id == "GU.9", x$canonical_events)
  expect_identical(absent[[1L]]$mapping_status, "NO_COMPATIBLE_TRANSCRIPT")
  ambiguous <- Filter(function(z) z$structure$donor == 4L,
    x$canonical_events)
  expect_identical(ambiguous[[1L]]$transcript_hypothesis_status, "AMBIGUOUS")
})

test_that("exon skip uses annotated flanks and translated frame", {
  p <- source_fixture_project(list(source_fixture_input("splice-structure.tsv",
    "splice_structure")))
  bundle <- Neoantimon2:::reference_bundle(p)
  reference <- Neoantimon2:::event_reference_open(bundle)
  on.exit(Neoantimon2:::event_reference_close(reference), add = TRUE)
  make_model <- function(middle_end) {
    exons <- data.frame(start = c(1, 16, 26), end = c(9, middle_end, 52))
    coordinates <- unlist(Map(seq.int, exons$start, exons$end), use.names = FALSE)
    sequence <- paste(vapply(seq_len(nrow(exons)), function(i)
      Neoantimon2:::event_reference_fetch(reference, "chrF",
        exons$start[[i]], exons$end[[i]]), ""), collapse = "")
    list(model = list(gene_id = "GF.1", contig = "chrF", strand = "+",
      transcript_id = paste0("manual-", middle_end), exons = exons),
      sequence = sequence, coordinates = coordinates, coding_start = 1L,
      coding_start_coordinate = 1L, sec_sites = list())
  }
  event <- list(source_type = "exon_skip", source_event_id = "manual-skip",
    structure = list(source_type = "exon_skip", gene_id = "GF.1",
      contig = "chrF", strand = "+", donor = 9L, acceptor = 26L,
      transcript_id = NULL))
  in_frame <- Neoantimon2:::source_splice_structure(event, make_model(24), reference)
  shifted <- Neoantimon2:::source_splice_structure(event, make_model(23), reference)
  in_orf <- Neoantimon2:::source_orf(event, in_frame, "in")
  expect_identical(in_orf$frame_state,
    "in_frame")
  expect_identical(Neoantimon2:::source_orf(event, shifted, "shift")$frame_state,
    "out_of_frame")
  expect_true(length(in_frame$coordinates) < length(make_model(24)$coordinates))
  expect_length(in_frame$novel_nt_intervals, 0L)
  expect_length(in_orf$novel_aa, 0L)
  expect_length(in_orf$inserted_sequence_aa, 0L)
  skip_peptides <- Neoantimon2:::source_peptide_windows(in_orf,
    Neoantimon2:::peptide_policy(list(class_i_lengths = list(3L),
      class_ii_lengths = list(4L))))
  expect_true(length(skip_peptides) > 0L)
  expect_true(all(vapply(skip_peptides, function(x)
    x$junction_crossing || x$novel_residue, TRUE)))
  expect_true(all(vapply(skip_peptides, `[[`, TRUE, "junction_crossing")))
  expect_false(any(vapply(skip_peptides, function(x) x$start_aa >= 4L, TRUE)))
  lost <- make_model(24)
  lost$coding_start <- match(16L, lost$coordinates)
  lost$coding_start_coordinate <- 16L
  lost_structure <- Neoantimon2:::source_splice_structure(event, lost, reference)
  expect_identical(lost_structure$status, "ORF_UNAVAILABLE_START_LOST")
  expect_length(Neoantimon2:::source_orf(event, lost_structure, "lost")$peptides, 0L)
})

test_that("retained intron translates real stop and shifted open tail", {
  make_case <- function(intron) {
    upstream <- paste0("ATG", paste(rep("AAA", 8L), collapse = ""))
    downstream <- paste(rep("CCC", 9L), collapse = "")
    genome <- paste0(upstream, intron, downstream)
    path <- tempfile("mini-intron-", fileext = ".fa")
    writeLines(c(">chrMini", genome), path)
    reference <- list(con = file(path, "rb"), fai = data.frame(
      contig = "chrMini", length = nchar(genome), offset = 9,
      line_bases = nchar(genome), line_width = nchar(genome) + 1L))
    exons <- data.frame(start = c(1L, 28L + nchar(intron)),
      end = c(27L, 27L + nchar(intron) + 27L))
    model <- list(model = list(gene_id = "GMINI", contig = "chrMini",
      strand = "+", transcript_id = "TXMINI", exons = exons),
      sequence = paste0(upstream, downstream),
      coordinates = c(1:27, seq.int(exons$start[[2L]], exons$end[[2L]])),
      coding_start = 1L, coding_start_coordinate = 1L, sec_sites = list())
    event <- list(source_type = "retained_intron", source_event_id = "mini",
      structure = list(source_type = "retained_intron", gene_id = "GMINI",
        contig = "chrMini", strand = "+", donor = 27L,
        acceptor = exons$start[[2L]], transcript_id = "TXMINI",
        retained_start = 28L, retained_end = exons$start[[2L]] - 1L))
    altered <- Neoantimon2:::source_splice_structure(event, model, reference)
    close(reference$con)
    Neoantimon2:::source_orf(event, altered, paste0("mini-", intron))
  }
  stopped <- make_case("TAA")
  expect_identical(stopped$termination, "STOP_CODON")
  expect_identical(stopped$frame_state, "in_frame")
  expect_equal(nchar(stopped$protein), 9L)
  expect_length(stopped$inserted_sequence_aa, 0L)
  expect_length(stopped$novel_aa, 0L)
  stopped_shifted <- make_case("TAAA")
  expect_identical(stopped_shifted$termination, "STOP_CODON")
  expect_length(stopped_shifted$novel_aa, 0L)
  expect_length(Neoantimon2:::source_peptide_windows(stopped_shifted,
    Neoantimon2:::peptide_policy()), 0L)
  shifted <- make_case("AAAA")
  expect_identical(shifted$frame_state, "out_of_frame")
  expect_true(shifted$termination %in% c("TRANSCRIPT_END_NO_STOP",
    "INCOMPLETE_TERMINAL_CODON"))
  expect_gt(length(shifted$novel_aa), 0L)
})

test_that("fusion in-frame novelty remains junction-specific", {
  protein <- "MKPGKPGKPGKPGKPGKPGK"
  in_frame <- list(status = "TRANSLATED", protein = protein,
    junction_aa = list(10L), novel_aa = list(), frame_state = "in_frame")
  policy <- Neoantimon2:::peptide_policy(list(class_i_lengths = list(3L),
    class_ii_lengths = list(4L)))
  windows <- Neoantimon2:::source_peptide_windows(in_frame, policy)
  expect_true(length(windows) > 0L)
  expect_true(all(vapply(windows, function(p)
    p$start_aa <= 10L && p$end_aa >= 11L, TRUE)))
  shifted <- in_frame
  shifted$frame_state <- "out_of_frame"
  shifted$novel_aa <- as.list(11:20)
  tail <- Neoantimon2:::source_peptide_windows(shifted, policy)
  expect_true(any(vapply(tail, function(p)
    p$start_aa >= 12L && !p$junction_crossing, TRUE)))
})

# Real-shaped deterministic genome fixture; these are specified structures,
# not patient observations. The retained region encodes 14 complete residues.
source_inserted_fixture <- function(phase = 0L, strand = "+") {
  path <- testthat::test_path("..", "fixtures", "source", "inserted-splice.fa")
  fai <- Neoantimon2:::reference_fai(paste0(path, ".fai"), path)
  if (strand == "-") {
    genome <- Neoantimon2:::reconstruction_reverse_complement(readLines(path)[[2L]])
    path <- tempfile(fileext = ".fa")
    writeLines(c(">chrInserted", genome), path)
  }
  reference <- list(con = file(path, "rb"), fai = fai)
  exons <- data.frame(start = c(1L, 79L + phase), end = c(36L + phase, 117L))
  if (strand == "-") exons <- data.frame(start = 118L - rev(exons$end),
    end = 118L - rev(exons$start))
  coordinates <- Neoantimon2:::translation_coordinates(exons, strand)
  sequence <- paste0(vapply(coordinates, function(p)
    Neoantimon2:::event_reference_fetch(reference, "chrInserted", p, p), ""),
    collapse = "")
  if (strand == "-") sequence <- chartr("ACGT", "TGCA", sequence)
  start <- 1L
  model <- list(model = list(gene_id = "GINSERT", contig = "chrInserted",
    strand = strand, transcript_id = "TXINSERT", exons = exons),
    sequence = sequence, coordinates = coordinates, coding_start = start,
    coding_start_coordinate = coordinates[[start]], sec_sites = list())
  list(model = model, reference = reference)
}

test_that("in-frame inserted splice sequence emits internal novel peptides", {
  fixture <- source_inserted_fixture()
  on.exit(close(fixture$reference$con), add = TRUE)
  events <- Neoantimon2:::source_splice_rows(list(input_id = "inserted",
    sample_id = "sample-1", version = "fixture-v1", resolved_path =
      testthat::test_path("..", "fixtures", "source", "inserted-splice.tsv")),
    "GRCh38.p14")
  policy <- Neoantimon2:::peptide_policy(list(class_i_lengths = list(8L),
    class_ii_lengths = list(13L)))
  for (event in events) {
    altered <- Neoantimon2:::source_splice_structure(event, fixture$model,
      fixture$reference)
    orf <- Neoantimon2:::source_orf(event, altered, event$source_event_id)
    interval <- altered$novel_nt_intervals[[1L]]
    retained <- event$source_type == "retained_intron"
    expect_identical(interval$start_nt, 37L)
    expect_identical(interval$end_nt, if (retained) 78L else 72L)
    expect_identical(interval$reference_coordinates, as.list(if (retained)
      37:78 else if (event$source_type == "alternative_donor") 37:72 else 43:78))
    expect_identical(interval$contig, "chrInserted")
    expect_identical(interval$strand, "+")
    expect_identical(orf$frame_state, "in_frame")
    expect_identical(orf$termination, "STOP_CODON")
    expect_identical(unlist(orf$inserted_sequence_aa), if (retained) 13:26 else 13:24)
    expect_identical(orf$novel_aa, orf$inserted_sequence_aa)
    windows <- Neoantimon2:::source_peptide_windows(orf, policy)
    internal <- Filter(function(p) p$start_aa == 14L && p$end_aa == 21L, windows)
    expect_length(internal, 1L)
    expect_true(internal[[1L]]$novel_residue)
    expect_false(internal[[1L]]$junction_crossing)
    expect_identical(internal[[1L]]$reference_comparison,
      "inserted_sequence_no_single_reference")
    expect_true(any(vapply(windows, `[[`, TRUE, "junction_crossing")))
    expect_true(any(vapply(windows, function(p)
      p$start_aa < 13L && p$end_aa >= 13L && p$novel_residue, TRUE)))
    expect_false(any(vapply(windows, function(p)
      p$end_aa <= 12L || p$start_aa > max(unlist(orf$novel_aa)), TRUE)))
    # Exact self matching is independent of structural novelty.
    proteome <- tempfile(fileext = ".fa")
    writeLines(c(">unrelated_reference_protein", internal[[1L]]$sequence), proteome)
    self <- Neoantimon2:::peptide_self_search(internal[[1L]]$sequence,
      proteome, list(), sec_encoding = "LITERAL_U")
    expect_true(self[[internal[[1L]]$sequence]]$exact_match)
    project <- source_fixture_project(list(), hla = list("patient-1" = "HLA-A*02:01"))
    origin <- Neoantimon2:::source_origin(project, event, "inserted-fixture",
      altered, orf, internal[[1L]])
    expect_null(origin$wt_peptide_sequence)
    expect_identical(origin$wt_comparison_status, "inserted_sequence_no_single_reference")
  }
})

test_that("inserted nucleotide overlap includes both boundary codons", {
  for (phase in 1:2) {
    fixture <- source_inserted_fixture(phase)
    event <- list(source_type = "retained_intron", structure = list(
      source_type = "retained_intron", gene_id = "GINSERT", contig = "chrInserted",
      strand = "+", transcript_id = "TXINSERT", donor = 36L + phase,
      acceptor = 79L + phase, retained_start = 37L + phase,
      retained_end = 78L + phase))
    altered <- Neoantimon2:::source_splice_structure(event, fixture$model,
      fixture$reference)
    close(fixture$reference$con)
    orf <- Neoantimon2:::source_orf(event, altered, paste0("boundary-", phase))
    expect_identical(orf$frame_state, "in_frame")
    expect_identical(unlist(orf$inserted_sequence_aa), 13:27)
    expect_identical(unlist(orf$novel_aa), 13:27)
    expect_false(28L %in% unlist(orf$novel_aa))
  }
})

test_that("minus-strand inserted intervals retain oriented genomic provenance", {
  fixture <- source_inserted_fixture(strand = "-")
  on.exit(close(fixture$reference$con), add = TRUE)
  event <- list(source_type = "retained_intron", structure = list(
    source_type = "retained_intron", gene_id = "GINSERT", contig = "chrInserted",
    strand = "-", transcript_id = "TXINSERT", donor = 82L, acceptor = 39L,
    retained_start = 40L, retained_end = 81L))
  altered <- Neoantimon2:::source_splice_structure(event, fixture$model,
    fixture$reference)
  interval <- altered$novel_nt_intervals[[1L]]
  expect_identical(interval$reference_coordinates, as.list(81:40))
  expect_identical(interval$start_nt, 37L)
  expect_identical(interval$end_nt, 78L)
  orf <- Neoantimon2:::source_orf(event, altered, "minus-inserted")
  expect_identical(unlist(orf$novel_aa), 13:26)
  expect_identical(substring(orf$protein, 13L, 26L), "AGSVLDEFRYTHQN")
})

test_that("deletion-only donor and acceptor do not invent inserted novelty", {
  fixture <- source_inserted_fixture()
  on.exit(close(fixture$reference$con), add = TRUE)
  for (type in c("alternative_donor", "alternative_acceptor")) {
    event <- list(source_type = type, structure = list(source_type = type,
      gene_id = "GINSERT", contig = "chrInserted", strand = "+",
      transcript_id = "TXINSERT", donor = if (type == "alternative_donor") 33L else 36L,
      acceptor = if (type == "alternative_acceptor") 82L else 79L))
    altered <- Neoantimon2:::source_splice_structure(event, fixture$model,
      fixture$reference)
    orf <- Neoantimon2:::source_orf(event, altered, type)
    expect_length(altered$novel_nt_intervals, 0L)
    expect_identical(orf$frame_state, "in_frame")
    expect_length(orf$novel_aa, 0L)
    windows <- Neoantimon2:::source_peptide_windows(orf, Neoantimon2:::peptide_policy())
    expect_true(length(windows) > 0L)
    expect_true(all(vapply(windows, `[[`, TRUE, "junction_crossing")))
  }
})

test_that("source biological IDs survive additive overlay evolution", {
  kinds <- c("source_event_id", "fusion_event_id", "transcript_structure_id",
    "altered_transcript_id", "orf_hypothesis_id", "protein_origin_id")
  payload <- list(structure = "unchanged", transcripts = list("A", "B"))
  before <- lapply(kinds, Neoantimon2:::source_id, payload = payload)
  expected <- lapply(kinds, function(kind) paste0(kind, ":",
    Neoantimon2:::infra_hash(list(version = "source-biological-id-v1",
      kind = kind, payload = payload))))
  expect_identical(before, expected)
  expect_identical(Neoantimon2:::source_identity_schema_version(), "source-biological-id-v1")
  p <- source_fixture_project(list(source_fixture_input("star-fusion.tsv", "star_fusion")),
    hla = list("patient-1" = "HLA-A*02:01"))
  old <- Neoantimon2:::source_extension_construct(p)
  testthat::local_mocked_bindings(source_extension_version = function() "source-event-2.1.0",
    .package = "Neoantimon2")
  expect_identical(lapply(kinds, Neoantimon2:::source_id, payload = payload), before)
  new <- Neoantimon2:::source_extension_construct(p)
  expect_identical(new$schema_version, "source-event-2.1.0")
  expect_identical(new$identity_schema_version, old$identity_schema_version)
  for (field in c("canonical_events", "hypotheses", "peptides", "origins", "candidates"))
    expect_identical(new[[field]], old[[field]])
})

test_that("provider evidence and field order do not perturb biological IDs", {
  input <- source_fixture_input("arriba.tsv", "arriba")
  original <- source_fixture_project(list(input), hla = list("patient-1" = "HLA-A*02:01"))
  before <- Neoantimon2:::source_extension_construct(original)
  fields <- lapply(readLines(input$path), function(line)
    strsplit(line, "\t", fixed = TRUE)[[1L]])
  header <- sub("^#", "", fields[[1L]])
  fields[[1L]] <- header
  fields[[2L]][match("split_reads1", header)] <- "101"
  fields[[2L]][match("confidence", header)] <- "low"
  changed <- tempfile(fileext = ".tsv")
  writeLines(vapply(fields, function(row)
    paste(c(rev(row), "additive_metadata"), collapse = "\t"), ""), changed)
  input$path <- changed
  after <- Neoantimon2:::source_extension_construct(source_fixture_project(list(input),
    hla = list("patient-1" = "HLA-A*02:01")))
  expect_false(identical(before$observations[[1L]]$observation_id,
    after$observations[[1L]]$observation_id))
  expect_false(identical(before$observations[[1L]]$support, after$observations[[1L]]$support))
  expect_identical(before$canonical_events[[1L]]$source_event_id,
    after$canonical_events[[1L]]$source_event_id)
  for (field in c("transcript_structure_id", "altered_transcript_id"))
    expect_identical(before$hypotheses[[1L]][[field]], after$hypotheses[[1L]][[field]])
  expect_identical(before$hypotheses[[1L]]$orf, after$hypotheses[[1L]]$orf)
  for (field in c("peptide_key", "sample_peptide_id"))
    expect_identical(vapply(before$origins, `[[`, "", field),
      vapply(after$origins, `[[`, "", field))
  for (field in c("candidate_key", "candidate_id"))
    expect_identical(vapply(before$candidates, `[[`, "", field),
      vapply(after$candidates, `[[`, "", field))
  # Candidate IDs from the approved pre-fix fixture output remain exact.
  expect_setequal(vapply(after$candidates, `[[`, "", "candidate_id"), c(
    "candidate_id:69f27013477f4c1d5d5e24b5c42b616966e7377cb2f3041174eda5da723f4718",
    "candidate_id:0398205cb2a1b1571a688d0f1b1965161a296bf313d0795e26c7242eaeaf752a",
    "candidate_id:a3bd6cbc37be2941f6b887a11d585d980e40b9888dba4c10d17eced7f5908818"))
})

test_that("frozen peptide grouping retains independent source origins", {
  contract <- Neoantimon2:::peptide_contract()
  sequence <- "MKPGKPGK"
  key <- Neoantimon2:::biological_id("peptide_key",
    list(ligand_sequence = sequence), contract)
  sample <- Neoantimon2:::biological_id("sample_peptide_id",
    list(context_id = "somatic:patient-1", patient_id = "patient-1",
      sample_id = "sample-1", peptide_key = key), contract)
  template <- list(transcript_id = "TX", transcript_version = NULL,
    reconstructed_sequence_checksum = "checksum", peptide_start_aa = 1L,
    peptide_end_aa = 8L, source_event_keys = list("small-variant-event"),
    phase_namespace = NULL, phase_set = NULL, haplotype_id = "haplotype",
    source_subject_id = "patient-1", source_antigen_key = NULL,
    scenario_id = "default")
  origins <- lapply(c("small_variant", "fusion", "splice"), function(type) {
    x <- template
    x$source_event_keys <- list(type)
    x$source_antigen_key <- type
    Neoantimon2:::biological_id("origin_id",
      list(sample_peptide_id = sample, origin_identity = x), contract)
  })
  expect_length(unique(unlist(origins)), 3L)
  candidate <- function() Neoantimon2:::biological_id("candidate_id",
    list(context_id = "somatic:patient-1", sample_id = "sample-1",
      candidate_key = Neoantimon2:::biological_id("candidate_key",
        list(species = "NCBITaxon:9606", hla_class = "I",
          ligand_sequence = sequence, mhc_key = "HLA-A*02:01"), contract)), contract)
  expect_identical(candidate(), candidate())
})

test_that("paired BND reaches the shared readback, origins and reporting route", {
  input <- source_fixture_input("savana-bnd.vcf", "somatic_sv_vcf")
  input$vcf_sample_id <- "fixture-tumor"
  input$binding_reason <- "Author-declared synthetic sample mapping"
  hla <- list("patient-1" = c("HLA-A*02:01", "HLA-DRA*01:01~HLA-DRB1*01:01"))
  p <- neo_run(source_fixture_project(list(input), hla = hla))
  x <- Neoantimon2:::source_read(p)
  expect_equal(length(x$observations), 4L)
  expect_setequal(vapply(x$observations, `[[`, "", "observed_status"),
    c("STRUCTURAL_HYPOTHESIS", "UNPAIRED_BREAKEND", "UNSUPPORTED_SV_TYPE"))
  translated <- Filter(function(z) identical(z$status, "TRANSLATED"), x$hypotheses)
  expect_length(translated, 1L)
  expect_identical(translated[[1L]]$orf$frame_state, "in_frame")
  expect_identical(translated[[1L]]$altered_transcript$junction_nt, c(15L, 39L))
  results <- neo_results(p)
  expect_setequal(results$hla_class, c("I", "II"))
  expect_true("MKPGKAAAAAAAAMK" %in% results$ligand_sequence)
  expect_true("PGKAAAAA" %in% results$ligand_sequence)
  expect_true(all(results$grading_status == "NOT_GRADED"))
  origins <- neo_origins(p)
  expect_gt(nrow(origins), 0L)
  expect_true(all(origins$sequence_certainty == "STRUCTURAL_HYPOTHESIS"))
  expect_setequal(unlist(results$origin_ids), origins$origin_id)
  expect_identical(neo_results(neo_project(path = p$path)), results)
  bundle <- neo_report_bundle(p)
  expect_equal(nrow(bundle$tables$source_observations), 4L)
  expect_equal(nrow(bundle$tables$source_hypotheses), 2L)
  exported <- neo_export_bundle(p)
  expect_identical(exported$graph$annotations$source, Neoantimon2:::external_plain(x))
  expect_identical(neo_export_bundle(neo_project(path = p$path))$manifest, exported$manifest)
  held <- neo_run(source_fixture_project(list(input)))
  hold <- Neoantimon2:::source_read(held)
  expect_length(hold$candidates, 0L)
  expect_gt(length(hold$observations), 0L)
  expect_identical(neo_export_bundle(held)$graph$annotations$source, Neoantimon2:::external_plain(hold))
})

test_that("breakend ALT retains the correct sides and insertion direction", {
  cases <- c("AGC[c:1[", "AGC]c:1]", "[c:1[GCA", "]c:1]GCA")
  parsed <- lapply(cases, Neoantimon2:::source_bnd_alt, ref = "A")
  expect_identical(vapply(parsed, `[[`, TRUE, "local_low"), c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(vapply(parsed, `[[`, TRUE, "mate_low"), c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(vapply(parsed, `[[`, "", "insertion"), rep("GC", 4L))
  expect_null(Neoantimon2:::source_bnd_alt("A[c:1]", "A"))
})

test_that("sequence declarations retain reference and supplied window provenance", {
  fragment <- tempfile(fileext = ".tsv")
  writeLines(c("record_id\tgroup_id\tsequence\tstrand\treading_frame\treference_protein_id\treference_start_aa",
    "matched\tgroup\tAUGAAACCUGGGAAACCUGGGAAACCU\t+\t1\tPF.1\t1",
    "changed\tgroup\tATGAAACCTGGGAAACCAGGGAAATTT\t+\t1\tPF.1\t1",
    "no-reference\tgroup\tGGGTTTCCCGGGTTTCCCGGGTTTCCCGGGTTTGGCCAT\t-\t1\t.\t.",
    "ambiguous\tgroup\tNNNNNN\t+\t1\t.\t."), fragment)
  scan <- tempfile(fileext = ".tsv")
  writeLines(c("record_id\tgroup_id\ttranscript_id\tregion\tstart_nt\tend_nt\treading_frame",
    "cds\tref\tTF.1\tCDS\t.\t.\t.",
    "short\tref\tTA.1\tTRANSCRIPT\t1\t3\t1"), scan)
  make_input <- function(path, role) list(input_id = role, input_role = role,
    sample_id = "sample-1", version = "synthetic", path = path)
  hla <- list("patient-1" = c("HLA-A*02:01", "HLA-DRA*01:01~HLA-DRB1*01:01"))
  project <- neo_run(source_fixture_project(list(make_input(fragment, "nucleic_acid_fragment"),
    make_input(scan, "transcript_scan")), hla = hla))
  origins <- neo_origins(project)
  expect_true("MKPGKPGK" %in% origins$peptide_sequence[origins$wt_definition == "REFERENCE_SCAN"])
  expect_true("KPGKPGKF" %in% origins$peptide_sequence[origins$wt_definition == "REFERENCE_DIFFERENT"])
  expect_true("KPGKPGKP" %in% origins$wt_peptide_sequence[origins$wt_definition == "REFERENCE_DIFFERENT"])
  expect_true("MAKPGKPGKPGKP" %in% origins$peptide_sequence[
    origins$wt_definition == "REFERENCE_UNCOMPARABLE"])
  expect_false(any(origins$wt_definition == "REFERENCE_MATCH"))
  ext <- Neoantimon2:::source_read(project)
  expect_true("AMBIGUOUS_CODON" %in% vapply(ext$hypotheses, `[[`, "", "status"))
  expect_true(any(vapply(ext$hypotheses, function(x)
    identical(x$orf$reference_comparison, "REFERENCE_MATCH"), TRUE)))
  expect_equal(nrow(neo_report_bundle(project)$tables$source_observations), 6L)
  expect_identical(neo_origins(neo_project(path = project$path)), origins)
})

test_that("long reference scan enumerates all overlapping windows", {
  reference <- paste0(strrep("MKPG", 600L), "ACDEFGHIKLMNPQR")
  windows <- Neoantimon2:::source_sequence_windows(list(protein = reference),
    list(comparison = "REFERENCE_SCAN", differences = integer()), list(class_ii_lengths = 15L))
  expect_length(windows, 2401L)
  expect_identical(windows[[2401L]]$sequence, "ACDEFGHIKLMNPQR")
  expect_identical(windows[[2401L]]$start_aa, 2401L)
})

test_that("Source sequence window visitor preserves order, differences and WT", {
  ns <- asNamespace("Neoantimon2")
  protein <- paste(rep("ACDEFGHIKLMNPQRSTVWY", 220L), collapse = "")
  orf <- list(protein = protein)
  policy <- list(class_ii_lengths = 15L)
  unchanged <- list(comparison = "REFERENCE_MATCH", reference = protein, differences = integer())
  expect_identical(ns$source_visit_sequence_windows(orf, unchanged, policy, function(x) stop("unexpected")), 0)
  item <- list(comparison = "REFERENCE_DIFFERENT", reference = protein,
    differences = c(1L, 7L, 4100L, 4399L, NA_integer_))
  expected <- ns$source_sequence_windows(orf, item, policy)
  actual <- list()
  n <- ns$source_visit_sequence_windows(orf, item, policy, function(row)
    actual[[length(actual) + 1L]] <<- row, batch = 7L)
  expect_identical(actual, expected)
  expect_identical(n, as.numeric(length(expected)))
  expect_true(all(vapply(actual, function(x) identical(x$sequence, x$wt_sequence), TRUE)))
  starts <- vapply(actual, `[[`, 0L, "start_aa")
  expect_true(all(vapply(starts, function(i) any(c(1L, 7L, 4100L, 4399L) >= i &
    c(1L, 7L, 4100L, 4399L) < i + 15L), TRUE)))
  expect_error(ns$source_visit_sequence_windows(orf, item, policy, identity, batch = 0L),
    "Invalid source sequence window batch")
  item$differences <- integer()
  expect_error(ns$source_sequence_windows(orf, item, policy), "invalid substring arguments")
})

test_that("Source ORF visitor preserves novel, junction and insertion annotations", {
  ns <- asNamespace("Neoantimon2")
  orf <- list(status = "TRANSLATED", protein = "ACDEFGHIKLMNPQ",
    novel_aa = list(4L), inserted_sequence_aa = list(4L),
    junction_aa = list(7L), frame_state = "out_of_frame")
  policy <- list(class_i_lengths = 8L, class_ii_lengths = integer())
  rows <- list()
  count <- ns$source_visit_peptide_windows(orf, policy, function(row)
    rows[[length(rows) + 1L]] <<- row)
  expect_identical(count, 7)
  expect_identical(vapply(rows, `[[`, 0L, "start_aa"), 1:7)
  expect_true(rows[[1L]]$novel_residue)
  expect_true(rows[[1L]]$junction_crossing)
  expect_identical(rows[[1L]]$reference_comparison, "inserted_sequence_no_single_reference")
  expect_identical(rows[[5L]]$reference_comparison, "junction_no_single_reference")
})

test_that("Source window progress retains scientific results and timing fields", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion.tsv", "star_fusion")),
    hla = list("patient-1" = "HLA-A*02:01"))
  expected <- ns$source_extension_construct(p)
  log <- tempfile(fileext = ".jsonl")
  on.exit(unlink(log), add = TRUE)
  testthat::local_mocked_bindings(run_progress_path = function(project) log, .package = "Neoantimon2")
  actual <- ns$source_extension_construct(p)
  expect_identical(actual, expected)
  events <- lapply(readLines(log), jsonlite::fromJSON, simplifyVector = FALSE)
  done <- Filter(function(x) identical(x$stage, "source_hypotheses") &&
    identical(x$status, "COMPLETED"), events)
  expect_length(done, 1L)
  expect_gte(done[[1L]]$windows, length(actual$origins))
  for (field in c("windows_wall_sec", "windows_wall_sec_cpu", "origins_wall_sec", "origins_wall_sec_cpu"))
    expect_gte(done[[1L]][[field]], 0)
})

test_that("direct VCF indels retain translated peptides and WT comparison policy", {
  cases <- list(
    list(alt = "ACCC", ligand = "MKPPGKPG", frameshift = FALSE),
    list(alt = "AA", ligand = "MKTRETRE", frameshift = TRUE))
  for (case in cases) {
    path <- tempfile(fileext = ".vcf")
    writeLines(c("##fileformat=VCFv4.2", "##reference=GRCh38.p14",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\tTUMOR",
      paste("chrW", 6, "indel", "A", case$alt, ".", "PASS", ".", "GT", "0/0", "0/1",
        sep = "\t")), path)
    input <- list(input_role = "somatic_vcf", input_id = "indel", sample_id = "sample-1",
      path = path, vcf_sample_id = "TUMOR", binding_reason = "Fixed fixture's tumor column")
    p <- neo_run(source_fixture_project(list(input), hla = list("patient-1" = "HLA-A*02:01")))
    result <- neo_results(p)
    match <- neo_origins(p, peptide = case$ligand)
    expect_gt(nrow(match), 0L)
    expect_true(case$ligand %in% result$ligand_sequence)
    if (case$frameshift) {
      expect_true(all(is.na(match$wt_peptide_sequence)))
      expect_true(all(match$wt_comparison_status != "COORDINATE_ALIGNED"))
    } else {
      expect_true("KPGKPGKP" %in% neo_origins(p)$wt_peptide_sequence ||
        "JUNCTION_INTERVAL" %in% match$wt_comparison_status)
    }
    expect_identical(neo_results(neo_project(path = p$path)), result)
  }
})

test_that("opposite-strand BND introns use the retained annotated exon boundaries", {
  left <- list(model = list(contig = "chrL", strand = "-"), sequence = "ATGAAACCC",
    coordinates = c(30L:25L, 20L:18L), coding_start = 1L)
  right <- list(model = list(contig = "chrR", strand = "+"), sequence = "ATGGGGTAA",
    coordinates = c(40L:42L, 50L:55L), coding_start = 1L)
  event <- list(source_type = "fusion", structure = list(evidence_type = "STRUCTURAL_HYPOTHESIS",
    left = list(contig = "chrL", position = 22L, strand = "-"),
    right = list(contig = "chrR", position = 45L, strand = "+"), insertion = ""))
  transcript <- Neoantimon2:::source_fusion_structure(event, left, right, NULL)
  expect_identical(transcript$junction_basis, "ANNOTATED_INTRON_BOUNDARIES")
  expect_identical(transcript$sequence, "ATGAAAGGGTAA")
  expect_identical(transcript$coordinates, c(30L:25L, 50L:55L))
  orf <- Neoantimon2:::source_orf(event, transcript, "synthetic-test")
  expect_identical(orf$protein, "MKG")
  expect_identical(orf$frame_state, "in_frame")
  event$structure$insertion <- "A"
  expect_null(Neoantimon2:::source_fusion_structure(event, left, right, NULL))
  event$structure$insertion <- ""
  event$structure$right$position <- 50L
  expect_null(Neoantimon2:::source_fusion_structure(event, left, right, NULL))
})

test_that("Severus 1.7 recovers oriented anchors and shares the exact SAVANA junction", {
  sev <- source_fixture_input("severus_somatic.vcf", "somatic_sv_vcf")
  sev$version <- "1.7"
  sev$vcf_sample_id <- "severus-tumor"
  sev$binding_reason <- "Author-declared tumor-to-sample mapping"
  sav <- source_fixture_input("savana-severus-shared.vcf", "somatic_sv_vcf")
  sav$vcf_sample_id <- "fixture-tumor"
  sav$binding_reason <- "Author-declared matching tumor sample"
  hla <- list("patient-1" = c("HLA-A*02:01", "HLA-DRA*01:01~HLA-DRB1*01:01"))
  p <- neo_run(source_fixture_project(list(sev, sav), hla = hla))
  x <- Neoantimon2:::source_read(p)
  valid <- Filter(function(x) x$observed_status == "STRUCTURAL_HYPOTHESIS", x$observations)
  expect_length(valid, 8L)
  matched <- Filter(function(z) z$source_record_id %in% c("SA", "severus_BND_shared_1"), valid)
  expect_length(unique(vapply(matched, `[[`, "", "source_event_id")), 1L)
  expect_setequal(vapply(matched, `[[`, "", "provider"), c("SAVANA", "Severus"))
  s <- Filter(function(z) z$provider == "Severus", matched)[[1L]]
  expect_identical(s$reference_anchors$mate$reported_position, 3L)
  expect_identical(s$reference_anchors$mate$position, 4L)
  expect_identical(s$reference_anchors$mate$reported_ref, "N")
  expect_identical(s$reference_anchors$mate$reference_base, "A")
  expect_identical(s$support$tumor_reads, "10")
  expect_identical(s$support$tumor_af, "0.40")
  failures <- vapply(x$observations, `[[`, "", "observed_status")
  expect_true(all(c("INSERTION_SEQUENCE_UNAVAILABLE", "SEVERUS_INSERTION_ORIENTATION_UNRESOLVED",
    "INCONSISTENT_INSERTION", "INCONSISTENT_MATE", "UNPAIRED_BREAKEND", "UNSUPPORTED_SV_TYPE",
    "BREAKEND_OUTSIDE_REFERENCE") %in% failures))
  expected <- Filter(function(h) h$source_event_id == s$source_event_id &&
    h$status == "TRANSLATED", x$hypotheses)[[1L]]
  expect_identical(expected$orf$protein, "MKPGKTYVRTYVRKPGKPGKP")
  expect_identical(expected$orf$frame_state, "in_frame")
  expect_identical(expected$altered_transcript$junction_nt, c(15L, 39L))
  expect_true(any(vapply(x$hypotheses, function(h)
    identical(h$orf$protein, "MKPGKKPGKPGKP"), TRUE)))
  observed <- neo_results(p)
  expect_true(all(c("MKPGKTYV", "MKPGKTYVRTYVRKP") %in% observed$ligand_sequence))
  expect_identical(neo_results(neo_project(path = p$path)), observed)
  expect_gt(nrow(neo_report_bundle(p)$tables$source_hypotheses), 0L)
  sev$vcf_sample_id <- "wrong-sample"
  expect_error(neo_run(source_fixture_project(list(sev), hla = hla)), "explicitly bound sample column")
})

test_that("SAVANA 1.3.5 model mates produce the expected in-frame fusion", {
  input <- source_fixture_input("savana135-model.vcf", "somatic_sv_vcf")
  input$version <- "1.3.5"
  input$vcf_sample_id <- "fixture-tumor"
  input$binding_reason <- "Declared artificial tumor column"
  p <- neo_run(source_fixture_project(list(input), hla = list("patient-1" = "HLA-A*02:01")))
  x <- Neoantimon2:::source_read(p)
  expect_identical(vapply(x$observations, `[[`, "", "observed_status"),
    rep("STRUCTURAL_HYPOTHESIS", 2L))
  expect_length(x$canonical_events, 2L) # two oriented transcript hypotheses
  expect_setequal(unlist(lapply(x$canonical_events, `[[`, "observation_ids")),
    vapply(x$observations, `[[`, "", "observation_id"))
  translated <- Filter(function(h) h$status == "TRANSLATED", x$hypotheses)
  expect_true(any(vapply(translated, function(h)
    identical(h$orf$protein, "MKPGKTYVRTYVRKPGKPGKP") &&
      identical(h$orf$frame_state, "in_frame"), TRUE)))
  expect_identical(neo_results(neo_project(path = p$path)), neo_results(p))
})

test_that("SAVANA CLASS is exact and mode scoped, including independently evaluated mates", {
  input <- source_fixture_input("savana135-model.vcf", "somatic_sv_vcf")
  input$version <- "1.3.5"
  input$vcf_sample_id <- "fixture-tumor"
  input$binding_reason <- "Declared artificial tumor column"
  p <- source_fixture_project(list(input))
  reference <- Neoantimon2:::event_reference_open(Neoantimon2:::reference_bundle(p))
  on.exit(Neoantimon2:::event_reference_close(reference))
  original <- readLines(input$path)
  bound <- p$inputs[[1L]]
  bound$resolved_path <- tempfile(fileext = ".vcf")
  on.exit(unlink(bound$resolved_path), add = TRUE)
  classify <- function(lines, version = "1.3.5", reverse = FALSE) {
    if (reverse) lines[(length(lines)-1L):length(lines)] <- rev(tail(lines, 2))
    writeLines(lines, bound$resolved_path)
    bound$version <- version
    Neoantimon2:::source_bnd_rows(bound, reference)
  }
  status <- function(lines, ...) vapply(classify(lines, ...), `[[`, "", "observed_status")
  replace <- function(value)
    sub("CLASS=PREDICTED_SOMATIC(?=\t)", value, original, perl = TRUE)
  expect_identical(status(replace("CLASS=RESCUED_SOMATIC")), rep("STRUCTURAL_HYPOTHESIS",2))
  for (value in c("PREDICTED_GERMLINE", "PREDICTED_NOISE", "PREDICTED_BOTH", "PREDICTED_NEITHER",
      "REJECTED_LOW_SUPPORT", "REJECTED_LOW_AF", "RESCUED_CNA", "PASSED_SOMATIC_STRICT",
      "PASSED_SOMATIC_LENIENT", "SOMATIC", "UNKNOWN", ".", "", "PREDICTED_SOMATIC,RESCUED_SOMATIC")) {
    expect_identical(status(replace(paste0("CLASS=",value))), rep("CLASSIFICATION_EXCLUDED",2))
  }
  expect_identical(status(replace("CLASSIFICATION=PREDICTED_SOMATIC")), rep("CLASSIFICATION_EXCLUDED",2))
  expect_identical(status(sub(";CLASS=PREDICTED_SOMATIC(?=\t)", "", original, perl = TRUE)), rep("CLASSIFICATION_EXCLUDED",2))
  expect_error(classify(replace("CLASS=SOMATIC;CLASS=PREDICTED_SOMATIC")), "duplicate VCF INFO key.*input.*line")
  expect_identical(status(original, version = "1.3.4"), rep("SAVANA_VERSION_MISMATCH",2))
  expect_identical(status(sub("source=SAVANAv1.3.5","source=other",original)), rep("CLASSIFICATION_EXCLUDED",2))
  expect_identical(status(append(original,"##source=other",after=2L)), rep("SAVANA_CALLER_AMBIGUOUS",2))
  for (description in c("Variant class as defined in params JSON custom.json",
                        "Variant class prediction from legacy strict/lenient filters None")) {
    alt <- sub("Variant class prediction from model None [(]after filtering for low AF or support[)]",
      description, replace("CLASS=PASSED_SOMATIC_STRICT"))
    expect_identical(status(alt), rep("SAVANA_CLASSIFICATION_MODE_UNSUPPORTED",2))
  }
  pacbio <- sub("Variant class prediction from model None [(]after filtering for low AF or support[)]",
    "Variant class prediction using PacBio filters", replace("CLASS=SOMATIC"))
  expect_identical(status(pacbio), rep("STRUCTURAL_HYPOTHESIS",2))
  mix <- original
  for (v in c("RESCUED_SOMATIC", "PREDICTED_NOISE")) {
    mix[length(mix)] <- sub("PREDICTED_SOMATIC",v,tail(original,1L),fixed=TRUE)
    for (reverse in c(FALSE,TRUE)) {
      expect_setequal(status(mix, reverse=reverse), if (v=="RESCUED_SOMATIC")
        "INCONSISTENT_MATE_CLASSIFICATION" else c("CLASSIFICATION_EXCLUDED","MATE_CLASSIFICATION_EXCLUDED"))
    }
  }
  guards <- list(
    FILTER_EXCLUDED = sub("\tPASS\t","\tLowQual\t",original),
    INSUFFICIENT_TUMOR_SUPPORT = sub("TUMOUR_READ_SUPPORT=5","TUMOUR_READ_SUPPORT=0",original),
    GENOTYPE_ALT_NOT_CONFIRMED = sub("0/1$","0/0",original),
    IMPRECISE_BREAKEND = replace("IMPRECISE;CLASS=PREDICTED_SOMATIC"),
    UNSUPPORTED_SV_TYPE = sub("SVTYPE=BND","SVTYPE=INS",original)
  )
  for (reason in names(guards)) expect_identical(status(guards[[reason]]),rep(reason,2))
})

test_that("source hypothesis checkpoint streams typed records in model order", {
  ns <- asNamespace("Neoantimon2")
  inputs <- list(source_fixture_input("star-fusion-cases.tsv", "star_fusion"))
  spec <- source_fixture_project(inputs)
  project <- neo_project(samples = spec$samples, config = spec$config,
    inputs = inputs, path = tempfile("source-index-project-", tmpdir = spec$config$paths$run_root))
  expected <- ns$source_extension_construct(project)
  project <- neo_run(project)
  current <- ns$source_read(project, materialize_hypotheses = FALSE)
  expect_s3_class(current$hypotheses, "neo_source_hypothesis_store")
  expect_identical(ns$source_hypothesis_collect(current$hypotheses), expected$hypotheses)
  expect_identical(ns$source_read(project), expected)
  expect_identical(ns$source_hypothesis_export(current$hypotheses)$rows,
    ns$external_plain(expected$hypotheses))

  path <- file.path(project$path, ns$source_hypothesis_file())
  con <- file(path, open = "ab")
  writeBin(as.raw(1), con)
  close(con)
  expect_error(ns$source_read(project, materialize_hypotheses = FALSE), "checksum|integrity",
    ignore.case = TRUE)
})

test_that("Source ingestion streams generated Origin and peptide records in legacy order", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = "HLA-A*02:01"))
  expected <- ns$source_extension_construct(p)
  expect_gt(length(expected$origins), 0L)
  path <- tempfile(fileext = ".sqlite")
  on.exit(unlink(path), add = TRUE)
  writer <- ns$source_record_writer(path, list(record_batch = 3L, byte_batch = 1024))
  on.exit(writer$close(), add = TRUE)
  ingestion <- ns$source_extension_construct(p, .record_sink = writer$add)
  expect_s3_class(ingestion, "neo_source_ingestion")
  expect_gte(ingestion$origin_count, length(expected$origins))
  expect_identical(ingestion$hypothesis_count, as.double(length(expected$hypotheses)))
  metadata_names <- setdiff(names(expected), c("origins", "peptides", "candidates", "self_matches"))
  expect_identical(unclass(ingestion)[metadata_names], expected[metadata_names])
  index <- writer$finish()
  store <- ns$source_record_open(index, pending = path)
  expect_true(ns$source_record_validate(store))
  origins <- peptides <- list()
  ns$source_record_visit(store, function(o, q, ordinal) {
    origins <<- c(origins, o)
    peptides <<- c(peptides, q)
  })
  expect_identical(origins, expected$origins)
  expect_identical(peptides, expected$peptides)
  altered_path <- tempfile(fileext = ".sqlite")
  on.exit(unlink(altered_path), add = TRUE)
  altered <- expected$peptides[[1L]]
  altered$peptide$sequence <- if (identical(altered$peptide$sequence, "ACDEFGHIK")) "LMNPQRSTV" else "ACDEFGHIK"
  bad_writer <- ns$source_record_writer(altered_path, list(record_batch = 2L, byte_batch = 1024))
  bad_writer$add(expected$origins[[1L]], altered)
  bad <- ns$source_record_open(bad_writer$finish(), pending = altered_path)
  expect_error(ns$source_record_validate(bad), "provenance linkage mismatch")
  expect_error(ns$source_extension_construct(p, .record_sink = "invalid"), "sink")
  expect_error(ns$source_extension_construct(p, .record_sink = function(...) stop("sink failed")),
    "sink failed")
})

test_that("Source candidate staging retains all ordered Origin links", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = c("HLA-A*02:01", "HLA-B*07:02")))
  expected <- ns$source_extension_construct(p)
  expect_gt(length(expected$candidates), 0L)
  origin_path <- tempfile(fileext = ".sqlite")
  candidate_path <- tempfile(fileext = ".sqlite")
  on.exit(unlink(c(origin_path, candidate_path)), add = TRUE)
  writer <- ns$source_record_writer(origin_path, list(record_batch = 2L, byte_batch = 1024))
  on.exit(writer$close(), add = TRUE)
  ns$source_extension_construct(p, .record_sink = writer$add)
  store <- ns$source_record_open(writer$finish(), pending = origin_path)
  staged <- ns$source_candidate_build(p, store, function(seq) expected$self_matches[[seq]], candidate_path)
  expect_s3_class(staged, "neo_source_candidate_staging")
  expect_identical(ns$source_candidate_materialize(staged), expected$candidates)
  expect_true(ns$source_candidate_validate(staged, store))
  expect_equal(staged$links, sum(vapply(expected$candidates, function(x) length(x$origin_ids), 0L)))
  pages <- list()
  ns$source_candidate_with(staged, function(db) {
    count <- ns$source_candidate_visit(db, function(rows, ordinals) {
      for (i in seq_along(rows)) {
        links <- character()
        ns$source_candidate_visit_links(db, ordinals[[i]], rows[[i]]$n_origins,
          function(ids) links <<- c(links, ids), batch = 1L)
        rows[[i]]$origin_ids <- as.list(links)
        pages[[length(pages) + 1L]] <<- rows[[i]]
      }
    }, batch = 1L)
    expect_equal(count, staged$count)
    expect_error(ns$source_candidate_visit_links(db, 1, 999, function(ids) NULL), "linkage")
  })
  expect_identical(pages, expected$candidates)
  origin_db <- DBI::dbConnect(RSQLite::SQLite(), origin_path, flags = RSQLite::SQLITE_RO)
  different <- DBI::dbGetQuery(origin_db, "SELECT id FROM origins WHERE grp != ? LIMIT 1",
    params = list(expected$candidates[[1L]]$sample_peptide_id))$id[[1L]]
  DBI::dbDisconnect(origin_db)
  candidate_db <- DBI::dbConnect(RSQLite::SQLite(), candidate_path, flags = RSQLite::SQLITE_RO)
  link_id <- DBI::dbGetQuery(candidate_db,
    "SELECT MIN(origin_id) AS id FROM links WHERE ordinal = 1")$id[[1L]]
  DBI::dbDisconnect(candidate_db)
  mutate_first_link <- function(value) {
    db <- DBI::dbConnect(RSQLite::SQLite(), candidate_path)
    DBI::dbExecute(db, "UPDATE links SET origin_id = ? WHERE ordinal = 1 AND origin_id = ?",
      params = list(value, link_id))
    DBI::dbDisconnect(db)
    link_id <<- value
    staged$checksum <<- ns$external_sha(candidate_path)
  }
  mutate_first_link(different)
  expect_error(ns$source_candidate_validate(staged, store), "group mismatch")
  mutate_first_link(paste0("origin_id:", strrep("0", 64L)))
  expect_error(ns$source_candidate_validate(staged, store), "missing Origin")
  expect_error(ns$source_candidate_build(p, store, function(seq) NULL, candidate_path), "already exists")
  cat("x", file = candidate_path, append = TRUE)
  expect_error(ns$source_candidate_materialize(staged), "checksum")
})

test_that("staged Source generation preserves complete typed results", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = c("HLA-A*02:01", "HLA-B*07:02")))
  expected <- ns$source_extension_construct(p)
  directory <- tempfile("source-staging-")
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  staged <- ns$source_extension_stage_internal(p, directory)
  expect_s3_class(staged, "neo_source_staged_extension")
  metadata <- staged$metadata
  metadata$hypotheses <- ns$source_hypothesis_collect(metadata$hypotheses)
  origins <- peptides <- list()
  ns$source_record_visit(staged$origins, function(o, q, ordinal) {
    origins <<- c(origins, o)
    peptides <<- c(peptides, q)
  })
  self <- list()
  ns$source_self_with(staged$self, function(db) {
    for (sequence in names(expected$self_matches)) self[[sequence]] <<- ns$source_self_get(db, sequence)
  })
  observed <- c(metadata, list(origins = origins, peptides = peptides,
    candidates = ns$source_candidate_materialize(staged$candidates), self_matches = self))
  expect_identical(observed, expected)
  cap <- predictor_test_capability("netmhcpan")
  request <- list(provider = "netmhcpan", task = "mhc1_presentation", options = list())
  old_plan <- ns$predictor_prepare(expected$candidates, request$provider, request$task, cap)
  alleles <- names(old_plan$batches)
  raw <- stats::setNames(lapply(alleles, function(allele) {
    queries <- old_plan$batches[[allele]]
    c("Pos MHC Peptide Score_EL %Rank_EL Aff(nM) %Rank_BA", vapply(seq_along(queries), function(i)
      paste(i, allele, queries[[i]]$peptide, ".5 2 11 3"), ""))
  }), alleles)
  old_storage <- Sys.getenv("NEO_PREDICTION_STORAGE", unset = NA_character_)
  on.exit(if (is.na(old_storage)) Sys.unsetenv("NEO_PREDICTION_STORAGE") else
    Sys.setenv(NEO_PREDICTION_STORAGE = old_storage), add = TRUE)
  Sys.setenv(NEO_PREDICTION_STORAGE = "legacy")
  reference <- ns$predictor_run(old_plan, tempfile(), fixture_raw = raw)
  Sys.unsetenv("NEO_PREDICTION_STORAGE")
  query_path <- tempfile(fileext = ".sqlite")
  on.exit(unlink(query_path), add = TRUE)
  ns$source_candidate_provider(staged$candidates, staged$origins, function(provider) {
    plan <- ns$predictor_prepare_request(request, provider, list(), cap, query_spool = query_path)
    expect_equal(plan$query_store$linked_candidates, length(expected$candidates))
    expect_identical(ns$predictor_run_identity(plan), ns$predictor_run_identity(old_plan))
    expect_identical(ns$predictor_run(plan, tempfile(), fixture_raw = raw), reference)
    core <- expected$candidates[[1L]]
    core$n_origins <- 1L
    core$origin_ids <- core$origin_ids[1L]
    merged <- list()
    ns$predictor_merge_candidate_pages(function(visit) visit(list(core)), expected$candidates)(
      function(rows) merged <<- c(merged, rows))
    baseline <- ns$predictor_prepare(merged, request$provider, request$task, cap)
    ns$predictor_candidate_union(list(core), provider$candidates, provider$candidate_links,
      function(union) {
        union_path <- tempfile(fileext = ".sqlite")
        on.exit(unlink(union_path), add = TRUE)
        joined <- ns$predictor_prepare_disk(union$candidates, request$provider, request$task,
          cap, union_path, candidate_links = union$candidate_links)
        expect_identical(ns$predictor_run_identity(joined), ns$predictor_run_identity(baseline))
        expect_identical(ns$predictor_run(joined, tempfile(), fixture_raw = raw, indexed = TRUE) |>
          ns$prediction_materialize(), ns$predictor_run(baseline, tempfile(), fixture_raw = raw))
      })
  })
  expect_error(ns$source_extension_stage_internal(p, directory), "already exists")
})

test_that("large typed hypothesis arrays retain the legacy JSON layout", {
  ns <- asNamespace("Neoantimon2")
  build <- function(n, repeats) {
    path <- tempfile(fileext = ".sqlite")
    writer <- ns$source_hypothesis_writer(path)
    on.exit(writer$close())
    # Exceed the 64 MiB JSON planning threshold using compact integer input
    # that expands to a list of typed coordinates under legacy normalization.
    rows <- lapply(seq_len(n), function(i) list(source_event_id = "event",
      transcript_structure_id = paste0("structure", i), status = "TRANSLATED",
      altered_transcript = list(coordinates = seq_len(repeats)),
      orf = list(text = "α\t\"quoted\"", score = pi, unknown = NULL)))
    for (row in rows) writer$add(row)
    store <- ns$source_hypothesis_open(writer$finish(), list(), pending = path)
    list(rows = rows, plan = ns$source_hypothesis_export(store), path = path)
  }
  # The wrapper's >16 branch uses the same 512-row JSON boundaries.
  x <- build(45L, 30000L)
  on.exit(unlink(x$path), add = TRUE)
  expect_s3_class(x$plan$fragment, "neo_json_array_fragment")
  a <- tempfile()
  b <- tempfile()
  on.exit(unlink(c(a, b)), add = TRUE)
  graph <- function(rows) list(annotations = list(source = list(hypotheses = rows)))
  ns$atomic_json(graph(ns$external_plain(x$rows)), a, fast = TRUE)
  ns$atomic_json(graph(x$plan$rows), b, fast = TRUE,
    fragments = list(annotations = list(source = list(hypotheses = x$plan$fragment))))
  expect_identical(ns$external_sha(a), ns$external_sha(b))
})
