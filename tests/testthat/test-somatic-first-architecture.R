architecture_vcf <- function(input_id, role, records) {
  path <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample-1", records), path)
  list(input_id = input_id, input_role = role, path = path, sample_id = "sample-1")
}

architecture_project <- function(inputs, patient_snp_self = NULL, somatic_vcf_filter = NULL) {
  base <- reconstruction_test_project()
  cfg <- base$config
  cfg$peptides <- peptide_test_policy(3L, 5L)
  cfg$patient_snp_self <- patient_snp_self
  cfg$somatic_vcf_filter <- somatic_vcf_filter
  neo_project(samples = base$samples, config = cfg, inputs = inputs,
    hla = list("patient-1" = "HLA-A*02:01"))
}

test_that("somatic FILTER controls seeds and phase, retaining the original record ledger", {
  rows <- c(
    "chr1\t4\taccept\tG\tC,T\t.\tPASS\t.\tGT:PS\t1|2:7",
    "chr1\t5\tphase\tA\tC\t.\tLowQual\t.\tGT:PS\t1|0:7",
    "chrF\t4\tnot-assessed\tA\tC\t.\t.\t.\tGT\t./.",
    "chrF\t7\tcompatible\tC\tG\t.\tq1;q2\t.\tDP\t20")
  tumor <- architecture_vcf("tumor", "somatic_vcf", rows)
  normal <- architecture_vcf("normal", "germline_vcf", "chrF\t7\t.\tC\tT\t.\tPASS\t.\tGT\t1/1")
  build <- function(mode = NULL, allow = NULL, t = tumor) architecture_project(list(t, normal),
    somatic_vcf_filter = if (!is.null(mode)) list(mode = mode, allow = allow))
  full <- Neoantimon2:::event_import_project(build(), scoped = TRUE)
  expect_identical(full, Neoantimon2:::event_import_project(build("all"), scoped = TRUE))
  expect_length(full, 6L)
  filtered <- Neoantimon2:::initialize_run(build("pass_only"))
  scoped <- Neoantimon2:::preflight_event_scope(filtered)
  expect_length(scoped$events, 2L)
  expect_setequal(vapply(scoped$events, `[[`, "", "alt"), c("C", "T"))
  expect_setequal(vapply(scoped$events, function(x)
    x$event_details_json$source_records[[1L]]$selected_alt_index, 0L), 1:2)
  receipt <- scoped$somatic_vcf_import[[1L]]
  expect_equal(receipt$decisions, list(ACCEPTED = 1, EXCLUDED = 2, UNEVALUATED = 1))
  expect_equal(receipt$gt_counts$NO_CALL, 1)
  expect_equal(receipt$gt_counts$GT_ABSENT, 1)
  trace <- read.delim(gzfile(file.path(filtered$path, receipt$source_trace)),
    colClasses = "character")
  expect_identical(trace$source_line, as.character(3:6))
  expect_identical(trace$decision, c("ACCEPTED", "EXCLUDED", "UNEVALUATED", "EXCLUDED"))
  allow <- Neoantimon2:::event_import_project(build("allowlist", c("PASS", "q1")), scoped = TRUE)
  expect_length(allow, 2L)
  allow <- Neoantimon2:::event_import_project(build("allowlist", c("PASS", "q1", "q2")), scoped = TRUE)
  expect_length(allow, 4L)
  expect_error(build("bad-mode"), "must be all, pass_only or allowlist")
  expect_error(architecture_project(list(normal), somatic_vcf_filter = list(mode = "pass_only")),
    "requires a somatic_vcf")
  expect_error(build("allowlist", "."), "literal dot")
  original <- neo_run(filtered)
  isolated <- neo_run(build(t = architecture_vcf("tumor", "somatic_vcf", rows[[1L]])))
  actual <- neo_origins(original)
  expected <- neo_origins(isolated)
  selected <- c("origin_id", "ligand_sequence", "wt_peptide_sequence", "wt_comparison_status",
    "peptide_phase_status", "peptide_phase_reason")
  expect_gt(nrow(actual), 0L)
  expect_identical(actual[selected], expected[selected])
  expect_identical(neo_origins(neo_project(path = original$path)), actual)
  cat("mutated", file = file.path(original$path, receipt$source_trace), append = TRUE)
  expect_error(neo_origins(neo_project(path = original$path)), "Declared checksum mismatch")
})

test_that("corruption in excluded somatic rows still stops import", {
  damaged <- c("chr1\t7\t.\tA\tG\t.\tLowQual\t.\tGT\t0/1",
    "chr1\t7\t.\tC\tG\t.\tLowQual\t.\tGT\t0/2",
    "chr1\t7\t.\tC\tC]chrF:9999]\t.\tLowQual\t.\tGT\t0/1")
  errors <- c("REF mismatch", "GT allele index exceeds ALT count", "BND mate position outside")
  for (i in seq_along(damaged)) {
    input <- architecture_vcf("tumor", "somatic_vcf", damaged[[i]])
    p <- architecture_project(list(input), somatic_vcf_filter = list(mode = "pass_only"))
    expect_error(Neoantimon2:::event_import_project(p), paste0(errors[[i]], ".*tumor at line 3"))
  }
})

test_that("query union preserves the inclusive overlap oracle across contigs", {
  make <- function(contig, start, end) list(contig = contig, start = start, end = end)
  targets <- list(make("chr1", 5L, 9L), make("chr1", 8L, 14L), make("chr1", 5L, 9L),
    make("chr1", 15L, 15L), make("chr1", 20L, 21L), make("chr2", 7L, 8L))
  query <- Neoantimon2:::germline_query_ranges(targets)
  expect_equal(query$summary, list(raw_intervals = 6L, unique_intervals = 5L,
    query_intervals = 3L, covered_bases = 15))
  expect_equal(query$regions$start - 1, c(4, 19, 6))
  index <- lapply(split(query$regions, query$regions$contig),
    function(x) list(start = x$start, right = x$end))
  starts <- rep(1:24, 3)
  ends <- starts + rep(0:2, each = 24L)
  contig <- rep(c("chr1", "chr2", "chr3"), each = 24L)
  expected <- vapply(seq_along(starts), function(i) any(vapply(targets, function(x)
    x$contig == contig[[i]] && x$start <= ends[[i]] && x$end >= starts[[i]], TRUE)), TRUE)
  expect_identical(Neoantimon2:::interval_overlap(index, contig, starts, ends), expected)
})

test_that("legal deferred VCF alleles hold only dependent origins and retain source records", {
  tumor <- architecture_vcf("tumor", "somatic_vcf", c(
    "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1",
    "chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t0/1"))
  off <- architecture_vcf("outside", "germline_vcf", c(
    "chrD\t4\t.\tN\tC\t.\tPASS\t.\tGT\t1/1",
    "chrD\t5\t.\tA\t*\t.\tPASS\t.\tGT\t1/1",
    "chrD\t6\t.\tA\t<NON_REF>\t.\tPASS\tEND=9\tGT\t0/0",
    "chrD\t6\t.\tA\tA.\t.\tPASS\tSVTYPE=BND\tGT\t1/1"))
  base <- neo_run(architecture_project(list(tumor, off)))
  expect_true(all(!is.na(neo_origins(base)$wt_peptide_sequence)))
  expect_identical(Neoantimon2:::germline_stage_read(base)$outside$summary$materialized_alleles, 0L)

  inside <- architecture_vcf("inside", "germline_vcf", c(
    "chr1\t5\t.\tA\tN\t.\tPASS\t.\tGT\t0/1",
    "chr1\t6\t.\tA\tG,*\t.\tPASS\t.\tGT\t1/2",
    "chr1\t7\t.\tC\t<DEL>\t.\tPASS\tEND=8\tGT\t1/1",
    "chrD\t4\t.\tA\tA]chr1:8]\t.\tPASS\tSVTYPE=BND\tGT\t1/1"))
  p <- neo_run(architecture_project(list(tumor, off, inside)))
  observed <- neo_origins(neo_project(path = p$path))
  affected <- observed[observed$transcript_id == "TA", , drop = FALSE]
  unaffected <- observed[observed$transcript_id == "TF", , drop = FALSE]
  expect_gt(nrow(affected), 0L)
  expect_gt(nrow(unaffected), 0L)
  expect_true(all(affected$peptide_phase_reason == "GERMLINE_ALLELE_UNRESOLVED"))
  expect_true(all(is.na(affected$wt_peptide_sequence)))
  expect_true(all(!is.na(unaffected$wt_peptide_sequence)))
  audit <- Neoantimon2:::germline_stage_read(p)$inside
  expect_setequal(vapply(audit$unresolved$chr1, `[[`, "", "reason"),
    c("AMBIGUOUS_N_ALLELE", "UNRESOLVED_SPANNING_DELETION",
      "UNRESOLVED_SYMBOLIC_ALLELE", "UNRESOLVED_BREAKEND_ALLELE"))
  star <- Filter(function(x) x$reason == "UNRESOLVED_SPANNING_DELETION", audit$unresolved$chr1)
  expect_identical(star[[1L]]$selected_alt_index, 2L)
  expect_identical(star[[1L]]$source_record, "inside:4")
})

test_that("out-of-scope corrupt VCF rows still fail before publishing candidates", {
  tumor <- architecture_vcf("tumor", "somatic_vcf",
    "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1")
  invalid <- c("chrD\t4\t.\tA\tA]chr1:8[\t.\tPASS\t.\tGT\t1/1",
    "chrD\t4\t.\tG\tC\t.\tPASS\t.\tGT\t1/1",
    "chrD\t4\t.\tA\tC,*\t.\tPASS\t.\tGT\t0/3")
  reasons <- c("Unsupported VCF ALT syntax", "REF mismatch", "allele index exceeds ALT count")
  for (i in seq_along(invalid)) {
    bad <- architecture_vcf("damaged-normal", "germline_vcf", invalid[[i]])
    p <- Neoantimon2:::initialize_run(architecture_project(list(tumor, bad)))
    expect_error(neo_run(p), paste0(reasons[[i]], ".*damaged-normal at line 3"))
    expect_identical(Neoantimon2:::read_manifest(p$path)$status, "FAILED")
  }
})

test_that("supported somatic alleles are retained when a neighboring breakpoint is unresolved", {
  tumor <- architecture_vcf("tumor", "somatic_vcf", c(
    "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1",
    "chr1\t7\t.\tC\t.C\t.\tPASS\tSVTYPE=BND\tGT\t0/1",
    "chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t0/1"))
  p <- neo_run(architecture_project(list(tumor)))
  origin <- neo_origins(p)
  expect_true(any(origin$transcript_id == "TA" &
    origin$peptide_phase_reason == "SOMATIC_ALLELE_UNRESOLVED", na.rm = TRUE))
  expect_false(any(origin$transcript_id == "TF" &
    origin$peptide_phase_reason == "SOMATIC_ALLELE_UNRESOLVED", na.rm = TRUE))
})

test_that("an unresolved somatic ALT excluded by GT does not hold the selected ALT", {
  one <- function(gt) architecture_vcf("tumor", "somatic_vcf",
    paste0("chr1\t4\t.\tG\tC,<NON_REF>\t.\tPASS\t.\tGT\t", gt))
  confirmed <- neo_run(architecture_project(list(one("0/1"))))
  p <- Neoantimon2:::read_runtime_snapshot(confirmed)
  symbolic <- Filter(function(x) x$alt == "<NON_REF>", p$events)[[1L]]
  expect_true(symbolic$event_details_json$source_records[[1L]]$genotype_excludes_allele)
  origins <- neo_origins(confirmed)
  expect_gt(nrow(origins), 0L)
  expect_false(any(origins$peptide_phase_reason == "SOMATIC_ALLELE_UNRESOLVED", na.rm = TRUE))
  unknown <- neo_origins(neo_run(architecture_project(list(one("./.")))))
  expect_true(any(unknown$peptide_phase_reason == "SOMATIC_ALLELE_UNRESOLVED", na.rm = TRUE))
})

test_that("mixed normal VCF and legacy table retain candidate-local evidence", {
  tumor <- architecture_vcf("tumor", "somatic_vcf",
    "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1")
  normal <- architecture_vcf("normal", "germline_vcf",
    "chr1\t6\t.\tA\tG\t.\tPASS\t.\tGT\t1/1")
  path <- tempfile(fileext = ".tsv")
  writeLines(c("CHROM\tPOS\tREF\tALT", "chr1\t6\tA\tG", "chrD\t4\tA\tC"), path)
  table <- list(input_id = "legacy", input_role = "germline_snp_table", sample_id = "sample-1",
    path = path)
  p <- architecture_project(list(tumor, normal, table))
  full <- Neoantimon2:::event_import_project(p)
  scoped <- Neoantimon2:::event_import_project(p, scoped = TRUE)
  expect_length(full, length(scoped) + 1L)
  comparable <- lapply(scoped, function(x) {
    x$event_details_json$source_records <- lapply(x$event_details_json$source_records, function(r) {
      r$original_record_sha256 <- NULL
      r
    })
    x
  })
  expect_identical(Filter(function(x) x$contig == "chr1", full), comparable)
  source <- Filter(function(x) x$event_role == "germline", scoped)[[1L]]$event_details_json$source_records
  expect_setequal(vapply(source, `[[`, "", "input_id"), c("legacy", "normal"))
  expect_identical(source[[which(vapply(source, `[[`, "", "input_id") == "legacy")]]$genotype_status,
    "UNKNOWN_NO_SAMPLE_GT")
})

test_that("somatic-first import keeps local evidence and counts without materializing off-target SNPs", {
  tumor <- architecture_vcf("tumor", "somatic_vcf", "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1")
  normal <- architecture_vcf("normal", "germline_vcf", c(
    "chr1\t6\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
    rep("chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t1/1", 30L),
    "chrD\t4\t.\tA\t.\t.\tPASS\tEND=8\tGT\t./."))
  p <- neo_run(architecture_project(list(tumor, normal)))
  audit <- Neoantimon2:::germline_stage_read(p)$normal
  expect_equal(audit$summary$records, 32)
  expect_equal(audit$summary$asserted_alleles, 31)
  expect_equal(audit$summary$materialized_alleles, 1)
  expect_true("TA.1" %in% unlist(audit$dependency_plan$transcripts))
  observed <- Neoantimon2:::read_runtime_snapshot(p)
  expect_length(observed$events, 2L)
  selected <- Filter(function(row) row$event_role == "germline", observed$events)[[1L]]
  expect_identical(selected$contig, "chr1")
  expect_identical(selected$event_details_json$source_records[[1L]]$line, 3L)
  expect_identical(selected$event_details_json$source_records[[1L]]$raw_format$sample, "1/1")
  expect_true(any(neo_origins(p)$wt_peptide_sequence == "MEP", na.rm = TRUE))
})

test_that("optional patient SNP comparison reaches unrelated genes and OFF preserves local WT", {
  tumor <- architecture_vcf("tumor", "somatic_vcf", "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1")
  normal <- architecture_vcf("normal", "germline_vcf", c(
    "chr1\t6\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
    "chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t1/1"))
  inputs <- list(tumor, normal)
  default <- architecture_project(inputs)
  off <- neo_run(architecture_project(inputs, FALSE))
  expect_identical(default$analysis_id, off$analysis_id)
  expect_false(file.exists(Neoantimon2:::patient_snp_self_path(off)))
  expect_null(Neoantimon2:::patient_snp_self_checkpoint(off))
  on <- neo_run(architecture_project(inputs, TRUE))
  fields <- c("ligand_sequence", "wt_peptide_sequence", "wt_comparison_status")
  expect_identical(neo_origins(on)[fields], neo_origins(off)[fields])
  view <- neo_explain(on, peptide = "MQP")$candidates[[1L]]$patient_snp_self
  expect_identical(view$comparison$modeled[["PF.1"]]$status, "HIT_IN_ALL_MODELED_PHASE_STATES")
  expect_equal(view$comparison$modeled[["PF.1"]]$copies_min, 2L)
  expect_false(view$comparison$modeled[["PF.1"]]$reference_hit)
  expect_identical(view$comparison$modeled[["PF.1"]]$source_lines, list(4L))
  expect_null(neo_explain(off, peptide = "MQP")$candidates[[1L]]$patient_snp_self)
  p <- neo_project(path = on$path)
  expect_identical(neo_explain(p, peptide = "MQP")$candidates[[1L]]$patient_snp_self, view)
})

test_that("personalized SNP hits distinguish phase, monoallelic loss, biallelic loss and gaps", {
  evaluate <- function(alt, records) {
    tumor <- architecture_vcf("tumor", "somatic_vcf",
      paste0("chr1\t4\t.\tG\t", alt, "\t.\tPASS\t.\tGT\t0/1"))
    normal <- architecture_vcf("normal", "germline_vcf", records)
    p <- neo_run(architecture_project(list(tumor, normal), TRUE))
    peptide <- if (alt == "C") "MQP" else "MKP"
    neo_explain(neo_project(path = p$path), peptide = peptide)$candidates[[1L]]$patient_snp_self
  }
  snp <- function(pos, alt, gt)
    paste("chrF", pos, ".", "A", alt, ".", "PASS", ".", "GT", gt, sep = "\t")
  # At PF's second codon AAA, CAA/AGA (trans) yields a Q copy and CGA/AAA
  # (cis) yields none. The reference MKP remains in one copy after A>C.
  phase <- evaluate("C", c(snp(4L, "C", "0/1"), snp(5L, "G", "0/1")))
  possible <- phase$comparison$modeled[["PF.1"]]
  expect_identical(possible$status, "POSSIBLE_HIT_BY_PHASE")
  expect_equal(c(possible$copies_min, possible$copies_max), c(0, 1))
  one <- evaluate("A", snp(4L, "C", "0/1"))$comparison$modeled[["PF.1"]]
  both <- evaluate("A", snp(4L, "C", "1/1"))$comparison$modeled[["PF.1"]]
  expect_equal(c(one$copies_min, one$copies_max), c(1, 1))
  expect_identical(both$status, "NO_HIT_IN_MODELED_COPIES")
  expect_equal(c(both$copies_min, both$copies_max), c(0, 0))
  gap <- evaluate("A", c(snp(4L, "C", "1/1"),
    "chrF\t7\t.\tC\t.\t.\tPASS\tEND=9\tGT\t./."))
  expect_null(gap$comparison$modeled[["PF.1"]])
  expect_identical(gap$unresolved_transcripts[["TF.1"]], "CODING_SEQUENCE_COVERAGE_UNRESOLVED")
})

test_that("Severus 1.5 originals recover all four ordered interbase directions", {
  path <- testthat::test_path("..", "fixtures", "source", "severus-v15-writer.vcf")
  bundle <- Neoantimon2:::reference_bundle(reconstruction_test_project())
  reference <- Neoantimon2:::event_reference_open(bundle)
  on.exit(Neoantimon2:::event_reference_close(reference))
  input <- list(input_id = "writer15", sample_id = "fixture-tumor", vcf_sample_id = "fixture-tumor",
    binding_reason = "Synthetic publisher writer fixture", version = "1.5", resolved_path = path)
  rows <- Neoantimon2:::source_bnd_rows(input, reference)
  left <- Filter(function(r) endsWith(r$source_record_id, "_1"), rows)
  expect_length(rows, 8L)
  expect_true(all(vapply(rows, function(r) r$observed_status == "STRUCTURAL_HYPOTHESIS", TRUE)))
  expect_identical(vapply(left, function(r) r$structure$left$position, 0L), c(15L,15L,16L,16L))
  expect_identical(vapply(left, function(r) r$structure$right$position, 0L), c(3L,4L,3L,4L))
  expect_identical(vapply(left, function(r) r$structure$left$strand, ""), c("+","+","-","-"))
  expect_identical(vapply(left, function(r) r$structure$right$strand, ""), c("-","+","-","+"))
  expect_identical(left[[2L]]$raw_fields[[1L]]$fields$ALT, "]chrW:3]N")
  input$version <- "1.7"
  expect_error(Neoantimon2:::source_bnd_rows(input, reference), "matching the declared caller version")
})

test_that("tabix scope includes REF spans and END gaps and preserves physical rows", {
  tabix <- Sys.which("tabix")
  bgzip <- Sys.which("bgzip")
  skip_if(!nzchar(tabix) || !nzchar(bgzip), "HTSlib fixtures require tabix and bgzip")
  normal <- architecture_vcf("normal", "germline_vcf", c(
    "chr1\t2\tgap\tT\t.\t.\tPASS\tEND=6\tGT\t./.",
    "chr1\t4\tfirst\tGAA\tG\t.\tPASS\t.\tGT\t1/1",
    "chr1\t4\tsecond\tGAA\tG\t.\tPASS\t.\tGT\t1/1",
    "chr1\t9\toff\tA\tC\t.\tPASS\t.\tGT\t1/1"))
  normal$path <- paste0(normal$path, ".gz")
  expect_identical(system2(bgzip, c("-c", shQuote(sub("\\.gz$", "", normal$path))),
    stdout = normal$path), 0L)
  expect_identical(system2(tabix, c("-p", "vcf", shQuote(normal$path))), 0L)
  input <- c(normal, list(resolved_path = normal$path))
  result <- Neoantimon2:::germline_index_query(input,
    list(windows = list(list(contig = "chr1", start = 6L, end = 6L)), anchors = list()))
  expect_equal(result$receipt$distinct_raw_records, 3L)
  raw <- readLines(gzfile(normal$path))
  expect_true(all(vapply(raw[3:5], function(line)
    exists(Neoantimon2:::germline_record_hash(line), result$rows, inherits = FALSE), TRUE)))
  expect_false(exists(Neoantimon2:::germline_record_hash(raw[6L]), result$rows, inherits = FALSE))
  tumor <- architecture_vcf("tumor", "somatic_vcf", "chr1\t4\t.\tG\tC\t.\tPASS\t.\tGT\t0/1")
  p <- neo_run(architecture_project(list(tumor, normal)))
  status <- Neoantimon2:::germline_stage_read(p)$normal
  expect_equal(status$summary$records, 4L)
  expect_true(6L %in% sequence(status$gaps$chr1$end - status$gaps$chr1$start + 1L,
    from = status$gaps$chr1$start))
})

test_that("tabix BED keeps WGS-scale coordinates in decimal with exact boundaries", {
  tabix <- Sys.which("tabix")
  bgzip <- Sys.which("bgzip")
  skip_if(!nzchar(tabix) || !nzchar(bgzip), "HTSlib fixtures require tabix and bgzip")
  records <- c(
    "chr1\t10000000\toutside\tA\tC\t.\tPASS\t.\tGT\t0/1",
    "chr1\t10000001\tinside\tA\tC\t.\tPASS\t.\tGT\t0/1",
    "chr1\t10000002\toutside\tA\tC\t.\tPASS\t.\tGT\t0/1")
  source <- architecture_vcf("normal", "germline_vcf", records)
  input <- c(source, list(resolved_path = paste0(source$path, ".gz")))
  expect_identical(system2(bgzip, c("-c", shQuote(source$path)), stdout = input$resolved_path), 0L)
  expect_identical(system2(tabix, c("-C", "-p", "vcf", shQuote(input$resolved_path))), 0L)
  ranges <- list(windows = list(list(contig = "chr1", start = 10000001, end = 10000001)),
    anchors = list())
  hit <- Neoantimon2:::germline_index_query(input, ranges)
  expect_equal(hit$receipt$returned_rows, 1)
  expect_true(exists(Neoantimon2:::germline_record_hash(records[[2L]]),
    envir = hit$rows, inherits = FALSE))
})

test_that("retained fusion fragments apply homozygous SNPs on both strands", {
  structure <- list(sequence = "ATGAACGTA", left_length = 6L, coding_start = 1L,
    coordinates = c(1:6, 9:7), contigs = c(rep("L", 6), rep("R", 3)))
  event <- list(structure = list(sample_id = "case", left = list(strand = "+"),
    right = list(strand = "-")))
  row <- function(id, contig, pos, ref, alt) list(event_id = id, event_role = "germline",
    sample_id = "case", event_type = "SNV", contig = contig, pos = pos, end = pos,
    ref = ref, alt = alt, event_details_json = list(phase_assertions = list(list(genotype_state = "BOTH"))))
  left <- row("l", "L", 5L, "A", "G")
  right <- row("r", "R", 8L, "A", "G")
  out <- Neoantimon2:::source_fusion_background(event, structure, list(left, right), list())
  expect_identical(out$sequence, "ATGAGCGCA")
  expect_identical(out$germline_event_ids, list("l", "r"))
  audit <- list(list(summary = list(sample_id = "case"), gaps = list(R = list(start = 7L, end = 8L))))
  expect_identical(Neoantimon2:::source_fusion_background(event, structure,
    list(left, right), audit)$reason, "BND_GERMLINE_CALLABILITY_GAP")
  right$event_details_json$phase_assertions[[1L]]$genotype_state <- "HET"
  expect_identical(Neoantimon2:::source_fusion_background(event, structure,
    list(left, right), list())$reason, "BND_GERMLINE_HAPLOTYPE_UNRESOLVED")
})

test_that("multi-normal phase closure retains transitive and conflicting shared evidence", {
  skip_if(Sys.which("samtools") == "", "fixture builds a temporary FASTA index")
  base <- reconstruction_test_project()
  cfg <- base$config
  fa <- tempfile(fileext = ".fa")
  seq <- readLines(cfg$resources$reference.genome_fasta$path)
  seq[2L] <- paste0(seq[2L], strrep("A", 16L))
  writeLines(seq, fa)
  stopifnot(system2("samtools", c("faidx", shQuote(fa))) == 0L)
  cfg$resources$reference.genome_fasta$path <- fa
  cfg$resources$reference.genome_fai$path <- paste0(fa, ".fai")
  input <- function(name, role, pos, ref, alt, gt, block)
    architecture_vcf(name, role, paste("chr1", pos, ".", ref, alt, ".", "PASS", ".",
      "GT:PS", paste(gt, block, sep = ":"), sep = "\t"))
  tumor <- input("tumor", "somatic_vcf", c(4, 40), c("G", "A"), c("C", "G"), "0|1", 101)
  n1 <- input("normal-1", "germline_vcf", c(6, 40, 42, 45), "A", c("G", "G", "<DEL>", "G"), "0|1",
    c(201, 201, 201, 999))
  other <- input("other-normal", "germline_vcf", c(40, 42, 46), "A", "G", "1|0", 201)
  other$sample_id <- "sample-2"
  other$vcf_sample_id <- "sample-1"
  other$binding_reason <- "The same VCF column label is reused by a different synthetic subject"
  subjects <- data.frame(sample_id = c("sample-1", "sample-2"),
    patient_id = c("patient-1", "patient-2"))
  for (contradiction in c(FALSE, TRUE)) {
    n2 <- input("normal-2", "germline_vcf", c(7, 42, if (contradiction) 40, 46),
      c("C", rep("A", if (contradiction) 3 else 2)),
      c("T", "<DEL>", if (contradiction) "G", "G"),
      c("0|1", "0|1", if (contradiction) "1|0", "0|1"),
      c(301, 301, if (contradiction) 301, 999))
    p <- neo_project(samples = subjects, config = cfg, inputs = list(tumor, n1, n2, other))
    read <- function(scoped) Neoantimon2:::phase_resolve_events(
      Neoantimon2:::event_import_project(p, scoped = scoped))
    first <- function(rows) Filter(function(x) x$sample_id == "sample-1", rows)
    full <- first(read(FALSE))
    all <- read(TRUE)
    reduced <- first(all)
    expect_length(Filter(function(x) x$sample_id == "sample-2", all), 3L)
    cross <- function(rows) {
      at <- function(pos) Filter(function(x) x$pos == pos, rows)[[1L]]$event_id
      Neoantimon2:::phase_relative_events(rows, at(4), at(7))
    }
    expect_identical(cross(reduced), cross(full))
    expect_identical(cross(reduced)$relation, if (contradiction) "UNKNOWN" else "SAME_HAPLOTYPE")
    expect_equal(sort(unique(vapply(reduced, `[[`, 0L, "pos"))), c(4, 6, 7, 40, 42))
    markers <- Filter(function(x) x$pos == 42L, reduced)
    records <- unlist(lapply(markers, function(x) x$event_details_json$source_records), recursive = FALSE)
    expect_setequal(vapply(records, `[[`, "", "input_id"), c("normal-1", "normal-2"))
    expect_true(all(vapply(markers, `[[`, "", "event_type") == "SV"))
  }
})

test_that("retained fragments project internal indels before translating a split sequence", {
  x <- list(sequence = "ATGAAACCCGGGTTT", left_length = 6L, coding_start = 1L,
    coordinates = c(1:6, rep(NA_integer_, 3), 10:5), contigs = c(rep("L", 6), rep(NA, 3), rep("R", 6)),
    junction_nt = c(6L, 9L), source_resume_nt = 10L,
    novel_nt_intervals = list(list(start_nt = 7L, end_nt = 9L, sequence = "CCC")))
  event <- list(structure = list(sample_id = "case", left = list(strand = "+"), right = list(strand = "-")))
  edit <- function(id, contig, start, ref, alt) list(event_id = id, event_role = "germline",
    sample_id = "case", contig = contig, pos = start, end = start + nchar(ref) - 1L,
    ref = ref, alt = alt, event_details_json = list(phase_assertions = list(list(genotype_state = "BOTH"))))
  left <- edit("left-ins", "L", 4L, "A", "AC")
  right <- edit("right-del", "R", 7L, "AC", "A")
  out <- Neoantimon2:::source_fusion_background(event, x, list(left, right), list())
  expect_identical(out$sequence, "ATGACAACCCGGTTT")
  expect_identical(out$junction_nt, c(7L, 10L))
  expect_identical(out$source_resume_nt, 11L)
  expect_identical(out$novel_nt_intervals[[1L]]$start_nt, 8L)
  expect_identical(out$germline_event_ids, list("left-ins", "right-del"))
  edge <- edit("edge-del", "R", 9L, "CC", "C")
  expect_identical(Neoantimon2:::source_fusion_background(event, x, list(edge), list())$reason,
    "BND_GERMLINE_EDIT_BOUNDARY_UNRESOLVED")
})

test_that("reciprocal pairs in a multi-breakend EVENT do not create standalone fusions", {
  path <- testthat::test_path("..", "fixtures", "source", "severus-v15-writer.vcf")
  lines <- readLines(path)
  lines[!startsWith(lines, "#")] <- sub("SVTYPE=BND", "SVTYPE=BND;EVENT=compound", lines[!startsWith(lines, "#")], fixed = TRUE)
  changed <- tempfile(fileext = ".vcf")
  writeLines(lines, changed)
  ref <- Neoantimon2:::event_reference_open(Neoantimon2:::reference_bundle(reconstruction_test_project()))
  on.exit(Neoantimon2:::event_reference_close(ref))
  observed <- Neoantimon2:::source_bnd_rows(list(input_id = "complex-event",
    sample_id = "fixture-tumor", vcf_sample_id = "fixture-tumor", version = "1.5",
    resolved_path = changed, binding_reason = "synthetic"), ref)
  expect_length(observed, 8L)
  expect_true(all(vapply(observed, `[[`, "", "observed_status") == "COMPLEX_BREAKEND_EVENT_UNRESOLVED"))
  expect_true(all(vapply(observed, function(row) length(row$raw_fields) >= 1L, TRUE)))
})

test_that("SAVANA retained background reaches the hypothesis and linked peptide origins", {
  input <- list(input_id = "savana", input_role = "somatic_sv_vcf", sample_id = "sample-1",
    path = normalizePath(testthat::test_path("..", "fixtures", "source", "savana-bnd.vcf"), mustWork = TRUE),
    vcf_sample_id = "fixture-tumor", binding_reason = "synthetic", version = "fixture-v1")
  normal <- architecture_vcf("normal", "germline_vcf", c(
    "chrF\t8\tleft\tC\tCGAA\t.\tPASS\t.\tGT\t1/1",
    "chrW\t6\tright\tACCC\tA\t.\tPASS\t.\tGT\t1/1"))
  p <- neo_run(architecture_project(list(input, normal)))
  result <- Neoantimon2:::source_read(neo_project(path = p$path))
  h <- Filter(function(x) length(x$altered_transcript$germline_event_ids) == 2L,
    result$hypotheses)[[1L]]
  genome <- readLines(testthat::test_path("..", "fixtures", "reconstruction", "genome.fa"))
  left <- genome[match(">chrF", genome) + 1L]
  right <- genome[match(">chrW", genome) + 1L]
  expected <- paste0(substr(left, 1L, 8L), "GAA", substr(left, 9L, 15L),
    strrep("GCT", 8L), substr(right, 1L, 6L), substring(right, 10L))
  expect_identical(h$altered_transcript$sequence, expected)
  expect_identical(h$altered_transcript$junction_nt, c(18L, 42L))
  observation <- Filter(function(x) x$observation_id %in% h$observation_ids, result$observations)[[1L]]
  expect_setequal(vapply(observation$raw_fields, function(x) x$fields$ID, ""), c("A", "B"))
  expect_true(any(vapply(result$origins, function(x) setequal(x$germline_context_ids,
    h$altered_transcript$germline_event_ids), TRUE)))
})

test_that("unresolved structural normal background retains the actual supporting row", {
  savana <- list(input_id = "savana", input_role = "somatic_sv_vcf", sample_id = "sample-1",
    path = normalizePath(testthat::test_path("..", "fixtures", "source", "savana-bnd.vcf"), mustWork = TRUE),
    vcf_sample_id = "fixture-tumor", binding_reason = "synthetic", version = "fixture-v1")
  background <- architecture_vcf("normal-sv", "germline_vcf",
    "chrF\t8\t.\tC\t<DEL>\t.\tPASS\tEND=10\tGT\t1/1")
  p <- neo_run(architecture_project(list(savana, background)))
  result <- Neoantimon2:::source_read(neo_project(path = p$path))
  pending <- Filter(function(x) identical(x$status, "BND_GERMLINE_ALLELE_UNRESOLVED"),
    result$hypotheses)
  expect_true(length(pending) > 0L)
  expect_type(pending[[1L]]$transcript_structure_id, "character")
  expect_length(pending[[1L]]$transcript_ids, 2L)
  evidence <- pending[[1L]]$germline_unresolved[[1L]]
  expect_identical(evidence$source_record, "normal-sv:3")
  expect_identical(evidence$reason, "UNRESOLVED_SYMBOLIC_ALLELE")
  expect_equal(c(evidence$start, evidence$end), c(8, 10))
})
