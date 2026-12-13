architecture_vcf <- function(input_id, role, records) {
  path <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample-1", records), path)
  list(input_id = input_id, input_role = role, path = path, sample_id = "sample-1")
}

architecture_project <- function(inputs, patient_snp_self = NULL) {
  base <- reconstruction_test_project()
  cfg <- base$config
  cfg$peptides <- peptide_test_policy(3L, 5L)
  cfg$patient_snp_self <- patient_snp_self
  neo_project(samples = base$samples, config = cfg, inputs = inputs,
    hla = list("patient-1" = "HLA-A*02:01"))
}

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
