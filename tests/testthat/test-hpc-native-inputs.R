test_that("normal callability masks affected WT and keeps other origins and checked reopen", {
  input <- function(id, role, data) {
    path <- tempfile(fileext = ".vcf")
    writeLines(c("##fileformat=VCFv4.2",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample-1", data), path)
    list(input_id = id, input_role = role, path = path, sample_id = "sample-1")
  }
  tumor <- input("tumor", "somatic_vcf", "chr1\t4\t.\tG\tA\t.\tPASS\t.\tGT\t0/1")
  normal_at <- function(ctg, pos, ref) input("normal", "germline_vcf",
    paste(ctg, pos, ".", ref, ".", ".", "RefCall", ".", "GT", "./.", sep = "\t"))
  run <- function(normal) {
    base <- reconstruction_test_project()
    cfg <- base$config
    cfg$peptides <- peptide_test_policy(3L, 5L)
    p <- neo_project(samples = base$samples, config = cfg,
      hla = list("patient-1" = "HLA-A*02:01"), inputs = list(tumor, normal))
    neo_run(p)
  }
  affected <- run(normal_at("chr1", 4L, "G"))
  unrelated <- run(normal_at("chrM", 4L, "A"))
  a <- neo_origins(affected)
  b <- neo_origins(unrelated)
  expect_gt(nrow(a), 0L)
  expect_equal(nrow(a), nrow(b))
  expect_setequal(a$ligand_sequence, b$ligand_sequence)
  expect_true(all(a$wt_comparison_status == "GERMLINE_CALLABILITY_GAP"))
  expect_true(all(a$normal_comparison_status == "UNRESOLVED"))
  expect_true(all(is.na(a$wt_peptide_sequence)))
  expect_true(all(a$sequence_certainty == "GERMLINE_CALLABILITY_GAP"))
  expect_true(all(a$peptide_phase_status == "undetermined"))
  expect_true(all(!is.na(b$wt_peptide_sequence)))
  expect_identical(neo_origins(neo_project(path = affected$path)), a)
  summary <- Neoantimon2:::germline_stage_read(affected)$normal$summary
  expect_equal(summary$no_event_reasons, list(NO_CALL = 1L))
  snapshot <- Neoantimon2:::read_runtime_snapshot(affected)
  plan <- Neoantimon2:::snv_pair_plan(snapshot$neoantigen_results, snapshot$peptide_origins,
    snapshot$events, "mhc1_ba")
  expect_gt(length(plan$pairs), 0L)
  expect_true(all(vapply(plan$pairs, function(p) p$reason == "GERMLINE_CALLABILITY_GAP", TRUE)))
  expect_length(plan$queries, 0L)
  audit <- Neoantimon2:::germline_stage_path(affected)
  cat("tampered", file = audit, append = TRUE)
  expect_error(Neoantimon2:::germline_stage_read(affected), "[Ii]ntegrity|[Cc]hecksum")
  expect_error(neo_origins(neo_project(path = affected$path)), "[Ii]ntegrity|[Cc]hecksum")
})

test_that("no-alt GTF scope hashes a stable contig set and preserves the input GTF", {
  cli <- file.path("..", "..", "inst", "setup", "workflow.R")
  candidates <- c(cli, system.file("setup", "workflow.R", package = "Neoantimon2"))
  cli <- candidates[nzchar(candidates) & file.exists(candidates)][1L]
  e <- new.env()
  e$internal <- function(name) getFromNamespace(name, "Neoantimon2")
  e$work <- tempfile("scope-")
  dir.create(e$work)
  e$sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
  e$write_json <- Neoantimon2:::atomic_json
  defs <- parse(cli)
  is_scope <- function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
    identical(x[[2L]], as.name("scope_gtf"))
  eval(Filter(is_scope, as.list(defs))[[1L]], e)
  gtf <- tempfile(fileext = ".gtf")
  lines <- c("## fixture", "chr1\tx\tgene", "chr2\tx\tgene", "chrAlt\tx\tgene")
  writeLines(lines, gtf)
  fai <- data.frame(contig = c("chr1", "chr2", paste0("chrNoAlt", seq_len(193L))))
  report <- e$scope_gtf(gtf, fai)
  expect_equal(e$sha(gtf), report$original_sha256)
  expect_equal(report$excluded_gtf_rows, list(chrAlt = 1L))
  expect_identical(readLines(report$path), lines[1:3])
  expect_equal(e$scope_gtf(gtf, fai[195:1, , drop = FALSE]), report)
  expect_identical(readLines(gtf), lines)
  one <- e$scope_gtf(gtf, fai[1L, , drop = FALSE])
  expect_false(identical(report$path, one$path))
  expect_equal(one$excluded_gtf_rows, list(chr2 = 1L, chrAlt = 1L))
  expect_identical(readLines(one$path), lines[1:2])
})
