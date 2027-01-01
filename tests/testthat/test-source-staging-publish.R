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

test_that("private Source stores publish atomically and detect corruption", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = c("HLA-A*02:01", "HLA-B*07:02")))
  root <- tempfile("source-publish-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  pending <- file.path(root, "pending")
  target <- file.path(root, "published")
  staged <- ns$source_extension_stage_internal(p, pending)
  expected <- ns$source_extension_construct(p)
  published <- ns$source_staged_publish(staged, target)
  expect_false(dir.exists(pending))
  expect_true(dir.exists(target))
  reopened <- ns$source_staged_open(p, target, published$inventory_sha256)
  metadata <- reopened$metadata
  metadata$hypotheses <- ns$source_hypothesis_collect(metadata$hypotheses)
  origins <- peptides <- list()
  ns$source_record_visit(reopened$origins, function(o, q, ordinal) {
    origins <<- c(origins, o)
    peptides <<- c(peptides, q)
  })
  self <- list()
  ns$source_self_with(reopened$self, function(db) {
    for (sequence in names(expected$self_matches)) self[[sequence]] <<- ns$source_self_get(db, sequence)
  })
  observed <- c(metadata, list(origins = origins, peptides = peptides,
    candidates = ns$source_candidate_materialize(reopened$candidates), self_matches = self))
  expect_identical(observed, expected)
  expect_error(ns$source_staged_open(p, target, strrep("0", 64L)), "checksum")
  self_path <- file.path(target, "self.sqlite")
  missing <- file.path(target, "temporarily-missing")
  expect_true(file.rename(self_path, missing))
  expect_error(ns$source_staged_open(p, target, published$inventory_sha256), "missing")
  expect_true(file.rename(missing, self_path))
  path <- file.path(target, "origins.sqlite")
  cat("x", file = path, append = TRUE)
  expect_error(ns$source_staged_open(p, target, published$inventory_sha256), "inventory mismatch")
  expect_error(ns$source_staged_publish(staged, target), "staging files|destination")
})

