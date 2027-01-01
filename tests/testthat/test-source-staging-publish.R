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
  expect_identical(ns$source_staged_materialize(reopened), expected)
  expect_s3_class(ns$source_staged_materialize(reopened, FALSE)$hypotheses,
    "neo_source_hypothesis_store")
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

test_that("empty Source staging retains the legacy empty result", {
  ns <- asNamespace("Neoantimon2")
  input <- source_fixture_input("star-fusion-cases.tsv", "star_fusion")
  input$path <- tempfile(fileext = ".tsv")
  writeLines(readLines(source_fixture_input("star-fusion-cases.tsv", "star_fusion")$path,
    n = 1L), input$path)
  on.exit(unlink(input$path), add = TRUE)
  p <- source_fixture_project(list(input), hla = list("patient-1" = "HLA-A*02:01"))
  root <- tempfile("empty-source-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  staged <- ns$source_extension_stage_internal(p, file.path(root, "pending"))
  published <- ns$source_staged_publish(staged, file.path(root, "published"))
  reopened <- ns$source_staged_open(p, published$path, published$inventory_sha256)
  expect_identical(ns$source_staged_materialize(reopened), ns$source_extension_construct(p))
})

