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

test_that("experimental Source checkpoint reopens and detects damage", {
  ns <- asNamespace("Neoantimon2")
  withr::local_envvar(NEO_WORKFLOW_PROGRESS = "1")
  input <- source_fixture_input("star-fusion-cases.tsv", "star_fusion")
  p <- source_fixture_project(list(input), hla = list("patient-1" = "HLA-A*02:01"))
  p <- ns$initialize_run(p)
  expected <- ns$source_extension_construct(p)
  staged <- ns$source_stage_run(p, staged = TRUE, return_staged = TRUE)
  expect_s3_class(staged, "neo_source_staged_extension")
  progress <- readLines(ns$run_progress_path(p), warn = FALSE)
  rows <- lapply(progress, jsonlite::fromJSON, simplifyVector = FALSE)
  completed <- Filter(function(x) identical(x$stage, "source_validation") &&
    identical(x$status, "COMPLETED"), rows)
  expect_length(completed, 1L)
  expect_equal(completed[[1L]]$origins, staged$origins$count)
  expect_identical(ns$source_staged_materialize(staged), expected)
  expect_identical(ns$source_read(p), expected)
  reused <- ns$source_stage_run(p, staged = TRUE, return_staged = TRUE)
  expect_identical(ns$source_staged_materialize(reused), expected)
  checkpoint <- Filter(function(x) x$step_id == "source_event_extension",
    ns$read_manifest(p$path)$checkpoints)[[1L]]
  expect_identical(checkpoint$status, "COMPLETED")
  expect_length(checkpoint$output_records, 6L)
  cat("x", file = staged$origins$path, append = TRUE)
  expect_error(ns$source_read(p), "checksum|integrity", ignore.case = TRUE)
  expect_error(ns$source_stage_run(p, staged = TRUE), "checksum|integrity", ignore.case = TRUE)
})

test_that("interrupted Source staging is not marked completed", {
  ns <- asNamespace("Neoantimon2")
  input <- source_fixture_input("star-fusion-cases.tsv", "star_fusion")
  p <- ns$initialize_run(source_fixture_project(list(input),
    hla = list("patient-1" = "HLA-A*02:01")))
  local_mocked_bindings(source_staged_publish = function(...) stop("injected failure"),
    .package = "Neoantimon2")
  expect_error(ns$source_stage_run(p, staged = TRUE), "injected failure")
  checkpoint <- Filter(function(x) x$step_id == "source_event_extension",
    ns$read_manifest(p$path)$checkpoints)[[1L]]
  expect_identical(checkpoint$status, "FAILED")
  expect_length(checkpoint$output_records, 0L)
  expect_error(ns$source_read(p), "checkpoint missing")
})

test_that("experimental Source checkpoint feeds indexed prediction without changing results", {
  ns <- asNamespace("Neoantimon2")
  withr::local_envvar(NEO_PEPTIDE_STORAGE = "sqlite-v3", NEO_SOURCE_STORAGE = "auto")
  base <- predictor_test_project()
  base$config$predictors[[1L]]$options <- list(snv_pairs = TRUE)
  core <- list(input_id = "predictor-fixture", input_role = "somatic_vcf",
    sample_id = "sample-1", path = base$inputs[[1L]]$resolved_path)
  p <- neo_project(samples = base$samples, config = base$config,
    hla = list("patient-1" = "HLA-A*02:01"),
    inputs = list(core, source_fixture_input("star-fusion-cases.tsv", "star_fusion")))
  legacy <- neo_run(p)
  Sys.setenv(NEO_SOURCE_STORAGE = "sqlite-v1")
  staged <- neo_run(p)
  cp <- function(project, prefix) Filter(function(x) startsWith(x$step_id, prefix),
    ns$read_manifest(project$path)$checkpoints)
  expect_length(cp(staged, "source_event_extension")[[1L]]$output_records, 6L)
  old <- cp(legacy, "prediction_")
  new <- cp(staged, "prediction_")
  expect_identical(vapply(new, `[[`, "", "step_id"), vapply(old, `[[`, "", "step_id"))
  expect_identical(neo_results(staged), neo_results(legacy))
  expect_identical(ns$source_read(staged), ns$source_read(legacy))
  local_mocked_bindings(source_staged_materialize = function(...) stop("Source fully materialized"),
    .package = "Neoantimon2")
  expect_silent(ns$read_runtime_snapshot(staged, indexed = TRUE, stream_candidates = TRUE))
})

test_that("Source self validation detects damaged payloads and sequence inventories", {
  ns <- asNamespace("Neoantimon2")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = "HLA-A*02:01"))
  root <- tempfile("source-self-validation-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  staged <- ns$source_extension_stage_internal(p, file.path(root, "pending"))
  expect_gt(staged$self$count, 0)
  duplicate <- file.path(root, "test-self.sqlite")
  expect_true(file.copy(staged$self$path, duplicate))
  store <- staged$self
  store$path <- duplicate
  db <- DBI::dbConnect(RSQLite::SQLite(), duplicate)
  first <- DBI::dbGetQuery(db, "SELECT seq, payload FROM self ORDER BY seq LIMIT 1")
  value <- unserialize(first$payload[[1L]])
  value$status <- "EVALUATED"
  value$exact_match <- TRUE
  value$matches <- list(list(protein_id = "synthetic", header = strrep("x", 5L * 1024L * 1024L),
    start_aa = 1L, end_aa = nchar(first$seq[[1L]])))
  DBI::dbExecute(db, "UPDATE self SET payload = ? WHERE seq = ?",
    params = list(list(serialize(value, NULL, version = 3L)), first$seq[[1L]]))
  DBI::dbDisconnect(db)
  store$checksum <- ns$external_sha(duplicate)
  expect_silent(ns$source_self_validate(store))
  db <- DBI::dbConnect(RSQLite::SQLite(), duplicate)
  DBI::dbExecute(db, "UPDATE self SET payload = ? WHERE seq = (SELECT seq FROM self ORDER BY seq LIMIT 1)",
    params = list(list(as.raw(c(0L, 1L, 2L)))))
  DBI::dbDisconnect(db)
  store$checksum <- ns$external_sha(duplicate)
  expect_error(ns$source_self_validate(store))
  unlink(duplicate)
  expect_true(file.copy(staged$self$path, duplicate))
  db <- DBI::dbConnect(RSQLite::SQLite(), duplicate)
  DBI::dbExecute(db, "UPDATE sequences SET seq = ? WHERE seq = (SELECT seq FROM sequences ORDER BY seq LIMIT 1)",
    params = list("ACDEFGHIKLMNPQRSTVWY"))
  DBI::dbDisconnect(db)
  store$checksum <- ns$external_sha(duplicate)
  expect_error(ns$source_self_validate(store), "sequence inventory mismatch")
})

test_that("requested Source staging rejects unavailable prerequisites", {
  ns <- asNamespace("Neoantimon2")
  withr::local_envvar(NEO_SOURCE_STORAGE = "invalid", NEO_PEPTIDE_STORAGE = "sqlite")
  expect_error(ns$source_staging_mode(), "Invalid NEO_SOURCE_STORAGE")
  Sys.setenv(NEO_SOURCE_STORAGE = "sqlite-v1")
  p <- source_fixture_project(list(source_fixture_input("star-fusion-cases.tsv", "star_fusion")),
    hla = list("patient-1" = "HLA-A*02:01"))
  expect_error(neo_run(p), "requires indexed Peptide v3")
})

