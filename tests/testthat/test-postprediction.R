test_that("streamed JSON preserves legacy envelopes across batch boundaries", {
  path <- tempfile()
  rows <- rep(list(list(id = "é{[\\\"", value = list(NULL, list(), 1.25),
    nested = list(x = list(y = TRUE)))), 1030)
  x <- list(run_manifest = list(version = "1"), events = rows, peptide_origins = list(),
    neoantigen_results = list(), multisample_summary = list())
  Neoantimon2:::atomic_json(x, path)
  tables <- setdiff(names(x), "run_manifest")
  expect_identical(Neoantimon2:::json_read_records(path, tables), jsonlite::read_json(path))
  con <- file(path, "wb")
  Neoantimon2:::json_write_chunks(x, con, leaf_bytes = 14400, verify = TRUE)
  close(con)
  expect_identical(Neoantimon2:::json_read_records(path, tables), x)
  expect_identical(Neoantimon2:::json_plain_chunks(x, leaf_bytes = 14400), x)
  for (bad in c('[{"id":"a"},]', '[{"id":]}]', '[{"id":"truncated', '[{}] []', '[{} {}]')) {
    writeLines(bad, path)
    expect_error(Neoantimon2:::json_read_records(path))
  }
  writeLines('{"run_manifest":{},"events":[],"events":[]}', path)
  expect_error(Neoantimon2:::json_read_records(path, tables), "Duplicate")
})

test_that("CLI report serialization retains the public table bytes and columns", {
  eager <- report_test_build()$tables
  deferred <- report_test_build(defer_raw = TRUE)$tables
  for (name in names(eager)) {
    paths <- vapply(seq_len(2), function(i) tempfile(fileext = ".tsv"), "")
    saved <- lapply(list(eager[[name]], deferred[[name]]), function(x) {
      at <- if (nrow(x)) rep(rev(seq_len(nrow(x))), length.out = 4100L) else integer()
      x[at, , drop = FALSE]
    })
    if (inherits(deferred[[name]]$source_record_json, "neo_report_raw_column"))
      class(saved[[2]]$source_record_json) <- c("AsIs", "neo_report_raw_column")
    left <- Neoantimon2:::report_write_table(saved[[1]], paths[[1]])
    right <- Neoantimon2:::report_write_table(saved[[2]], paths[[2]])
    expect_identical(left[names(left) != "file"], right[names(right) != "file"])
    compressed <- tempfile(fileext = ".tsv.gz")
    gzip <- Neoantimon2:::report_write_table(saved[[2]], compressed, "tsv-gzip")
    con <- gzfile(compressed, "rb")
    unpacked <- readBin(con, "raw", left$bytes + 1)
    close(con)
    expect_identical(unpacked, readBin(paths[[1]], "raw", left$bytes + 1))
    expect_identical(gzip$columns, left$columns)
  }
})

test_that("report recovery finalizes a failed snapshot from verified scientific checkpoints", {
  e <- new.env()
  sys.source(system.file("examples", "first-real-run.R", package = "Neoantimon2"), envir = e)
  fixture <- e$first_real_run_example(tempfile("recovery-"))
  p <- neo_run(do.call(neo_project, fixture))
  read <- Neoantimon2:::read_manifest
  manifest <- read(p$path)
  expected <- neo_results(p)
  stage <- which(vapply(manifest$checkpoints, function(cp) cp$step_id == "pipeline", TRUE))
  manifest$status <- "FAILED"
  manifest$checkpoints[[stage]]$status <- "FAILED"
  manifest$checkpoints[[stage]]$output_records <- list()
  manifest$checkpoints[[stage]]$error <- list(code = "PIPELINE_FAILED")
  Neoantimon2:::write_manifest(manifest, p$path)
  expect_true(file.rename(Neoantimon2:::runtime_snapshot_path(p), tempfile()))
  finish <- function(project, snapshot, runs) {
    expect_length(runs, 0L)
    Neoantimon2:::results_from_snapshot(project, snapshot)
  }
  expect_identical(Neoantimon2:::resume_report_pipeline(p, list(), finish), expected)
  checkpoints <- read(p$path)$checkpoints
  expect_identical(checkpoints[-stage], manifest$checkpoints[-stage])
  expect_identical(read(p$path)$status, "COMPLETED")
  expect_error(Neoantimon2:::with_pipeline_writer(p, function()
    Neoantimon2:::resume_report_pipeline(p, list(), finish)), "locked")
  target <- Neoantimon2:::input_evidence_path(p)
  cat("damaged", file = target, append = TRUE)
  expect_error(Neoantimon2:::resume_report_pipeline(p, list(), finish), "checksum")
})

test_that("report recovery verifies paged Evidence checkpoints without rerunning science", {
  withr::local_envvar(NEO_PEPTIDE_STORAGE = "sqlite-v3")
  e <- new.env()
  sys.source(system.file("examples", "first-real-run.R", package = "Neoantimon2"), envir = e)
  fixture <- e$first_real_run_example(tempfile("paged-recovery-"))
  project <- Neoantimon2:::run_runtime(do.call(neo_project, fixture), indexed = TRUE,
    finish_science = function(project, completed) project)
  raw <- Neoantimon2:::input_evidence_open(project)
  expect_identical(raw$storage_version, Neoantimon2:::evidence_paged_storage_version())
  expect_type(Neoantimon2:::verify_report_recovery(project, list()), "list")
  cat("tamper", file = file.path(project$path, raw$candidate_paths$record$path), append = TRUE)
  expect_error(Neoantimon2:::verify_report_recovery(project, list()), "checksum|integrity")
})

test_that("an interrupted table or manifest write leaves the report unpublished", {
  e <- new.env()
  sys.source(system.file("examples", "first-real-run.R", package = "Neoantimon2"), envir = e)
  root <- tempfile("unpublished-report-")
  p <- neo_run(do.call(neo_project, e$first_real_run_example(file.path(root, "run"))))
  target <- file.path(root, "report")
  injected <- "report_tsv_write"
  writes <- 0L
  testthat::local_mocked_bindings(report_measure = function(stage, code, detail = list()) {
    if (stage == "report_tsv_write") writes <<- writes + 1L
    if (stage == injected && (stage != "report_tsv_write" || writes == 3L))
      stop("Injected report write failure")
    force(code)
  }, .package = "Neoantimon2")
  original <- Neoantimon2:::read_manifest(p$path)
  for (format in c("tsv", "tsv-gzip")) for (injected in c("report_tsv_write", "report_manifest")) {
    writes <- 0L
    expect_error(Neoantimon2:::report_bundle(p, target, return_tables = FALSE, format = format), "Injected")
    expect_false(file.exists(target))
    expect_length(list.files(root, pattern = "^\\.report-", all.files = TRUE), 0L)
    expect_identical(Neoantimon2:::read_manifest(p$path), original)
  }
  injected <- ""
  recovered <- Neoantimon2:::resume_report_pipeline(p, list(), function(project, snapshot, runs)
    Neoantimon2:::report_bundle(project, target, snapshot = snapshot, runs = runs, return_tables = FALSE))
  expect_true(file.exists(file.path(target, "manifest.json")))
  expect_identical(recovered$manifest$project_run_id, p$run_id)
  eager <- neo_report_bundle(p, file.path(root, "eager"))
  expect_identical(recovered$manifest, eager$manifest)
  expect_null(recovered$tables)
  compressed <- Neoantimon2:::resume_report_pipeline(p, list(), function(project, snapshot, runs)
    Neoantimon2:::report_bundle(project, file.path(root, "compressed"), snapshot = snapshot,
      runs = runs, return_tables = FALSE, format = "tsv-gzip"))
  expect_invisible(Neoantimon2:::report_check_storage(compressed$manifest, "tsv-gzip"))
  expect_error(Neoantimon2:::report_check_storage(compressed$manifest, "tsv"), "format mismatch")
  expect_equal(compressed$manifest$contract, eager$manifest$contract)
  expect_true(all(endsWith(vapply(compressed$manifest$tables, `[[`, "", "file"), ".tsv.gz")))
  expect_identical(Neoantimon2:::read_manifest(p$path), original)
})
