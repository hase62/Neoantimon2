test_that("large peptide records retain ordered typed fields and authenticate selected parts", {
  ns <- asNamespace("Neoantimon2")
  path <- tempfile()
  dir.create(file.path(path, "intermediate"), recursive = TRUE)
  path <- normalizePath(path)
  on.exit(unlink(path, recursive = TRUE))
  p <- list(path = path)
  value <- list(
    origins = stats::setNames(rep(list(list(score = -0, coverage = NA_integer_,
      evidence = list(NULL, c(TRUE, FALSE)))), 10001L), as.character(seq_len(10001L))),
    candidates = list(list(sample = "synthetic", order = c(2L, 1L))),
    metadata = NULL
  )
  output <- ns$peptide_write_parts(p, value, list(record_batch = 1024L))
  relative <- "intermediate/peptide_candidates.rds"
  expect_gt(length(output), 10L)
  expect_identical(ns$peptide_read_artifact(path, relative, output), value)
  expect_identical(ns$peptide_read_artifact(path, relative, output, "candidates"),
    value["candidates"])
  writeLines("tampered", file.path(path, output[[2L]]$path))
  expect_error(ns$peptide_read_artifact(path, relative, output), "checksum")
  expect_identical(ns$peptide_read_artifact(path, relative, output, "candidates"),
    value["candidates"])
  expect_error(ns$peptide_read_artifact(path, relative, output[-2L]), "inventory")
})

test_that("snapshot JSON projection is incremental and retains ordinal fields", {
  ns <- asNamespace("Neoantimon2")
  path <- tempfile()
  on.exit(unlink(path))
  rows <- lapply(seq_len(1100L), function(i) list(id = as.character(i), payload = rep("ACDE", 3)))
  ns$atomic_json(list(run_manifest = list(id = "synthetic"), events = rows, origins = rows), path)
  max_batch <- 0L
  selected <- ns$json_read_records(path, c("events", "origins"), project_records = function(field, batch) {
    max_batch <<- max(length(batch), max_batch)
    if (field == "events") lapply(batch, `[`, "id") else list(length(batch))
  })
  expect_lte(max_batch, 512L)
  expect_identical(selected$events, lapply(rows, `[`, "id"))
  expect_equal(sum(unlist(selected$origins)), length(rows))
})

test_that("streamed JSON fragments retain legacy subdivision and bytes", {
  ns <- asNamespace("Neoantimon2")
  rows <- lapply(seq_len(1050L), function(i) list(id = i, note = if (i == 700L) "日本語" else "ASCII"))
  value <- list(candidates = list(), annotations = list(core_peptides = rows, source = NULL))
  fragment <- function(emit, encode, limit) ns$json_write_array_batches(function(accept) {
    accept(rows[seq_len(333L)])
    accept(rows[334:1030])
    accept(rows[1031:1050])
  }, emit, encode, limit)
  bytes <- function(value, fragments = NULL) {
    f <- tempfile()
    on.exit(unlink(f))
    con <- file(f, "wb")
    tryCatch(ns$json_write_chunks(value, con, leaf_bytes = 2048, verify = TRUE,
      fast = TRUE, fragments = fragments), finally = close(con))
    readBin(f, "raw", file.info(f)$size)
  }
  expected <- bytes(value)
  value$annotations["core_peptides"] <- list(NULL)
  expect_identical(bytes(value, list(annotations = list(core_peptides = fragment))), expected)
})

test_that("streamed Origin rows keep global types, order and report file bytes", {
  ns <- asNamespace("Neoantimon2")
  origins <- list(list(origin_id = "b", sample_id = "s", peptide_sequence = "ACD", score = 1),
    list(origin_id = "c", sample_id = "s", peptide_sequence = "BBB", score = .1, extra = list("note")),
    list(origin_id = "a", sample_id = "s", peptide_sequence = "ACD", flag = TRUE))
  row <- function(o) c(o, list(peptide_unit_id = "unit", report_source_event_refs = list(),
    report_context_event_refs = list("context"), source_event_mapping_status = "DECLARED",
    compound_source_context = FALSE, report_candidate_ids = list("x"),
    molecular_evidence_join = "declared", source_record_json = structure(list(o), class = "neo_report_raw")))
  old <- options(Neoantimon2.record_batch = 1L)
  on.exit(options(old), add = TRUE)
  for (format in c("tsv", "tsv-gzip")) {
    paths <- c(tempfile(), tempfile())
    on.exit(unlink(paths), add = TRUE)
    frame <- ns$report_sort_table("origins", ns$report_frame(lapply(origins, row)))
    full <- ns$report_write_table(frame, paths[[1L]], format)
    stream <- ns$report_write_origins(origins, row, character(), paths[[2L]], format)
    full$file <- stream$file
    expect_identical(stream, full)
  }
})
