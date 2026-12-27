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
