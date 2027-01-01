test_that("context checkpoints keep typed payloads and stable ordering across batches", {
  ns <- asNamespace("Neoantimon2")
  root <- tempfile("context-store-")
  dir.create(file.path(root, "intermediate"), recursive = TRUE)
  root <- normalizePath(root, mustWork = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  old <- Sys.getenv("NEO_CONTEXT_STORAGE", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("NEO_CONTEXT_STORAGE") else
    Sys.setenv(NEO_CONTEXT_STORAGE = old), add = TRUE)
  Sys.setenv(NEO_CONTEXT_STORAGE = "sqlite")
  record <- function(id, tx, order, position = integer(), protein = "M") list(
    reconstruction_id = id, transcript_id = tx, order = order,
    translation = list(mutant_protein = protein, spec = list(
      reference_protein_catalog = "MU", sec_aa_positions = position)))
  rows <- list(record("z", "TX2", 1L), record("a", "TX1", 2L, 2L),
    record("z", "TX2", 3L), record("b", "TX1", 4L, protein = strrep("M", 4097L)))
  produce <- function(emit) for (row in rows) emit(row)
  relative <- "intermediate/translation_resolution.rds"
  budget <- list(record_batch = 2L, byte_batch = 8192)
  written <- ns$context_write_stage(list(path = root), relative, produce, translated = TRUE, budget = budget)
  expect_gte(written$batches, 2L)
  opened <- ns$context_open_artifact(root, relative, written$records)
  expect_s3_class(opened, "neo_context_store")
  expect_identical(ns$context_store_materialize(opened), rows)
  expect_identical(ns$context_transcript_ids(opened), c("TX1", "TX2"))
  expect_identical(ns$context_peptide_profile(opened), ns$context_peptide_profile(rows))
  ordered <- list()
  ns$context_store_visit(opened, function(page) ordered <<- c(ordered, page), by_id = TRUE)
  expect_identical(ordered, rows[c(2L, 4L, 1L, 3L)])

  expect_error(ns$context_open_artifact(root, relative, written$records[1L]), "inventory")
  cat("damaged", file = opened$path, append = TRUE)
  expect_error(ns$context_open_artifact(root, relative, written$records), "checksum|integrity")
})

test_that("reconstruction and translation can feed Peptide using verified context readers", {
  ns <- asNamespace("Neoantimon2")
  old <- Sys.getenv("NEO_CONTEXT_STORAGE", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("NEO_CONTEXT_STORAGE") else
    Sys.setenv(NEO_CONTEXT_STORAGE = old), add = TRUE)
  Sys.setenv(NEO_CONTEXT_STORAGE = "sqlite")
  project <- peptide_test_run()
  reconstructed <- ns$context_read_stage(project, "sequence_reconstruction",
    "intermediate/sequence_reconstruction.rds")
  translated <- ns$context_read_stage(project, "translation_resolution",
    "intermediate/translation_resolution.rds")
  expect_s3_class(reconstructed, "neo_context_store")
  expect_s3_class(translated, "neo_context_store")
  events <- ns$phase_read_validated(project)
  reference <- ns$reference_bundle(project)
  expect_identical(ns$context_store_materialize(reconstructed), ns$reconstruction_contexts(project, reference, events))
  expect_identical(ns$context_store_materialize(translated), ns$translation_contexts(
    project, reference, events, ns$context_store_materialize(reconstructed)))
  expect_identical(ns$peptide_read(project)$origins,
    ns$peptide_construct(project, ns$context_store_materialize(translated), events)$origins)
})
