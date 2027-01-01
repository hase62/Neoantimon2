test_that("indexed peptide checkpoints preserve ordered records and duplicate provenance", {
  project <- peptide_test_run()
  snapshot <- Neoantimon2:::read_runtime_snapshot(project)
  events <- snapshot$events
  contexts <- readRDS(Neoantimon2:::translation_stage_path(project))
  expect_gt(length(contexts), 0)
  repeated <- contexts[[1L]]
  repeated$reconstruction_id <- paste0("zz:", repeated$reconstruction_id)
  repeated$translation$translation_id <- paste0("second:", repeated$translation$translation_id)
  contexts <- c(list(repeated), contexts)
  resource <- Filter(function(x) identical(x$logical_name, "reference.protein_fasta"), project$resources)
  identity <- Neoantimon2:::identity_records(resource)
  germline <- Neoantimon2:::germline_stage_read(project)
  metadata <- list(translation_artifact = Neoantimon2:::translation_stage_output(project),
    self_proteome_checksum = Neoantimon2:::peptide_reference_checksum(project))
  expected <- c(Neoantimon2:::peptide_construct(project, contexts, events,
    resource[[1L]]$resolved_path, identity, germline_audit = germline), metadata)

  target <- tempfile("peptide-sqlite-")
  on.exit(unlink(target, recursive = TRUE), add = TRUE)
  dir.create(file.path(target, "intermediate"), recursive = TRUE)
  target <- normalizePath(target, mustWork = TRUE)
  project$path <- target
  outputs <- Neoantimon2:::peptide_store_build(project, contexts, events, resource[[1L]]$resolved_path,
    identity, "UNDECLARED", germline, metadata, list(record_batch = 1L, byte_batch = 65536))
  path <- "intermediate/peptide_candidates.rds"
  actual <- Neoantimon2:::peptide_read_artifact(target, path, outputs)
  expect_identical(actual, expected)
  expect_true(any(vapply(actual$peptides, function(x) length(x$provenance_occurrences) > 1L, TRUE)))

  store <- Neoantimon2:::peptide_open_artifact(target, path, outputs)
  seen <- 0L
  Neoantimon2:::peptide_store_visit(store, "origins", function(batch) {
    seen <<- seen + length(batch)
    i <- vapply(batch, `[[`, "", "origin_id")
    found <- Neoantimon2:::with_peptide_store(store,
      function(db) Neoantimon2:::peptide_store_get(db, "origins", i))
    expect_identical(unname(found), batch)
    FALSE
  })
  expect_identical(seen, length(actual$origins))
  ids <- vapply(actual$peptides, `[[`, "", "peptide_id")
  projected <- Neoantimon2:::with_peptide_store(store,
    function(db) Neoantimon2:::peptide_store_evidence(db, ids))
  for (p in actual$peptides) {
    record <- projected[[p$peptide_id]]
    expect_identical(record$provenance, p$provenance)
    expect_identical(record$reconstruction_ids, as.list(sort(unique(
      vapply(p$provenance_occurrences, `[[`, "", "reconstruction_id")), method = "radix")))
  }

  # The pipeline can check the same typed relations and publish its JSON
  # without loading the complete Origin table into R.
  snapshot$peptide_origins <- store
  snapshot$neoantigen_results <- actual$candidates
  contract <- Neoantimon2:::runtime_contract(snapshot)
  expect_true(Neoantimon2:::validate_snapshot(snapshot, contract))
  Neoantimon2:::write_runtime_snapshot(project, snapshot)
  legacy <- snapshot
  legacy$peptide_origins <- actual$origins
  emitted <- jsonlite::read_json(Neoantimon2:::runtime_snapshot_path(project))
  expect_identical(emitted, jsonlite::fromJSON(Neoantimon2:::json_pretty_legacy(legacy), simplifyVector = FALSE))
  lost <- snapshot
  lost$neoantigen_results[[1L]]$origin_ids <- list()
  expect_error(Neoantimon2:::validate_snapshot(lost, contract), "All origins must be preserved")

  cat("damaged", file = store$path, append = TRUE)
  expect_error(Neoantimon2:::peptide_open_artifact(target, path, outputs), "checksum|integrity")
})
