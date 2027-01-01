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
  streamed <- snapshot
  streamed$neoantigen_results <- store
  expect_true(Neoantimon2:::validate_snapshot(streamed, contract))
  Neoantimon2:::write_runtime_snapshot(project, streamed)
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

test_that("the CLI can defer verified Origins and rejects disagreement with its snapshot", {
  previous <- Sys.getenv("NEO_PEPTIDE_STORAGE", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("NEO_PEPTIDE_STORAGE") else
    Sys.setenv(NEO_PEPTIDE_STORAGE = previous), add = TRUE)
  Sys.setenv(NEO_PEPTIDE_STORAGE = "sqlite")
  ns <- asNamespace("Neoantimon2")
  p <- peptide_test_run()
  full <- ns$read_runtime_snapshot(p)
  deferred <- ns$read_runtime_snapshot(p, indexed = TRUE)
  streamed <- ns$read_runtime_snapshot(p, indexed = TRUE, stream_candidates = TRUE)
  expect_s3_class(streamed$neoantigen_results, "neo_peptide_store")
  candidates <- list()
  ns$peptide_candidate_pages(streamed$neoantigen_results)(function(rows) candidates <<- c(candidates, rows))
  expect_identical(ns$external_plain_peptides(candidates), full$neoantigen_results)
  expect_s3_class(deferred$peptide_origins, "neo_peptide_store")
  expect_identical(ns$runtime_origin_count(deferred$peptide_origins), as.double(length(full$peptide_origins)))
  ids <- vapply(full$peptide_origins, `[[`, "", "origin_id")
  expect_identical(ns$runtime_origin_select(deferred$peptide_origins, rev(ids)), full$peptide_origins)

  added <- full$peptide_origins[[1L]]
  added$origin_id <- "zz:additional-origin"
  view <- ns$merged_runtime_origins(deferred$peptide_origins, list(added, full$peptide_origins[[1L]]))
  expect_identical(view$ids, c(ids, added$origin_id))
  expect_identical(ns$with_merged_runtime_origins(view, function(get, visit) get(rev(view$ids))),
    rev(c(full$peptide_origins, list(added))))
  conflict <- full$peptide_origins[[1L]]
  conflict$gene_symbol <- "CONFLICT"
  expect_error(ns$merged_runtime_origins(deferred$peptide_origins, list(conflict)), "ANNOTATION_CONFLICT")
  extension <- list(origins = list(added), candidates = full$neoantigen_results[1L])
  legacy_graph <- ns$external_snapshot_graph(p, full, extension, NULL, NULL, NULL)
  indexed_graph <- ns$external_snapshot_graph(p, deferred, extension, NULL, NULL, NULL)
  expect_identical(setdiff(names(indexed_graph), "origin_view"), names(legacy_graph))
  pages <- list()
  ns$external_candidate_link_pages(indexed_graph$candidates, indexed_graph$origin_view$ids)(
    function(rows) pages[[length(pages) + 1L]] <<- rows)
  expect_identical(unlist(pages, recursive = FALSE), legacy_graph$links)

  # Even if the supplied snapshot checksum matches the changed artifact, it
  # must agree with the independently verified Peptide checkpoint.
  bogus <- full
  bogus$peptide_origins[[1L]]$gene_symbol <- "CORRUPTED"
  ns$atomic_json(bogus, ns$runtime_snapshot_path(p))
  manifest <- ns$read_manifest(p$path)
  step <- which(vapply(manifest$checkpoints, function(cp) cp$step_id == "pipeline", TRUE))
  manifest$checkpoints[[step]]$output_records <- list(ns$runtime_output_record(p))
  expect_error(ns$read_runtime_snapshot(p, manifest, indexed = TRUE), "Origins differ")

  for (change in c("modify", "reorder", "omit")) {
    bogus <- full
    if (change == "modify") bogus$neoantigen_results[[1L]]$ligand_sequence <- "ACDEFGHIK"
    if (change == "reorder") bogus$neoantigen_results <- rev(bogus$neoantigen_results)
    if (change == "omit") bogus$neoantigen_results <- bogus$neoantigen_results[-1L]
    ns$atomic_json(bogus, ns$runtime_snapshot_path(p))
    manifest$checkpoints[[step]]$output_records <- list(ns$runtime_output_record(p))
    expect_error(ns$read_runtime_snapshot(p, manifest, indexed = TRUE, stream_candidates = TRUE),
      "Candidates differ|neoantigen_results inventory differs")
  }
})
