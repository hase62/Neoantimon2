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

  linked_target <- tempfile("peptide-sqlite-linked-")
  on.exit(unlink(linked_target, recursive = TRUE), add = TRUE)
  dir.create(file.path(linked_target, "intermediate"), recursive = TRUE)
  linked_target <- normalizePath(linked_target, mustWork = TRUE)
  linked_project <- project
  linked_project$path <- linked_target
  linked_outputs <- Neoantimon2:::peptide_store_build(linked_project, contexts, events,
    resource[[1L]]$resolved_path, identity, "UNDECLARED", germline, metadata,
    list(record_batch = 1L, byte_batch = 65536), linked_candidates = TRUE)
  linked_store <- Neoantimon2:::peptide_open_artifact(linked_target, path, linked_outputs)
  expect_s3_class(linked_store$index, "neo_peptide_sqlite_v3")
  expect_identical(Neoantimon2:::peptide_store_read(linked_store), expected)
  linked_pages <- list()
  Neoantimon2:::peptide_candidate_pages(linked_store)(function(rows)
    linked_pages <<- c(linked_pages, rows))
  expect_identical(linked_pages, expected$candidates)
  Neoantimon2:::peptide_linked_candidate_provider(linked_store, function(provider) {
    count <- 0L
    provider$candidates(function(rows) for (candidate in rows) {
      ids <- character()
      provider$candidate_links(candidate, function(page) ids <<- c(ids, page))
      old <- expected$candidates[[match(candidate$candidate_id,
        vapply(expected$candidates, `[[`, "", "candidate_id"))]]
      expect_identical(as.list(ids), old$origin_ids)
      expect_identical(unname(provider$origins(ids)), expected$origins[match(ids,
        vapply(expected$origins, `[[`, "", "origin_id"))])
      count <<- count + 1L
    })
    expect_equal(count, length(expected$candidates))
    cap <- predictor_test_capability("netmhcpan")
    baseline <- Neoantimon2:::predictor_prepare(expected$candidates, "netmhcpan",
      "mhc1_presentation", cap)
    query_path <- tempfile(fileext = ".sqlite")
    on.exit(unlink(query_path), add = TRUE)
    paged <- Neoantimon2:::predictor_prepare_disk(provider$candidates, "netmhcpan",
      "mhc1_presentation", cap, query_path, candidate_links = provider$candidate_links)
    expect_identical(Neoantimon2:::predictor_run_identity(paged),
      Neoantimon2:::predictor_run_identity(baseline))
    fp <- function(x) Neoantimon2:::predictor_fingerprints(list(), x, list(), peptide_artifact = "fixture")
    expect_identical(fp(paged), fp(baseline))
    added <- expected$candidates[[1L]]
    added$origin_ids <- c(added$origin_ids, list("origin-extra-synthetic"))
    merged <- list()
    Neoantimon2:::predictor_merge_candidate_pages(function(visit) visit(expected$candidates),
      list(added))(function(rows) merged <<- c(merged, rows))
    legacy_merged <- Neoantimon2:::predictor_prepare(merged, "netmhcpan", "mhc1_presentation", cap)
    Neoantimon2:::predictor_candidate_union(provider$candidates, list(added), NULL,
      function(union) {
        union$candidates(function(rows) for (candidate in rows) {
          ids <- character()
          union$candidate_links(candidate, function(page) ids <<- c(ids, page))
          old <- merged[[match(candidate$candidate_id, vapply(merged, `[[`, "", "candidate_id"))]]
          expect_identical(as.list(ids), old$origin_ids)
          expect_identical(candidate$n_origins, old$n_origins)
        })
        union_path <- tempfile(fileext = ".sqlite")
        on.exit(unlink(union_path), add = TRUE)
        joined <- Neoantimon2:::predictor_prepare_disk(union$candidates, "netmhcpan",
          "mhc1_presentation", cap, union_path, candidate_links = union$candidate_links)
        expect_identical(Neoantimon2:::predictor_run_identity(joined),
          Neoantimon2:::predictor_run_identity(legacy_merged))
        expect_identical(fp(joined), fp(legacy_merged))
      }, core_links = provider$candidate_links)
  })
  linked_snapshot <- snapshot
  linked_snapshot$peptide_origins <- linked_store
  linked_snapshot$neoantigen_results <- linked_store
  expect_true(Neoantimon2:::validate_snapshot(linked_snapshot,
    Neoantimon2:::runtime_contract(linked_snapshot)))
  Neoantimon2:::write_runtime_snapshot(linked_project, linked_snapshot)
  expected_snapshot <- snapshot
  expected_snapshot$peptide_origins <- expected$origins
  expected_snapshot$neoantigen_results <- expected$candidates
  expect_identical(jsonlite::read_json(Neoantimon2:::runtime_snapshot_path(linked_project)),
    jsonlite::fromJSON(Neoantimon2:::json_pretty_legacy(expected_snapshot), simplifyVector = FALSE))
  corrupt <- tempfile(fileext = ".sqlite")
  on.exit(unlink(corrupt), add = TRUE)
  expect_true(file.copy(linked_store$path, corrupt))
  corrupt_db <- DBI::dbConnect(RSQLite::SQLite(), corrupt)
  DBI::dbExecute(corrupt_db, paste("UPDATE candidate_origin_links SET phase_flag = (phase_flag + 1) % 3",
    "WHERE (grp, id) = (SELECT grp, id FROM candidate_origin_links ORDER BY grp, id LIMIT 1)"))
  expect_error(Neoantimon2:::peptide_validate_candidate_links(corrupt_db), "phase mismatch")
  DBI::dbDisconnect(corrupt_db)
  cat("damaged", file = linked_store$path, append = TRUE)
  expect_error(Neoantimon2:::peptide_open_artifact(linked_target, path, linked_outputs),
    "checksum|integrity")

  # Storage stress only: preserve the typed fixture while assigning artificial
  # distinct Origin IDs to one shared peptide group. The IDs are not asserted
  # to be biological hashes. All phase categories and a duplicate provenance
  # occurrence cross multiple database pages.
  fixture_origin <- actual$origins[[1L]]
  fixture_peptide <- actual$peptides[[1L]]
  fanout_size <- as.integer(Sys.getenv("NEO_TEST_PEPTIDE_FANOUT", "1025"))
  if (length(fanout_size) != 1L || is.na(fanout_size) || fanout_size < 2L || fanout_size > 999999L)
    stop("Invalid synthetic Peptide fanout size")
  testthat::local_mocked_bindings(peptide_generate = function(project, contexts, events,
      germline_audit, append_pair, append_status) {
    for (i in seq_len(fanout_size)) {
      origin <- fixture_origin
      peptide <- fixture_peptide
      origin$origin_id <- sprintf("origin:synthetic-%06d", i)
      peptide$peptide_id <- origin$origin_id
      origin$peptide_phase_status <- c("resolved", "undetermined", "not_applicable")[[1L + (i %% 3L)]]
      append_pair(origin, peptide)
      if (i == 1L) {
        peptide$provenance_occurrences[[1L]]$reconstruction_id <- "reconstruction:extra"
        append_pair(origin, peptide)
      }
    }
  }, .package = "Neoantimon2")
  make_stress <- function(linked) {
    root <- tempfile("peptide-fanout-")
    dir.create(file.path(root, "intermediate"), recursive = TRUE)
    root <- normalizePath(root, mustWork = TRUE)
    q <- project
    q$path <- root
    output <- Neoantimon2:::peptide_store_build(q, contexts, events, resource[[1L]]$resolved_path,
      identity, "UNDECLARED", germline, metadata, list(record_batch = 64L, byte_batch = 2^20),
      linked_candidates = linked)
    list(root = root, store = Neoantimon2:::peptide_open_artifact(root, path, output))
  }
  fanout_v2 <- make_stress(FALSE)
  fanout_v3 <- make_stress(TRUE)
  on.exit(unlink(c(fanout_v2$root, fanout_v3$root), recursive = TRUE), add = TRUE)
  old_fanout <- Neoantimon2:::peptide_store_read(fanout_v2$store)
  new_fanout <- Neoantimon2:::peptide_store_read(fanout_v3$store)
  expect_identical(new_fanout, old_fanout)
  expect_true(any(vapply(new_fanout$candidates, function(x) length(x$origin_ids) == fanout_size, TRUE)))
  expect_true(any(vapply(new_fanout$peptides, function(x) length(x$provenance_occurrences) > 1L, TRUE)))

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
  source_store <- function(row) {
    path <- tempfile(fileext = ".sqlite")
    writer <- ns$source_record_writer(path)
    writer$add(row, list(origin_id = row$origin_id))
    ns$source_record_open(writer$finish(), pending = path)
  }
  shared <- source_store(full$peptide_origins[[1L]])
  on.exit(unlink(shared$path), add = TRUE)
  both <- ns$merged_runtime_origins(deferred$peptide_origins, list(), shared)
  expect_identical(both$ids, ids)
  expect_identical(ns$with_merged_runtime_origins(both, function(get, visit) get(both$ids)),
    full$peptide_origins)
  bad <- source_store(conflict)
  on.exit(unlink(bad$path), add = TRUE)
  expect_error(ns$merged_runtime_origins(deferred$peptide_origins, list(), bad), "ANNOTATION_CONFLICT")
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

test_that("experimental linked Peptide checkpoints pass the standard run and indexed reopen", {
  previous <- Sys.getenv("NEO_PEPTIDE_STORAGE", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("NEO_PEPTIDE_STORAGE") else
    Sys.setenv(NEO_PEPTIDE_STORAGE = previous), add = TRUE)
  Sys.setenv(NEO_PEPTIDE_STORAGE = "sqlite-v3")
  p <- peptide_test_run()
  store <- Neoantimon2:::peptide_runtime_store(p)
  expect_s3_class(store$index, "neo_peptide_sqlite_v3")
  complete <- Neoantimon2:::read_runtime_snapshot(p)
  indexed <- Neoantimon2:::read_runtime_snapshot(p, indexed = TRUE, stream_candidates = TRUE)
  expect_s3_class(indexed$neoantigen_results, "neo_peptide_store")
  rows <- list()
  Neoantimon2:::peptide_candidate_pages(indexed$neoantigen_results)(function(page)
    rows <<- c(rows, page))
  expect_identical(Neoantimon2:::external_plain_peptides(rows), complete$neoantigen_results)
  provider <- Neoantimon2:::peptide_linked_candidate_provider
  called <- FALSE
  testthat::local_mocked_bindings(peptide_linked_candidate_provider = function(store, code) {
    called <<- TRUE
    provider(store, code)
  }, .package = "Neoantimon2")
  predicted <- neo_run(predictor_test_project())
  expect_true(called)
  manifest <- Neoantimon2:::read_manifest(predicted$path)
  cp <- Filter(function(x) startsWith(x$step_id, "prediction_"), manifest$checkpoints)
  expect_length(cp, 1L)
  expect_identical(cp[[1L]]$status, "COMPLETED")
  Neoantimon2:::verify_checkpoint_outputs(cp[[1L]], predicted$path)
  called <- FALSE
  scored <- neo_run(recognition_gold_project())
  expect_true(called)
  scored_manifest <- Neoantimon2:::read_manifest(scored$path)
  prediction_cp <- Filter(function(x) startsWith(x$step_id, "prediction_"), scored_manifest$checkpoints)
  expect_true(length(prediction_cp) >= 1L)
  scores <- lapply(prediction_cp, function(x) Neoantimon2:::predictor_read_run(
    Neoantimon2:::predictor_artifact_root(scored), sub("^prediction_", "predictor-run-", x$step_id),
    indexed = TRUE))
  expect_gt(sum(vapply(scores, function(x) Neoantimon2:::prediction_count(x, "evidence"), 0)), 0)
})

test_that("indexed standard runtime persists paged Evidence links from Peptide v3", {
  withr::local_envvar(NEO_PEPTIDE_STORAGE = "sqlite-v3")
  n <- asNamespace("Neoantimon2")
  project <- n$run_runtime(predictor_test_project(), indexed = TRUE,
    finish_science = function(project, completed) project)
  raw <- n$input_evidence_open(project)
  expect_identical(raw$storage_version, n$evidence_paged_storage_version())
  actual <- n$evidence_materialize(raw, "candidate_links")$candidate_links
  peptide <- n$peptide_read(project)
  events <- n$phase_read_checkpoint(project)
  expected <- n$somatic_raw_construct(events, peptide, list(), project$run_id)$candidate_links
  expect_identical(actual, expected)
  manifest <- n$read_manifest(project$path)
  cp <- Filter(function(x) identical(x$step_id, "source_input_evidence"), manifest$checkpoints)
  expect_length(cp, 1L)
  n$verify_checkpoint_outputs(cp[[1L]], project$path)
  again <- n$read_runtime_snapshot(project, indexed = TRUE, stream_candidates = TRUE)
  expect_s3_class(again$neoantigen_results, "neo_peptide_store")
  cat("tamper", file = file.path(project$path, raw$candidate_paths$record$path), append = TRUE)
  expect_error(n$read_runtime_snapshot(project, indexed = TRUE, stream_candidates = TRUE),
    "checksum|integrity")
})

test_that("indexed Candidate export writes the same bundle without materializing Core Candidates", {
  withr::local_envvar(NEO_PEPTIDE_STORAGE = "sqlite")
  ns <- asNamespace("Neoantimon2")
  p <- peptide_test_run()
  eager <- ns$read_runtime_snapshot(p, indexed = TRUE)
  indexed <- ns$read_runtime_snapshot(p, indexed = TRUE, stream_candidates = TRUE)
  root <- withr::local_tempdir()
  target <- file.path(root, c("full", "indexed", "indexed-events"))
  left <- ns$export_bundle(p, target[[1L]], eager, return_graph = FALSE)
  right <- ns$export_bundle(p, target[[2L]], indexed, return_graph = FALSE)
  expect_identical(right, left)
  manifest <- ns$read_manifest(p$path)
  pipeline <- Filter(function(cp) cp$step_id == "pipeline", manifest$checkpoints)[[1L]]
  checksum <- pipeline$output_records[[1L]]$checksum$value
  events <- ns$external_event_store()
  on.exit(events$close(), add = TRUE)
  expect_error(ns$read_runtime_snapshot(p, indexed = TRUE, stream_candidates = TRUE,
    export_events = events), "already validated snapshot")
  deferred <- ns$read_runtime_snapshot(p, indexed = TRUE, stream_candidates = TRUE,
    validated_sha256 = checksum, export_events = events)
  expect_s3_class(deferred$events, "neo_export_event_store")
  third <- ns$export_bundle(p, target[[3L]], deferred, return_graph = FALSE)
  expect_identical(third, left)
  for (file in c("manifest.json", ns$external_export_files())) for (path in target[-1L])
    expect_identical(ns$external_sha(file.path(target[[1L]], file)),
      ns$external_sha(file.path(path, file)), info = file)

  base <- eager$neoantigen_results[[1L]]
  extra <- lapply(c(sprintf("a:%04d", 1:260), base$candidate_id, sprintf("z:%04d", 1:260)),
    function(id) {
      row <- base
      row$candidate_id <- id
      row$origin_ids <- list("added-origin")
      row
    })
  duplicate <- extra[[1L]]
  duplicate$origin_ids <- list("another-origin")
  extra <- c(extra, list(duplicate))
  expected <- ns$external_merge_graph(c(eager$neoantigen_results, extra),
    list(), origin_ids = character(), materialize_links = FALSE)$candidates
  actual <- list()
  visit <- ns$external_merged_candidate_pages(indexed$neoantigen_results, extra)
  visit(function(batch) {
    expect_lte(length(batch), 512L)
    actual <<- c(actual, batch)
  })
  expect_identical(actual, expected)
  conflicts <- extra
  conflicts[[261L]]$mhc_key <- "unrelated"
  expect_error(ns$external_merged_candidate_pages(indexed$neoantigen_results, conflicts)(identity),
    "ANNOTATION_CONFLICT")
  origins <- ns$merged_runtime_origins(indexed$peptide_origins, list())
  expect_error(ns$external_indexed_candidate_links(visit, origins)(identity), "MISSING_ORIGIN")
})

test_that("export Event spool rejects duplicate keys and reads by Event ID order", {
  ns <- asNamespace("Neoantimon2")
  store <- ns$external_event_store()
  on.exit(store$close(), add = TRUE)
  late <- list(event_id = "event-z", sample_id = "sample", detail = list(utf8 = "由来", value = 1L))
  early <- list(event_id = "event-a", sample_id = "sample", detail = list(utf8 = "行", value = NULL))
  store$append(list(late))
  store$append(list(early))
  actual <- list()
  store$visit(function(rows) actual <<- c(actual, rows))
  expect_identical(actual, list(early, late))
  expect_error(store$append(list(late)), "UNIQUE constraint")
})

test_that("Peptide transaction retains its original error after automatic rollback", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, "CREATE TABLE test_rows (id TEXT, payload BLOB)")
  Neoantimon2:::peptide_store_transaction(db, Neoantimon2:::peptide_store_append(db,
    "test_rows", data.frame(id = c("a", "b"), payload = I(list(as.raw(1:3), as.raw(4:6))))))
  observed <- DBI::dbGetQuery(db, "SELECT id, payload FROM test_rows ORDER BY id")
  expect_identical(observed$id, c("a", "b"))
  expect_identical(as.list(observed$payload), list(as.raw(1:3), as.raw(4:6)))
  expect_error(Neoantimon2:::peptide_store_transaction(db, {
    DBI::dbExecute(db, "ROLLBACK")
    stop("original synthetic write error")
  }), "original synthetic write error")
})

test_that("indexed Event primary keys use the contract's NFC identity", {
  n <- asNamespace("Neoantimon2")
  composed <- "event-\u00e9"
  decomposed <- "event-e\u0301"
  expect_false(identical(composed, decomposed))
  expect_identical(n$canonical_bytes(list(composed)), n$canonical_bytes(list(decomposed)))
  store <- n$external_event_store()
  on.exit(store$close(), add = TRUE)
  store$enforce_primary()
  first <- list(event_id = composed, sample_id = "sample")
  store$append(list(first))
  expect_error(store$append(list(list(event_id = decomposed, sample_id = "sample"))),
    "UNIQUE constraint")
  actual <- list()
  store$visit_original(function(rows) actual <<- c(actual, rows))
  expect_identical(actual, list(first))
  expect_error(store$enforce_primary(), "after insertion")
  expect_error(n$phase_write_projected(list(first, list(event_id = decomposed)), tempfile()),
    "duplicate primary key")
})
