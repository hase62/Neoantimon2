test_that("native no-predictor export is automatic, deterministic and verified", {
  p <- peptide_test_run()
  b <- neo_export_bundle(p)
  expect_identical(b$manifest$contract, "external-export-1.0.0")
  expect_identical(neo_export_bundle(p)$manifest, b$manifest)
  expect_identical(neo_export_bundle(neo_project(path = p$path))$manifest, b$manifest)
  copy <- neo_export_bundle(p, tempfile("export-copy-"))
  expect_identical(copy$manifest, b$manifest)
  expect_setequal(vapply(b$graph$candidates, `[[`, "", "candidate_id"), neo_results(p)$candidate_id)
  expect_equal(length(b$graph$links), sum(vapply(b$graph$candidates,
    function(c) length(c$origin_ids), 0L)))
  expect_gt(length(b$graph$annotations$core_peptides), 0)
  expect_true(all(vapply(b$graph$annotations$core_peptides,
    function(p) length(p$provenance_occurrences) > 0, TRUE)))
  writeLines("tampered", file.path(copy$path, "peptides.tsv"))
  expect_error(neo_export_bundle(p, copy$path), "INTEGRITY_FAILURE")
  expect_error(neo_export_bundle(p, file.path(p$path, "intermediate", "export")), "UNSAFE_PATH")
})

test_that("legacy unspecified presenters have explicit query coverage without inferred HLA", {
  cfg <- neo_config(env = character(), paths = list(run_root = tempfile("legacy-runs-")))
  p <- neo_project(config = cfg, fixture_kind = "synthetic",
    samples = data.frame(sample_id = "sample-1", patient_id = "patient-1"),
    analysis_context = fixture("simple_somatic")$run_manifest$analysis_contexts)
  p <- Neoantimon2:::run_runtime(p, function(p) {
    x <- fixture("simple_somatic"); x$run_manifest <- Neoantimon2:::read_manifest(p$path)$run_manifest
    for (table in c("events", "peptide_origins", "neoantigen_results"))
      for (i in seq_along(x[[table]])) x[[table]][[i]]$analysis_id <- p$analysis_id
    x
  })
  b <- neo_export_bundle(p)
  expect_equal(b$manifest$unsupported_presenter_queries, 1L)
  expect_equal(nrow(read.delim(file.path(b$path, "pmhc_queries.tsv"))), 0L)
  expect_identical(read.delim(file.path(b$path, "query_coverage.tsv"))$pmhc_query_status,
    "UNSUPPORTED_PRESENTER")
  expect_length(b$graph$candidates, 1L)
})

test_that("empty bundles have headers and preserve literal U", {
  cfg <- neo_config(env = character(), paths = list(run_root = tempfile("empty-runs-")))
  p <- neo_run(neo_project(config = cfg, fixture_kind = "synthetic"))
  b <- neo_export_bundle(p)
  expect_length(b$graph$candidates, 0)
  for (f in c("peptides", "pmhc_queries", "candidates", "origins", "events", "candidate_origin_links"))
    expect_equal(nrow(utils::read.delim(file.path(b$path, paste0(f, ".tsv")))), 0)
  sec <- neo_export_bundle(peptide_test_run(sec = TRUE))
  expect_true(any(grepl("U", vapply(sec$graph$candidates, `[[`, "", "peptide_sequence"), fixed = TRUE)))
})

test_that("snapshot export normalizes RDS rows without changing the merged graph", {
  plain <- Neoantimon2:::external_plain
  core <- external_test_graph()$candidates[[1L]]
  core$origin_ids <- list("o1")
  core$extra <- list(one = list("a"), empty = list(), nothing = NULL, score = 0.123456789012345)
  origin <- list(origin_id = "o1", sample_id = "s1", source_event_ids = list("event-1"))
  extra_origin <- list(origin_id = "o2", sample_id = "s1", source_event_ids = "source-1",
    feature = list(vector = c(1L, 2L), array = I("one"), text = "a\"b\nc"))
  source <- list(candidates = list(core), origins = list(extra_origin),
    observations = list(list(provider = "SAVANA", value = I("single"))))
  source$candidates[[1L]]$origin_ids <- "o2"
  lr <- list(candidates = list(core), origins = list(extra_origin),
    observations = list(list(provider = "IsoQuant", value = NULL)))
  lr$candidates[[1L]]$candidate_id <- "c2"
  lr$candidates[[1L]]$origin_ids <- "o2"
  lr$candidates[[1L]]$extra <- list(values = c(1.5, 3.25), empty = character(), null = NULL)
  snapshot <- plain(list(neoantigen_results = list(core), peptide_origins = list(origin),
    events = list(list(event_id = "event-1", extra = core$extra))))
  peptide <- list(list(pos = 5:7, provenance = I("one")))
  make <- function(source, lr, priority = NULL)
    Neoantimon2:::external_snapshot_graph(NULL, snapshot, source, lr, priority, peptide)
  whole <- function(source, lr, priority = NULL)
    Neoantimon2:::external_merge_graph(
      c(if (is.null(priority)) snapshot$neoantigen_results else priority$rows, source$candidates, lr$candidates),
      c(snapshot$peptide_origins, source$origins, lr$origins), snapshot$events,
      list(core_peptides = peptide, source = source, long_read = lr))
  expect_identical(make(source, lr), whole(source, lr))
  expect_identical(make(source, lr)$candidates[[1L]]$origin_ids, list("o1", "o2"))
  expect_identical(make(source, lr)$candidates[[1L]]$extra, snapshot$neoantigen_results[[1L]]$extra)
  priority <- list(rows = list(core))
  priority$rows[[1L]]$extra <- list(original = I("frozen"))
  expect_identical(make(source, lr, priority), whole(source, lr, priority))
  held <- list(candidates = list(), origins = list(), observations = list(list(status = "UNPAIRED_BREAKEND")))
  expect_identical(make(held, NULL), whole(held, NULL))
  bad <- source
  bad$candidates[[1L]]$sample_id <- "s2"
  expect_error(make(bad, lr), "ANNOTATION_CONFLICT.*sample_id")
  bad <- source
  bad$origins[[1L]]$sample_id <- "s2"
  expect_error(make(bad, lr), "ANNOTATION_CONFLICT.*Origin")
  bad <- source
  bad$candidates[[1L]]$origin_ids <- list("absent")
  expect_error(make(bad, NULL), "MISSING_ORIGIN")
})
