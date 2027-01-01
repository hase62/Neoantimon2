test_that("interval lookup reports nested edits and exact retained runs in original order", {
  build <- Neoantimon2:::source_interval_index
  query <- Neoantimon2:::source_interval_query
  runs <- Neoantimon2:::source_coordinate_runs(c(60:55, NA, 7:10, 59:57, 4L))
  expect_identical(runs, list(start = c(4L, 7L, 55L), end = c(4L, 10L, 60L)))
  start <- c(1L, 53L, 2L, 55L, 61L, 59L, 35L, 4L)
  end <- c(100L, 56L, 3L, 55L, 61L, 59L, 47L, 4L)
  keys <- c(rep("chr1", 7L), "chr2")
  expect_identical(query(build(keys, start, end), "chr1", runs$start, runs$end),
    c(1L, 2L, 4L, 6L))
  set.seed(291201)
  start <- sample.int(5000L, 1000L, replace = TRUE)
  end <- start + c(10000L, sample.int(100L, 999L, replace = TRUE))
  keys <- rep(c("chr1", "chr2"), length.out = length(start))
  index <- build(keys, start, end)
  for (i in seq_len(20L)) {
    left <- sample.int(7500L, 12L); right <- left + 6L
    expected <- which(keys == "chr1" & vapply(seq_along(start), function(j)
      any(start[[j]] <= right & end[[j]] >= left), TRUE))
    expect_identical(query(index, "chr1", left, right), expected)
  }
})

test_that("fusion holds respect contig order, audit input order, and edit order", {
  event <- list(structure = list(sample_id = "s",
    left = list(strand = "+"), right = list(strand = "-")))
  structure <- list(sequence = "ATGAAAAAAAATTTTTT",
    coordinates = c(1:4, 9:11, NA_integer_, 20:12),
    contigs = c(rep("chr1", 7L), NA_character_, rep("chr2", 9L)),
    left_length = 7L, source_resume_nt = 9L, coding_start = 1L)
  row <- function(id, contig, pos, end = pos, alt = "T", sample = "s")
    list(event_id = id, event_role = "germline", sample_id = sample, contig = contig,
      pos = pos, end = end, ref = "A", alt = alt)
  gap <- function(id, contig, start, end) {
    list(summary = list(sample_id = "s", input_id = id),
      gaps = stats::setNames(list(list(start = start, end = end)), contig))
  }
  bg <- Neoantimon2:::source_fusion_background
  rows <- list(row("intronic", "chr1", 6L), row("other", "chr1", 4L, sample = "other"),
    row("right-first", "chr2", 18L, 19L, "N"), row("left-second", "chr1", 4L))
  expect_identical(bg(event, structure, rows[1:2], list()), structure)
  reason <- bg(event, structure, rows, list())
  expect_identical(reason$reason, "BND_GERMLINE_NON_SNP_UNRESOLVED")
  expect_identical(reason$germline_unresolved[[1L]]$event_id, "right-first")

  first <- gap("first", "chr1", 1L, 2L)
  second <- gap("second", "chr2", c(14L, 18L), c(15L, 19L))
  second$unresolved <- list(chr1 = list(list(start = 4L, end = 9L, input_id = "second")))
  held <- bg(event, structure, rows, list(first, second))
  expect_identical(held$reason, "BND_GERMLINE_ALLELE_UNRESOLVED")
  expect_identical(held$germline_unresolved[[1L]]$input_id, "second")
  second$unresolved <- NULL
  held <- bg(event, structure, rows, list(first, second))
  expect_identical(held$reason, "BND_GERMLINE_CALLABILITY_GAP")
  expect_identical(held$germline_unresolved[[1L]]$input_id, "first")
  held <- bg(event, structure, rows, list(second))
  expect_identical(vapply(held$germline_unresolved, `[[`, 0L, "start"), c(18L, 14L))
})

test_that("phase keeps duplicate eligible anchors and poisons only shared-marker edges", {
  expect_identical(Neoantimon2:::phase_orientations(list()), list())
  expect_identical(Neoantimon2:::phase_orientations(list(list(event_details_json = list()))), list())
  anchor <- function(block, input, side = "LEFT", mechanism = "GT_PS", record = "record:1",
                     state = side, status = "INTERPRETABLE")
    list(block_id = block, input_id = input, local_side = side, genotype_state = state,
      status = status, mechanism = mechanism, source_record = record)
  row <- function(id, pos, assertions, sample = "s") {
    list(event_id = id, patient_id = "p", sample_id = sample, genome_assembly = "a",
      contig = "c", pos = pos, ref = "A", alt = "C",
      event_details_json = list(phase_assertions = assertions))
  }
  a <- anchor("block:a", "input:a")
  b <- anchor("block:b", "input:b", "RIGHT")
  c <- anchor("block:c", "input:c")
  own <- anchor("block:d", "input:a", mechanism = "PGT_PID")
  rows <- list(row("e1", 1L, list(a, a, b)), row("e2", 2L, list(b, c)),
    row("e3", 3L, list(a, anchor("block:c", "input:c", "RIGHT"))),
    row("e4", 4L, list(a, own, anchor("block:f", "input:a", record = "other"))),
    row("e5", 1L, list(anchor("block:g", "input:z")), sample = "different"))
  out <- Neoantimon2:::phase_orientations(rows)
  expect_identical(vapply(out, `[[`, "", "orientation"),
    c("CONFLICT", "CONFLICT", "SAME", "CONFLICT"))
  expect_identical(vapply(out, `[[`, "", "evidence"),
    c("SHARED_MARKER", "SHARED_MARKER", "SOURCE_ASSERTION", "SHARED_MARKER"))
  expect_identical(length(out[[1L]]$anchors), 2L)
  expect_identical(out[[1L]]$anchors[[1L]], out[[1L]]$anchors[[2L]])
  expect_identical(out[[1L]]$anchors[[1L]]$anchor_event_ids, list("e1"))
  expect_identical(out[[1L]]$anchors[[1L]]$source_records, list("record:1", "record:1"))
  conflict <- anchor(NULL, "input:a", NULL, state = "UNKNOWN", status = "CONFLICT")
  expect_identical(Neoantimon2:::phase_orientations(list(rows[[1L]],
    row("e6", 1L, list(conflict)))), list())
})

test_that("batched TSV cells retain the existing JSON and quoting bytes", {
  row <- list(id = "α\t\"A\"\n", array = list(0, list(), list(a = NULL, b = "é,[]\\\"\n")),
    vector = c(NA_integer_, 10L), object = list(x = as.Date("2020-01-01")),
    scalar = "comma,", missing = NULL)
  rows <- c(rep(list(row), 520L), list(list(id = "x", array = list(list(), 0L, NA_real_))))
  fields <- names(row)
  expect_identical(Neoantimon2:::external_tsv_flat(rows, fields),
    Neoantimon2:::somatic_flat(rows, fields))
  old <- tempfile(); new <- tempfile()
  on.exit(unlink(c(old, new)))
  utils::write.table(Neoantimon2:::somatic_flat(rows, fields), old, sep = "\t",
    row.names = FALSE, quote = TRUE, qmethod = "double", na = "")
  Neoantimon2:::external_write_tsv(rows, fields, new)
  expect_identical(readBin(old, "raw", file.size(old)), readBin(new, "raw", file.size(new)))
})

test_that("plain peptide records match jsonlite round trips and atomic JSON bytes", {
  row <- list(sequence = "ACDEFGHI", ranges = c(1L, 10L), status = list(kept = TRUE),
    examples = list(NA_character_, NA_integer_, NA, c(TRUE, NA), integer(), NULL,
      structure(list(), names = character()), c("A", "B\n")),
    flags = logical())
  plain <- list(sequence = "ACDEFGHI", ranges = c(1L, 10L),
    statuses = list(kept = TRUE, pending = NULL), flags = logical())
  rows <- list(row, plain, list(num = c(0, pi)), list(text = "日本語"),
    list(example = structure(list(1L, 2L), names = c("x", ""))),
    list(example = structure(list(1L, 2L), names = c("x", "x"))),
    list(example = structure(c(1L, 2L), dim = c(1L, 2L))), list(date = as.Date("2000-01-01")))
  prior <- Neoantimon2:::external_plain(rows)
  current <- Neoantimon2:::external_plain_peptides(rows)
  expect_identical(current, prior)
  old <- tempfile(); new <- tempfile()
  on.exit(unlink(c(old, new)))
  Neoantimon2:::atomic_json(prior, old)
  Neoantimon2:::atomic_json(current, new)
  expect_identical(readBin(old, "raw", file.size(old)), readBin(new, "raw", file.size(new)))
})

test_that("compact phase paths keep the first shortest edge and its evidence", {
  ns <- asNamespace("Neoantimon2")
  edge <- function(a, b, orientation, evidence) list(kind = "block_orientation",
    source_block = a, target_block = b, orientation = orientation, evidence = evidence,
    anchors = list(list(o = "retained on Event")))
  row <- function(id, block, links = list(), phase_status = "EVALUATED") {
    list(event_id = id, patient_id = "person", sample_id = "sample", contig = "c",
      phase_status = phase_status, phase_links_json = links,
      event_details_json = list(phase_assertions = list(list(block_id = block, local_side = "LEFT"))))
  }
  rows <- list(row("a", "A", list(
    edge("A", "B", "FLIPPED", "SHARED_MARKER"),
    edge("A", "B", "SAME", "SOURCE_ASSERTION"),
    edge("A", "C", "CONFLICT", "SHARED_MARKER"))),
    row("b", "B", list(edge("B", "C", "FLIPPED", "SHARED_MARKER"))), row("c", "C"),
    row("d", "C", phase_status = "NOT_EVALUABLE"))
  index <- ns$phase_relation_index(rows)
  expect_identical(ns$phase_relative_events(index, "a", "b"),
    list(relation = "OPPOSITE_HAPLOTYPE", evidence = "SHARED_MARKER"))
  expect_identical(ns$phase_relative_events(index, "a", "c"),
    list(relation = "SAME_HAPLOTYPE", evidence = "TRANSITIVE"))
  expect_identical(ns$phase_relative_events(index, "c", "b"),
    list(relation = "OPPOSITE_HAPLOTYPE", evidence = "SHARED_MARKER"))
  expect_identical(ns$phase_relative_events(index, "c", "d"),
    list(relation = "UNKNOWN", evidence = "NONE"))
})

test_that("phase checkpoint projection preserves Event values, order and validation", {
  ns <- asNamespace("Neoantimon2")
  inputs <- c("source_a.vcf", "source_b_flipped.vcf")
  files <- vapply(inputs, function(name)
    normalizePath(testthat::test_path("..", "fixtures", "phase", name)), "")
  p <- phase_event_test_project(files, rep("somatic_vcf", length(files)), inputs)
  rows <- ns$event_import_project(p)
  expected <- ns$phase_resolve_events(rows)
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  projection <- ns$phase_write_projected(rows, path)
  owner <- new.env(parent = emptyenv())
  owner$events <- rows
  expect_identical(ns$phase_apply_projection(owner, projection), expected)
  expect_null(owner$events)
  expect_identical(ns$json_read_records(path), ns$external_plain(expected))
  expect_error(ns$phase_write_projected(c(rows, rows[1L]), path), "duplicate primary key")
  expect_identical(ns$json_read_records(path), ns$external_plain(expected))
  expected_bytes <- readBin(path, "raw", file.size(path))
  local_mocked_bindings(phase_assertion_should_spool = function(rows) TRUE,
    .package = "Neoantimon2")
  spilled <- ns$phase_write_projected(rows, path)
  expect_s3_class(spilled$assertions, "neo_phase_assertions")
  staged_path <- spilled$assertions$path
  expect_true(file.exists(staged_path))
  expect_identical(readBin(path, "raw", file.size(path)), expected_bytes)
  owner$events <- rows
  expect_identical(ns$phase_apply_projection(owner, spilled), expected)
  expect_false(file.exists(staged_path))
  expect_identical(ns$phase_resolve_events(rows), expected)
})

test_that("spilled Phase assertions preserve empty and oversized records and detect missing pages", {
  ns <- asNamespace("Neoantimon2")
  values <- list(list(), list(list(text = strrep("x", 5L * 1024L * 1024L))),
    list(list(text = "日本語", integer = 1L, missing = NULL)))
  local_mocked_bindings(phase_event_assertions = function(row) values[[row]],
    .package = "Neoantimon2")
  store <- ns$phase_assertion_spool(as.list(seq_along(values)), function(...) invisible(NULL))
  path <- store$path
  on.exit(ns$phase_assertion_close(store), add = TRUE)
  expect_identical(ns$phase_assertion_get(store, 2L), values[[2L]])
  expect_identical(ns$phase_assertion_subset(store, c(3L, 1L, 2L)), values[c(3L, 1L, 2L)])
  store$page <- NULL
  DBI::dbExecute(store$db, "DELETE FROM assertions WHERE ordinal = 2")
  expect_error(ns$phase_assertion_get(store, 2L), "inventory")
  ns$phase_assertion_close(store)
  expect_false(file.exists(path))
})

test_that("failed Phase assertion generation removes its temporary store", {
  ns <- asNamespace("Neoantimon2")
  before <- list.files(tempdir(), pattern = "^neo-phase-assertions-")
  local_mocked_bindings(phase_event_assertions = function(row) stop("injected phase failure"),
    .package = "Neoantimon2")
  expect_error(ns$phase_assertion_spool(list(1L), function(...) invisible(NULL)),
    "injected phase failure")
  expect_identical(list.files(tempdir(), pattern = "^neo-phase-assertions-"), before)
})

test_that("Phase assertion storage override selects a layout without changing the science", {
  ns <- asNamespace("Neoantimon2")
  withr::local_envvar(c(NEO_PHASE_ASSERTION_STORAGE = "memory"))
  expect_false(ns$phase_assertion_should_spool(list(1L)))
  Sys.setenv(NEO_PHASE_ASSERTION_STORAGE = "sqlite")
  expect_true(ns$phase_assertion_should_spool(list(1L)))
  expect_false(ns$phase_assertion_should_spool(list()))
  Sys.setenv(NEO_PHASE_ASSERTION_STORAGE = "bad")
  expect_error(ns$phase_assertion_should_spool(list(1L)), "must be auto")
})

test_that("indexed Phase reread rejects canonical duplicate Event keys", {
  ns <- asNamespace("Neoantimon2")
  input <- normalizePath(testthat::test_path("..", "fixtures", "phase", "source_a.vcf"))
  p <- phase_event_test_project(input, "somatic_vcf", "source_a")
  rows <- ns$phase_resolve_events(ns$event_import_project(p))
  first <- rows[[1L]]
  first$event_id <- "event-\u00e9"
  second <- first
  second$event_id <- "event-e\u0301"
  expect_error(ns$validate_table(list(first, second), "events"), "duplicate primary key")
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  ns$atomic_json(list(first, second), path)
  testthat::local_mocked_bindings(
    phase_stage_path = function(project) path,
    phase_stage_fingerprints = function(project) list(),
    checkpoint_reusable = function(...) TRUE,
    .package = "Neoantimon2")
  store <- ns$external_event_store()
  on.exit(store$close(), add = TRUE)
  expect_error(ns$phase_read_indexed(p, store), "UNIQUE constraint")
})

test_that("source target validation indexes Events only for targeted evidence", {
  ns <- asNamespace("Neoantimon2")
  events <- list(list(event_id = "a", sample_id = "one"))
  expect_invisible(ns$somatic_validate_source_targets(list(), events))
  expect_invisible(ns$somatic_validate_source_targets(
    list(list(kind = "expression")), events))
  expect_invisible(ns$somatic_validate_source_targets(
    list(list(kind = "dna_reads", sample_id = "one",
      rows = list(list(event_id = "a")))), events))
  expect_error(ns$somatic_validate_source_targets(
    list(list(kind = "dna_reads", sample_id = "two",
      rows = list(list(event_id = "a")))), events), "event/sample")
  expect_error(ns$somatic_validate_source_targets(
    list(list(kind = "rna_reads", sample_id = "one",
      rows = list(list(event_id = "a"), list(event_id = "a")))), events), "Duplicate")
  event_store <- ns$external_event_store()
  on.exit(event_store$close(), add = TRUE)
  many <- lapply(seq_len(300L), function(i) list(event_id = sprintf("event-%04d", i), sample_id = "one"))
  event_store$append(many)
  rows <- lapply(rev(many), function(x) list(event_id = x$event_id))
  source <- list(kind = "dna_reads", sample_id = "one", rows = rows)
  expect_invisible(ns$somatic_validate_source_targets(list(source), event_store))
  source$rows[[1L]]$event_id <- "missing"
  expect_error(ns$somatic_validate_source_targets(list(source), event_store), "event/sample")
  source$rows[[1L]]$event_id <- "event-0300"
  source$sample_id <- "other"
  expect_error(ns$somatic_validate_source_targets(list(source), event_store), "event/sample")
  source$sample_id <- "one"
  source$rows[[1L]]$event_id <- source$rows[[2L]]$event_id
  expect_error(ns$somatic_validate_source_targets(list(source), event_store), "Duplicate")
})
