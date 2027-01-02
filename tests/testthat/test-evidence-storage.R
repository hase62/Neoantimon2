test_that("Evidence parts preserve legacy identity, order, sources, links and reports", {
  event <- somatic_test_event()
  second <- event
  second$event_id <- "event:0"
  second$contig <- "chr2"
  second$pos <- 2
  second$end <- 9
  second$event_role <- "germline"
  second$expression_json <- list(multiline = "由来\tSomething\nQuoted \"source\"", count = 14L)
  events <- list(event, second)
  peptide <- somatic_test_peptide()
  peptide$origins[[1L]]$germline_context_ids <- list(second$event_id)
  sources <- list(somatic_test_source("dna_reads", list(somatic_test_row())),
    somatic_test_source("expression", list(list(sample_id = "sample-1", transcript_id = "TX1.4",
      gene_id = "GENE1", gene_tpm = "3", transcript_tpm = "1.25"))))
  old <- somatic_raw_construct(events, peptide, sources, "evidence-fixture")
  origin_lookup <- stats::setNames(peptide$origins, vapply(peptide$origins, `[[`, "", "origin_id"))
  peptide_lookup <- stats::setNames(lapply(peptide$peptides, function(x) list(
    peptide_id = x$peptide_id, provenance = x$provenance,
    reconstruction_ids = as.list(sort(unique(vapply(x$provenance_occurrences,
      `[[`, "", "reconstruction_id")), method = "radix")))),
    vapply(peptide$peptides, `[[`, "", "peptide_id"))
  event_lookup <- stats::setNames(old$event_evidence, vapply(old$event_evidence, `[[`, "", "event_id"))
  projector <- somatic_link_projector(function(ids) origin_lookup[ids],
    function(ids) peptide_lookup[ids], function(ids) event_lookup[ids], old$expression_evidence, sources)
  candidate <- peptide$candidates[[1L]]
  ids <- unlist(candidate$origin_ids, use.names = FALSE)
  linked <- candidate
  linked$origin_ids <- list()
  attr(linked, "neo_linked_origins") <- TRUE
  attr(linked, "neo_link_count") <- length(ids)
  pages <- list()
  headers <- projector(list(linked), candidate_links = function(row, visit) visit(ids),
    path_sink = function(row, paths) pages[[length(pages) + 1L]] <<- paths)
  expect_s3_class(headers[[1L]], "neo_paged_evidence_link")
  expect_equal(headers[[1L]]$path_count, length(ids))
  expect_identical(unlist(pages, recursive = FALSE), old$candidate_links[[1L]]$origin_paths)
  expect_error(projector(list(linked)), "requires paged")
  expect_error(projector(list(linked), candidate_links = function(row, visit) visit(character()),
    path_sink = function(...) NULL), "count mismatch")
  for (row in old$evidence_rows) {
    prefix <- sub(":.*$", ":", row$evidence_id)
    expect_identical(row$evidence_id, paste0(prefix,
      infra_hash(row[setdiff(names(row), c("evidence_id", "run_id"))])))
  }
  for (row in old$event_evidence)
    expect_identical(row$evidence_id, paste0("somatic-event-evidence:",
      infra_hash(row[setdiff(names(row), c("evidence_id", "run_id"))])))

  root <- normalizePath(withr::local_tempdir(), mustWork = TRUE)
  dir.create(file.path(root, "intermediate"))
  paged_peptide <- peptide
  link_sets <- stats::setNames(lapply(peptide$candidates, function(x)
    unlist(x$origin_ids, use.names = FALSE)), vapply(peptide$candidates, `[[`, "", "candidate_id"))
  paged_peptide$candidates <- function(visit) {
    records <- lapply(peptide$candidates, function(x) {
      attr(x, "neo_link_count") <- length(x$origin_ids)
      x$origin_ids <- list()
      attr(x, "neo_linked_origins") <- TRUE
      x
    })
    visit(records)
  }
  paged_peptide$candidate_links <- function(candidate, visit) visit(link_sets[[candidate$candidate_id]])
  paged_writer <- evidence_writer(root, "paged-links-", function(...) NULL, paged_links = TRUE)
  on.exit(paged_writer$close(), add = TRUE)
  paged_raw <- paged_writer$finish(evidence_construct(events, paged_peptide, sources,
    "evidence-fixture", paged_writer, budget = list(record_batch = 1L, byte_batch = 5000L)))
  validate_evidence_generated(paged_raw, events, paged_peptide)
  paged_outputs <- evidence_output_records(paged_raw)
  verify_checkpoint_outputs(list(output_records = paged_outputs), root)
  paged_raw <- evidence_validate_index(paged_raw, root, paged_outputs)
  expect_identical(paged_raw$storage_version, evidence_paged_storage_version())
  expect_identical(evidence_materialize(paged_raw), old)
  wrong_count <- paged_raw
  wrong_count$candidate_paths$count <- wrong_count$candidate_paths$count + 1
  expect_error(evidence_validate_index(wrong_count, root, paged_outputs), "inventory mismatch")
  wrong_header <- paged_raw
  wrong_header$parts$candidate_links[[1L]]$keys$sample_id[[1L]] <- "wrong-sample"
  expect_error(evidence_validate_index(wrong_header, root, paged_outputs), "identity mismatch")
  cat("damaged", file = file.path(root, paged_raw$candidate_paths$record$path), append = TRUE)
  expect_error(evidence_subset(paged_raw, "candidate_links", "candidate_id",
    candidate$candidate_id), "checksum|integrity")
  writer <- evidence_writer(root, "fixture-", function(...) NULL)
  index <- writer$finish(evidence_construct(events, peptide, sources, "evidence-fixture", writer,
    budget = list(record_batch = 1L, byte_batch = 5000L)))
  validate_evidence_generated(index, events, peptide)
  outputs <- evidence_output_records(index)
  verify_checkpoint_outputs(list(output_records = outputs), root)
  raw <- evidence_validate_index(index, root, outputs)
  ordinary <- evidence_getter(raw, "event_evidence", "event_id", c("tumor", "normal"), disk = FALSE)
  indexed_lookup <- evidence_getter(raw, "event_evidence", "event_id", c("tumor", "normal"), disk = TRUE)
  for (id in c(event$event_id, second$event_id, "event:missing", event$event_id))
    expect_identical(indexed_lookup$get(id), ordinary$get(id))
  ordinary$close()
  indexed_lookup$close()
  indexed_lookup$close()
  expect_length(raw$parts$event_evidence, 2L)
  expect_identical(evidence_materialize(raw), old)
  event_store <- external_event_store()
  on.exit(event_store$close(), add = TRUE)
  event_store$append(events)
  stored_writer <- evidence_writer(root, "indexed-events-", function(...) NULL)
  stored <- stored_writer$finish(evidence_construct(event_store, peptide, list(), "evidence-fixture",
    stored_writer, budget = list(record_batch = 1L, byte_batch = 5000L)))
  validate_evidence_generated(stored, event_store, peptide)
  empty_source_old <- somatic_raw_construct(events, peptide, list(), "evidence-fixture")
  expect_identical(evidence_materialize(evidence_validate_index(stored, root,
    evidence_output_records(stored))), empty_source_old)
  indexed_with_sources <- evidence_writer(root, "indexed-source-events-", function(...) NULL)
  indexed_with_sources <- indexed_with_sources$finish(evidence_construct(event_store, peptide,
    sources, "evidence-fixture", indexed_with_sources,
    budget = list(record_batch = 1L, byte_batch = 5000L)))
  validate_evidence_generated(indexed_with_sources, event_store, peptide)
  expect_identical(evidence_materialize(evidence_validate_index(indexed_with_sources, root,
    evidence_output_records(indexed_with_sources))), old)
  paged <- peptide
  paged$candidates <- function(visit) for (candidate in peptide$candidates) visit(list(candidate))
  streamed <- evidence_writer(root, "paged-", function(...) NULL)
  streamed <- streamed$finish(evidence_construct(events, paged, sources, "evidence-fixture", streamed,
    budget = list(record_batch = 1L, byte_batch = 5000L)))
  validate_evidence_generated(streamed, events, paged)
  expect_identical(evidence_materialize(evidence_validate_index(streamed, root,
    evidence_output_records(streamed))), old)
  broken <- streamed
  broken$parts$candidate_links[[1L]]$keys$sample_id[[1L]] <- "foreign-sample"
  expect_error(validate_evidence_generated(broken, events, paged), "candidate ID or sample mismatch")
  broken$parts$candidate_links <- list()
  expect_error(validate_evidence_generated(broken, events, paged), "candidate inventory is incomplete")
  expect_identical(evidence_subset(raw, "event_evidence", "event_id", second$event_id), old$event_evidence[2])
  expect_identical(evidence_subset(raw, "evidence_rows", "evidence_id", old$evidence_rows[[49L]]$evidence_id),
    old$evidence_rows[49])
  expect_identical(input_display_rows(NULL, peptide$candidates, peptide$origins, raw),
    input_display_rows(NULL, peptide$candidates, peptide$origins, old))
  expect_identical(somatic_eligibility_construct(raw, somatic_evidence_policy(list())$eligibility),
    somatic_eligibility_construct(old, somatic_evidence_policy(list())$eligibility))

  written <- report_sort_table("molecular_event_evidence",
    report_frame(lapply(old$event_evidence, report_with_raw, defer = TRUE), "event_id"))
  for (format in c("tsv", "tsv-gzip")) {
    first <- file.path(root, paste0("legacy.", format))
    next_path <- file.path(root, paste0("parts.", format))
    left <- report_write_table(written, first, format)
    right <- report_write_evidence(raw, next_path, format)
    expect_identical(left$columns, right$columns)
    expect_identical(left$sha256, right$sha256)
  }

  metric <- raw$parts$evidence_rows[[1L]]$record$path
  writeBin(as.raw(1L), file.path(root, metric))
  expect_identical(evidence_subset(raw, "event_evidence", "event_id", second$event_id), old$event_evidence[2])
  expect_error(evidence_apply(raw, "evidence_rows", function(...) NULL), "[Cc]hecksum")
  expect_error(verify_checkpoint_outputs(list(output_records = outputs), root), "[Cc]hecksum")
})

test_that("Indexed CN lookup preserves all overlap and build classifications", {
  source <- somatic_test_source("facets_cn", list())
  source$reference_build <- "GRCh38"
  seg <- function(id, start, end, contig = "1") list(segment_id = id, start = start,
    end = end, contig = contig, total_cn = 2, minor_cn = 1, major_cn = 1, normal_cn = 2,
    provenance = list(source = "synthetic"))
  event <- somatic_test_event()
  event$genome_assembly <- "GRCh38"
  for (segments in list(list(), list(seg("single", 5L, 80L)), list(seg("x", 1L, 90L),
      seg("z", 10L, 15L), seg("y", 1L, 20L), seg("other", 1L, 110L, "2")))) {
    indexed <- somatic_cn_index(segments)
    for (contig in c("chr1", "chr2", "chr3")) for (pos in c(1L, 10L, 16L, 80L, 100L)) {
      event$contig <- contig
      event$pos <- pos
      event$end <- pos + 6L
      expect_identical(somatic_cn_map(event, indexed, source), somatic_cn_map(event, segments, source))
    }
  }
})

test_that("ordinary Evidence import does not reopen the Reconstruction checkpoint", {
  root <- normalizePath(withr::local_tempdir(), mustWork = TRUE)
  dir.create(file.path(root, "intermediate"))
  broken <- reconstruction_stage_path(list(path = root))
  writeLines("deliberately unavailable to this Evidence importer", broken)
  expect_identical(input_source_rows(list(), list(somatic_test_event()), list(path = root)), list())
  source <- somatic_test_source("dna_reads")
  source$resolved_path <- file.path(root, "evidence.tsv")
  writeLines(c("event_id\ttumor_ref_reads\ttumor_alt_reads", "event:a\t25\t5"), source$resolved_path)
  parsed <- input_source_rows(list(source), list(somatic_test_event()), list(path = root))
  expect_identical(parsed[[1L]]$rows[[1L]]$event_id, "event:a")
})

test_that("disk Event relations preserve a large Origin's ordered evidence links", {
  events <- lapply(seq_len(300L), function(i)
    somatic_test_event(paste0("event:", sprintf("%04d", i)), pos = i))
  peptide <- somatic_test_peptide()
  peptide$origins <- peptide$origins[1L]
  peptide$peptides <- peptide$peptides[1L]
  peptide$candidates <- peptide$candidates[1L]
  peptide$origins[[1L]]$source_event_ids <- as.list(vapply(events, `[[`, "", "event_id"))
  legacy <- somatic_raw_construct(events, peptide, list(), "fixture")
  root <- normalizePath(withr::local_tempdir(), mustWork = TRUE)
  dir.create(file.path(root, "intermediate"))
  writer <- evidence_writer(root, "many-event-", function(...) NULL)
  value <- writer$finish(evidence_construct(events, peptide, list(), "fixture", writer,
    budget = list(record_batch = 41L, byte_batch = 1024^2)))
  value <- evidence_validate_index(value, root, evidence_output_records(value))
  expect_identical(evidence_materialize(value), legacy)
  broken <- peptide
  broken$origins[[1L]]$source_event_ids[[301L]] <- "event:missing"
  writer <- evidence_writer(root, "missing-event-", function(...) NULL)
  expect_error(evidence_construct(events, broken, list(), "fixture", writer,
    budget = list(record_batch = 41L, byte_batch = 1024^2)),
    "Origin source event evidence missing")
})
