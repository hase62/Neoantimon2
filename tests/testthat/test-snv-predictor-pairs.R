test_that("SNV comparisons share physical queries and keep distinct Origin mappings", {
  a <- predictor_test_candidate("mutant", "ACDEFGHIK")
  a$origin_ids <- list("reference", "patient-normal", "no-comparator", "conditional")
  b <- predictor_test_candidate("also-a-native-candidate", "ACDEYGHIK")
  b$origin_ids <- list("indel")
  origin <- function(id, sequence, events = "snv", phase = "resolved", germline = list())
    list(origin_id = id, source_event_ids = as.list(events), wt_peptide_sequence = sequence,
      peptide_phase_status = phase, germline_context_ids = germline, wt_comparison_status = "COORDINATE_ALIGNED",
      normal_sequence_ref = "fixture-normal")
  origins <- list(origin("reference", "ACDEYGHIK"), origin("patient-normal", "ACDEYGHIK",
    germline = list("normal-event")), origin("no-comparator", NULL),
    origin("conditional", "ACDEYGHIK", phase = "undetermined"),
    origin("indel", "ACDEFGHIK", events = "indel"))
  events <- list(list(event_id = "snv", event_role = "somatic", event_type = "SNV"),
    list(event_id = "indel", event_role = "somatic", event_type = "DEL"))
  plan <- Neoantimon2:::snv_pair_plan(list(a, b), origins, events, "mhc1_presentation")
  by_origin <- stats::setNames(origins, vapply(origins, `[[`, "", "origin_id"))
  sorted_a <- a
  sorted_a$origin_ids <- as.list(sort(unlist(a$origin_ids, use.names = FALSE), method = "radix"))
  link_map <- list(mutant = unlist(sorted_a$origin_ids, use.names = FALSE),
    `also-a-native-candidate` = unlist(b$origin_ids, use.names = FALSE))
  linked_a <- sorted_a; linked_a$origin_ids <- list(); linked_a$n_origins <- length(sorted_a$origin_ids)
  linked_b <- b; linked_b$origin_ids <- list(); linked_b$n_origins <- length(b$origin_ids)
  attr(linked_a, "neo_linked_origins") <- TRUE; attr(linked_b, "neo_linked_origins") <- TRUE
  streamed <- Neoantimon2:::snv_pair_plan(list(linked_a, linked_b), function(ids) by_origin[ids],
    events, "mhc1_presentation", candidate_links = function(candidate, visit) {
      ids <- link_map[[candidate$candidate_id]]
      for (i in seq_along(ids)) visit(ids[[i]])
    })
  expect_identical(streamed, Neoantimon2:::snv_pair_plan(list(sorted_a, b), origins, events, "mhc1_presentation"))
  expect_length(plan$queries, 1L)
  expect_length(plan$pairs, 4L)
  expect_identical(plan$pairs[[2L]]$wild_type_basis, "PATIENT_NORMAL_RECONSTRUCTION")
  expect_identical(plan$pairs[[3L]]$reason, "NO_DISTINCT_EQUAL_LENGTH_WT")
  expect_identical(plan$pairs[[4L]]$reason, "PEPTIDE_PHASE_UNRESOLVED")
  prepared <- Neoantimon2:::predictor_prepare(c(list(a, b), plan$queries), "netmhcpan",
    "mhc1_presentation", predictor_test_capability("netmhcpan"))
  prepared$snv_pairs <- plan$pairs
  expect_length(prepared$queries, 2L)
  allele <- names(prepared$batches)[[1L]]
  header <- "Pos MHC Peptide Score_EL %Rank_EL Aff(nM) %Rank_BA"
  raw <- c(header, paste(1:2, allele, c("ACDEFGHIK", "ACDEYGHIK"), ".5", "2", c(11, 13), "3"))
  run <- function(lines) {
    fixture <- stats::setNames(list(paste(lines, collapse = "\n")), allele)
    root <- tempfile()
    result <- Neoantimon2:::predictor_run(prepared, root, fixture_raw = fixture)
    expect_identical(Neoantimon2:::predictor_read_run(root, result$run_id), result)
    result
  }
  complete <- run(raw)
  expect_identical(complete$snv_pairs[[1L]]$status, "SUCCESS")
  expect_identical(complete$snv_pairs[[1L]]$wild_type_BA_nM, 13)
  expect_identical(complete$snv_pairs[[1L]]$mutant_BA_nM, 11)
  expect_identical(complete$snv_pairs[[3L]]$status, "NOT_EVALUABLE")
  expect_setequal(unlist(complete$candidate_ids), c(a$candidate_id, b$candidate_id))
  expect_true(all(vapply(complete$evidence, function(row)
    row$candidate_id %in% unlist(complete$candidate_ids), TRUE)))
  partial <- run(raw[1:2])
  expect_identical(partial$snv_pairs[[1L]]$status, "PARTIAL_SUCCESS")
  expect_identical(partial$snv_pairs[[1L]]$wild_type_status, "FAILED")
  expect_true("missing_output_row" %in% partial$snv_pairs[[1L]]$wild_type_reasons)
})

test_that("indexed prediction records match typed legacy rows, including error order", {
  n <- asNamespace("Neoantimon2")
  previous <- Sys.getenv("NEO_PREDICTION_STORAGE", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("NEO_PREDICTION_STORAGE") else
    Sys.setenv(NEO_PREDICTION_STORAGE = previous))
  native <- predictor_test_candidate("mutant", "ACDEFGHIK")
  other <- predictor_test_candidate("missing", "ACDEFAHIK")
  wild <- n$predictor_comparison_query(native, "ACDEYGHIK", "snv-wt:fixture", "origin")
  setup <- n$predictor_prepare(list(other, wild, native), "netmhcpan", "mhc1_presentation",
    predictor_test_capability("netmhcpan"))
  setup$snv_pairs <- list(list(candidate_id = native$candidate_id,
    origin_id = "origin", wild_type_query_id = wild$candidate_id),
    list(candidate_id = other$candidate_id, origin_id = "unresolved", reason = "NO_DISTINCT_EQUAL_LENGTH_WT"))
  allele <- names(setup$batches)[[1L]]
  raw <- stats::setNames(list(c("Pos MHC Peptide Score_EL %Rank_EL Aff(nM) %Rank_BA",
    paste(1, allele, "ACDEFGHIK .5 2 11 3"), paste(2, allele, "invalid"),
    paste(3, allele, "ACDEFGHIK .5 2 11 3"), paste(4, allele, "ACDEYGHIK .5 2 13 3"))), allele)
  Sys.setenv(NEO_PREDICTION_STORAGE = "legacy")
  reference <- n$predictor_run(setup, tempfile(), fixture_raw = raw)
  Sys.setenv(NEO_PREDICTION_STORAGE = "sqlite")
  root <- tempfile()
  saved <- n$predictor_run(setup, root, fixture_raw = raw, indexed = TRUE)
  expect_s3_class(saved, "neo_prediction_store")
  expect_identical(n$prediction_materialize(saved), reference)
  expect_identical(n$predictor_read_run(root, saved$run_id), reference)
  # Exercise disk-backed membership on the same typed prediction rows. Extra
  # candidates have no measurements; this was permitted by the old validator.
  large <- saved
  large$candidate_ids <- c(saved$candidate_ids, as.list(sprintf("extra-%06d", seq_len(100001L))))
  expect_silent(n$predictor_validate_result(large))
  missing_native <- large
  missing_native$candidate_ids <- Filter(function(id) !identical(id, native$candidate_id),
    missing_native$candidate_ids)
  expect_error(n$predictor_validate_result(missing_native), "identity mismatch")
  expect_equal(n$prediction_count(saved, "snv_pairs"), 2L)
  expect_identical(n$prediction_subset(saved, "statuses", other$candidate_id),
    Filter(function(x) identical(x$candidate_id, other$candidate_id), reference$statuses))
  expect_identical(n$prediction_presence(saved, "evidence", c(native$candidate_id, other$candidate_id),
    "evaluated"), c(TRUE, FALSE))
  expect_identical(vapply(reference$statuses, `[[`, "", "reason"),
    c("malformed_row", "duplicate_output_row", "missing_output_row"))
  cat("damage", file = saved$store$path, append = TRUE)
  expect_error(n$predictor_read_run(root, saved$run_id, indexed = TRUE), "record store integrity")
})

test_that("paged prediction membership matches the in-memory index", {
  n <- asNamespace("Neoantimon2")
  ids <- as.list(c(sprintf("candidate-%05d", seq_len(10250L)), "candidate-00001"))
  resident <- n$predictor_validation_membership(ids)
  disk <- n$predictor_validation_membership(ids, disk = TRUE)
  on.exit(disk$close())
  pages <- list(list(list(candidate_id = "candidate-00001"), list(candidate_id = "missing"),
    list(candidate_id = NULL)), lapply(c("candidate-10250", "candidate-10000"),
      function(id) list(candidate_id = id)))
  for (page in pages) {
    resident$prepare(page)
    disk$prepare(page)
    expect_identical(vapply(page, function(row) resident$has(row$candidate_id), TRUE),
      vapply(page, function(row) disk$has(row$candidate_id), TRUE))
  }
  expect_error(n$predictor_validation_membership(list("valid", NA_character_), disk = TRUE),
    "Invalid prediction candidate identity")
})

test_that("indexed Prediction deduplicates large Origin arrays without changing evidence", {
  n <- asNamespace("Neoantimon2")
  previous <- Sys.getenv("NEO_PREDICTION_STORAGE", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("NEO_PREDICTION_STORAGE") else
    Sys.setenv(NEO_PREDICTION_STORAGE = previous))
  candidate <- predictor_test_candidate("synthetic-large", "ACDEFGHIK")
  candidate$origin_ids <- as.list(sprintf("origin-%05d", seq_len(513L)))
  prepared <- n$predictor_prepare(list(candidate), "netmhcpan", "mhc1_presentation",
    predictor_test_capability("netmhcpan"))
  allele <- names(prepared$batches)[[1L]]
  raw <- stats::setNames(list(c("Pos MHC Peptide Score_EL %Rank_EL Aff(nM) %Rank_BA",
    paste(1, allele, "ACDEFGHIK .5 2 11 3"))), allele)
  Sys.setenv(NEO_PREDICTION_STORAGE = "legacy")
  expected <- n$predictor_run(prepared, tempfile(), fixture_raw = raw)
  Sys.setenv(NEO_PREDICTION_STORAGE = "sqlite")
  root <- tempfile()
  actual <- n$predictor_run(prepared, root, fixture_raw = raw, indexed = TRUE)
  expect_identical(actual$store$version, "neo_prediction_sqlite_v2")
  expect_equal(actual$store$link_sets, 1)
  expect_equal(actual$store$links, length(candidate$origin_ids))
  large <- actual
  large$candidate_ids <- c(actual$candidate_ids, as.list(sprintf("extra-%06d", seq_len(100001L))))
  expect_silent(n$predictor_validate_result(large))
  expect_identical(n$prediction_materialize(actual), expected)
  expect_identical(n$predictor_read_run(root, actual$run_id), expected)
  projected <- list()
  n$prediction_visit(actual, "evidence", function(rows) projected <<- c(projected, rows),
    resolve_links = FALSE)
  expect_length(projected, length(expected$evidence))
  expect_true(all(vapply(projected, function(row) !"biological_peptide_ids" %in% names(row), TRUE)))
  expect_identical(lapply(projected, function(row) row$raw_score),
    lapply(expected$evidence, function(row) row$raw_score))
  db <- DBI::dbConnect(RSQLite::SQLite(), actual$store$path)
  DBI::dbExecute(db, "DELETE FROM evidence_links WHERE ordinal = 1")
  DBI::dbDisconnect(db)
  expect_error(n$predictor_validate_result(actual), "link")
  expect_error(n$predictor_read_run(root, actual$run_id, indexed = TRUE), "record store integrity")
})

test_that("paged WT planning preserves no-call, compound and phase reasons", {
  n <- asNamespace("Neoantimon2")
  candidate <- predictor_test_candidate("mutant", "ACDEFGHIK")
  candidate$origin_ids <- as.list(c("compound", "no-call", "phase", "resolved"))
  make_origin <- function(id, events, phase = "resolved", callability = "COORDINATE_ALIGNED")
    list(origin_id = id, source_event_ids = as.list(events), wt_peptide_sequence = "ACDEYGHIK",
      peptide_phase_status = phase, germline_context_ids = list(),
      wt_comparison_status = callability, normal_sequence_ref = "normal")
  origins <- list(make_origin("compound", c("snv", "indel")),
    make_origin("no-call", "snv", callability = "GERMLINE_CALLABILITY_GAP"),
    make_origin("phase", "snv", phase = "undetermined"), make_origin("resolved", "snv"))
  by_id <- stats::setNames(origins, vapply(origins, `[[`, "", "origin_id"))
  expected <- n$snv_pair_plan(list(candidate), origins, "snv", "mhc1_presentation")
  linked <- candidate; linked$origin_ids <- list(); linked$n_origins <- length(candidate$origin_ids)
  attr(linked, "neo_linked_origins") <- TRUE
  actual <- n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv", "mhc1_presentation",
    candidate_links = function(candidate, visit) {
      visit(c("compound", "no-call")); visit(c("phase", "resolved"))
    })
  expect_identical(actual, expected)
  expect_identical(lapply(actual$pairs, `[[`, "reason"), list("COMPOUND_SOMATIC_ORIGIN",
    "GERMLINE_CALLABILITY_GAP", "PEPTIDE_PHASE_UNRESOLVED", NULL))
})

test_that("WT planning pages preserve canonical bytes, native artifacts and all pair records", {
  n <- asNamespace("Neoantimon2")
  storage <- Sys.getenv("NEO_PREDICTION_STORAGE", unset = NA_character_)
  on.exit(if (is.na(storage)) Sys.unsetenv("NEO_PREDICTION_STORAGE") else
    Sys.setenv(NEO_PREDICTION_STORAGE = storage))
  Sys.setenv(NEO_PREDICTION_STORAGE = "sqlite")
  native <- predictor_test_candidate("mutant", "ACDEFGHIK")
  native$origin_ids <- as.list(paste0("source-", seq_len(513L)))
  origins <- lapply(seq_along(native$origin_ids), function(i)
    list(origin_id = native$origin_ids[[i]], source_event_ids = list("snv"),
      wt_peptide_sequence = if (i %% 2L) "ACDEYGHIK" else NULL,
      peptide_phase_status = "resolved", germline_context_ids = list(),
      wt_comparison_status = "COORDINATE_ALIGNED", normal_sequence_ref = "normal-é"))
  by_id <- stats::setNames(origins, unlist(native$origin_ids))
  # A linked Candidate need not materialize a concentrated Origin array.
  sorted_ids <- sort(unlist(native$origin_ids, use.names = FALSE), method = "radix")
  sorted_candidate <- native; sorted_candidate$origin_ids <- as.list(sorted_ids)
  linked <- native
  linked$origin_ids <- list()
  linked$n_origins <- 1L
  attr(linked, "neo_linked_origins") <- TRUE
  attr(linked, "neo_link_count") <- length(sorted_ids)
  page_sizes <- integer()
  links <- function(candidate, visit) {
    stopifnot(identical(candidate$candidate_id, native$candidate_id))
    for (first in seq.int(1L, length(sorted_ids), by = 128L)) {
      ids <- sorted_ids[seq.int(first, min(first + 127L, length(sorted_ids)))]
      page_sizes <<- c(page_sizes, length(ids))
      visit(ids)
    }
  }
  direct <- n$snv_pair_plan(list(sorted_candidate), origins, "snv", "mhc1_presentation")
  streamed <- n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
    "mhc1_presentation", candidate_links = links)
  expect_identical(streamed, direct)
  expect_true(length(page_sizes) > 1L && max(page_sizes) <= 128L)
  expect_error(n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
    "mhc1_presentation", candidate_links = function(candidate, visit) visit(rep("x", 257L))),
    "link page")
  expect_error(n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
    "mhc1_presentation", candidate_links = function(candidate, visit) visit(sorted_ids[[1L]])),
    "link count mismatch")
  expect_error(n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
    "mhc1_presentation", candidate_links = function(candidate, visit) visit(rep(sorted_ids[[1L]], 2L))),
    "link page")
  expect_error(n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
    "mhc1_presentation", candidate_links = function(candidate, visit) visit("unknown-origin")),
    "Origin is missing")
  # Connect the actual staged link reader to WT planning. Candidate and link
  # ordering match the existing sorted scientific Origin list.
  sorted_native <- native
  sorted_native$origin_ids <- as.list(sort(unlist(native$origin_ids), method = "radix"))
  linked <- sorted_native
  linked$origin_ids <- list()
  linked$n_origins <- length(sorted_native$origin_ids)
  attr(linked, "neo_linked_origins") <- TRUE
  candidate_db_path <- tempfile(fileext = ".sqlite")
  on.exit(unlink(candidate_db_path), add = TRUE)
  db <- DBI::dbConnect(RSQLite::SQLite(), candidate_db_path)
  DBI::dbExecute(db, "CREATE TABLE candidates (ordinal INTEGER PRIMARY KEY, id TEXT, payload BLOB)")
  DBI::dbExecute(db, paste("CREATE TABLE links (ordinal INTEGER, origin_id TEXT,",
    "PRIMARY KEY (ordinal, origin_id)) WITHOUT ROWID"))
  DBI::dbAppendTable(db, "candidates", data.frame(ordinal = 1L, id = linked$candidate_id,
    payload = I(list(serialize(linked, NULL, version = 3L)))))
  DBI::dbAppendTable(db, "links", data.frame(ordinal = 1L,
    origin_id = unlist(sorted_native$origin_ids, use.names = FALSE)))
  DBI::dbDisconnect(db)
  staged <- structure(list(version = 1L, count = 1, links = length(sorted_native$origin_ids),
    checksum = n$external_sha(candidate_db_path), path = candidate_db_path),
    class = "neo_source_candidate_staging")
  expected_pairs <- n$snv_pair_plan(list(sorted_native), origins, "snv", "mhc1_presentation")$pairs
  n$source_candidate_with(staged, function(db) {
    link_pages <- function(candidate, visit) n$source_candidate_visit_links(db, 1,
      linked$n_origins, visit, batch = 128L)
    path <- tempfile(fileext = ".sqlite")
    on.exit(unlink(path), add = TRUE)
    planned <- n$snv_pair_plan(list(linked), function(ids) by_id[ids], "snv",
      "mhc1_presentation", spool = path, stream_queries = TRUE, candidate_links = link_pages)
    observed <- list()
    n$snv_plan_visit(planned$pairs, function(row) observed[[length(observed) + 1L]] <<- row)
    expect_identical(observed, expected_pairs)
  })
  request <- list(provider = "netmhcpan", task = "mhc1_presentation", options = list(snv_pairs = TRUE))
  compare <- function(lookup, spool = NULL) n$predictor_prepare_request(request,
    list(candidates = list(native), origins = lookup), "snv", predictor_test_capability("netmhcpan"),
    pair_spool = spool)
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  reference <- compare(origins)
  indexed <- compare(function(ids) by_id[ids], path)
  iterator <- indexed$snv_pairs
  expect_s3_class(iterator, "neo_snv_plan_spool")
  expect_equal(n$snv_plan_count(iterator), 513L)
  expect_gt(iterator$pages, 1L)
  expect_true(iterator$page_rows <= 256L)
  n$canonical_write(list(pairs = n$snv_plan_canonical(iterator)), canonical_file <- tempfile(), TRUE)
  on.exit(unlink(canonical_file), add = TRUE)
  expect_identical(readBin(canonical_file, "raw", n = file.size(canonical_file)),
    charToRaw(n$infra_canonical_bytes(list(pairs = reference$snv_pairs))))
  expect_identical(n$predictor_run_identity(indexed), n$predictor_run_identity(reference))
  fp <- function(plan) n$predictor_fingerprints(list(), plan, request$options, peptide_artifact = "fixture")
  expect_identical(fp(indexed), fp(reference))
  expect_identical(indexed$batches, reference$batches)

  allele <- names(indexed$batches)[[1L]]
  raw <- stats::setNames(list(c("Pos MHC Peptide Score_EL %Rank_EL Aff(nM) %Rank_BA",
    paste(1, allele, "ACDEFGHIK .5 2 11 3"), paste(2, allele, "ACDEYGHIK .5 2 13 3"))), allele)
  sorted_reference <- n$predictor_prepare_request(request,
    list(candidates = list(sorted_candidate), origins = origins), "snv",
    predictor_test_capability("netmhcpan"))
  linked_pair_db <- tempfile(); linked_query_db <- tempfile()
  on.exit(unlink(c(linked_pair_db, linked_query_db)), add = TRUE)
  linked_plan <- n$predictor_prepare_request(request,
    list(candidates = function(visit) visit(list(linked)), origins = function(ids) by_id[ids],
      candidate_links = links), "snv", predictor_test_capability("netmhcpan"),
    pair_spool = linked_pair_db, query_spool = linked_query_db)
  expect_equal(linked_plan$query_store$linked_candidates, 1)
  expect_identical(n$predictor_run_identity(linked_plan), n$predictor_run_identity(sorted_reference))
  expect_identical(fp(linked_plan), fp(sorted_reference))
  expect_identical(n$predictor_run(linked_plan, tempfile(), fixture_raw = raw),
    n$predictor_run(sorted_reference, tempfile(), fixture_raw = raw))
  old <- n$predictor_run(reference, tempfile(), fixture_raw = raw)
  root <- tempfile()
  new <- n$predictor_run(indexed, root, fixture_raw = raw, indexed = TRUE)
  expect_identical(n$prediction_materialize(new), old)
  expect_identical(n$predictor_read_run(root, new$run_id), old)

  pair_db <- tempfile()
  query_db <- tempfile()
  on.exit(unlink(c(pair_db, query_db)), add = TRUE)
  fully_indexed <- n$predictor_prepare_request(request,
    list(candidates = function(visit) visit(list(native)), origins = function(ids) by_id[ids]),
    "snv", predictor_test_capability("netmhcpan"), pair_spool = pair_db, query_spool = query_db)
  expect_equal(fully_indexed$snv_pairs$template_count, 1L)
  expect_equal(n$predictor_plan_counts(fully_indexed)$queries, 2L)
  expect_identical(n$predictor_run_identity(fully_indexed), n$predictor_run_identity(reference))
  expect_identical(fp(fully_indexed), fp(reference))
  expect_identical(n$predictor_run(fully_indexed, tempfile(), fixture_raw = raw), old)

  empty_path <- tempfile()
  on.exit(unlink(empty_path), add = TRUE)
  empty <- n$snv_pair_plan(list(), list(), "snv", request$task, spool = empty_path)
  expect_identical(n$infra_stream_hash(list(pairs = n$snv_plan_canonical(empty$pairs))),
    n$infra_hash(list(pairs = list())))
  iterator$count <- iterator$count + 1
  expect_error(n$snv_plan_visit(iterator, function(pair) NULL), "plan count mismatch")
})
