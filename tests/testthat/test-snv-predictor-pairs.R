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
