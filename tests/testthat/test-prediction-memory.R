test_that("streamed canonical bytes match both existing numeric dialects", {
  n <- asNamespace("Neoantimon2")
  values <- list(NULL, NA_integer_, NA_real_, NA_character_, list(),
    stats::setNames(list(), character()), 7L, 7, -0, 1 / 3, 2^-1022,
    "e\u0301", "α", "line\nbreak",
    list(z = 1, A = list(3L, NULL), "\u00e9" = "µ"))
  big <- rep(values, 400L)
  fixtures <- list(values, list(z = big, a = 8L), stats::setNames(list(), character()),
    list(candidates = stats::setNames(big, paste0("q", seq_along(big)))))
  path <- tempfile()
  for (x in fixtures) for (infra in c(FALSE, TRUE)) {
    bytes <- if (infra) n$infra_canonical_bytes else n$canonical_bytes
    n$canonical_write(x, path, infra)
    expect_identical(readBin(path, "raw", n = file.size(path)), charToRaw(bytes(x)))
  }
  records <- stats::setNames(as.list(seq_len(9000L)), paste0("r", seq_len(9000L)))
  project <- function(i) list(candidate_id = paste0("synthetic-", i), number = i)
  old <- list(numeric = 4L, candidates = lapply(records, project))
  new <- list(numeric = 4L, candidates = n$canonical_projection(records, project))
  expect_identical(n$infra_stream_hash(new), n$infra_hash(old))
  expect_error(n$infra_stream_hash(list("\u00e9" = 1, "e\u0301" = 2)), "Invalid object keys")
  expect_error(n$infra_stream_hash(list(Inf)), "Non-finite")
})

test_that("physical execution preserves queries and records their actual outputs", {
  n <- asNamespace("Neoantimon2")
  executable <- tempfile("neo-predictor-")
  writeLines(c("#!/bin/sh", "input=$2", "allele=$4",
    "printf 'Pos HLA Peptide Score_EL %%Rank_EL Aff(nM) %%Rank_BA\\n'",
    "awk -v allele=\"$allele\" '{print NR, allele, $1, 0.51, 1.2, 200, 1.5}' \"$input\""),
    executable)
  Sys.chmod(executable, "0755")
  cap <- predictor_test_capability("netmhcpan")
  cap$predictor_version <- "4.2f"
  cap$executable_path <- executable
  x <- lapply(seq_along(c("ACDEFGHIK", "ACDEFAHIK", "ACDEFGHIK")), function(i)
    predictor_test_candidate(paste0("synthetic", i), c("ACDEFGHIK", "ACDEFAHIK", "ACDEFGHIK")[[i]]))
  p <- n$predictor_prepare(x, "netmhcpan", "mhc1_binding", cap)
  local <- Sys.getenv("NEO_PREDICTION_BATCH_QUERIES", unset = NA_character_)
  on.exit(if (is.na(local)) Sys.unsetenv("NEO_PREDICTION_BATCH_QUERIES") else
    Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = local))
  Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = 0)
  baseline <- n$predictor_run(p, tempfile("neo-unsplit-"))
  Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = 1)
  root <- file.path(tempfile("neo-split-"), "prediction_runs")
  split <- n$predictor_run(p, root)
  expect_identical(split$run_id, baseline$run_id)
  expect_length(split$commands, 2L)
  expect_length(split$statuses, 0L)
  expect_identical(split$evidence[[1L]]$candidate_id, baseline$evidence[[1L]]$candidate_id)
  science <- function(result) lapply(result$evidence, function(row)
    row[setdiff(names(row), c("raw_output_ref", "raw_row_index"))])
  expect_identical(science(split), science(baseline))
  expect_length(unique(vapply(split$evidence, `[[`, "", "raw_output_ref")), 2L)
  expect_identical(n$predictor_read_run(root, split$run_id), split)
  Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = 0)
  retry <- n$predictor_run(p, root, list(retry_token = "verified"),
    previous = list(root = root, run_id = split$run_id, options = list()))
  expect_length(retry$commands, 2L)
  expect_true(all(vapply(retry$commands, function(c) identical(c$reused_from_run_id, split$run_id), TRUE)))

  Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = 1)
  stopped <- 0L
  interrupt <- function(stage, code, detail = list()) {
    if (stage == "prediction_batch_execution") {
      stopped <<- stopped + 1L
      if (stopped == 2L) stop("synthetic interruption")
    }
    force(code)
  }
  interrupted_root <- file.path(tempfile("neo-interrupted-"), "prediction_runs")
  expect_error(n$predictor_run(p, interrupted_root, progress = interrupt, resume_batches = TRUE),
    "synthetic interruption")
  expect_false(file.exists(file.path(interrupted_root, split$run_id, "result.rds")))
  # A lower/higher memory hint on restart must preserve the saved layout.
  Sys.setenv(NEO_PREDICTION_BATCH_QUERIES = 2)
  resumed <- n$predictor_run(p, interrupted_root, resume_batches = TRUE)
  expect_length(resumed$commands, 2L)
  expect_identical(resumed$commands[[1L]]$reused_after_interruption, TRUE)
  expect_null(resumed$commands[[2L]]$reused_after_interruption)
  expect_identical(resumed$evidence, split$evidence)

})
