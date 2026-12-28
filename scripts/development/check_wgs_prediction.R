# Read-only verification of a synthetic standard-workflow run and its reopen.
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Usage: Rscript check_wgs_prediction.R WORK_DIRECTORY")
work <- normalizePath(args[[1L]], mustWork = TRUE)
internal <- function(name) getFromNamespace(name, "Neoantimon2")
read_json <- function(path) jsonlite::read_json(path, simplifyVector = FALSE)
run <- read_json(file.path(work, "status-run.json"))
reopen <- read_json(file.path(work, "status-reopen.json"))
if (!isTRUE(run$environment$synthetic) || !isTRUE(reopen$environment$synthetic))
  stop("This benchmark verifier expects synthetic input")
for (name in c("status", "candidates", "origins", "prediction", "peptide_scope")) {
  if (!identical(run[[name]], reopen[[name]])) stop("Changed after reopen: ", name)
}
report <- read_json(file.path(work, "report", "manifest.json"))
for (table in report$tables) {
  path <- file.path(work, "report", table$file)
  if (!identical(internal("external_sha")(path), table$sha256))
    stop("Changed report artifact: ", table$file)
}

project <- file.path(work, "project")
artifacts <- file.path(project, "intermediate", "prediction_runs")
run_paths <- list.dirs(artifacts, recursive = FALSE, full.names = TRUE)
if (!length(run_paths)) stop("No exercised predictor")
stage <- function(name) {
  path <- file.path(project, "intermediate", name)
  if (file.exists(path)) readRDS(path)
}
peptide <- internal("peptide_read")(Neoantimon2::neo_project(path = project), "candidates")
extension <- stage("source_event_extension.rds")
long_read <- stage("long_read_extension.rds")
candidates <- internal("prediction_inputs")(peptide, extension, long_read)$candidates
by_candidate <- internal("external_value_index")(vapply(candidates, `[[`, "", "candidate_id"), candidates)

read_report_fields <- function(file, fields) {
  header <- names(utils::read.delim(file, nrows = 0L, check.names = FALSE))
  if (!all(fields %in% header)) stop("Missing required report columns")
  utils::read.delim(file, check.names = FALSE,
    colClasses = ifelse(header %in% fields, "character", "NULL"))
}
reported <- read_report_fields(file.path(work, "report", "pmhc_predictions.tsv"),
  c("run_id", "candidate_id", "source", "record_kind", "task", "metric", "unit", "raw_score"))
reported <- reported[reported$source == "Native" & reported$record_kind == "measurement", , drop = FALSE]
report_keys <- function(run_id, candidate, task, metric, unit)
  paste(run_id, candidate, task, metric, unit, sep = "\037")
report_rows <- report_keys(reported$run_id, reported$candidate_id, reported$task, reported$metric, reported$unit)
if (anyDuplicated(report_rows)) stop("Duplicate Native report measurement identity")
report_values <- internal("external_value_index")(report_rows, as.list(as.numeric(reported$raw_score)))
same_tsv_score <- function(observed, expected) {
  # TSV decimal formatting can round the last representable bits. A valid
  # zero still compares only to zero.
  length(observed) == 1L && is.finite(observed) && is.finite(expected) &&
    abs(observed - expected) <= 32 * .Machine$double.eps * max(abs(observed), abs(expected))
}

verify_run <- function(path) {
  result <- internal("predictor_read_run")(dirname(path), basename(path))
  provider <- result$provider
  if (!provider %in% c("netmhcpan", "netmhciipan")) stop("Expected an official DTU provider")
  raw <- new.env(hash = TRUE, parent = emptyenv())
  for (artifact in result$raw_artifacts) if (artifact$kind == "raw_output") {
    text <- paste(readLines(file.path(path, artifact$file), warn = FALSE), collapse = "\n")
    raw[[artifact$file]] <- internal("predictor_parse_text")(text, provider)$rows
  }
  queries <- 0L
  for (command in result$commands) {
    input <- readLines(file.path(path, command$input_file), warn = FALSE)
    if (anyDuplicated(input)) stop("Duplicate peptide query in a DTU allele batch")
    queries <- queries + length(input)
  }
  verify_row <- function(row, sequence, allele) {
    table <- raw[[basename(row$raw_output_ref)]]
    source <- table[[row$raw_row_index]]
    source_allele <- if (is.null(source$HLA)) source$MHC else source$HLA
    pair <- internal("predictor_pair_key")
    if (!identical(pair(source_allele, source$Peptide), pair(allele, sequence)) ||
        !identical(as.numeric(source[[row$predictor_column]]), row$raw_score))
      stop("DTU raw row mismatch")
    invisible(NULL)
  }
  for (e in result$evidence) {
    candidate <- by_candidate[[e$candidate_id]]
    if (is.null(candidate)) stop("Missing candidate for DTU evidence")
    verify_row(e, candidate$ligand_sequence, e$external_allele)
    key <- report_keys(result$run_id, e$candidate_id, e$task, e$metric, e$unit)
    if (!same_tsv_score(report_values[[key]], e$raw_score)) stop("Native report score mismatch")
  }
  n_pairs <- sum(vapply(result$snv_pairs, function(p) {
    candidate <- by_candidate[[p$candidate_id]]
    allele <- internal("predictor_allele")(candidate, provider)
    for (e in p$mutant_evidence) verify_row(e, p$mutant_sequence, allele)
    for (e in p$wild_type_evidence) verify_row(e, p$wild_type_sequence, allele)
    identical(p$status, "SUCCESS")
  }, TRUE))
  if (!queries || !length(result$evidence)) stop("No evaluated DTU evidence")
  list(provider = provider, version = result$predictor_version, task = result$task,
    candidate_requests = length(result$candidate_ids), batches = length(result$commands),
    unique_batch_queries = queries, native_raw_values = length(result$evidence),
    snv_pairs = length(result$snv_pairs), snv_pairs_successful = n_pairs,
    statuses = as.list(table(vapply(result$statuses, `[[`, "", "status"))))
}
output <- list(status = run$status, candidates = run$candidates, origins = run$origins,
  report_tables = length(report$tables), predictors = lapply(run_paths, verify_run))
cat(jsonlite::toJSON(output, auto_unbox = TRUE, pretty = TRUE), "\n")
