#!/usr/bin/env Rscript
# Component benchmark of the actual grouping stages, on a disposable clone of
# benchmark_peptide_grouping_io.R's NEOI-marked synthetic fixture only.
# Usage: baseline|compact|compact-v4 DATABASE SYNTHETIC_PROJECT_RDS SEED_STORE BASELINE_R WORK_DIR
# The fixture repeats one ligand in artificial distinct groups. To prevent
# synthetic Candidate ID collisions, this script appends the group to IDs;
# therefore its Candidate records are not scientific results or valid projects.
args <- commandArgs(TRUE)
if (length(args) != 6L || !args[[1L]] %in% c("baseline", "compact", "compact-v4"))
  stop("Expected baseline|compact|compact-v4 DATABASE SYNTHETIC_PROJECT_RDS SEED_STORE BASELINE_R WORK_DIR")
library(Neoantimon2)
ns <- asNamespace("Neoantimon2")
db <- DBI::dbConnect(RSQLite::SQLite(), normalizePath(args[[2L]], mustWork = TRUE))
on.exit(DBI::dbDisconnect(db), add = TRUE)
if (DBI::dbGetQuery(db, "PRAGMA application_id")[[1L]][[1L]] != 1313165129)
  stop("Refusing to modify a database without the NEOI synthetic fixture marker")
if (!dir.exists(args[[6L]]) || length(list.files(args[[6L]], all.files = TRUE, no.. = TRUE)))
  stop("WORK_DIR must be an existing empty directory")
DBI::dbExecute(db, "PRAGMA journal_mode=MEMORY")
DBI::dbExecute(db, "PRAGMA temp_store=FILE")
cache_mib <- suppressWarnings(as.integer(Sys.getenv("NEO_BENCH_SQLITE_CACHE_MIB", "32")))
if (length(cache_mib) != 1L || is.na(cache_mib) || cache_mib < 8L || cache_mib > 256L)
  stop("NEO_BENCH_SQLITE_CACHE_MIB must be between 8 and 256")
DBI::dbExecute(db, paste0("PRAGMA cache_size=-", cache_mib * 1024L))
DBI::dbExecute(db, paste0("PRAGMA temp.cache_size=-", cache_mib * 1024L))
cat("sqlite_main_cache_mib", cache_mib, "sqlite_temp_cache_mib", cache_mib, "\n")
DBI::dbExecute(db, "DROP INDEX IF EXISTS origin_groups")
DBI::dbExecute(db, "DROP TABLE candidates")
DBI::dbExecute(db, "DROP TABLE candidate_origin_links")
DBI::dbExecute(db, "CREATE TABLE candidates (id TEXT PRIMARY KEY,payload BLOB) WITHOUT ROWID")
DBI::dbExecute(db, paste("CREATE TABLE candidate_origin_links",
  "(grp TEXT NOT NULL,id TEXT NOT NULL,phase_flag INTEGER NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
DBI::dbExecute(db, "CREATE TABLE self (seq TEXT PRIMARY KEY,payload BLOB) WITHOUT ROWID")
seed <- DBI::dbConnect(RSQLite::SQLite(), normalizePath(args[[4L]], mustWork = TRUE), flags = RSQLite::SQLITE_RO)
seq <- DBI::dbGetQuery(db, "SELECT seq FROM origins LIMIT 1")$seq[[1L]]
self <- DBI::dbGetQuery(seed, "SELECT seq,payload FROM self WHERE seq=?", params = list(seq))
DBI::dbDisconnect(seed)
if (nrow(self) != 1L) stop("Synthetic seed self result missing")
ns$peptide_store_append(db, "self", self)
project <- readRDS(normalizePath(args[[3L]], mustWork = TRUE))
if (!is.list(project) || is.null(project$hla) || is.null(project$config) || is.null(project$analysis_id))
  stop("Invalid synthetic project fixture")
project$path <- file.path(normalizePath(args[[6L]], mustWork = TRUE), "project")
dir.create(file.path(project$path, "intermediate"), recursive = TRUE)
registry <- lapply(project$hla, ns$peptide_presenters)
resolved <- lapply(registry, function(x) {
  presenters <- Filter(function(p) p$status == "RESOLVED", x)
  presenters[!duplicated(vapply(presenters, `[[`, "", "mhc_key"))]
})
policy <- ns$peptide_policy(project$config$peptides)
contract <- ns$phase_window_contract()
batch <- 256L; byte_limit <- 8 * 1024^2; linked_candidates <- TRUE
pending <- normalizePath(args[[2L]], mustWork = TRUE)
cache <- c(main = cache_mib * 1024L, temp = cache_mib * 1024L)
max_origin_bytes <- suppressWarnings(as.numeric(Sys.getenv("NEO_BENCH_MAX_ORIGIN_BYTES", "16384")))
if (length(max_origin_bytes) != 1L || !is.finite(max_origin_bytes) || max_origin_bytes < 1)
  stop("Invalid NEO_BENCH_MAX_ORIGIN_BYTES")
if (args[[1L]] == "baseline") {
  expression <- parse(file = args[[5L]])
  definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
    identical(x[[2L]], as.name("peptide_store_build")), as.list(expression))
  if (length(definition) != 1L) stop("Baseline writer definition is ambiguous")
  stages <- list()
  visit <- function(x) {
    if (!is.call(x)) return(invisible(NULL))
    if (identical(x[[1L]], as.name("run_progress_stage")) && length(x) >= 4L &&
        identical(x[[3L]], "peptide_candidate_and_request_grouping")) stages[[length(stages) + 1L]] <<- x
    for (item in as.list(x)[-1L]) visit(item)
  }
  visit(definition[[1L]][[3L]])
  if (length(stages) != 1L) stop("Baseline grouping stage is ambiguous")
  context <- new.env(parent = ns); context$stage <- stages[[1L]]
  group <- eval(quote(function(project, db, resolved, policy, contract, batch,
    byte_limit, linked_candidates, pending, cache, max_origin_bytes) eval(stage, envir = environment())), context)
} else if (args[[1L]] == "compact-v4") {
  started_keys <- proc.time()
  maximum_keys <- DBI::dbGetQuery(db, paste("SELECT COALESCE(MAX(length(CAST(grp AS BLOB)) +",
    "length(CAST(id AS BLOB))),0) AS n FROM grouping_projection"))$n[[1L]]
  cat("fixture_key_max", maximum_keys, "setup_wall", (proc.time() - started_keys)[["elapsed"]], "\n")
  # The real writer already records this bound during Origin ingestion.
  group <- function(...) ns$peptide_store_group_candidates(..., group_lookup = TRUE,
    max_lookup_key_bytes = maximum_keys)
} else group <- ns$peptide_store_group_candidates
original <- ns$peptide_candidate
fake_id <- function(...) {
  result <- original(...)
  result$candidate_id <- paste(result$candidate_id, result$sample_peptide_id, sep = "|")
  result
}
Sys.setenv(NEO_WORKFLOW_PROGRESS = "1")
read_io <- function() {
  if (!file.exists("/proc/self/io")) return(NULL)
  lines <- readLines("/proc/self/io", warn = FALSE)
  stats::setNames(as.numeric(sub("^[^:]+:[[:space:]]*", "", lines)), sub(":.*", "", lines))
}
io_before <- read_io()
testthat::with_mocked_bindings(group(project, db, resolved, policy, contract, batch,
  byte_limit, linked_candidates, pending, cache, max_origin_bytes), peptide_candidate = fake_id, .package = "Neoantimon2")
io_after <- read_io()
if (!is.null(io_before) && !is.null(io_after))
  for (key in c("rchar", "wchar", "syscr", "syscw", "read_bytes", "write_bytes"))
    if (key %in% names(io_before) && key %in% names(io_after))
      cat("grouping_io", key, unname(io_after[[key]] - io_before[[key]]), "\n")
cat("grouping", args[[1L]], "origins", DBI::dbGetQuery(db, "SELECT count(*) AS n FROM origins")$n,
  "candidates", DBI::dbGetQuery(db, "SELECT count(*) AS n FROM candidates")$n,
  "links", DBI::dbGetQuery(db, "SELECT count(*) AS n FROM candidate_origin_links")$n, "\n")
