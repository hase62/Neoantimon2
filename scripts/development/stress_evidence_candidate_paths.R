#!/usr/bin/env Rscript
# Synthetic Evidence path storage stress; not a WGS or biological validation.
# From the repository root: Rscript scripts/development/stress_evidence_candidate_paths.R
#   write|read ABSOLUTE_SCRATCH [ORIGINS]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L || !args[[1L]] %in% c("write", "read") ||
    !grepl("^/", args[[2L]])) stop("Expected write|read ABSOLUTE_SCRATCH [ORIGINS]")
mode <- args[[1L]]
root <- args[[2L]]
n <- if (length(args) == 3L) suppressWarnings(as.integer(args[[3L]])) else 200000L
if (length(n) != 1L || is.na(n) || n < 1L || n > 999999L) stop("Invalid synthetic Origin count")
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("Neoantimon2")
id <- function(i) sprintf("origin:synthetic-%06d", i)
main <- function() {
if (mode == "write") {
  link <- Sys.readlink(root)
  if (file.exists(root) || dir.exists(root) || (!is.na(link) && nzchar(link))) stop("Scratch path exists")
  dir.create(file.path(root, "intermediate"), recursive = TRUE)
  root <- normalizePath(root, mustWork = TRUE)
  candidate <- list(candidate_id = "candidate:synthetic", sample_id = "sample:synthetic",
    n_origins = n, origin_ids = list())
  attr(candidate, "neo_linked_origins") <- TRUE
  origin_lookup <- function(ids) stats::setNames(lapply(ids, function(x) list(origin_id = x,
    sample_peptide_id = "peptide:synthetic", source_event_ids = list("event:synthetic"),
    germline_context_ids = list(), transcript_id = NULL, sequence_context_id = "translation:synthetic")), ids)
  peptide_lookup <- function(ids) stats::setNames(lapply(ids, function(x) list(peptide_id = x,
    provenance = list(phase_condition = NULL, peptide_phase = NULL),
    reconstruction_ids = list("reconstruction:synthetic"))), ids)
  event_lookup <- function(ids) stats::setNames(lapply(ids, function(x) list(event_id = x,
    evidence_id = "evidence:synthetic", source_event_role = "somatic")), ids)
  written <- 0
  next_update <- 10000
  progress <- function(field, detail) if (identical(field, "candidate_paths")) {
    written <<- written + detail$rows
    if (written >= next_update) {
      cat("PROGRESS synthetic_paths=", written, "\n", sep = "")
      next_update <<- next_update + 10000
    }
  }
  writer <- ns$evidence_writer(root, "paths-", progress, paged_links = TRUE)
  on.exit(writer$close(), add = TRUE)
  producer <- function(row, visit) for (first in seq.int(1L, n, by = 256L))
    visit(id(seq.int(first, min(first + 255L, n))))
  projector <- ns$somatic_link_projector(origin_lookup, peptide_lookup, event_lookup, list(), list())
  header <- projector(list(candidate), candidate_links = producer, path_sink = writer$append_paths)
  writer$finish_candidate(header[[1L]])
  writer$append("candidate_links", header, as.numeric(utils::object.size(header)))
  raw <- writer$finish(list(schema_version = ns$somatic_evidence_version(), run_id = "synthetic",
    expression_evidence = list(), cn_segments = list(), source_provenance = list()))
  saveRDS(list(raw = raw, records = ns$evidence_output_records(raw)), file.path(root, "index.rds"), version = 3L)
  cat("BUILT synthetic_candidate=1 paths=", n, " db_bytes=",
    file.size(file.path(root, raw$candidate_paths$record$path)), "\n", sep = "")
} else {
  info <- readRDS(file.path(root, "index.rds"))
  ns$verify_checkpoint_outputs(list(output_records = info$records), root)
  raw <- ns$evidence_validate_index(info$raw, root, info$records)
  accessor <- ns$evidence_accessor(raw, "candidate_links")
  on.exit(accessor$close(), add = TRUE)
  candidate <- accessor$at(1L)
  if (length(candidate$origin_paths) != n) stop("Evidence path count mismatch")
  for (i in seq_len(n)) {
    p <- candidate$origin_paths[[i]]
    if (!identical(p$origin_id, id(i)) || !identical(p$event_evidence_ids,
        stats::setNames(list("evidence:synthetic"), "event:synthetic")))
      stop("Evidence path mismatch at ", i)
  }
  cat("MATCH explicit full-object read paths=", n, "; synthetic IDs only\n", sep = "")
}
}
main()
