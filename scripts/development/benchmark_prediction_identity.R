#!/usr/bin/env Rscript
# Run from independent R processes against verified Neoantimon2 libraries.
# Optional Origin count increases per-query load without changing the query inventory.
args <- commandArgs(TRUE)
if (!length(args) || length(args) > 2L || any(!grepl("^[1-9][0-9]*$", args)))
  stop("Usage: benchmark_prediction_identity.R CANDIDATES [ORIGINS_PER_CANDIDATE]")
n <- as.integer(args[[1L]])
per_candidate <- if (length(args) == 2L) as.integer(args[[2L]]) else 2L
stopifnot(!is.na(n), !is.na(per_candidate))
ns <- asNamespace("Neoantimon2")
alphabet <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1L]]
tail <- function(i) paste0(alphabet[(i %/% 20^(0:7)) %% 20 + 1L], collapse = "")
allele <- "HLA-A*02:01"
make_candidate <- function(i) {
  id <- sprintf("candidate-%07d", i)
  peptide <- paste0("M", tail(i))
  list(candidate_id = id, sample_peptide_id = paste0("peptide-", id),
    peptide_sequence = peptide, ligand_sequence = peptide, hla_class = "I",
    hla_allele = allele, mhc_key = allele, analysis_context = "synthetic",
    sample_id = "sample", origin_ids = as.list(paste0("origin-", i, "-", seq_len(per_candidate))))
}
has_disk_queue <- exists("predictor_prepare_disk", ns, inherits = FALSE)
disk <- has_disk_queue && ns$predictor_query_indexed(FALSE)
candidates <- if (disk) function(visit) {
  for (first in seq.int(1L, n, by = 256L))
    visit(lapply(seq.int(first, min(first + 255L, n)), make_candidate))
} else lapply(seq_len(n), make_candidate)
origins <- function(ids) {
  indices <- as.integer(sub("^origin-([0-9]+)-[0-9]+$", "\\1", ids))
  stats::setNames(lapply(seq_along(ids), function(i)
    list(origin_id = ids[[i]], source_event_ids = list("synthetic-event"),
      wt_peptide_sequence = paste0("V", tail(indices[[i]])),
      peptide_phase_status = "phase_invariant", wt_comparison_status = "REFERENCE_COMPARABLE")), ids)
}
events <- list(list(event_id = "synthetic-event", event_role = "somatic", event_type = "SNV"))
cap <- c(ns$predictor_registry()$netmhcpan, list(available = TRUE, availability_status = "available",
  predictor_version = "4.2f", model_version = "synthetic", model_identity = NULL, executable_checksum = NULL))
measure <- function(label, code) {
  wall <- system.time(value <- force(code), gcFirst = FALSE)
  cat(jsonlite::toJSON(list(stage = label, elapsed_sec = unname(wall[["elapsed"]]),
    cpu_sec = unname(sum(wall[c("user.self", "sys.self")])),
    process_memory_kib = as.list(.Call(ns$neo_process_memory))), auto_unbox = TRUE), "\n")
  value
}
has_spool <- exists("snv_plan_spool", ns, inherits = FALSE)
spool <- if (has_spool) ns$snv_plan_spool(origins)
plan_args <- list(candidates, origins, events, "mhc1_binding")
if (length(spool)) {
  plan_args$spool <- spool
  if (disk) plan_args$stream_queries <- TRUE
}
plan <- measure("snv_pair_plan", do.call(ns$snv_pair_plan, plan_args))
rm(plan_args)
pair_count <- if (has_spool) ns$snv_plan_count(plan$pairs) else length(plan$pairs)
if (length(spool)) {
  cat(jsonlite::toJSON(list(stage = "snv_spool", bytes = file.size(spool),
    pages = plan$pairs$pages, max_buffer_bytes = plan$pairs$max_buffer_bytes), auto_unbox = TRUE), "\n")
}
if (disk) {
  query_path <- tempfile("synthetic-predictor-query-", fileext = ".sqlite")
  prepared <- measure("predictor_prepare", ns$predictor_prepare_disk(function(visit) {
    ns$predictor_visit_candidate_input(candidates, visit)
    ns$predictor_visit_candidate_input(plan$queries, visit)
  }, "netmhcpan", "mhc1_binding", cap, query_path))
  query_count <- prepared$query_store$queries
  cat(jsonlite::toJSON(list(stage = "query_spool", bytes = file.size(query_path),
    pages = prepared$query_store$pages, max_buffer_bytes = prepared$query_store$max_buffer_bytes),
    auto_unbox = TRUE), "\n")
} else {
  prepared <- measure("predictor_prepare", ns$predictor_prepare(c(candidates, plan$queries),
    "netmhcpan", "mhc1_binding", cap))
  query_count <- length(prepared$queries)
}
prepared$snv_pairs <- plan$pairs
stopifnot(length(prepared$batches) == 1L, query_count == 2L * n,
  pair_count == n * as.double(per_candidate))
rm(candidates, origins, plan)
invisible(gc())
id <- measure("predictor_run_identity", ns$predictor_run_identity(prepared, list(snv_pairs = TRUE)))
fp <- measure("predictor_fingerprints", ns$predictor_fingerprints(NULL, prepared,
  list(snv_pairs = TRUE), peptide_artifact = list(path = "synthetic")))
cat(jsonlite::toJSON(c(list(run_id = id, logical_queries = query_count,
  pairs = pair_count), fp), auto_unbox = TRUE), "\n")
