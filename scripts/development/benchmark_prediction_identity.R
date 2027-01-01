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
candidates <- lapply(seq_len(n), function(i) {
  id <- sprintf("candidate-%07d", i)
  peptide <- paste0("M", tail(i))
  list(candidate_id = id, sample_peptide_id = paste0("peptide-", id),
    peptide_sequence = peptide, ligand_sequence = peptide, hla_class = "I",
    hla_allele = allele, mhc_key = allele, analysis_context = "synthetic",
    sample_id = "sample", origin_ids = as.list(paste0("origin-", i, "-", seq_len(per_candidate))))
})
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
if (length(spool)) plan_args$spool <- spool
plan <- measure("snv_pair_plan", do.call(ns$snv_pair_plan, plan_args))
rm(plan_args)
pair_count <- if (has_spool) ns$snv_plan_count(plan$pairs) else length(plan$pairs)
if (length(spool)) {
  cat(jsonlite::toJSON(list(stage = "snv_spool", bytes = file.size(spool),
    pages = plan$pairs$pages, max_buffer_bytes = plan$pairs$max_buffer_bytes), auto_unbox = TRUE), "\n")
}
prepared <- measure("predictor_prepare", ns$predictor_prepare(c(candidates, plan$queries),
  "netmhcpan", "mhc1_binding", cap))
prepared$snv_pairs <- plan$pairs
stopifnot(length(prepared$batches) == 1L, length(prepared$queries) == 2L * n,
  pair_count == n * as.double(per_candidate))
rm(candidates, origins, plan)
invisible(gc())
id <- measure("predictor_run_identity", ns$predictor_run_identity(prepared, list(snv_pairs = TRUE)))
fp <- measure("predictor_fingerprints", ns$predictor_fingerprints(NULL, prepared,
  list(snv_pairs = TRUE), peptide_artifact = list(path = "synthetic")))
cat(jsonlite::toJSON(c(list(run_id = id, logical_queries = length(prepared$queries),
  pairs = pair_count), fp), auto_unbox = TRUE), "\n")
