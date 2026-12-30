#!/usr/bin/env Rscript
# Run from independent R processes against two verified Neoantimon2 libraries.
# Both runs use the same synthetic queries and Origin pairs, without a predictor.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, as.integer(args[[1L]]) > 0L)
n <- as.integer(args[[1L]])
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
    sample_id = "sample", origin_ids = as.list(paste0("origin-", i, "-", 1:2)))
})
origins <- do.call(c, lapply(candidates, function(c) lapply(c$origin_ids, function(id)
  list(origin_id = id, source_event_ids = list("synthetic-event"),
    wt_peptide_sequence = paste0("V", substring(c$ligand_sequence, 2L)),
    peptide_phase_status = "phase_invariant", wt_comparison_status = "REFERENCE_COMPARABLE"))))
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
plan <- measure("snv_pair_plan", ns$snv_pair_plan(candidates, origins, events, "mhc1_binding"))
prepared <- measure("predictor_prepare", ns$predictor_prepare(c(candidates, plan$queries),
  "netmhcpan", "mhc1_binding", cap))
prepared$snv_pairs <- plan$pairs
stopifnot(length(prepared$batches) == 1L, length(prepared$queries) == 2L * n,
  length(prepared$snv_pairs) == 2L * n)
rm(candidates, origins, plan)
invisible(gc())
id <- measure("predictor_run_identity", ns$predictor_run_identity(prepared, list(snv_pairs = TRUE)))
fp <- measure("predictor_fingerprints", ns$predictor_fingerprints(NULL, prepared,
  list(snv_pairs = TRUE), peptide_artifact = list(path = "synthetic")))
cat(jsonlite::toJSON(c(list(run_id = id, logical_queries = length(prepared$queries),
  pairs = length(prepared$snv_pairs)), fp), auto_unbox = TRUE), "\n")
