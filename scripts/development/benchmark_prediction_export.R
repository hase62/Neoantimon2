#!/usr/bin/env Rscript
# Use independent Mk.1 and candidate libraries with R_LIBS. No predictor I/O:
# synthetic NetMHCpan-shaped rows exercise preparation, validation and export.
args <- commandArgs(TRUE)
if (length(args) == 3L && identical(args[[1L]], "--saved-project")) {
  ns <- asNamespace("Neoantimon2")
  project <- Neoantimon2::neo_project(path = args[[2L]])
  target <- args[[3L]]
  ledger <- paste0(target, ".progress.jsonl")
  if (file.exists(target) || file.exists(ledger)) stop("Use a new export destination")
  options(Neoantimon2.report_progress = ledger)
  measure <- ns$external_measure
  snapshot <- measure(project, "benchmark_snapshot", ns$read_runtime_snapshot(project))
  invisible(gc())
  measure(project, "benchmark_export",
    ns$export_bundle(project, target, snapshot, return_graph = FALSE))
  quit(save = "no", status = 0L)
}
stopifnot(length(args) %in% 2:4)
n <- as.integer(args[[1L]])
target <- args[[2L]]
dir.create(target)
profile <- "profile" %in% args[-(1:2)]
with_wt <- "with-wt" %in% args[-(1:2)]
ns <- asNamespace("Neoantimon2")
alphabet <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1L]]
sequence <- function(i) paste0(c("ACD", alphabet[1L + i %/% 19^(0:5) %% 19L]), collapse = "")
allele <- c("HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02")
ids <- sprintf("candidate-%08d", seq_len(n))
origin_ids <- function(i) sprintf("origin-%08d-%02d", i, seq_len(2L + i %% 2L))
candidates <- lapply(seq_len(n), function(i) {
  seq <- sequence(i)
  a <- allele[i %% length(allele) + 1L]
  list(candidate_id = ids[[i]], sample_peptide_id = paste0("pep", i),
    peptide_sequence = seq, ligand_sequence = seq, hla_allele = a, mhc_key = a,
    hla_class = "I", sample_id = "synthetic", origin_ids = as.list(origin_ids(i)),
    dna_evidence = list(notes = paste0('quote " and tab\t and newline\n', strrep("synthetic ", 40L))))
})
origins <- unlist(lapply(seq_len(n), function(i) lapply(origin_ids(i), function(id)
  list(origin_id = id, sample_id = "synthetic", peptide_sequence = candidates[[i]]$peptide_sequence,
    measurements = list(integer(0), list(), NULL, 0L, 3.2, list(NA_real_)),
    evidence = list(variant = list(start = i, end = i + 1L))))), recursive = FALSE)
cap <- list(tasks = c("mhc1_binding", "mhc1_presentation"), hla_class = "I",
  lengths = 8:12, alphabet = paste(alphabet, collapse = ""), available = TRUE)
row <- list(run_id = "synthetic", analysis_context = "fixture", sample_id = "synthetic",
  peptide_id = "", candidate_id = "", presenter = "", external_allele = "",
  task = "mhc1_binding", predictor = "netmhcpan", predictor_version = "synthetic",
  model_version = NULL, model_version_status = "unknown", metric = "BA_nM",
  raw_score = 0, percentile_rank = 0, score_direction = "lower_is_better", unit = "nM",
  status = "evaluated", message = NULL, raw_output_ref = "mock.txt", raw_row_index = 1L,
  predictor_column = "Aff(nM)", adapter_version = ns$predictor_adapter_version(),
  evidence_schema_version = ns$predictor_evidence_schema_version())
prediction <- list(run_id = "synthetic", provider = "netmhcpan", task = "mhc1_binding",
  evidence_schema_version = row$evidence_schema_version, adapter_version = row$adapter_version,
  candidate_ids = as.list(ids), core_evidence = list(), statuses = list(), raw_artifacts = list(),
  evidence = unlist(lapply(seq_len(n), function(i) lapply(c("BA_nM", "BA_rank", "EL_score", "EL_rank"),
    function(metric) { row$candidate_id <- ids[[i]]; row$metric <- metric; row })), recursive = FALSE))
measure <- function(name, code) {
  path <- file.path(target, name)
  gc()
  if (profile) Rprof(paste0(path, ".Rprof"), interval = 0.01, memory.profiling = TRUE)
  time <- system.time(result <- force(code), gcFirst = FALSE)
  if (profile) {
    Rprof(NULL)
    print(head(summaryRprof(paste0(path, ".Rprof"), memory = "both")$by.total, 20L))
  }
  cat(name, unname(time[1:3]), length(candidates), length(origins), length(prediction$evidence), "\n")
  result
}
if (with_wt) {
  candidates <- lapply(candidates, function(candidate) {
    candidate$analysis_context <- "synthetic"
    candidate
  })
  wt_origins <- lapply(origins, function(o) {
    o$wt_peptide_sequence <- paste0("V", substring(o$peptide_sequence, 2L))
    o$source_event_ids <- list("fixture-snv")
    o$peptide_phase_status <- "phase_invariant"
    o$wt_comparison_status <- "REFERENCE_COMPARABLE"
    o
  })
  plan <- measure("prediction_snv_pair_plan", ns$snv_pair_plan(candidates, wt_origins,
    list(list(event_id = "fixture-snv", event_role = "somatic", event_type = "SNV")), "mhc1_binding"))
  stopifnot(length(plan$pairs) == length(origins), length(plan$queries) == length(candidates))
  prepared <- measure("prediction_prepare_with_wt", ns$predictor_prepare(c(candidates,
    plan$queries), "netmhcpan", "mhc1_binding", cap))
  stopifnot(length(prepared$queries) == 2L * length(candidates))
  cat("mutant", length(candidates), "WT queries", length(plan$queries), "Origin pairs", length(plan$pairs), "\n")
  saveRDS(list(plan = plan, prepared = prepared), file.path(target, "prepared-wt.rds"), compress = FALSE)
  quit(save = "no", status = 0L)
}
prepared <- measure("prediction_prepare", ns$predictor_prepare(candidates, "netmhcpan", "mhc1_binding", cap))
invisible(measure("prediction_validate", ns$predictor_validate_result(prediction)))
graph <- measure("export_graph_links", ns$external_merge_graph(candidates, origins, normalize = FALSE))
invisible(measure("export_tsv", {
  for (table in c("candidates", "origins", "links"))
    ns$external_write_tsv(graph[[table]], ns$external_fields(graph[[table]], character()),
      file.path(target, paste0(table, ".tsv")))
}))
invisible(measure("export_json", {
  writer <- ns$atomic_json
  parameters <- list(graph, file.path(target, "annotations.json"))
  if ("fast" %in% names(formals(writer))) parameters$fast <- TRUE
  do.call(writer, parameters)
}))
saveRDS(prepared, file.path(target, "prepared.rds"), compress = FALSE)
