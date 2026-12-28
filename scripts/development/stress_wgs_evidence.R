#!/usr/bin/env Rscript
# Run outside the checkout, with the selected installed Core first on .libPaths.
# build N OUTPUT, legacy N OUTPUT, or verify N OUTPUT in a fresh R process.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, args[[1L]] %in% c("build", "legacy", "verify"))
action <- args[[1L]]
n <- as.integer(args[[2L]])
stopifnot(!is.na(n), n >= 2L)
root <- normalizePath(args[[3L]], mustWork = TRUE)
ns <- asNamespace("Neoantimon2")
started <- proc.time()
progress <- function(stage, detail = list()) ns$run_progress(file.path(root, "evidence-progress.jsonl"),
  stage, "UPDATE", started, detail)
if (action == "verify") {
  raw <- readRDS(file.path(root, "input-index.rds"))
  records <- ns$evidence_output_records(raw)
  ns$verify_checkpoint_outputs(list(output_records = records), root)
  raw <- ns$evidence_validate_index(raw, root, records)
  progress("evidence_verify_checksum", list(parts = length(records)))
  observed <- 0L
  ns$evidence_apply(raw, "evidence_rows", function(batch) {
    ids <- vapply(batch, `[[`, "", "evidence_id")
    stopifnot(!anyDuplicated(ids), all(startsWith(ids, "somatic-evidence:")),
      all(vapply(batch, function(row) identical(row$run_id, "synthetic-evidence-stress"), TRUE)))
    observed <<- observed + length(batch)
  })
  stopifnot(observed == 25 * n + 2 * length(raw$expression_evidence))
  progress("evidence_verify_metric_rows", list(metric_rows = observed))
  queries <- readRDS(file.path(root, "candidate-origins.rds"))
  links <- 0L
  origin_links <- 0L
  ns$evidence_apply(raw, "candidate_links", function(batch) {
    links <<- links + length(batch)
    origin_links <<- origin_links + sum(lengths(lapply(batch, `[[`, "origin_paths")))
  })
  stopifnot(links == length(queries$candidates), origin_links == length(queries$origins))
  progress("evidence_candidate_links", list(candidates = links, origins = origin_links))
  report <- ns$report_write_evidence(raw, file.path(root, "molecular_event_evidence.tsv.gz"), "tsv-gzip")
  stopifnot(report$rows == n)
  progress("evidence_report", list(rows = report$rows, report_bytes = report$bytes))
  display <- ns$input_display_reader(raw)
  projector <- ns$input_display_projector(queries$origins, display$get)
  options(Neoantimon2.record_batch = 1024L)
  ns$external_write_tsv(queries$candidates, c("candidate_id", "tumor_vaf", "dna_vaf_display"),
    file.path(root, "export-display.tsv"), project_batch = projector)
  display$close()
  progress("evidence_export_display", list(candidates = links, bytes = file.info(file.path(root, "export-display.tsv"))$size))
  cat(jsonlite::toJSON(list(events = n, metric_rows = observed, expression_metric_rows = 2L * length(raw$expression_evidence),
    candidate_links = links, origin_links = origin_links, report = report), auto_unbox = TRUE), "\n")
  quit(status = 0L)
}

dir.create(file.path(root, "intermediate"), showWarnings = FALSE)
sample <- function(i) paste0("synthetic-", i %% 2L)
positions <- seq_len(n)
ids <- sprintf("event:synthetic:%09d", positions)
provenance <- paste(rep("fixture-由来", 24L), collapse = ":")
events <- lapply(positions, function(i) {
  pl <- 23L + (i %% 11L)
  record <- list(format = "VCF", original = list(alts = list("A")), selected_alt_index = 1L,
    input_id = "synthetic-vcf", line = i + 2L, raw_format = list(keys = "AD:DP", sample = paste0("50,", pl, ":", 50L + pl)))
  list(event_id = ids[[i]], event_key = paste0("event-key:", i), event_role = "somatic",
    sample_id = sample(i), analysis_context = "synthetic-evidence", genome_assembly = "GRCh38",
    contig = if (i %% 3L) "chr1" else "chr2", pos = i, end = i,
    tumor_ref_count = 50L, tumor_alt_count = pl, normal_ref_count = 75L, normal_alt_count = 0L,
    tumor_count_unit = "read", normal_count_unit = "read",
    event_details_json = list(source_records = list(record)),
    expression_json = list(original_provenance = paste0(provenance, i)))
})
source <- function(s, kind, rows) list(kind = kind, sample_id = s,
  source_id = paste(s, kind, sep = ":"), source = paste0("synthetic:", kind), source_version = "1.0",
  resolved_path = paste0("synthetic-fixture/", kind), reference_build = "GRCh38",
  sha256 = paste(rep("a", 64), collapse = ""), rows = rows)
sources <- list()
for (i in 0:1) {
  s <- sample(i)
  indices <- positions[positions %% 2L == i]
  # Use an explicit table for some measurements, direct VCF and frozen counts
  # for others. Intervals cross some loci and overlap for an ambiguous subset.
  rna <- lapply(indices[seq.int(1L, length(indices), by = 5L)], function(j)
    list(event_id = ids[[j]], sample_id = s, rna_ref_reads = 30L, rna_alt_reads = 5L))
  dna <- lapply(indices[seq.int(1L, length(indices), by = 7L)], function(j)
    list(event_id = ids[[j]], sample_id = s, tumor_depth = 50L + events[[j]]$tumor_alt_count))
  cn <- lapply(seq.int(1L, n, by = 1000L), function(j)
    list(chrom = if (j %% 3L) "chr1" else "chr2", loc.start = j, loc.end = j + 1050L,
      tcn.em = 2, lcn.em = 1, normal_cn = 2))
  sources <- c(sources, list(source(s, "dna_reads", dna), source(s, "rna_reads", rna),
    source(s, "facets_cn", cn), source(s, "purity", list(list(sample_id = s, purity = 0.62))),
    source(s, "expression", list(list(sample_id = s, transcript_id = "ENST0001.1",
      gene_id = "ENSG001", transcript_tpm = 5, gene_tpm = 10)))))
}
idx <- seq.int(1L, n, by = 8L)
origins <- lapply(idx, function(i) list(origin_id = paste0("origin:", i), sample_id = sample(i),
  sample_peptide_id = paste0("peptide:", i), transcript_id = "ENST0001",
  sequence_context_id = paste0("translation:", i),
  source_event_ids = as.list(ids[c(i, if (i + 2L <= n) i + 2L)]), germline_context_ids = list()))
peptides <- lapply(origins, function(o) list(peptide_id = o$origin_id, provenance = list(),
  provenance_occurrences = list(list(reconstruction_id = o$sequence_context_id))))
candidates <- lapply(origins, function(o) list(candidate_id = paste0("candidate:", o$origin_id),
  sample_id = o$sample_id, origin_ids = list(o$origin_id)))
peptide <- list(origins = origins, peptides = peptides, candidates = candidates)
progress("evidence_fixture", list(events = n, candidates = length(candidates), origins = length(origins)))
if (action == "legacy") {
  raw <- ns$somatic_raw_construct(events, peptide, sources, "synthetic-evidence-stress",
    progress = function(stage, value) {
      progress(stage)
      result <- force(value)
      progress(paste0(stage, "_complete"), list(records = length(result)))
      result
    })
  ns$somatic_validate_raw(raw, events, peptide)
  saveRDS(raw, file.path(root, "legacy-evidence.rds"), version = 3L)
  quit(status = 0L)
}
last <- 0
totals <- new.env(parent = emptyenv())
writer <- ns$evidence_writer(root, "parts-", function(field, detail) {
  old <- totals[[field]]
  totals[[field]] <- list(records = sum(old$records, detail$rows), batches = detail$batch,
    max_batch_bytes = max(c(old$max_batch_bytes, detail$batch_bytes)))
  now <- proc.time()[["elapsed"]]
  if (now - last >= 45) {
    progress("evidence_storage_batches", as.list(totals))
    last <<- now
  }
})
raw <- writer$finish(ns$evidence_construct(events, peptide, sources, "synthetic-evidence-stress", writer))
ns$validate_evidence_generated(raw, events, peptide)
saveRDS(raw, file.path(root, "input-index.rds"), version = 3L)
saveRDS(peptide[c("origins", "candidates")], file.path(root, "candidate-origins.rds"), version = 3L)
progress("evidence_storage_complete", as.list(totals))
