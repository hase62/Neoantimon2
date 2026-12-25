#!/usr/bin/env Rscript
# From a repository root: Rscript scripts/development/benchmark_source_phase.R
#   BASELINE_ROOT baselinesource|source|baselinephase|phase G H OUTPUT [profile] [dense|fanout]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 5:7)
ns <- asNamespace("Neoantimon2")
old <- new.env(parent = ns)
for (name in c("phase.R", "source_reconstruction.R")) {
  sys.source(file.path(args[[1L]], "R", name), old)
}
mode <- args[[2L]]
n <- as.integer(args[[3L]])
h <- as.integer(args[[4L]])
output <- args[[5L]]
profile <- "profile" %in% args[-(1:5)]
dense <- "dense" %in% args[-(1:5)]
fanout <- "fanout" %in% args[-(1:5)]
stopifnot(n > 0L, h > 0L, !fanout || n >= 2L * h)
engine <- if (startsWith(mode, "baseline")) old else ns
if (endsWith(mode, "source")) {
  variants <- lapply(seq_len(n), function(i) list(event_id = paste0("G", i),
    event_role = "germline", sample_id = if (i %% 10L == 0L) "other" else "s",
    contig = if (i %% 5L == 0L) "chr2" else "chr1",
    pos = i * 4L + 1000L, end = i * 4L + 1000L, ref = "A", alt = "T"))
  if (dense) for (i in seq_len(min(24L, n))) {
    variants[[i]]$contig <- "chr1"
    variants[[i]]$sample_id <- "s"
    variants[[i]]$pos <- variants[[i]]$end <- 65L + i
    variants[[i]]$event_details_json <- list(phase_assertions = list(list(genotype_state = "BOTH")))
  }
  event <- list(structure = list(sample_id = "s", left = list(strand = "+"),
    right = list(strand = "-")))
  fixture <- lapply(seq_len(h), function(i) {
    position <- 1000000L + i
    list(sequence = paste0("ATG", strrep("A", 37L), "GGG", strrep("A", 40L)),
      left_length = 40L, coding_start = 1L, source_resume_nt = 44L,
      junction_nt = c(40L, 43L), novel_nt_intervals = list(),
      coordinates = c(60:99, rep(NA_integer_, 3L),
        seq.int(position, length.out = 40L, by = -1L)),
      contigs = c(rep("chr1", 40L), rep(NA_character_, 3L), rep("chr2", 40L)))
  })
  counts <- list2env(list(interval_queries = 0, fragment_hits = 0, unique_hits = 0,
    background_apply = 0), parent = emptyenv())
  work <- function() {
    if (identical(engine, ns)) {
      index <- engine$source_background_index(variants, list())
      lapply(fixture, function(s) engine$source_fusion_background(event, s,
        variants, list(), index = index, measure = counts))
    } else lapply(fixture, function(s) engine$source_fusion_background(event, s, variants, list()))
  }
} else {
  # Consecutive block edges, exact markers, and many anchors on one ineligible
  # input. The fanout case retains all cross-input pairs on a single edge.
  block <- function(i) sprintf("block:%08d", i)
  rows <- lapply(seq_len(n), function(i) {
    marker <- if (i <= 2L * h) (i + 1L) %/% 2L else if (i <= 2L * h + h) n + 1L else i
    belongs <- i %% 2L
    if (fanout) marker <- if (i <= 2L * h) 1L else i
    a <- list(status = "INTERPRETABLE", input_id = if (i <= 2L * h && belongs == 0L) "B" else "A",
      genotype_state = "LEFT", local_side = "LEFT", block_id = block(marker + belongs),
      source_record = paste0("record:", i), mechanism = "GT_PS")
    list(patient_id = "p", sample_id = "s", genome_assembly = "test",
      contig = "chr1", pos = marker, ref = "A", alt = "T", event_id = sprintf("E%08d", i),
      event_details_json = list(phase_assertions = list(a)))
  })
  work <- function() engine$phase_orientations(rows)
}
gc()
if (profile) {
  Rprof(paste0(output, ".Rprof"), interval = 0.01, memory.profiling = TRUE)
  Rprofmem(paste0(output, ".Rprofmem"), threshold = 100000)
}
timing <- system.time(result <- work(), gcFirst = FALSE)
if (profile) {
  Rprof(NULL)
  Rprofmem(NULL)
  print(summaryRprof(paste0(output, ".Rprof"), memory = "both")$by.total)
}
saveRDS(result, output, compress = FALSE)
print(timing)
if (endsWith(mode, "source")) {
  cat("legacy same-sample variant visits", h * sum(vapply(variants,
    function(v) v$sample_id == "s", TRUE)), "\n")
  if (identical(engine, ns)) print(as.list(counts))
} else cat("anchor evidence", sum(lengths(lapply(result, `[[`, "anchors"))), "\n")
cat("mode", mode, "n", n, "h", h, "records", length(result),
  "bytes", file.size(output), "UTC", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
