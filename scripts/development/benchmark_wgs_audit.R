args <- commandArgs(TRUE)
stopifnot(length(args) == 6L)
.libPaths(c(args[[1L]], .libPaths()))
library(Neoantimon2)
internal <- function(name) getFromNamespace(name, "Neoantimon2")
fasta <- args[[2L]]
targets <- utils::read.delim(args[[3L]], stringsAsFactors = FALSE)
target_list <- lapply(seq_len(nrow(targets)), function(i) as.list(targets[i, ]))
index <- lapply(split(targets, targets$contig), function(x) {
  x <- x[order(x$start, method = "radix"), ]
  list(start = x$start, right = cummax(x$end))
})
plan <- list(transcripts = list(), anchors = list(), windows = unname(target_list), index = index)
input <- list(input_id = "normal", input_role = "germline_vcf", path = args[[4L]],
  sample_id = "sample", vcf_sample_id = "normal", binding_reason = "Generated genome-wide SNVs")
cfg <- neo_config(scientific = list(genome_assembly = "GRCh38.p14"), checksum = "sha256", env = character())
project <- neo_project(samples = list(list(sample_id = "sample", patient_id = "synthetic")),
  config = cfg, inputs = list(input))
reference <- list(con = file(fasta, "rb"), fai = internal("reference_fai")(paste0(fasta, ".fai"), fasta),
  assembly = "GRCh38.p14")
audit <- new.env(parent = emptyenv())
started <- proc.time()
rows <- internal("event_parse_vcf")(project, project$inputs[[1L]], reference, audit, plan)
end <- proc.time()
close(reference$con)
ids <- unname(vapply(rows, `[[`, "", "event_id"))
source_lines <- unname(vapply(rows,
  function(x) x$event_details_json$source_records[[1L]]$line, 0L))
writeLines(paste(ids, source_lines, sep = "\t"), args[[6L]])
jsonlite::write_json(list(audit = audit$normal$summary, elapsed = unname((end - started)[["elapsed"]]),
  cpu = unname(sum((end - started)[c("user.self", "sys.self")]))), args[[5L]],
  auto_unbox = TRUE, pretty = TRUE)
