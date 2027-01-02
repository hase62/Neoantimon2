#!/usr/bin/env Rscript
# Regression for completeness classification; run from the repository root.
env <- new.env(parent = globalenv())
sys.source("scripts/development/compare_wgs_checkpoints.R", envir = env)
summary <- lapply(c("event_import.json", "phase_resolution.json", "sequence_reconstruction.rds",
  "translation_resolution.rds", "peptide_candidates.rds"), function(name)
    list(file = name, comparison = "IDENTICAL"))
summary <- c(summary, lapply(c("source_bnd_import.rds", "source_event_extension.rds"),
  function(name) list(file = name, comparison = "ABSENT_ON_BOTH")))
evidence <- list(comparison = "IDENTICAL")
manifests <- list(list(input_records = list(list(input_role = "somatic_vcf"))))
assess <- function(x = summary, e = evidence, m = manifests)
  env$checkpoint_completeness(x, e, m)
stopifnot(identical(assess()$science, "MATCH"), !length(assess()$missing_required))
for (i in 2:5) {
  changed <- summary
  changed[[i]]$comparison <- "ABSENT_ON_BOTH"
  result <- assess(changed)
  stopifnot(identical(result$science, "INCOMPLETE"),
    changed[[i]]$file %in% unlist(result$missing_required))
}
result <- assess(e = list(comparison = "ABSENT_ON_BOTH"))
stopifnot(identical(result$science, "INCOMPLETE"),
  "input_evidence" %in% unlist(result$missing_required))
with_sv <- list(list(input_records = list(list(input_role = "somatic_sv_vcf"))))
result <- assess(m = with_sv)
stopifnot(identical(result$science, "INCOMPLETE"),
  all(c("source_bnd_import.rds", "source_event_extension.rds") %in% unlist(result$missing_required)))
with_fusion <- list(list(input_records = list(list(input_role = "star_fusion"))))
result <- assess(m = with_fusion)
stopifnot(identical(result$science, "INCOMPLETE"),
  identical(unlist(result$missing_required), "source_event_extension.rds"))
for (i in 6:7) summary[[i]]$comparison <- "IDENTICAL"
stopifnot(identical(assess(m = with_sv)$science, "MATCH"))

# Only the recognized v2 physical path inventory is ignored. Scientific
# metadata and unexpected fields in the older format remain comparable.
v1 <- list(schema_version = "fixture", storage_version = "source-evidence-parts-1",
  run_id = "one", parts = list(), source_provenance = list(source = "original"))
v2 <- v1
v2$storage_version <- "source-evidence-parts-2"
v2$run_id <- "two"
v2$candidate_paths <- list(record = list(path = "physical.sqlite"), count = 4L)
metadata <- function(x) env$input_evidence_scientific_metadata(x, character())
stopifnot(identical(metadata(v1), metadata(v2)))
changed <- v2
changed$source_provenance$source <- "changed"
stopifnot(!identical(metadata(v1), metadata(changed)))
v1$candidate_paths <- list(unexpected = TRUE)
stopifnot(!identical(metadata(v1), metadata(v2)))

# Verify that completed, checksum-bound files pass, but an unfinished owner
# or altered file cannot be promoted to a matching checkpoint.
root <- tempfile("neo-checkpoint-compare-test-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
env$paths <- file.path(root, c("left", "right"))
for (path in env$paths) {
  dir.create(file.path(path, "intermediate"), recursive = TRUE)
  writeLines("[]", file.path(path, "intermediate", "event_import.json"))
}
env$paths <- normalizePath(env$paths, winslash = "/", mustWork = TRUE)
relative <- "intermediate/event_import.json"
checksum <- digest::digest(file = file.path(env$paths[[1L]], relative), algo = "sha256", serialize = FALSE)
checkpoint <- list(step_id = "event_import", status = "COMPLETED", output_records = list(
  list(path = relative, checksum = list(algorithm = "sha256", scope = "file", value = checksum))))
env$manifest <- list(list(checkpoints = list(checkpoint)), list(checkpoints = list(checkpoint)))
stopifnot(identical(env$verify("event_import.json"), c(TRUE, TRUE)))
env$manifest[[2L]]$checkpoints[[1L]]$status <- "RUNNING"
incomplete <- tryCatch(env$verify("event_import.json"), error = identity)
stopifnot(inherits(incomplete, "error"), grepl("incomplete", conditionMessage(incomplete)))
env$manifest[[2L]]$checkpoints[[1L]]$status <- "COMPLETED"
env$verified_checkpoints <- new.env(hash = TRUE, parent = emptyenv())
cat("changed", file = file.path(env$paths[[2L]], relative), append = TRUE)
tampered <- tryCatch(env$verify("event_import.json"), error = identity)
stopifnot(inherits(tampered, "error"), grepl("checksum", conditionMessage(tampered), ignore.case = TRUE))
cat("checkpoint completeness classification: PASS\n")
