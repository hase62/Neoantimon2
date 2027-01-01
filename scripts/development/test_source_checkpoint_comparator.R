#!/usr/bin/env Rscript
# Run against two independently created synthetic projects: one legacy Source
# checkpoint and one staged Source checkpoint. Never mutate either input.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: test_source_checkpoint_comparator.R LEGACY_PROJECT STAGED_PROJECT")
env <- new.env(parent = globalenv())
sys.source("scripts/development/compare_wgs_checkpoints.R", envir = env)
n <- asNamespace("Neoantimon2")
env$paths <- vapply(args, normalizePath, "", mustWork = TRUE)
env$manifest <- lapply(env$paths, n$read_manifest)
root <- tempfile("neo-source-comparator-test-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
scratch <- file.path(root, "positive")
dir.create(scratch)
result <- env$compare_source_streamed(scratch)
stopifnot(identical(result$method, "ORDERED_SOURCE_SERIALIZED"))

if (!file.copy(env$paths[[2L]], root, recursive = TRUE)) stop("Could not copy synthetic project")
copy <- normalizePath(file.path(root, basename(env$paths[[2L]])), mustWork = TRUE)
descriptor_path <- file.path(copy, "intermediate/source_event_extension.rds")
descriptor <- readRDS(descriptor_path)
if (!inherits(descriptor, "neo_source_staged_checkpoint")) stop("Second Source checkpoint must be staged")
directory <- file.path(copy, descriptor$directory)
inventory_path <- file.path(directory, "inventory.rds")
inventory <- readRDS(inventory_path)
candidate_path <- file.path(directory, "candidates.sqlite")
db <- DBI::dbConnect(RSQLite::SQLite(), candidate_path)
row <- DBI::dbGetQuery(db, "SELECT ordinal, payload FROM candidates ORDER BY ordinal LIMIT 1")
if (nrow(row) != 1L) stop("Synthetic Source candidate is required")
candidate <- unserialize(row$payload[[1L]])
candidate$gene_symbols <- list("SYNTHETIC_COMPARATOR_CHANGE")
DBI::dbExecute(db, "UPDATE candidates SET payload = ? WHERE ordinal = ?",
  params = list(list(serialize(candidate, NULL, version = 3L)), row$ordinal[[1L]]))
DBI::dbDisconnect(db)
inventory$candidates$checksum <- n$external_sha(candidate_path)
inventory$files$candidates <- inventory$candidates$checksum
saveRDS(inventory, inventory_path, version = 3L)
descriptor$inventory_sha256 <- n$external_sha(inventory_path)
saveRDS(descriptor, descriptor_path, version = 3L)
manifest <- n$read_manifest(copy)
which_cp <- which(vapply(manifest$checkpoints,
  function(x) identical(x$step_id, "source_event_extension"), TRUE))
stopifnot(length(which_cp) == 1L)
for (j in seq_along(manifest$checkpoints[[which_cp]]$output_records)) {
  item <- manifest$checkpoints[[which_cp]]$output_records[[j]]
  item$checksum$value <- n$external_sha(file.path(copy, item$path))
  manifest$checkpoints[[which_cp]]$output_records[[j]] <- item
}
n$write_manifest(manifest, copy)
n$verify_checkpoint_outputs(manifest$checkpoints[[which_cp]], copy)
env$paths[[2L]] <- copy
env$manifest[[2L]] <- manifest
scratch <- file.path(root, "negative")
dir.create(scratch)
changed <- tryCatch(env$compare_source_streamed(scratch), error = identity)
if (!inherits(changed, "error") ||
    !grepl("Different typed Source records: candidates", conditionMessage(changed), fixed = TRUE))
  stop("Comparator did not reject the changed Source candidate")
cat("Source typed comparison and changed-candidate rejection: PASS\n")
