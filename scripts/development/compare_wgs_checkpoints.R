#!/usr/bin/env Rscript
# Compare typed scientific checkpoints from independently completed projects.
# Run outside performance timing with the installed review library.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: compare_wgs_checkpoints.R BASELINE_PROJECT PROJECT")
paths <- vapply(args, normalizePath, "", mustWork = TRUE)
if (identical(paths[[1L]], paths[[2L]])) stop("Use independently generated projects")
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
ns <- asNamespace("Neoantimon2")
manifest <- lapply(paths, ns$read_manifest)

verify <- function(name) {
  relative <- paste0("intermediate/", name)
  vapply(seq_along(paths), function(i) {
    file <- file.path(paths[[i]], relative)
    records <- unlist(lapply(manifest[[i]]$checkpoints, `[[`, "output_records"),
      recursive = FALSE)
    bound <- Filter(function(x) identical(x$path, relative), records)
    if (!length(bound) && !file.exists(file)) return(FALSE)
    if (length(bound) != 1L || !identical(bound[[1L]]$checksum$value,
      digest::digest(file = file, algo = "sha256", serialize = FALSE)))
      stop("Damaged or unregistered checkpoint: ", name, " side ", i)
    TRUE
  }, TRUE)
}

# Spill one side at a time so the two legacy RDS graphs never coexist.
# Ordinary record arrays are compared in ordinal batches. Preserve root and
# field attributes, including names, and keep indivisible values intact.
verify_peptide <- function(i) {
  cp <- Filter(function(x) x$step_id == "peptide_candidates", manifest[[i]]$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED")
    stop("Missing peptide checkpoint on side ", i)
  ns$verify_checkpoint_outputs(cp[[1L]], paths[[i]])
  cp[[1L]]$output_records
}
partition <- function(i, relative, directory) {
  dir.create(directory)
  if (relative == "peptide_candidates.rds") {
    records <- verify_peptide(i)
    path <- paste0("intermediate/", relative)
    index <- readRDS(file.path(paths[[i]], path))
    sharded <- inherits(index, "neo_peptide_parts_v1")
    fields <- if (sharded) vapply(index$fields, `[[`, "", "name") else names(index)
    get <- if (sharded) function(field) ns$peptide_read_artifact(paths[[i]], path, records, field)[[1L]]
      else function(field) index[[field]]
    attrs <- list(names = fields)
  } else {
    index <- readRDS(file.path(paths[[i]], "intermediate", relative))
    fields <- names(index)
    if (!is.list(index) || is.null(fields) || anyDuplicated(fields)) {
      saveRDS(index, file.path(directory, "whole.rds"), version = 3L)
      return(list(whole = TRUE, length = length(index)))
    }
    get <- function(field) index[[field]]
    attrs <- attributes(index)
  }
  field_index <- lapply(seq_along(fields), function(j) {
    field <- get(fields[[j]])
    slice <- is.list(field) && length(field) > 1024L &&
      (is.null(attributes(field)) || identical(names(attributes(field)), "names"))
    starts <- if (slice) seq.int(1L, length(field), by = 1024L) else 1L
    for (k in seq_along(starts)) {
      value <- if (slice) field[seq.int(starts[[k]], min(starts[[k]] + 1023L, length(field)))]
        else field
      saveRDS(value, file.path(directory, sprintf("%05d-%06d.rds", j, k)), version = 3L)
    }
    list(length = length(field), parts = length(starts))
  })
  list(whole = FALSE, length = length(fields), attributes = attrs, fields = field_index)
}
compare_rds <- function(relative, scratch) {
  physical <- file.path(paths, "intermediate", relative)
  records <- if (relative == "peptide_candidates.rds") lapply(1:2, verify_peptide) else list(NULL, NULL)
  if (identical(records[[1L]], records[[2L]]) &&
      identical(ns$external_sha(physical[[1L]]), ns$external_sha(physical[[2L]])))
    return(list(method = "CHECKSUM", records = NULL))
  dirs <- file.path(scratch, c("left", "right"))
  on.exit(unlink(dirs, recursive = TRUE))
  left <- partition(1L, relative, dirs[[1L]])
  right <- partition(2L, relative, dirs[[2L]])
  if (!identical(left, right)) stop("Different typed checkpoint shape: ", relative)
  for (file in list.files(dirs[[1L]])) {
    if (!identical(readRDS(file.path(dirs[[1L]], file)), readRDS(file.path(dirs[[2L]], file))))
      stop("Different typed checkpoint: ", relative, " part ", file)
  }
  list(method = "PARTITIONED", records = left$length)
}

compare_events <- function(relative) {
  next_record <- function(reader, value = FALSE) .Call(ns$neo_json_next, reader, value)
  a <- .Call(ns$neo_json_open, file.path(paths[[1L]], "intermediate", relative))
  on.exit(.Call(ns$neo_json_close, a), add = TRUE)
  b <- .Call(ns$neo_json_open, file.path(paths[[2L]], "intermediate", relative))
  on.exit(.Call(ns$neo_json_close, b), add = TRUE)
  stopifnot(identical(next_record(a), "["), identical(next_record(b), "["))
  index <- 0L
  repeat {
    left <- next_record(a, TRUE); right <- next_record(b, TRUE)
    stopifnot(!is.null(left), !is.null(right))
    if (identical(left, "]") || identical(right, "]")) {
      stopifnot(identical(left, right), is.null(next_record(a)), is.null(next_record(b)))
      break
    }
    # Formatting can differ. With unequal bytes decode both values and check
    # types and original ordering. Embedded arrays and evidence stay ordered.
    if (!identical(left, right) && !identical(jsonlite::fromJSON(left, simplifyVector = FALSE),
      jsonlite::fromJSON(right, simplifyVector = FALSE)))
      stop("Different typed event at ordinal ", index + 1L, " in ", relative)
    index <- index + 1L
    la <- next_record(a); rb <- next_record(b)
    if (identical(la, "]") && identical(rb, "]")) {
      stopifnot(is.null(next_record(a)), is.null(next_record(b)))
      break
    }
    stopifnot(identical(la, ","), identical(rb, ","))
  }
  index
}

main <- function() {
  scratch <- tempfile("neo-checkpoint-compare-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE))
  summary <- lapply(c("event_import.json", "phase_resolution.json", "sequence_reconstruction.rds",
    "translation_resolution.rds", "peptide_candidates.rds", "source_bnd_import.rds",
    "source_event_extension.rds"), function(relative) {
    present <- verify(relative)
    if (!any(present)) return(list(file = relative, comparison = "ABSENT_ON_BOTH"))
    if (!all(present)) stop("Checkpoint exists on one side only: ", relative)
    if (endsWith(relative, ".json")) {
      records <- compare_events(relative)
      method <- "ORDERED_JSON"
    } else {
      result <- compare_rds(relative, scratch)
      records <- result$records
      method <- result$method
    }
    list(file = relative, comparison = "IDENTICAL", method = method, top_level_records = records)
  })
  cat(jsonlite::toJSON(list(science = "MATCH", checkpoints = summary), pretty = TRUE,
    auto_unbox = TRUE), "\n")
}
main()
