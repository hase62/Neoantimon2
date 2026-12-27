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

summary <- lapply(c("event_import.json", "phase_resolution.json", "sequence_reconstruction.rds",
  "translation_resolution.rds", "peptide_candidates.rds", "source_bnd_import.rds",
  "source_event_extension.rds"), function(relative) {
  present <- verify(relative)
  if (!any(present)) return(list(file = relative, comparison = "ABSENT_ON_BOTH"))
  if (!all(present)) stop("Checkpoint exists on one side only: ", relative)
  if (endsWith(relative, ".json")) {
    records <- compare_events(relative)
  } else {
    left <- readRDS(file.path(paths[[1L]], "intermediate", relative))
    right <- readRDS(file.path(paths[[2L]], "intermediate", relative))
    if (!identical(left, right)) {
      differences <- union(setdiff(names(left), names(right)), setdiff(names(right), names(left)))
      fields <- intersect(names(left), names(right))
      differences <- c(differences, fields[!vapply(fields, function(field)
        identical(left[[field]], right[[field]]), TRUE)])
      stop("Different typed checkpoint: ", relative, " fields: ", paste(differences, collapse = ", "))
    }
    records <- length(left)
  }
  list(file = relative, comparison = "IDENTICAL", top_level_records = records)
})
cat(jsonlite::toJSON(list(science = "MATCH", checkpoints = summary), pretty = TRUE,
  auto_unbox = TRUE), "\n")
