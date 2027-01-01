#!/usr/bin/env Rscript
# Compare typed scientific checkpoints from independently completed projects.
# Run outside performance timing with the installed review library.
args <- commandArgs(TRUE)
if (sys.nframe() == 0L && length(args) != 2L)
  stop("Usage: compare_wgs_checkpoints.R BASELINE_PROJECT PROJECT")
paths <- if (length(args) == 2L) vapply(args, normalizePath, "", mustWork = TRUE) else character()
if (length(paths) && identical(paths[[1L]], paths[[2L]])) stop("Use independently generated projects")
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
ns <- asNamespace("Neoantimon2")
manifest <- lapply(paths, ns$read_manifest)
verified_checkpoints <- new.env(hash = TRUE, parent = emptyenv())

# A matching subset is useful evidence, but is not a full scientific match.
# Source checkpoints are optional only when neither input declares that source.
checkpoint_completeness <- function(summary, evidence, manifests) {
  required <- c("phase_resolution.json", "sequence_reconstruction.rds",
    "translation_resolution.rds", "peptide_candidates.rds")
  source_roles <- c("star_fusion", "arriba", "splice_structure", "spliceai_vcf",
    "star_junction", "somatic_sv_vcf", "nucleic_acid_fragment", "transcript_scan")
  roles <- unique(unlist(lapply(manifests, function(m)
    lapply(m$input_records, `[[`, "input_role")), use.names = FALSE))
  if (any(roles %in% source_roles)) required <- c(required, "source_event_extension.rds")
  if ("somatic_sv_vcf" %in% roles) required <- c(required, "source_bnd_import.rds")
  states <- stats::setNames(vapply(summary, `[[`, "", "comparison"),
    vapply(summary, `[[`, "", "file"))
  missing <- required[is.na(match(required, names(states))) |
    states[match(required, names(states))] != "IDENTICAL"]
  if (!identical(evidence$comparison, "IDENTICAL")) missing <- c(missing, "input_evidence")
  list(science = if (length(missing)) "INCOMPLETE" else "MATCH",
    missing_required = as.list(missing))
}

verify <- function(name) {
  relative <- paste0("intermediate/", name)
  vapply(seq_along(paths), function(i) {
    file <- file.path(paths[[i]], relative)
    records <- unlist(lapply(manifest[[i]]$checkpoints, `[[`, "output_records"),
      recursive = FALSE)
    bound <- Filter(function(x) identical(x$path, relative), records)
    if (!length(bound) && !file.exists(file)) return(FALSE)
    owner <- Filter(function(cp) any(vapply(cp$output_records,
      function(x) identical(x$path, relative), TRUE)), manifest[[i]]$checkpoints)
    if (length(owner) != 1L || !identical(owner[[1L]]$status, "COMPLETED") ||
        length(bound) != 1L)
      stop("Damaged, incomplete or unregistered checkpoint: ", name, " side ", i)
    key <- paste(i, owner[[1L]]$step_id, sep = ":")
    if (is.null(verified_checkpoints[[key]])) {
      ns$verify_checkpoint_outputs(owner[[1L]], paths[[i]])
      verified_checkpoints[[key]] <- TRUE
    }
    TRUE
  }, TRUE)
}

# Spill one side at a time so the two legacy RDS graphs never coexist.
# Ordinary record arrays are compared in ordinal batches. Preserve root and
# field attributes, including names, and keep indivisible values intact.
verify_stage <- function(i, step) {
  cp <- Filter(function(x) x$step_id == step, manifest[[i]]$checkpoints)
  if (length(cp) != 1L || cp[[1L]]$status != "COMPLETED")
    stop("Missing ", step, " checkpoint on side ", i)
  ns$verify_checkpoint_outputs(cp[[1L]], paths[[i]])
  cp[[1L]]$output_records
}
partition_peptide <- function(i, relative, directory, records, translation_equivalent) {
  path <- paste0("intermediate/", relative)
  store <- ns$peptide_open_artifact(paths[[i]], path, records)
  sqlite <- inherits(store, "neo_peptide_store")
  fields <- if (sqlite) store$index$order else if (!is.null(store$fields))
    names(store$fields) else names(store$legacy)
  spec <- lapply(seq_along(fields), function(j) {
    name <- fields[[j]]
    size <- if (sqlite && name %in% names(store$index$counts)) store$index$counts[[name]] else NULL
    output <- function(value, k)
      saveRDS(value, file.path(directory, sprintf("%05d-%06d.rds", j, k)), version = 3L)
    visit <- NULL
    if (length(size)) {
      visit <- function(consume) ns$peptide_store_visit(store, name, consume)
    } else if (!is.null(store$fields) && isTRUE(store$fields[[name]]$split)) {
      field <- store$fields[[name]]
      size <- field$length
      visit <- function(consume) for (p in field$parts) consume(store$read_part(p))
    }
    if (is.null(visit)) {
      value <- if (sqlite) store$index$metadata[[name]] else if (!is.null(store$fields))
        store$read_part(store$fields[[name]]$parts[[1L]]) else store$legacy[[name]]
      if (identical(name, "translation_artifact") && translation_equivalent) {
        cp <- verify_stage(i, "translation_resolution")
        if (!identical(value, cp[[1L]])) stop("Peptide translation provenance mismatch on side ", i)
        value <- "verified-translation-resolution"
      }
      if (is.list(value) && length(value) > 1024L &&
          (is.null(attributes(value)) || identical(names(attributes(value)), "names"))) {
        size <- length(value)
        visit <- function(consume) consume(value)
      } else {
        output(value, 1L)
        return(list(length = length(value), parts = 1L))
      }
    }
    buffer <- if (name == "self_matches") stats::setNames(list(), character()) else list()
    ordinal <- 0L
    observed <- 0
    visit(function(rows) {
      observed <<- observed + length(rows)
      buffer <<- c(buffer, rows)
      while (length(buffer) >= 1024L) {
        ordinal <<- ordinal + 1L
        output(buffer[seq_len(1024L)], ordinal)
        buffer <<- buffer[-seq_len(1024L)]
      }
      FALSE
    })
    if (length(buffer) || !ordinal) {
      ordinal <- ordinal + 1L
      output(buffer, ordinal)
    }
    if (observed != size) stop("Peptide part count mismatch: ", name)
    list(length = as.double(size), parts = ordinal)
  })
  # Use one count type across RDS and SQLite.
  spec <- lapply(spec, function(x) { x$length <- as.double(x$length); x })
  list(whole = FALSE, length = length(fields), attributes = list(names = fields), fields = spec)
}

context_steps <- c(sequence_reconstruction.rds = "sequence_reconstruction",
  translation_resolution.rds = "translation_resolution")

partition_context <- function(i, relative, directory, records) {
  value <- ns$context_open_artifact(paths[[i]], paste0("intermediate/", relative), records, verified = TRUE)
  if (!is.list(value) || (!inherits(value, "neo_context_store") && !is.null(attributes(value))))
    stop("Expected ordered context records: ", relative)
  buffer <- list()
  ordinal <- 0L
  flush <- function() {
    n <- min(1024L, length(buffer))
    saveRDS(buffer[seq_len(n)], file.path(directory, sprintf("%06d.rds", ordinal + 1L)), version = 3L)
    buffer <<- buffer[-seq_len(n)]
    ordinal <<- ordinal + 1L
  }
  ns$context_store_visit(value, function(rows) {
    buffer <<- c(buffer, rows)
    while (length(buffer) >= 1024L) flush()
  })
  if (length(buffer)) flush()
  list(whole = FALSE, length = as.double(ns$context_store_count(value)), attributes = NULL)
}

partition_source_hypotheses <- function(value, i, records, directory, field) {
  indexed <- inherits(value, "neo_source_hypothesis_store")
  size <- if (indexed) value$count else length(value)
  if (indexed) {
    name <- ns$source_hypothesis_file()
    if (sum(vapply(records, function(r) identical(r$path, name), TRUE)) != 1L)
      stop("Source hypothesis store is unregistered on side ", i)
    value <- ns$source_hypothesis_open(value, list(path = paths[[i]]))
  }
  buffer <- list()
  file <- 0L
  observed <- 0
  flush <- function(n) {
    file <<- file + 1L
    saveRDS(buffer[seq_len(n)], file.path(directory, sprintf("%05d-%06d.rds", field, file)),
      version = 3L)
    buffer <<- buffer[-seq_len(n)]
  }
  ns$source_hypothesis_visit(value, function(rows) {
    if (length(rows)) for (start in seq.int(1L, length(rows), by = 16L)) {
      end <- min(start + 15L, length(rows))
      buffer <<- c(buffer, rows[seq.int(start, end)])
      if (length(buffer) >= 16L) flush(16L)
    }
    observed <<- observed + length(rows)
    FALSE
  })
  if (length(buffer) || !file) flush(length(buffer))
  if (observed != size) stop("Source hypothesis count mismatch on side ", i)
  list(length = as.double(size), parts = file)
}

partition <- function(i, relative, directory, records, translation_equivalent) {
  dir.create(directory)
  if (relative == "peptide_candidates.rds")
    return(partition_peptide(i, relative, directory, records, translation_equivalent))
  if (relative %in% names(context_steps)) return(partition_context(i, relative, directory, records))
  {

    index <- readRDS(file.path(paths[[i]], "intermediate", relative))
    if (relative == "source_event_extension.rds" &&
        inherits(index, "neo_source_staged_checkpoint"))
      stop("Source staged checkpoint files are not registered")
    fields <- names(index)
    if (!is.list(index) || anyDuplicated(fields) ||
        (is.null(fields) && !is.null(attributes(index)))) {
      saveRDS(index, file.path(directory, "whole.rds"), version = 3L)
      return(list(whole = TRUE, length = length(index)))
    }
    if (is.null(fields)) {
      count <- length(index)
      for (start in seq_len(ceiling(count / 1024))) {
        first <- (start - 1L) * 1024L + 1L
        saveRDS(index[seq.int(first, min(first + 1023L, count))],
          file.path(directory, sprintf("%06d.rds", start)), version = 3L)
      }
      return(list(whole = FALSE, length = count, attributes = NULL))
    }
    get <- function(field) index[[field]]
    attrs <- attributes(index)
  }
  field_index <- lapply(seq_along(fields), function(j) {
    field <- get(fields[[j]])
    if (relative == "source_event_extension.rds" && fields[[j]] == "hypotheses")
      return(partition_source_hypotheses(field, i, records, directory, j))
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
compare_source_streamed <- function(scratch) {
  sections <- c("metadata", "hypotheses", "origins", "peptides", "candidates", "self")
  write_side <- function(i) {
    index <- readRDS(file.path(paths[[i]], "intermediate/source_event_extension.rds"))
    staged <- inherits(index, "neo_source_staged_checkpoint")
    if (staged) {
      project <- list(path = paths[[i]], inputs = manifest[[i]]$input_records,
        config = manifest[[i]]$config)
      checkpoint <- Filter(function(x) identical(x$step_id, "source_event_extension"),
        manifest[[i]]$checkpoints)[[1L]]
      store <- ns$source_read_stage(project, checkpoint, FALSE, return_staged = TRUE)
      metadata <- store$metadata
      field_names <- c(names(metadata), "origins", "peptides", "candidates", "self_matches")
    } else {
      field_names <- names(index)
      metadata <- index[setdiff(names(index), c("origins", "peptides", "candidates", "self_matches"))]
    }
    directory <- file.path(scratch, paste0("source-", i))
    dir.create(directory)
    files <- stats::setNames(file.path(directory, sections), sections)
    connections <- lapply(files, file, open = "wb")
    on.exit(for (con in connections) try(close(con), silent = TRUE), add = TRUE)
    emit <- function(section, value) serialize(value, connections[[section]], version = 3L)
    counts <- stats::setNames(rep(0, length(sections) + 1L), c(sections, "links"))
    hypotheses <- metadata$hypotheses
    metadata$hypotheses <- NULL
    emit("metadata", list(fields = field_names, metadata = metadata))
    counts[["metadata"]] <- length(field_names)
    if (inherits(hypotheses, "neo_source_hypothesis_store") && !staged) {
      records <- verify_stage(i, "source_event_extension")
      if (sum(vapply(records, function(x) identical(x$path, ns$source_hypothesis_file()), TRUE)) != 1L)
        stop("Source hypothesis store is unregistered on side ", i)
      hypotheses <- ns$source_hypothesis_open(hypotheses, list(path = paths[[i]]))
    }
    ns$source_hypothesis_visit(hypotheses, function(rows) {
      for (row in rows) emit("hypotheses", row)
      counts[["hypotheses"]] <<- counts[["hypotheses"]] + length(rows)
      FALSE
    })
    if (staged) {
      ns$source_record_visit(store$origins, function(origins, peptides, ordinal) {
        for (row in origins) emit("origins", row)
        for (row in peptides) emit("peptides", row)
        counts[["origins"]] <<- counts[["origins"]] + length(origins)
        counts[["peptides"]] <<- counts[["peptides"]] + length(peptides)
      })
    } else {
      for (row in index$origins) emit("origins", row)
      for (row in index$peptides) emit("peptides", row)
      counts[["origins"]] <- length(index$origins)
      counts[["peptides"]] <- length(index$peptides)
    }
    candidate <- function(row, visit) {
      ids <- row$origin_ids
      if (!is.list(ids) || !is.null(attributes(ids))) stop("Invalid Source Origin links")
      row$origin_ids <- list()
      emit("candidates", row)
      emit("candidates", as.double(row$n_origins))
      emitted <- 0
      visit(function(page) {
        if (!is.character(page) || anyNA(page)) stop("Invalid Source Origin link page")
        for (id in page) emit("candidates", id)
        emitted <<- emitted + length(page)
      })
      if (emitted != row$n_origins) stop("Source candidate link count mismatch")
      counts[["candidates"]] <<- counts[["candidates"]] + 1
      counts[["links"]] <<- counts[["links"]] + emitted
    }
    if (staged) ns$source_candidate_with(store$candidates, function(db) {
      ns$source_candidate_visit(db, function(rows, ordinals) for (j in seq_along(rows)) {
        row <- rows[[j]]; ordinal <- ordinals[[j]]
        candidate(row, function(visit) ns$source_candidate_visit_links(db, ordinal,
          row$n_origins, visit, candidate_id = row$candidate_id))
      })
    }) else for (row in index$candidates) {
      ids <- row$origin_ids
      candidate(row, function(visit) if (length(ids)) for (start in seq.int(1L, length(ids), by = 256L))
        visit(unlist(ids[seq.int(start, min(start + 255L, length(ids)))], use.names = FALSE)))
    }
    if (staged) ns$source_self_with(store$self, function(db) {
      query <- DBI::dbSendQuery(db, "SELECT seq, payload FROM self ORDER BY seq")
      on.exit(DBI::dbClearResult(query))
      repeat {
        page <- DBI::dbFetch(query, n = 256L)
        if (!nrow(page)) break
        for (j in seq_len(nrow(page))) {
          emit("self", page$seq[[j]])
          emit("self", unserialize(page$payload[[j]]))
        }
        counts[["self"]] <<- counts[["self"]] + nrow(page)
      }
    }) else for (key in names(index$self_matches)) {
      emit("self", key); emit("self", index$self_matches[[key]])
      counts[["self"]] <- counts[["self"]] + 1
    }
    for (con in connections) close(con)
    list(counts = counts, hashes = vapply(files, ns$external_sha, ""))
  }
  left <- write_side(1L)
  right <- write_side(2L)
  if (!identical(left$counts, right$counts)) stop("Different Source record or link counts")
  mismatch <- names(left$hashes)[left$hashes != right$hashes]
  if (length(mismatch)) stop("Different typed Source records: ", paste(mismatch, collapse = ", "))
  list(method = "ORDERED_SOURCE_SERIALIZED", records = left$counts[["metadata"]])
}

compare_rds <- function(relative, scratch, translation_equivalent) {
  physical <- file.path(paths, "intermediate", relative)
  step <- switch(relative, peptide_candidates.rds = "peptide_candidates",
    source_event_extension.rds = "source_event_extension", unname(context_steps[relative]))
  records <- if (!is.na(step)) lapply(1:2, verify_stage, step) else list(NULL, NULL)
  staged_records <- function(side) any(vapply(side, function(x)
    grepl("^intermediate/source-store-[A-Za-z0-9._-]+/inventory[.]rds$", x$path), TRUE))
  if (identical(relative, "source_event_extension.rds") && any(vapply(records, staged_records, TRUE)))
    return(compare_source_streamed(scratch))
  if (identical(records[[1L]], records[[2L]]) &&
      identical(ns$external_sha(physical[[1L]]), ns$external_sha(physical[[2L]])) &&
      !(relative == "peptide_candidates.rds" && translation_equivalent) &&
      !identical(relative, "source_event_extension.rds"))
    return(list(method = "CHECKSUM", records = NULL))
  dirs <- file.path(scratch, c("left", "right"))
  on.exit(unlink(dirs, recursive = TRUE))
  left <- partition(1L, relative, dirs[[1L]], records[[1L]], translation_equivalent)
  right <- partition(2L, relative, dirs[[2L]], records[[2L]], translation_equivalent)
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

event_artifact <- function() {
  representations <- c("event_import.json", "event_import.rds")
  present <- vapply(representations, verify, logical(2L))
  if (any(rowSums(present) != 1L) || !identical(present[1L, ], present[2L, ]))
    stop("Event import checkpoint missing, ambiguous or stored in different representations")
  representations[present[1L, ]]
}

input_evidence_scientific_metadata <- function(raw, fields) {
  physical <- if (identical(raw$storage_version, ns$evidence_paged_storage_version())) "candidate_paths"
  raw[setdiff(names(raw), c(fields, "run_id", "storage_version", "parts", physical))]
}

compare_input_evidence <- function() {
  projects <- lapply(seq_along(paths), function(i) list(path = paths[[i]], run_id = manifest[[i]]$run_id))
  left <- ns$input_evidence_open(projects[[1L]], manifest[[1L]])
  right <- ns$input_evidence_open(projects[[2L]], manifest[[2L]])
  if (is.null(left) || is.null(right)) {
    if (is.null(left) && is.null(right)) return(list(comparison = "ABSENT_ON_BOTH"))
    stop("Input evidence exists on one side only")
  }
  fields <- ns$evidence_fields()
  # The v2 candidate-path record is a physical storage inventory. Its
  # checksum is verified by input_evidence_open/accessor; compare the typed
  # Candidate/Origin paths below rather than treating that inventory as
  # scientific metadata.
  metadata <- function(raw) input_evidence_scientific_metadata(raw, fields)
  if (!identical(metadata(left), metadata(right))) stop("Different input evidence metadata")
  size <- function(raw, field) {
    if (ns$evidence_is_index(raw)) sum(vapply(raw$parts[[field]], `[[`, 0L, "rows"))
    else length(raw[[field]])
  }
  cross_check <- function(field) {
    count <- size(left, field)
    if (count != size(right, field)) stop("Different input evidence count: ", field)
    a <- ns$evidence_accessor(left, field)
    on.exit(a$close(), add = TRUE)
    b <- ns$evidence_accessor(right, field)
    on.exit(b$close(), add = TRUE)
    bind <- function(row, run_id) {
      if ("run_id" %in% names(row)) {
        if (!identical(row$run_id, run_id)) stop("Wrong row run identity: ", field)
        row$run_id <- "project-run"
      }
      row
    }
    for (i in seq_len(count))
      if (!identical(bind(a$at(i), projects[[1L]]$run_id), bind(b$at(i), projects[[2L]]$run_id)))
        stop("Different typed input evidence: ", field, " at ordinal ", i)
    count
  }
  list(comparison = "IDENTICAL", method = "ORDERED_EVIDENCE",
    records = as.list(stats::setNames(vapply(fields, cross_check, 0), fields)))
}

main <- function() {
  scratch <- tempfile("neo-checkpoint-compare-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE))
  translation_changed <- FALSE
  summary <- lapply(c(event_artifact(), "phase_resolution.json", "sequence_reconstruction.rds",
    "translation_resolution.rds", "peptide_candidates.rds", "source_bnd_import.rds",
    "source_event_extension.rds"), function(relative) {
    present <- verify(relative)
    if (!any(present)) return(list(file = relative, comparison = "ABSENT_ON_BOTH"))
    if (!all(present)) stop("Checkpoint exists on one side only: ", relative)
    if (endsWith(relative, ".json")) {
      records <- compare_events(relative)
      method <- "ORDERED_JSON"
    } else {
      result <- compare_rds(relative, scratch, translation_changed)
      records <- result$records
      method <- result$method
      if (relative == "translation_resolution.rds")
        translation_changed <<- method != "CHECKSUM"
    }
    list(file = relative, comparison = "IDENTICAL", method = method, top_level_records = records)
  })
  evidence <- compare_input_evidence()
  assessment <- checkpoint_completeness(summary, evidence, manifest)
  cat(jsonlite::toJSON(c(assessment, list(comparison_scope = "checkpoints_and_input_evidence",
    checkpoints = summary,
    input_evidence = evidence)), pretty = TRUE,
    auto_unbox = TRUE), "\n")
  if (!identical(assessment$science, "MATCH")) quit(save = "no", status = 2L)
}
if (sys.nframe() == 0L) main()
