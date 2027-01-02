peptide_stage_path <- function(project)
  file.path(project$path, "intermediate", "peptide_candidates.rds")

peptide_stage_output <- function(project) list(path = "intermediate/peptide_candidates.rds",
  checksum = list(algorithm = "sha256", scope = "file",
    value = digest::digest(file = peptide_stage_path(project), algo = "sha256", serialize = FALSE)))

peptide_reference_checksum <- function(project) {
  found <- Filter(function(x) x$logical_name == "reference.protein_fasta", project$resources)
  if (!length(found) || is.null(found[[1L]]$resolved_path) ||
      !file.exists(found[[1L]]$resolved_path)) return(NULL)
  list(algorithm = "sha256", value = digest::digest(file = found[[1L]]$resolved_path,
    algo = "sha256", serialize = FALSE))
}

peptide_stage_fingerprints <- function(project) {
  inputs <- list(translation_output = translation_stage_output(project))
  if (germline_stage_enabled(project)) inputs$germline_import <- germline_stage_output(project)
  if (length(peptide_fasta_inputs(project))) inputs$peptide_fasta <-
    sorted_records(identity_records(peptide_fasta_inputs(project)))
  config <- list(implementation = "peptide-candidate-v3-window-phase", policy = peptide_policy(project$config$peptides),
    contract = phase_window_contract()$peptide_version, phase_policy = peptide_phase_version(), hla = project$hla)
  # Older modes retain their existing fingerprints. A v4 request must not
  # silently reuse a previously completed v2/v3 physical checkpoint.
  if (identical(Sys.getenv("NEO_PEPTIDE_STORAGE", "auto"), "sqlite-v4"))
    config$storage_format <- "sqlite-v4"
  checkpoint_fingerprints(
  inputs = inputs,
  config = config,
  dependencies = list(reference = sorted_records(identity_records(project$resources)),
    self_proteome_content = peptide_reference_checksum(project)))
}

peptide_stage_run <- function(project, contexts, events, retain = TRUE) {
  # The complete T009 artifact checksum covers proteins, mapping and provenance.
  fp <- peptide_stage_fingerprints(project)
  cp <- Filter(function(x) x$step_id == "peptide_candidates", read_manifest(project$path)$checkpoints)
  if (length(cp) && cp[[1L]]$status == "COMPLETED" &&
      checkpoint_reusable(project, "peptide_candidates", fp))
    return(if (retain) peptide_read(project) else peptide_runtime_store(project))
  if (!length(cp)) checkpoint_update(project, "peptide_candidates", fingerprints = fp)
  checkpoint_update(project, "peptide_candidates", "RUNNING", fp)
  tryCatch({
    resources <- Filter(function(x) x$logical_name == "reference.protein_fasta", project$resources)
    resource <- if (length(resources)) resources[[1L]] else NULL
    if (!is.null(resource) && !identical(resource$integrity,
        integrity_record(resource$resolved_path, resource$integrity$mode, resource$integrity$declared)))
      stop("Reference proteome changed since project binding")
    # T009 already validated the bundle. Its bound catalog sequence and Sec
    # annotation establish the literal-U representation without a new GTF parse.
    profile <- context_peptide_profile(contexts)
    literal_u <- profile$has_sec && profile$literal_u
    mode <- Sys.getenv("NEO_PEPTIDE_STORAGE", "auto")
    if (!mode %in% c("auto", "sqlite", "sqlite-v3", "sqlite-v4", "legacy")) stop("Invalid NEO_PEPTIDE_STORAGE")
    sqlite <- mode %in% c("sqlite", "sqlite-v3", "sqlite-v4") || (mode == "auto" && (inherits(contexts, "neo_context_store") ||
      context_store_count(contexts) >= 1024L || profile$long_protein))
    budget <- wgs_memory_budget()
    if (sqlite) {
      outputs <- peptide_store_build(project, contexts, events, resource$resolved_path,
        identity_records(resources), if (literal_u) "LITERAL_U" else "UNDECLARED",
        germline_stage_read(project), list(translation_artifact = translation_stage_output(project),
          self_proteome_checksum = peptide_reference_checksum(project)), budget,
        linked_candidates = mode %in% c("sqlite-v3", "sqlite-v4"),
        group_lookup = identical(mode, "sqlite-v4"))
      checkpoint_update(project, "peptide_candidates", "COMPLETED", fp, output_records = outputs)
      return(if (retain) peptide_read(project) else peptide_runtime_store(project))
    }
    result <- peptide_construct(project, contexts, events, resource$resolved_path,
      identity_records(resources), if (literal_u) "LITERAL_U" else "UNDECLARED",
      germline_audit = germline_stage_read(project))
    result$translation_artifact <- translation_stage_output(project)
    result$self_proteome_checksum <- peptide_reference_checksum(project)
    outputs <- run_progress_stage(project, "peptide_serialize",
      peptide_write_parts(project, result, budget), detail = budget)
    checkpoint_update(project, "peptide_candidates", "COMPLETED", fp,
      output_records = outputs)
    result
  }, error = function(e) {
    checkpoint_update(project, "peptide_candidates", "FAILED", fp,
      error = list(code = runtime_error_code(e)))
    stop(e)
  })
}

peptide_write_parts <- function(project, value, budget = wgs_memory_budget()) {
  target <- peptide_stage_path(project)
  # Small runs retain the previous single-file format.
  if (length(value$origins) < 10000L) {
    event_atomic_rds(value, target)
    return(list(peptide_stage_output(project)))
  }
  prefix <- "intermediate/peptide-parts-v1"
  dir.create(file.path(project$path, prefix), showWarnings = FALSE)
  outputs <- list()
  fields <- lapply(seq_along(value), function(i) {
    field <- value[[i]]
    split <- is.list(field) && length(field) > budget$record_batch &&
      (is.null(attributes(field)) || identical(names(attributes(field)), "names"))
    starts <- if (split) seq.int(1L, length(field), by = budget$record_batch) else 1L
    ordinal <- 0L
    write_part <- function(start, end) {
      payload <- if (split) field[seq.int(start, end)] else field
      if (split && identical(names(value)[[i]], "peptides") && start < end &&
          !is.null(budget$byte_batch) && as.numeric(utils::object.size(payload)) > budget$byte_batch) {
        mid <- start + (end - start) %/% 2L
        return(c(write_part(start, mid), write_part(mid + 1L, end)))
      }
      ordinal <<- ordinal + 1L
      relative <- sprintf("%s/%04d-%06d.rds", prefix, i, ordinal)
      event_atomic_rds(payload, file.path(project$path, relative))
      record <- event_checkpoint_record(project, relative)
      outputs[[length(outputs) + 1L]] <<- record
      relative
    }
    parts <- lapply(starts, function(start) write_part(start,
      min(length(field), start + budget$record_batch - 1L)))
    list(name = names(value)[[i]], split = split, length = length(field), parts = unlist(parts))
  })
  event_atomic_rds(structure(list(fields = fields, records = outputs, policy = budget),
    class = "neo_peptide_parts_v1"), target)
  c(list(peptide_stage_output(project)), outputs)
}

peptide_read <- function(project, fields = NULL, manifest = read_manifest(project$path)) {
  checkpoint <- Filter(function(x) identical(x$step_id, "peptide_candidates"), manifest$checkpoints)
  if (length(checkpoint) != 1L || checkpoint[[1L]]$status != "COMPLETED")
    stop("Peptide candidate checkpoint integrity failure")
  peptide_read_artifact(project$path, file.path("intermediate", "peptide_candidates.rds"),
    checkpoint[[1L]]$output_records, fields)
}

peptide_runtime_store <- function(project, manifest = read_manifest(project$path), fields = NULL) {
  checkpoint <- Filter(function(x) identical(x$step_id, "peptide_candidates"), manifest$checkpoints)
  if (length(checkpoint) != 1L || checkpoint[[1L]]$status != "COMPLETED")
    stop("Peptide candidate checkpoint integrity failure")
  records <- checkpoint[[1L]]$output_records
  relative <- "intermediate/peptide_candidates.rds"
  store <- peptide_open_artifact(project$path, relative, records)
  if (inherits(store, "neo_peptide_store")) store else
    peptide_read_artifact(project$path, relative, records, fields, opened = store)
}

peptide_open_artifact <- function(root, relative, records) {
  index <- external_value_index(vapply(records, `[[`, "", "path"), records)
  checked <- function(path) {
    record <- index[[path]]
    if (is.null(record)) stop("Unregistered peptide artifact: ", path)
    verify_checkpoint_outputs(list(output_records = list(record)), root)
    readRDS(file.path(root, path))
  }
  value <- checked(relative)
  if (inherits(value, "neo_peptide_sqlite_v2") || inherits(value, "neo_peptide_sqlite_v3")) {
    if (length(records) != 2L || !identical(value$record, records[[2L]]) ||
        !grepl("^intermediate/peptide-store-[a-zA-Z0-9]+[.]sqlite$", value$record$path) ||
        length(value$batch) != 1L || !is.numeric(value$batch) || !is.finite(value$batch) ||
        value$batch < 1L || value$batch > 256L || value$batch != floor(value$batch) ||
        !identical(names(value$counts), c("statuses", "peptides", "origins",
          "candidates", "self_matches", "predictor_inputs")) ||
        anyNA(value$counts) || any(value$counts < 0 | !is.finite(value$counts)))
      stop("Invalid SQLite peptide inventory")
    verify_checkpoint_outputs(list(output_records = list(value$record)), root)
    return(structure(list(index = value, path = file.path(root, value$record$path)),
      class = "neo_peptide_store"))
  }
  if (!inherits(value, "neo_peptide_parts_v1"))
    return(list(legacy = value))
  keys <- vapply(value$fields, `[[`, "", "name")
  parts <- unlist(lapply(value$fields, `[[`, "parts"), use.names = FALSE)
  if (!identical(value$records, records[-1L]) || anyDuplicated(keys) || anyDuplicated(parts) ||
      !identical(parts, setdiff(vapply(records, `[[`, "", "path"), relative)) ||
      any(!grepl("^intermediate/peptide-parts-v1/[0-9]{4}-[0-9]{6}[.]rds$", parts)))
    stop("Invalid peptide parts inventory")
  list(fields = stats::setNames(value$fields, keys), read_part = checked)
}

peptide_read_artifact <- function(root, relative, records, fields = NULL,
                                  opened = peptide_open_artifact(root, relative, records)) {
  store <- opened
  if (inherits(store, "neo_peptide_store")) return(peptide_store_read(store, fields))
  if (is.null(store$fields))
    return(if (is.null(fields)) store$legacy else store$legacy[fields])
  keys <- names(store$fields)
  wanted <- if (is.null(fields)) seq_along(keys) else match(fields, keys)
  if (anyNA(wanted)) stop("Unknown peptide field")
  lapply(store$fields[wanted], function(field) {
    parts <- lapply(field$parts, store$read_part)
    if (!length(parts) || (!isTRUE(field$split) && length(parts) != 1L) ||
        sum(lengths(parts)) != field$length) stop("Invalid peptide part length")
    if (isTRUE(field$split)) do.call(c, parts) else parts[[1L]]
  })
}
