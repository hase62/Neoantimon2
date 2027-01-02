# Independent interoperability envelopes; never part of biological identity.
external_version <- function() "1.0.0"
external_plain <- function(x) {
  if (as.numeric(utils::object.size(x)) > 64 * 1024^2) return(json_plain_chunks(x))
  jsonlite::fromJSON(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", digits = NA),
    simplifyVector = FALSE)
}
external_sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
external_error <- function(code, message) {
  e <- simpleError(paste0(code, ": ", message))
  attr(e, "neo_error_code") <- code
  stop(e)
}
external_sort <- function(rows, field) {
  if (!length(rows)) return(list())
  rows[order(vapply(rows, `[[`, "", field), method = "radix")]
}
external_fields <- function(rows, required) sort(unique(c(required,
  unlist(lapply(rows, names), use.names = FALSE))), method = "radix")
external_measure <- function(project, stage, code, detail = list()) {
  path <- getOption("Neoantimon2.report_progress")
  if (is.null(path)) path <- run_progress_path(project)
  run_progress_stage(NULL, stage, code, path = path, detail = detail)
}

# Batch nested cells with the same jsonlite encoder used for a single cell.
# Bound each encoded string by the array slice or the one indivisible cell.
external_tsv_json <- function(values) {
  if (length(values) == 1L)
    return(as.character(jsonlite::toJSON(values[[1L]], auto_unbox = TRUE, null = "null", digits = NA)))
  if (length(values) > 256L || as.numeric(utils::object.size(values)) > 8 * 1024^2) {
    mid <- length(values) %/% 2L
    return(c(external_tsv_json(values[seq_len(mid)]),
      external_tsv_json(values[seq.int(mid + 1L, length(values))])))
  }
  text <- jsonlite::toJSON(unname(values), auto_unbox = TRUE, null = "null", digits = NA)
  .Call(neo_json_array_cells, text, length(values))
}

external_tsv_flat <- function(rows, fields) {
  columns <- lapply(fields, function(field) {
    values <- lapply(rows, `[[`, field)
    sizes <- lengths(values)
    nested <- sizes > 0L & (sizes != 1L | vapply(values, is.list, TRUE))
    simple <- sizes == 1L & !nested
    out <- rep(NA_character_, length(values))
    out[simple] <- vapply(values[simple], as.character, "")
    if (any(nested)) out[nested] <- external_tsv_json(values[nested])
    out
  })
  names(columns) <- fields
  as.data.frame(columns, check.names = FALSE, stringsAsFactors = FALSE)
}

external_write_tsv <- function(rows, fields, path, project = NULL, project_batch = identity) {
  size <- 4096L
  external_write_tsv_visit(function(visit) {
    if (length(rows)) for (start in seq.int(1L, length(rows), by = size))
      visit(rows[seq.int(start, min(length(rows), start + size - 1L))])
  }, fields, path, project, project_batch)
}

external_write_tsv_visit <- function(produce, fields, path, project = NULL, project_batch = identity) {
  written <- 0
  output <- file(path, "wt")
  on.exit(close(output), add = TRUE)
  write <- function(batch) {
    first <- written == 0
    written <<- written + length(batch)
    detail <- list(table = basename(path), rows = length(batch), row_end = written)
    flat <- external_measure(project, "export_tsv_encode", external_tsv_flat(project_batch(batch), fields), detail)
    external_measure(project, "export_tsv_write",
      utils::write.table(flat, output, sep = "\t", row.names = FALSE,
        col.names = first, quote = TRUE, qmethod = "double", na = ""), detail)
  }
  produce(write)
  if (!written) write(list())
}

external_origin_write_plan <- function(view, threshold) {
  fields <- c("origin_id", "sample_id", "peptide_sequence")
  small <- list()
  bytes <- 0
  with_merged_runtime_origins(view, function(get, visit) visit(function(rows) {
    fields <<- external_fields(rows, fields)
    if (!is.null(small)) {
      bytes <<- bytes + external_array_payload_bytes(rows)
      small <<- if (bytes > threshold && length(view$ids) > 16L) NULL else c(small, rows)
    }
  }))
  list(fields = fields, rows = small)
}

external_export_files <- function() c("peptides.tsv", "pmhc_queries.tsv", "candidates.tsv",
  "origins.tsv", "events.tsv", "source_events.tsv", "long_read_events.tsv", "query_coverage.tsv",
  "candidate_origin_links.tsv", "annotations.json")

external_completed <- function(project, snapshot = read_runtime_snapshot(project)) {
  if (!inherits(project, "neo_project") || is.null(project$path))
    external_error("INCOMPLETE_RUN", "Require an initialized neo_project")
  check_run_location(project$path, project$config)
  for (name in c("results", "cache")) if (!within_path(resolve_path(file.path(project$path, name)),
      resolve_path(project$path))) external_error("UNSAFE_PATH", "Derived artifact namespace escapes run")
  if (read_manifest(project$path)$status != "COMPLETED")
    external_error("INCOMPLETE_RUN", "External operations require a completed run")
  snapshot
}

external_normalize_added_rows <- function(rows, snapshot_rows, id) {
  if (!length(snapshot_rows)) return(external_plain(rows))
  added <- !vapply(rows, `[[`, "", id) %in% vapply(snapshot_rows, `[[`, "", id)
  if (any(added)) rows[added] <- external_plain(rows[added])
  rows
}

# Core peptide records mostly contain plain strings, coordinates and flags.
# The native pass returns the same parsed lists as a JSON round trip for
# these types. Use the existing bounded JSON path for any other record.
external_plain_peptides <- function(rows) {
  if (!is.list(rows) || !is.null(attributes(rows))) return(external_plain(rows))
  result <- .Call(neo_json_plain_records, rows)
  fallback <- vapply(result, function(x) identical(x, NA), TRUE)
  if (any(fallback)) result[fallback] <- external_plain(rows[fallback])
  result
}

external_array_payload_bytes <- function(rows)
  as.numeric(utils::object.size(rows) - utils::object.size(vector("list", length(rows))))

# Size added by a streamed list to the original envelope, whose empty list
# already accounts for its header. Skip the slot estimate above the threshold.
external_record_charge <- function(payload, count)
  if (payload > 64 * 1024^2) payload else
    payload + as.numeric(utils::object.size(vector("list", count))) - as.numeric(utils::object.size(list()))

# The split artifact and every consumed part are bound by the checkpoint.
# Prove the legacy large-envelope threshold with a subset before electing to
# stream. Small artifacts retain jsonlite's exact small-envelope formatting.
external_peptide_fragment <- function(project) {
  relative <- "intermediate/peptide_candidates.rds"
  intermediate <- file.path(project$path, "intermediate")
  if (!file.exists(file.path(project$path, relative)) ||
      (!dir.exists(file.path(intermediate, "peptide-parts-v1")) &&
       !length(list.files(intermediate, pattern = "^peptide-store-.*[.]sqlite$")))) return(NULL)
  checkpoint <- Filter(function(cp) identical(cp$step_id, "peptide_candidates"),
    read_manifest(project$path)$checkpoints)
  if (length(checkpoint) != 1L || checkpoint[[1L]]$status != "COMPLETED")
    stop("Peptide candidate checkpoint integrity failure")
  store <- peptide_open_artifact(project$path, relative, checkpoint[[1L]]$output_records)
  if (inherits(store, "neo_peptide_store")) {
    count <- store$index$counts[["peptides"]]
    if (count <= 16L) return(NULL)
    size <- 0
    peptide_store_visit(store, "peptides", function(rows) {
      size <<- size + external_array_payload_bytes(external_plain_peptides(rows))
      size > 64 * 1024^2
    })
    if (size <= 64 * 1024^2) return(NULL)
    return(function(emit, encode, leaf_bytes) json_write_array_batches(function(accept) {
      observed <- peptide_store_visit(store, "peptides", function(rows) {
        accept(external_plain_peptides(rows))
        FALSE
      })
      if (!identical(as.double(observed), count)) stop("Invalid SQLite peptide part sequence")
    }, emit, encode, leaf_bytes))
  }
  field <- store$fields$peptides
  if (!isTRUE(field$split) || field$length <= 16L) return(NULL)
  read_part <- function(path) external_measure(project, "export_peptide_part_read", store$read_part(path))
  normalize <- function(rows) external_measure(project, "export_peptide_normalize",
    external_plain_peptides(rows), list(records = length(rows)))
  batches <- function(accept, paths = field$parts) {
    count <- 0L
    for (path in paths) {
      part <- read_part(path)
      if (!is.list(part) || !is.null(attributes(part))) return(FALSE)
      if (!length(part)) stop("Invalid empty peptide part")
      for (start in seq.int(1L, length(part), by = 512L)) {
        rows <- part[seq.int(start, min(start + 511L, length(part)))]
        if (isTRUE(accept(normalize(rows)))) return(TRUE)
      }
      count <- count + length(part)
    }
    if (count != field$length) stop("Invalid peptide part length")
    FALSE
  }
  size <- 0
  large <- external_measure(project, "export_peptide_stream_plan", batches(function(rows) {
    size <<- size + external_array_payload_bytes(rows)
    size > 64 * 1024^2
  }))
  if (!large) return(NULL)
  function(emit, encode, leaf_bytes) json_write_array_batches(function(accept) {
    done <- 0L
    batches(function(rows) {
      accept(rows)
      done <<- done + length(rows)
      FALSE
    })
    if (done != field$length) stop("Invalid peptide part sequence")
  }, emit, encode, leaf_bytes)
}

external_candidate_fragment <- function(candidates, project_batch) {
  if (length(candidates) <= 16L) return(NULL)
  visit <- function(accept) {
    for (start in seq.int(1L, length(candidates), by = 512L)) {
      end <- min(start + 511L, length(candidates))
      if (isTRUE(accept(project_batch(candidates[seq.int(start, end)])))) return(TRUE)
    }
    FALSE
  }
  size <- 0
  large <- visit(function(rows) {
    size <<- size + external_array_payload_bytes(rows)
    size > 8 * 1024^2
  })
  if (!large) return(NULL)
  function(emit, encode, leaf_bytes) json_write_array_batches(visit, emit, encode, leaf_bytes)
}

external_snapshot_graph <- function(project, snapshot, source, lr, priority, peptide,
                                    report_extensions = FALSE) {
  source_store <- attr(source, "neo_source_origin_store")
  if (!is.null(source_store)) {
    if (!report_extensions || !inherits(snapshot$peptide_origins, "neo_peptide_store"))
      stop("Indexed Source Origins require an indexed report graph")
    attr(source, "neo_source_origin_store") <- NULL
  }
  core <- if (is.null(priority)) snapshot$neoantigen_results else priority$rows
  extended <- !is.null(source) || !is.null(lr)
  annotations <- list(core_peptides = peptide, source = source, long_read = lr)
  if (report_extensions) {
    if (!is.null(source)) annotations$source <- source[c("canonical_events", "observations",
      "hypotheses", "peptides")]
    if (!is.null(lr)) annotations$long_read <- lr[c("events", "observations", "peptides")]
  }
  indexed <- inherits(snapshot$peptide_origins, "neo_peptide_store")
  added_origins <- c(source$origins, lr$origins)
  origins <- if (!indexed) c(snapshot$peptide_origins, added_origins)
  view <- if (indexed) external_measure(project, "export_origin_index",
    merged_runtime_origins(snapshot$peptide_origins, added_origins, source_store))
  candidate_store <- inherits(core, "neo_peptide_store")
  added_candidates <- c(source$candidates, lr$candidates)
  graph <- external_measure(project, "export_graph_links", external_merge_graph(
    if (candidate_store) list() else c(core, added_candidates), origins,
    snapshot$events, annotations, normalize = FALSE, origin_ids = view$ids,
    materialize_links = !indexed || (report_extensions && !candidate_store)))
  if (indexed) {
    graph$origin_view <- view
    if (report_extensions) graph$origins <- report_origin_projection(view)
  }

  # Merge and check conflicts with the original records first. The winning
  # snapshot row comes first for shared IDs. Normalize only rows that came
  # from RDS and the annotations payload, leaving validated JSON rows intact.
  parsed_candidates <- if (is.null(priority)) core else list()
  if (candidate_store) {
    graph$candidate_pages <- external_merged_candidate_pages(core, added_candidates,
      include_core = report_extensions)
    if (report_extensions) {
      fields <- c("candidate_id", "sample_id", "peptide_sequence", "mhc_key",
        "hla_class", "analysis_context", "origin_ids", "final_grade")
      pages <- list()
      graph$candidate_pages(function(rows, core_rows) {
        pages[[length(pages) + 1L]] <<- lapply(rows, function(row)
          row[intersect(fields, names(row))])
      })
      graph$candidates <- unlist(pages, recursive = FALSE)
      if (!length(graph$candidates)) graph$candidates <- list()
    }
  } else if (!is.null(priority) || length(added_candidates))
    graph <- external_measure(project, "export_added_candidates_normalize", {
      graph$candidates <- external_normalize_added_rows(graph$candidates, parsed_candidates, "candidate_id")
      if (!indexed || report_extensions)
        graph$links <- external_normalize_added_rows(graph$links, parsed_candidates, "candidate_id")
      graph
    })
  if (!indexed && length(added_origins))
    graph$origins <- external_measure(project, "export_added_origins_normalize",
      external_normalize_added_rows(graph$origins, snapshot$peptide_origins, "origin_id"))
  if (!is.null(peptide))
    graph$annotations["core_peptides"] <- list(external_measure(project, "export_peptide_normalize",
      external_plain_peptides(peptide), list(records = length(peptide))))
  if (extended) {
    hypothesis_store <- annotations$source$hypotheses
    streamed <- inherits(hypothesis_store, "neo_source_hypothesis_store")
    if (streamed) annotations$source["hypotheses"] <- list(list())
    peptide_view <- annotations$source$peptides
    streamed_peptides <- inherits(peptide_view, "neo_source_peptide_view")
    if (streamed_peptides) annotations$source["peptides"] <- list(list())
    graph$annotations[c("source", "long_read")] <- external_measure(project,
      "export_extension_annotations_normalize", external_plain(annotations[c("source", "long_read")]))
    if (streamed) graph$annotations$source$hypotheses <- hypothesis_store
    if (streamed_peptides) graph$annotations$source$peptides <- peptide_view
  }
  graph
}

external_graph <- function(project, snapshot = read_runtime_snapshot(project),
                           raw = external_measure(project, "export_input_evidence_read",
                             input_evidence_open(project)), include_core_peptides = TRUE,
                           report_extensions = FALSE, source = source_read(project),
                           display = TRUE) {
  snapshot <- external_completed(project, snapshot)
  if (longitudinal_aggregate(project)) {
    graphs <- longitudinal_sample_graphs(project, longitudinal_settings(project))
    parts <- lapply(graphs, function(g) {
      x <- external_graph(g$project)
      x$candidates <- Filter(function(c) c$sample_id == g$sample_id, x$candidates)
      x$origins <- Filter(function(o) o$sample_id == g$sample_id, x$origins)
      x$events <- Filter(function(e) e$sample_id == g$sample_id, x$events)
      x
    })
    candidates <- unlist(lapply(parts, `[[`, "candidates"), recursive = FALSE)
    origins <- unlist(lapply(parts, `[[`, "origins"), recursive = FALSE)
    events <- unlist(lapply(parts, `[[`, "events"), recursive = FALSE)
    annotations <- list(sample_graphs = parts)
    graph <- external_measure(project, "export_graph_links",
      external_merge_graph(candidates, origins, events, annotations, normalize = FALSE))
    graph <- external_measure(project, "export_graph_normalize", external_plain(graph))
  } else {
    parts <- external_measure(project, "export_extension_read",
      list(source = source, long_read = long_read_read(project),
        priority = somatic_priority_original_read(project, snapshot)))
    peptide <- if (include_core_peptides && file.exists(peptide_stage_path(project)))
      external_measure(project, "export_peptide_read", peptide_read(project, "peptides")$peptides) else NULL
    graph <- external_snapshot_graph(project, snapshot, parts$source, parts$long_read,
      parts$priority, peptide, report_extensions = report_extensions)
  }
  if (display && (is.null(graph$origin_view) || report_extensions)) graph$candidates <-
    external_measure(project, "export_display_evidence",
      input_display_rows(project, graph$candidates, graph$origins, raw))
  graph
}

external_merge_candidate <- function(group) {
  first <- group[[1L]]
  for (row in group[-1L]) for (field in c("sample_id", "peptide_sequence", "mhc_key", "hla_class"))
    if (!identical(row[[field]], first[[field]]))
      external_error("ANNOTATION_CONFLICT", paste(first$candidate_id, field))
  first$origin_ids <- as.list(sort(unique(as.character(unlist(lapply(group,
    `[[`, "origin_ids")))), method = "radix"))
  first$n_origins <- length(first$origin_ids)
  first
}

external_merge_graph <- function(candidates, origins, events = list(), annotations = list(),
                                 normalize = TRUE, origin_ids = NULL, materialize_links = TRUE) {
  # An ID shared by extensions denotes the same candidate with more origins.
  ids <- vapply(candidates, `[[`, "", "candidate_id")
  candidate_index <- external_group_index(ids)
  merged <- lapply(sort(unique(ids), method = "radix"), function(id)
    external_merge_candidate(candidates[external_index_get(candidate_index, id)]))
  if (is.null(origin_ids)) {
    oids <- vapply(origins, `[[`, "", "origin_id")
    origin_index <- external_group_index(oids)
    for (id in unique(oids[duplicated(oids)])) {
      group <- origins[external_index_get(origin_index, id)]
      if (length(unique(vapply(group, function(o) infra_hash(external_plain(o)), ""))) != 1L)
        external_error("ANNOTATION_CONFLICT", paste("Origin", id))
    }
    origins <- external_sort(origins[!duplicated(oids)], "origin_id")
  } else {
    if (materialize_links) origin_index <- external_value_index(origin_ids, rep(list(TRUE), length(origin_ids)))
    origins <- list()
  }
  links <- if (materialize_links) unlist(lapply(merged, function(c) lapply(c$origin_ids, function(id) {
    if (!exists(id, envir = origin_index, inherits = FALSE))
      external_error("MISSING_ORIGIN", paste(c$candidate_id, id))
    list(candidate_id = c$candidate_id, origin_id = id, sample_id = c$sample_id)
  })), recursive = FALSE)
  graph <- list(candidates = merged, origins = origins, links = links,
    events = if (inherits(events, "neo_export_event_store")) events else
      external_sort(events, "event_id"), annotations = annotations)
  if (normalize) external_plain(graph) else graph
}

external_candidate_link_pages <- function(candidates, origin_ids = NULL) {
  index <- if (!is.null(origin_ids))
    external_value_index(origin_ids, rep(list(TRUE), length(origin_ids)))
  consume <- if (is.function(candidates)) candidates else function(visit) visit(candidates)
  function(visit) {
    page <- vector("list", 4096L)
    n <- 0L
    consume(function(rows) {
      for (candidate in rows) for (id in candidate$origin_ids) {
        if (!is.null(index) && !exists(id, envir = index, inherits = FALSE))
          external_error("MISSING_ORIGIN", paste(candidate$candidate_id, id))
        n <<- n + 1L
        page[[n]] <<- list(candidate_id = candidate$candidate_id, origin_id = id,
          sample_id = candidate$sample_id)
        if (n == length(page)) {
          visit(page)
          n <<- 0L
        }
      }
    })
    if (n) visit(page[seq_len(n)])
    invisible(NULL)
  }
}

external_records <- function(root, files) lapply(files, function(f)
  list(file = f, sha256 = external_sha(file.path(root, f))))

external_annotation_records <- function(graph, family, table) {
  rows <- graph$annotations[[family]][[table]]
  for (part in graph$annotations$sample_graphs)
    rows <- c(rows, external_annotation_records(part, family, table))
  # Distinct canonical IDs imply distinct full records. Rows with a repeated
  # or missing ID still follow the original full-record deduplication rule.
  id <- if (family == "source") "source_event_id" else "long_read_source_event_id"
  keys <- vapply(rows, function(row) if (is.null(row[[id]])) "" else row[[id]], "")
  possible <- which(!nzchar(keys) | duplicated(keys) | duplicated(keys, fromLast = TRUE))
  keep <- rep(TRUE, length(rows))
  keep[possible] <- !duplicated(vapply(rows[possible], function(r) infra_hash(external_plain(r)), ""))
  rows <- rows[keep]
  rows
}

external_verify_files <- function(root, records) {
  files <- vapply(records, `[[`, "", "file")
  if (anyDuplicated(files)) external_error("INTEGRITY_FAILURE", "Duplicate artifact names")
  for (r in records) {
    # Only flat, explicitly named artifacts can be referenced by an envelope.
    if (!grepl("^[A-Za-z0-9_.-]+$", r$file) || r$file %in% c(".", ".."))
      external_error("UNSAFE_PATH", "Invalid artifact name")
    path <- resolve_path(file.path(root, r$file))
    if (!within_path(path, resolve_path(root)) || !file.exists(path) || dir.exists(path) ||
        !identical(external_sha(path), r$sha256))
      external_error("INTEGRITY_FAILURE", paste("Artifact", r$file))
  }
  invisible(TRUE)
}

external_bundle_metadata <- function(project, root) {
  meta <- jsonlite::read_json(file.path(root, "manifest.json"))
  if (!identical(meta$schema_version, external_version()) ||
      !identical(meta$run_id, project$run_id) ||
      !identical(meta$analysis_id, project$analysis_id) ||
      !identical(meta$source_manifest_sha256, external_sha(manifest_file(project$path))))
    external_error("BUNDLE_MISMATCH", "Export source/version mismatch")
  identity <- meta; identity$bundle_id <- NULL
  if (!identical(meta$bundle_id, infra_hash(identity)))
    external_error("INTEGRITY_FAILURE", "Bundle envelope mismatch")
  if (!identical(vapply(meta$files, `[[`, "", "file"), external_export_files()))
    external_error("INTEGRITY_FAILURE", "Incomplete export file inventory")
  external_verify_files(root, meta$files)
  meta
}

external_bundle_read <- function(project, root) {
  external_completed(project)
  meta <- external_bundle_metadata(project, root)
  graph <- jsonlite::read_json(file.path(root, "annotations.json"))
  list(path = resolve_path(root), manifest = meta, graph = graph)
}

neo_export_bundle <- function(project, dir = NULL) {
  export_bundle(project, dir)
}

export_bundle <- function(project, dir = NULL, snapshot = read_runtime_snapshot(project),
                          return_graph = TRUE) {
  if (is.null(dir)) dir <- file.path(project$path, "results", "export_bundle")
  dir <- resolve_path(dir)
  # Export may be copied outside runs, but never overwrite or overlap originals.
  forbidden <- c(file.path(project$path, "intermediate"), file.path(project$path, "manifest"),
    project$config$paths$repository, vapply(project$inputs, `[[`, "", "resolved_path"),
    vapply(Filter(function(r) !is.null(r$resolved_path), project$resources), `[[`, "", "resolved_path"))
  if (any(vapply(forbidden, function(p) within_path(dir, resolve_path(p)) ||
      within_path(resolve_path(p), dir), TRUE))) external_error("UNSAFE_PATH", "Export overlaps source inputs")
  if (file.exists(file.path(dir, "manifest.json"))) {
    meta <- external_measure(project, "export_existing_verify", external_bundle_metadata(project, dir))
    if (!return_graph) return(invisible(meta))
    graph <- external_graph(project, snapshot)
    saved <- jsonlite::read_json(file.path(dir, "annotations.json"))
    if (!identical(saved, graph) && !identical(infra_hash(saved), infra_hash(graph)))
      external_error("BUNDLE_MISMATCH", "Persisted annotation graph changed")
    return(structure(list(path = dir, manifest = meta, graph = saved), class = "neo_export_bundle"))
  }
  if (file.exists(dir)) external_error("EXPORT_EXISTS", "Refusing an existing incomplete export target")
  peptide_fragment <- if (!return_graph && !longitudinal_aggregate(project)) external_peptide_fragment(project)
  candidate_fragment <- NULL
  project_candidates <- identity
  source <- source_read(project, materialize_hypotheses = return_graph)
  if (is.null(peptide_fragment) && !inherits(snapshot$peptide_origins, "neo_peptide_store")) {
    graph <- external_graph(project, snapshot, source = source)
  } else {
    raw <- external_measure(project, "export_input_evidence_read", input_evidence_open(project))
    graph <- external_graph(project, snapshot, raw = NULL, include_core_peptides = is.null(peptide_fragment),
      source = source)
    if (!is.null(raw)) {
      evidence <- input_display_reader(raw)
      on.exit(evidence$close(), add = TRUE)
      view <- graph$origin_view
      project_display <- if (is.null(view)) input_display_projector(graph$origins, evidence$get) else
        function(rows) with_merged_runtime_origins(view, function(get, visit)
          input_display_indexed_batches(rows, function(ids) get(ids, c("origin_id", "source_event_ids")), evidence$get))
      project_candidates <- function(rows) external_measure(project, "export_display_evidence_batch",
        project_display(rows), list(records = length(rows)))
      if (is.null(graph$candidate_pages) && !is.null(peptide_fragment))
        candidate_fragment <- external_candidate_fragment(graph$candidates, project_candidates)
      if (is.null(graph$candidate_pages) && is.null(candidate_fragment)) {
        graph$candidates <- project_candidates(graph$candidates)
        project_candidates <- identity
      }
    }
  }
  source_plan <- source_hypothesis_export(graph$annotations$source$hypotheses)
  if (!is.null(source_plan)) graph$annotations$source["hypotheses"] <- list(source_plan$rows)
  source_charge <- if (is.null(source_plan)) 0 else source_plan$charge
  dir.create(dirname(dir), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".export-", tmpdir = dirname(dir))
  if (!dir.create(tmp)) stop("Could not create export staging directory")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  write_tsv <- function(rows, fields, name, project_batch = identity)
    external_write_tsv(rows, fields, file.path(tmp, name), project, project_batch)
  candidate_pages <- graph$candidate_pages
  graph$candidate_pages <- NULL
  candidate_charge <- 0
  if (is.null(candidate_pages)) {
    query <- external_measure(project, "export_query_inventory", {
      sequences <- sort(unique(vapply(graph$candidates, `[[`, "", "peptide_sequence")), method = "radix")
      presenters <- vapply(graph$candidates, `[[`, "", "mhc_key")
      unique_presenters <- unique(presenters)
      ready <- vapply(unique_presenters, external_query_eligible, TRUE)
      eligible <- ready[match(presenters, unique_presenters)]
      query_status <- Map(function(c, ok)
        list(candidate_id = c$candidate_id, pmhc_query_status = if (ok) "ELIGIBLE" else "UNSUPPORTED_PRESENTER"),
        graph$candidates, eligible)
      queries <- lapply(graph$candidates[eligible], function(c) c[external_query_fields()])
      keys <- vapply(queries, function(q) paste(q$peptide_sequence, q$mhc_key, sep = "\037"), "")
      first <- !duplicated(keys)
      list(peptides = lapply(sequences, function(s) list(peptide_sequence = s)),
        queries = queries[first][order(keys[first], method = "radix")], status = query_status,
        unsupported = sum(!eligible))
    })
    write_tsv(query$peptides, "peptide_sequence", "peptides.tsv")
    write_tsv(query$queries, external_query_fields(), "pmhc_queries.tsv")
  } else {
    query <- external_measure(project, "export_indexed_candidate_inventory",
      external_indexed_candidate_plan(candidate_pages, project_candidates, tmp, project, peptide_fragment))
    graph["candidates"] <- list(if (is.null(query$rows)) list() else query$rows)
    candidate_fragment <- query$fragment
    if (is.null(query$rows)) candidate_charge <- query$charge
  }
  origin_view <- graph$origin_view
  graph$origin_view <- NULL
  event_store <- graph$events
  event_charge <- 0
  if (inherits(event_store, "neo_export_event_store")) {
    graph$events <- list()
    event_charge <- event_store$charge()
  } else event_store <- NULL
  origin_fragment <- event_fragment <- NULL
  for (table in c("candidates", "origins", "events")) {
    if (table == "candidates" && !is.null(candidate_pages)) next
    if (table == "events" && !is.null(event_store)) {
      plan <- external_write_indexed_events(event_store, file.path(tmp, "events.tsv"), project)
      graph["events"] <- list(if (is.null(plan$rows)) list() else plan$rows)
      event_fragment <- plan$fragment
      if (!is.null(plan$rows)) event_charge <- 0
      next
    }
    if (table == "origins" && !is.null(origin_view)) {
      threshold <- if (!is.null(peptide_fragment) || as.numeric(utils::object.size(graph)) + candidate_charge + event_charge +
          source_charge > 64 * 1024^2)
        8 * 1024^2 else 64 * 1024^2
      plan <- external_origin_write_plan(origin_view, threshold)
      if (is.null(plan$rows)) {
        visit_origins <- function(consume) with_merged_runtime_origins(origin_view, function(get, visit) visit(consume))
        external_write_tsv_visit(visit_origins, plan$fields, file.path(tmp, "origins.tsv"), project)
        origin_fragment <- function(emit, encode, leaf_bytes)
          json_write_array_batches(visit_origins, emit, encode, leaf_bytes)
      } else {
        graph$origins <- plan$rows
        write_tsv(plan$rows, plan$fields, "origins.tsv")
      }
      next
    }
    required <- switch(table, candidates = c("candidate_id", "sample_id", "peptide_sequence",
      "mhc_key", "hla_class", "origin_ids"), origins = c("origin_id", "sample_id", "peptide_sequence"),
      events = c("event_id", "sample_id"))
    streamed <- table == "candidates" && !is.null(candidate_fragment)
    if (streamed) required <- c(required, "tumor_vaf", "dna_vaf_display")
    write_tsv(graph[[table]], external_fields(graph[[table]], required), paste0(table, ".tsv"),
      if (streamed) project_candidates else identity)
  }
  link_fields <- c("candidate_id", "origin_id", "sample_id")
  link_fragment <- NULL
  if (is.null(origin_view)) write_tsv(graph$links, link_fields, "candidate_origin_links.tsv")
  else {
    visit_links <- if (is.null(candidate_pages))
      external_candidate_link_pages(graph$candidates, origin_view$ids) else
      external_indexed_candidate_links(candidate_pages, origin_view)
    # While writing the TSV, retain only a small JSON array. Leave the original
    # envelope formatting unchanged when the whole export fits one JSON leaf.
    threshold <- if (!is.null(peptide_fragment) || !is.null(origin_fragment) ||
        as.numeric(utils::object.size(graph)) + candidate_charge + event_charge +
          source_charge > 64 * 1024^2) 8 * 1024^2 else 64 * 1024^2
    small <- list()
    bytes <- 0
    external_write_tsv_visit(function(consume) visit_links(function(page) {
      if (!is.null(small)) {
        bytes <<- bytes + external_array_payload_bytes(page)
        small <<- if (bytes > threshold) NULL else c(small, page)
      }
      consume(page)
    }), link_fields, file.path(tmp, "candidate_origin_links.tsv"), project)
    graph["links"] <- list(if (length(small)) small)
    if (is.null(small)) link_fragment <- function(emit, encode, leaf_bytes)
      json_write_array_batches(visit_links, emit, encode, leaf_bytes)
  }
  if (is.null(candidate_pages))
    write_tsv(query$status, c("candidate_id", "pmhc_query_status"), "query_coverage.tsv")
  # Extension events have their own canonical ID namespaces, preserved verbatim.
  source_events <- external_annotation_records(graph, "source", "canonical_events")
  long_read_events <- external_annotation_records(graph, "long_read", "events")
  write_tsv(source_events, external_fields(source_events, "source_event_id"), "source_events.tsv")
  write_tsv(long_read_events, external_fields(long_read_events, "long_read_source_event_id"), "long_read_events.tsv")
  fragments <- list()
  if (!is.null(candidate_fragment)) fragments$candidates <- candidate_fragment
  if (!is.null(origin_fragment)) fragments$origins <- origin_fragment
  if (!is.null(event_fragment)) fragments$events <- event_fragment
  if (!is.null(link_fragment)) fragments$links <- link_fragment
  if (!is.null(peptide_fragment)) fragments$annotations <- list(core_peptides = peptide_fragment)
  if (!is.null(source_plan$fragment))
    fragments$annotations$source <- list(hypotheses = source_plan$fragment)
  if (!length(fragments)) fragments <- NULL
  external_measure(project, "export_annotations_json",
    atomic_json(graph, file.path(tmp, "annotations.json"), fast = TRUE, fragments = fragments))
  meta <- list(schema_version = external_version(), contract = "external-export-1.0.0",
    package_version = as.character(utils::packageVersion("Neoantimon2")),
    run_id = project$run_id, analysis_id = project$analysis_id,
    source_manifest_sha256 = external_sha(manifest_file(project$path)),
    query_semantics = "literal-AA20+U; exact canonical mhc_key; no normalization",
    coverage = "core/source/long-read; extension events and provenance in annotations.json",
    unsupported_presenter_queries = query$unsupported,
    files = external_measure(project, "export_file_hashes", external_records(tmp, external_export_files())))
  meta$bundle_id <- infra_hash(meta)
  external_measure(project, "export_manifest_write", atomic_json(meta, file.path(tmp, "manifest.json")))
  external_measure(project, "export_staging_verify", external_bundle_metadata(project, tmp))
  external_measure(project, "export_publish", {
    if (!file.rename(tmp, dir)) stop("Could not atomically store export")
  })
  if (!return_graph) return(invisible(meta))
  rm(graph)
  structure(list(path = dir, manifest = meta,
    graph = jsonlite::read_json(file.path(dir, "annotations.json"))), class = "neo_export_bundle")
}
