# Optional reporting projection only. Biological/scoring identity is never changed.
report_version <- function() "result-report-0.1.0"
report_format <- function(format) {
  if (is.null(format)) return("tsv")
  scalar_text(format, "report.format")
  if (!format %in% c("tsv", "tsv-gzip")) stop("report.format must be tsv or tsv-gzip")
  format
}

report_storage <- function(format) {
  if (format == "tsv-gzip")
    list(schema_version = "result-report-storage-1.0.0", format = format, compression_level = 1L)
}

report_check_storage <- function(manifest, format) {
  if (!identical(manifest$storage, report_storage(format)))
    stop("Report storage format mismatch; use the original report.format or a new output directory")
  extension <- if (format == "tsv-gzip") ".tsv.gz" else ".tsv"
  if (!length(manifest$tables) || any(!endsWith(vapply(manifest$tables, `[[`, "", "file"), extension)))
    stop("Report storage inventory mismatch")
}

report_table_path <- function(dir, name, format)
  file.path(dir, paste0(name, if (format == "tsv-gzip") ".tsv.gz" else ".tsv"))
report_chars <- function(x) unique(as.character(unlist(x, use.names = FALSE)))
# Explicit 17-digit finite-double encoding supports round-trip TSV/list JSON.
# The original upstream decimal score string is retained separately, unchanged.
report_json <- function(x) {
  encoded <- .Call(neo_report_json, x)
  if (!is.null(encoded)) return(encoded)
  report_json_fallback(x)
}

report_json_fallback <- function(x) {
  if(is.null(x))return("null")
  if(is.data.frame(x))return(paste0("[",paste(vapply(report_rows(x),report_json,""),collapse=","),"]"))
  if(is.list(x)) {
    if(!length(x))return(if(is.null(names(x)))"[]" else "{}")
    values<-vapply(x,report_json,"")
    if(is.null(names(x)))return(paste0("[",paste(values,collapse=","),"]"))
    if(anyNA(names(x))||any(!nzchar(names(x)))||anyDuplicated(names(x)))stop("JSON object keys must be unique and nonempty")
    keys<-vapply(names(x),function(k)as.character(jsonlite::toJSON(k,auto_unbox=TRUE)),"")
    return(paste0("{",paste(paste0(keys,":",values),collapse=","),"}"))
  }
  if(is.object(x)&&!inherits(x,"AsIs"))return(as.character(jsonlite::toJSON(x,auto_unbox=TRUE,null="null",na="null",digits=NA,force=TRUE)))
  values<-if(is.numeric(x))vapply(x,function(v)if(is.na(v)||!is.finite(v))"null" else sprintf("%.17g",v),"") else
    if(is.logical(x))ifelse(is.na(x),"null",ifelse(x,"true","false")) else
      vapply(x,function(v)if(is.na(v))"null" else as.character(jsonlite::toJSON(v,auto_unbox=TRUE)),"")
  if(length(values)==1L)return(unname(values))
  paste0("[",paste(values,collapse=","),"]")
}
report_hash <- function(x) digest::digest(report_json(x),algo="sha256",serialize=FALSE)
report_rows <- function(x) {
  if (is.null(x)) return(list())
  if (!is.data.frame(x)) return(x)
  lapply(seq_len(nrow(x)), function(i) lapply(x, function(col)
    if (is.list(col)) col[[i]] else col[i]))
}
report_column_kind <- function(values, field) {
  present <- Filter(Negate(is.null), values)
  if (field == "source_record_json" && length(present) &&
      all(vapply(present, inherits, TRUE, "neo_report_raw"))) return("raw")
  if (field %in% c("native_public_result", "original_event_record") && length(present) &&
      all(vapply(present, inherits, TRUE, "neo_report_json_text"))) return("json_text")
  if (any(vapply(present, is.list, TRUE)) || any(lengths(present) != 1L)) return("list")
  if (length(present) && all(vapply(present, is.numeric, TRUE))) return("numeric")
  if (length(present) && all(vapply(present, is.logical, TRUE))) return("logical")
  "character"
}

report_column <- function(values, kind) {
  if (kind == "raw") return(I(structure(values, class = "neo_report_raw_column")))
  if (kind == "list") return(I(values))
  if (kind == "json_text") return(vapply(values, function(v)
    if (is.null(v)) "null" else as.character(v), ""))
  if (kind == "numeric") return(vapply(values, function(v) if (is.null(v)) NA_real_ else as.numeric(v), 0))
  if (kind == "logical") return(vapply(values, function(v) if (is.null(v)) NA else v, TRUE))
  vapply(values, function(v) if (is.null(v)) NA_character_ else as.character(v), "")
}

report_frame <- function(rows, required = character()) {
  fields <- external_fields(rows, required)
  cols <- stats::setNames(lapply(fields, function(field) {
    values <- lapply(rows, `[[`, field)
    report_column(values, report_column_kind(values, field))
  }), fields)
  as.data.frame(cols, check.names = FALSE, stringsAsFactors = FALSE)
}
report_with_raw <- function(r, raw = r, defer = FALSE) {
  r$source_record_json <- if (defer) structure(list(raw), class = "neo_report_raw")
    else report_json(raw)
  r
}
report_index <- function(rows, field) {
  if (!length(rows)) return(new.env(hash = TRUE, parent = emptyenv()))
  groups <- split(rows,vapply(rows,`[[`,"",field))
  external_value_index(names(groups), groups)
}
report_lookup <- function(index, keys) {
  if (is.function(index)) return(index(as.character(keys)))
  mget(as.character(keys), index, ifnotfound = list(NULL), inherits = FALSE)
}
report_gather <- function(index, keys)
  unname(unlist(report_lookup(index, keys), recursive = FALSE))

report_candidates_by_origin <- function(index, ids) {
  if (is.function(index)) return(index(ids))
  lapply(report_lookup(index, ids), function(links) vapply(links, `[[`, "", "candidate_id"))
}

report_event_candidate_lookup <- function(index, page) {
  if (is.function(index)) {
    ids <- unique(vapply(unlist(page, recursive = FALSE), `[[`, "", "origin_id"))
    if (length(ids) <= 4096L) {
      lookup <- external_value_index(ids, index(ids))
      return(function(keys) as.character(unlist(report_lookup(lookup, keys), use.names = FALSE)))
    }
  }
  function(keys) as.character(unlist(report_candidates_by_origin(index, keys), use.names = FALSE))
}
report_key <- function(...) paste(..., sep = "\037")
report_event_ref <- function(domain, id) paste0("report-event:", report_hash(list(domain = domain, event_id = id)))
report_peptide_ref <- function(sample, sequence) paste0("report-peptide:",
  report_hash(list(sample_id = sample, peptide_sequence = sequence)))
report_scalar <- function(x, default = NA_character_) if (is.null(x) || !length(x)) default else x

report_origin_projection <- function(view) {
  fields <- c("origin_id", "sample_id", "peptide_sequence", "source_event_ids", "germline_context_ids",
    "phase_unresolved_event_ids", "source_antigen_key", "source_domain", "gene_symbol", "genes_json",
    "transcript_id", "transcript_version", "protein_id")
  rows <- vector("list", length(view$ids))
  offset <- 0
  with_merged_runtime_origins(view, function(get, visit) visit(function(page) {
    index <- offset + seq_along(page)
    rows[index] <<- page
    offset <<- offset + length(page)
  }, fields))
  rows
}

report_event_node <- function(domain, id, raw, ref, sample = NULL, available = TRUE) {
  list(event_ref = ref, event_domain = domain, event_id = id,
    sample_id = report_scalar(if (is.null(raw$sample_id)) sample else raw$sample_id),
    event_role = report_scalar(raw$event_role, if (domain == "core") "unknown" else "structural_source"),
    record_status = if (available) "PRESERVED_SOURCE_RECORD" else "SOURCE_EVENT_RECORD_UNAVAILABLE",
    event_type = report_scalar(raw$event_type, report_scalar(raw$source_type,
      if (domain == "long_read") "long_read_isoform" else NA_character_)),
    contig = report_scalar(raw$contig), pos = report_scalar(raw$pos, NA_real_),
    end = report_scalar(raw$end, NA_real_), ref = report_scalar(raw$ref), alt = report_scalar(raw$alt),
    original_location = if (!is.null(raw$structure)) raw$structure else
      raw[intersect(c("contig", "pos", "end", "ref", "alt", "mate_contig", "mate_pos"), names(raw))],
    raw = raw)
}

report_catalog <- function(graph, link_store = NULL) {
  indexed <- inherits(graph$events, "neo_export_event_store")
  catalog <- new.env(hash = TRUE, parent = emptyenv())
  event_refs <- new.env(hash = TRUE, parent = emptyenv())
  structure_by_id <- new.env(hash = TRUE, parent = emptyenv())
  event_order <- list()
  cached_ref <- function(domain, id) {
    key <- report_key(domain, id)
    ref <- event_refs[[key]]
    if (is.null(ref)) {
      ref <- report_event_ref(domain, id)
      event_refs[[key]] <- ref
    }
    ref
  }
  add <- function(domain, id, raw, sample = NULL, available = TRUE) {
    if (!is.character(id) || length(id) != 1L || !nzchar(id)) stop("Reporting Event identity missing")
    ref <- cached_ref(domain, id)
    node <- report_event_node(domain, id, raw, ref, sample, available)
    if (is.null(catalog[[ref]])) {
      catalog[[ref]] <- node
      event_order[[length(event_order) + 1L]] <<- ref
      if (domain != "core") structure_by_id[[id]] <- c(structure_by_id[[id]], list(node))
    } else if (!identical(catalog[[ref]], node)) stop("Conflicting Event records in the same namespace")
    ref
  }
  if (!indexed) for (e in graph$events) add("core", e$event_id, e)
  source <- external_annotation_records(graph, "source", "canonical_events")
  lr <- external_annotation_records(graph, "long_read", "events")
  for (e in source) add("source", e$source_event_id, e, e$structure$sample_id)
  for (e in lr) add("long_read", e$long_read_source_event_id, e, e$context$sample_id)
  mappings <- if (is.null(link_store)) list() else NULL
  for (family in c("source", "long_read")) {
    field <- if (family == "source") "source_event_id" else "long_read_source_event_id"
    add_peptide <- function(p)
      if (!is.null(p$origin_id) && !is.null(p[[field]])) {
        mapping <- list(origin_id = p$origin_id, domain = family, id = p[[field]],
          field = paste(family, "peptides", field, sep = "."))
        if (is.null(link_store)) mappings[[length(mappings) + 1L]] <<- mapping
        else link_store$mapping_append(mapping)
      }
    peptides <- graph$annotations[[family]]$peptides
    if (inherits(peptides, "neo_source_peptide_view")) {
      if (family != "source" || is.null(link_store)) stop("Invalid streamed Source mapping")
      source_peptide_visit(peptides, function(rows) for (p in rows) add_peptide(p))
    } else for (p in external_annotation_records(graph, family, "peptides")) add_peptide(p)
  }
  if (is.null(link_store)) mapping_index <- report_index(mappings, "origin_id")
  else link_store$mapping_seal()
  sets <- new.env(hash = TRUE, parent = emptyenv())
  set_cache_budget <- 4 * 1024^2
  set_cache_bytes <- 0
  links <- if (is.null(link_store)) vector("list", length(graph$origins))
  unlinked <- logical(length(graph$origins))
  core <- list()
  mapped_origins <- character()
  mapping_rows <- NULL
  link_page_budget <- if (!is.null(link_store)) min(8 * 1024^2, wgs_memory_budget()$byte_batch)
  for (i in seq_along(graph$origins)) {
    if (!is.null(link_store) && (i - 1L) %% 128L == 0L) {
      page <- graph$origins[seq.int(i, min(i + 127L, length(graph$origins)))]
      prefetched <- link_store$mapping_prefetch(vapply(page, `[[`, "", "origin_id"))
      mapped_origins <- prefetched$present
      mapping_rows <- prefetched$rows
    }
    if (indexed && (i - 1L) %% 128L == 0L) {
      page <- graph$origins[seq.int(i, min(i + 127L, length(graph$origins)))]
      ids <- report_chars(lapply(page, function(o)
        o[c("source_event_ids", "germline_context_ids", "phase_unresolved_event_ids")]))
      core <- graph$events$lookup(ids)
    }
    o <- graph$origins[[i]]
    own <- list()
    put <- function(domain, id, field, context = FALSE) {
      e <- if (domain == "core") core[[id]]
      if (is.null(e)) {
        ref <- cached_ref(domain, id)
        if (is.null(catalog[[ref]])) add(domain, id, list(), o$sample_id, available = FALSE)
        e <- catalog[[ref]]
      } else ref <- e$event_ref
      phase_peer <- identical(field, "phase_unresolved_event_ids")
      is_source <- !context && !phase_peer && (domain != "core" || identical(e$event_role, "somatic") ||
        identical(e$record_status, "SOURCE_EVENT_RECORD_UNAVAILABLE"))
      if (is_source && e$record_status == "PRESERVED_SOURCE_RECORD" &&
          !is.na(e$sample_id) && !identical(e$sample_id, o$sample_id))
        stop("Causative Event/Origin sample mismatch")
      own[[length(own) + 1L]] <<- list(origin_id = o$origin_id, sample_id = o$sample_id,
        event_ref = ref, event_domain = domain, event_id = id, source_field = field,
        link_role = if (phase_peer) "unresolved_phase_context" else if (context) "germline_context" else
          if (is_source) "generation_source_set_member" else "non_somatic_context",
        is_source = is_source, source_record_status = e$record_status,
        source_event_sample_id = e$sample_id)
    }
    for (id in report_chars(o$source_event_ids)) put("core", id, "source_event_ids")
    for (id in report_chars(o$germline_context_ids)) put("core", id, "germline_context_ids", TRUE)
    for (id in setdiff(report_chars(o$phase_unresolved_event_ids), report_chars(o$source_event_ids)))
      put("core", id, "phase_unresolved_event_ids")
    mapped <- FALSE
    add_mapping <- function(m) {
      mapped <<- TRUE
      put(m$domain, m$id, m$field)
    }
    if (is.null(link_store)) for (m in mapping_index[[o$origin_id]]) add_mapping(m)
    else if (o$origin_id %in% mapped_origins) {
      if (is.null(mapping_rows)) link_store$mapping_visit(o$origin_id, add_mapping)
      else {
        group <- mapping_rows[[o$origin_id]]
        if (!length(group)) stop("Missing report mapping page")
        for (m in group) add_mapping(m)
      }
      if (!mapped) stop("Missing report mapping page")
    }
    if (!mapped && !is.null(o$source_antigen_key) && !identical(o$source_domain, "provided_peptide")) {
      # Exact registered identity only. Never infer a namespace from an ID prefix.
      at <- structure_by_id[[o$source_antigen_key]]
      if (length(at) == 1L) put(at[[1L]]$event_domain, at[[1L]]$event_id, "source_antigen_key_exact_registered")
      else if (length(at) > 1L) stop("Ambiguous structural Event namespace; explicit origin mapping is required")
      else put("unresolved_structural", o$source_antigen_key, "source_antigen_key_unresolved")
    }
    if (!length(own)) unlinked[[i]] <- TRUE
    if (length(own)) {
      keys <- vapply(own, function(l) report_key(l$event_ref, l$link_role), "")
      own <- own[!duplicated(keys)]
      sources <- sort(unique(vapply(Filter(function(l) l$is_source, own), `[[`, "", "event_ref")), method = "radix")
      # All links for this Origin carry the same immutable source-set array.
      # Construct it once: allocating a separate copy for each link is
      # quadratic when a single Origin has many causative Events.
      source_refs <- as.list(sources)
      set_id <- NA_character_
      if (length(sources)) {
        # Keep the fast short-set cache while avoiding R's name length limit
        # for one Origin with many independent sources. The source-set ID
        # itself is always computed by the existing report hash.
        key_bytes <- sum(nchar(sources, type = "bytes")) + length(sources) - 1
        hashed <- key_bytes > 8192
        key <- if (hashed) paste0("hash:", report_hash(source_refs)) else
          paste0("short:", paste(sources, collapse = "\037"))
        set_id <- sets[[key]]
        if (is.null(set_id)) {
          set_id <- paste0("report-source-set:", if (hashed) substring(key, 6L) else report_hash(source_refs))
          bytes <- nchar(key, type = "bytes") + 256
          if (bytes <= set_cache_budget) {
            if (set_cache_bytes + bytes > set_cache_budget) {
              sets <- new.env(hash = TRUE, parent = emptyenv())
              set_cache_bytes <- 0
            }
            sets[[key]] <- set_id
            set_cache_bytes <- set_cache_bytes + bytes
          }
        }
      }
      own <- lapply(own, function(l) {
        l$source_set_id <- set_id; l$source_set_event_refs <- source_refs
        l$compound_source_context <- length(sources) > 1L
        l$independent_causation_claimed <- FALSE; l
      })
      if (is.null(link_store)) links[[i]] <- own else {
        # Each persisted link includes the complete source-set array. Bound
        # serialization pages by that array's size, not only link count.
        charge <- max(1, as.numeric(utils::object.size(source_refs)))
        batch <- max(1L, min(128L, as.integer(floor(link_page_budget / charge))))
        for (start in seq.int(1L, length(own), by = batch))
          link_store$append(own[seq.int(start, min(start + batch - 1L, length(own)))])
      }
    }
  }
  if (!is.null(link_store)) link_store$seal()
  events <- unname(mget(as.character(event_order), catalog, inherits = FALSE))
  visit <- function(consume, raw = FALSE) {
    if (indexed) {
      if (raw) graph$events$visit(function(rows, refs) {
        consume(unname(Map(function(row, ref) report_event_node("core", row$event_id, row, ref), rows, refs)))
      }, report_refs = TRUE) else graph$events$visit_summary(consume)
    }
    if (length(events)) for (start in seq.int(1L, length(events), by = 128L))
      consume(events[seq.int(start, min(start + 127L, length(events)))])
  }
  list(events = events, visit = visit,
    count = length(events) + if (indexed) runtime_event_count(graph$events) else 0L,
    links = if (is.null(link_store) && !all(unlinked)) unlist(links, recursive = FALSE) else list(),
    origins_without_declared_events = vapply(graph$origins[unlinked], `[[`, "", "origin_id"))
}

report_prediction_fields <- function() c("source", "analysis_id", "prediction_scope", "provider", "predictor_version", "model_version",
  "run_id", "task", "metric", "metric_kind", "metric_semantics", "unit", "score_direction")
report_visit_predictions <- function(graph, runs, external, emit) {
  ids <- vapply(graph$candidates, `[[`, "", "candidate_id")
  candidates <- external_value_index(ids, graph$candidates)
  coverage <- new.env(hash = TRUE, parent = emptyenv())
  record <- function(row) {
    coverage[[report_key(row$analysis_id, row$candidate_id)]] <- TRUE
    emit(row)
  }
  native <- function(e, run, kind) {
    list(source = "Native", analysis_id = "Native", prediction_scope = "peptide_hla", candidate_id = e$candidate_id,
      provider = report_scalar(e$predictor, report_scalar(run$provider)),
      predictor_version = report_scalar(e$predictor_version, report_scalar(run$predictor_version, "")),
      model_version = report_scalar(e$model_version, report_scalar(run$model_version, "")),
      run_id = report_scalar(e$run_id, report_scalar(run$run_id)), task = report_scalar(e$task, report_scalar(run$task)),
      metric = report_scalar(e$metric), metric_kind = if (identical(e$unit, "percent")) "percentile_rank" else "raw_score",
      metric_semantics = if (identical(e$unit, "percent")) if (endsWith(report_scalar(e$task, ""), "_binding")) "mhc_binding_percentile" else
        if (endsWith(report_scalar(e$task, ""), "_presentation")) "mhc_presentation_percentile" else "raw" else "raw",
      raw_score = if (is.null(e$raw_score)) NA_real_ else e$raw_score,
      original_score_text = NA_character_, unit = report_scalar(e$unit), score_direction = report_scalar(e$score_direction),
      prediction_status = report_scalar(e$status, "unavailable"), reason = report_scalar(e$reason, ""),
      record_kind = kind, evidence_id = report_scalar(e$evidence_id), source_record = e)
  }
  for (run in runs) {
    emit_native <- function(field, kind) prediction_visit(run, field, function(rows) {
      for (e in rows) if (!is.null(e$candidate_id) && !is.null(candidates[[e$candidate_id]]))
        record(native(e, run, kind))
    })
    emit_native("evidence", "measurement")
    emit_native("statuses", "provider_status")
  }
  for (a in external) for (e in a$payload$evidence) if (!is.null(candidates[[e$candidate_id]])) {
    if (identical(e$status, "evaluated") && (is.null(e$numeric_score) || !is.finite(e$numeric_score)))
      stop("Evaluated external observation lacks a finite score")
    if (any(!report_chars(e$origin_ids) %in% report_chars(candidates[[e$candidate_id]]$origin_ids)))
      stop("External observation has an Origin outside its candidate")
    record(list(source = "External", analysis_id = a$manifest$analysis_id,
      candidate_id = e$candidate_id, prediction_scope = e$scope, model_input_mhc_key = e$mhc_key, provider = e$provider, predictor_version = e$predictor_version,
      model_version = e$model_version, run_id = e$run_id, task = e$task, metric = e$metric,
      metric_kind = e$metric_kind, metric_semantics = e$metric_semantics,
      raw_score = if (is.null(e$numeric_score)) NA_real_ else e$numeric_score,
      original_score_text = e$score, unit = e$unit, score_direction = e$score_direction,
      prediction_status = e$status, reason = e$reason, record_kind = "measurement",
      evidence_id = e$evidence_id, source_record = e))
  }
  # These are explicit coverage records, not invented measurements or negatives.
  for (id in ids) {
    if (!isTRUE(coverage[[report_key("Native", id)]]))
      emit(list(source = "Native", analysis_id = "Native", candidate_id = id,
        prediction_status = "NOT_RECORDED", record_kind = "coverage_status", raw_score = NA_real_,
        reason = "No persisted Native prediction record for this candidate"))
    for (a in external) if (!isTRUE(coverage[[report_key(a$manifest$analysis_id, id)]]))
      emit(list(source = "External", analysis_id = a$manifest$analysis_id,
        candidate_id = id, prediction_status = "NOT_PREDICTED", record_kind = "coverage_status", raw_score = NA_real_,
        reason = "No matched observation in explicitly selected analysis"))
  }
  invisible(NULL)
}

report_prediction_rows <- function(graph, runs, external) {
  rows <- list()
  report_visit_predictions(graph, runs, external, function(row) rows[[length(rows) + 1L]] <<- row)
  rows
}

report_scope_sample_key <- function(sample)
  if (is.na(sample)) "missing" else paste0("sample:", sample)

report_best <- function(visit_events, graph, candidates, origins, nr, predictions, selectors,
                        event_index, origin_link_index, origin_event_index,
                        emit = NULL, summarize = NULL) {
  # Native policy ranks are consumed, never reconstructed from Grade labels.
  native_scopes <- unique(vapply(graph$candidates, function(c) report_key(c$sample_id, c$hla_class,
    report_scalar(nr[[c$candidate_id]]$policy_version), report_scalar(c$analysis_context)), ""))
  external_rows <- Filter(function(p) p$source == "External" && p$record_kind == "measurement", predictions)
  eligible_selector <- function(p) {
    if (is.null(selectors)) return(TRUE)
    any(vapply(selectors, function(s) all(vapply(names(s), function(f)
      identical(p[[f]], s[[f]]), TRUE)), TRUE))
  }
  if (!is.null(selectors)) {
    if (!is.list(selectors)) stop("external_channels must be a list of named selectors")
    for (s in selectors) {
      if (!is.list(s) || !length(s) || is.null(names(s)) || any(!names(s) %in% report_prediction_fields()))
        stop("Invalid external channel selector")
      for (f in names(s)) yield_text(s[[f]], paste("External selector", f))
      if (!any(vapply(external_rows, function(p) all(vapply(names(s), function(f) identical(p[[f]], s[[f]]), TRUE)), TRUE)))
        stop("Requested external representative channel is not in the selected analyses")
    }
  }
  external_rows <- Filter(eligible_selector, external_rows)
  scopes <- list()
  for (key in native_scopes) {
    cs <- Filter(function(c) identical(report_key(c$sample_id,c$hla_class,report_scalar(nr[[c$candidate_id]]$policy_version),report_scalar(c$analysis_context)),key),graph$candidates)
    first <- cs[[1L]];scopes[[length(scopes)+1L]] <- list(source="Native",sample_id=first$sample_id,hla_class=first$hla_class,
      analysis_context=report_scalar(first$analysis_context),policy_version=report_scalar(nr[[first$candidate_id]]$policy_version),
      candidate_ids=vapply(cs,`[[`,"","candidate_id"),scope_id=paste0("report-rank-scope:",report_hash(list(source="Native",key=key))))
  }
  fields <- report_prediction_fields()
  keys <- vapply(external_rows,function(p) report_json(p[fields]),"")
  for (key in unique(keys)) {
    ps <- external_rows[keys==key]
    for (sample in unique(vapply(ps,function(p)candidates[[p$candidate_id]]$sample_id,"")))
      for (cl in unique(vapply(ps,function(p)candidates[[p$candidate_id]]$hla_class,""))) {
        own <- Filter(function(p) identical(candidates[[p$candidate_id]]$sample_id,sample) && identical(candidates[[p$candidate_id]]$hla_class,cl),ps)
        if(!length(own))next
        sc <- ps[[1L]][fields];sc$sample_id<-sample;sc$hla_class<-cl
        sc$candidate_ids<-unique(vapply(own,`[[`,"","candidate_id"));sc$predictions<-own
        sc$scope_id<-paste0("report-rank-scope:",report_hash(sc[c(fields,"sample_id","hla_class")]))
        scopes[[length(scopes)+1L]]<-sc
      }
  }
  best <- list()
  if (is.null(emit)) emit <- function(row) best[[length(best) + 1L]] <<- row
  scopes<-lapply(scopes,function(sc) {
    if(!is.null(sc$predictions))sc$prediction_index<-report_index(sc$predictions,"candidate_id")
    sc
  })
  scope_of<-new.env(hash = TRUE, parent = emptyenv())
  for(sc in scopes)for(id in sc$candidate_ids)scope_of[[id]]<-c(scope_of[[id]],sc$scope_id)
  sample_groups <- split(scopes, vapply(scopes, function(scope)
    report_scope_sample_key(scope$sample_id), ""))
  scopes_by_sample <- list2env(sample_groups, hash = TRUE, parent = emptyenv())
  consider <- function(e, i, links, linked_candidates) {
    el<-Filter(function(l)isTRUE(l$is_source),links)
    oids<-unique(vapply(el,`[[`,"","origin_id"))
    cids<-unique(linked_candidates(oids))
    own_scopes <- scopes_by_sample[[report_scope_sample_key(e$sample_id)]]
    if(!length(own_scopes))own_scopes<-list(list(source="Native",sample_id=e$sample_id,hla_class=NA_character_,scope_id="no_candidate_scope",candidate_ids=character()))
    selected_count <- 0L
    for(sc in own_scopes) {
      ids<-cids[vapply(cids,function(id)sc$scope_id %in% scope_of[[id]],TRUE)];available<-character();pick<-NULL
      if(sc$source=="Native") {
        available<-Filter(function(id) {
          r<-nr[[id]]; !is.null(r$rank_within_sample_class)&&is.finite(r$rank_within_sample_class)&&
            identical(r$rank_status,"RANKED")&&identical(r$primary_prediction_status,"evaluated")
        },as.list(ids));available<-unlist(available,use.names=FALSE)
        if(length(available))pick<-available[order(vapply(available,function(id)nr[[id]]$rank_within_sample_class,0),available,method="radix")][1L]
      } else {
        ps<-Filter(function(p)identical(p$prediction_status,"evaluated")&&is.finite(p$raw_score),report_gather(sc$prediction_index,ids))
        if(length(ps)) {
          direction<-sc$score_direction;if(!direction %in% c("higher_is_better","lower_is_better"))stop("Unknown external score direction")
          byid<-split(ps,vapply(ps,`[[`,"","candidate_id"))
          if(any(vapply(byid,function(z)length(unique(vapply(z,`[[`,0,"raw_score")))>1L,TRUE)))stop("Conflicting scores within exact analysis/channel")
          available<-names(byid);scores<-vapply(byid,function(z)z[[1L]]$raw_score,0)
          pick<-available[order(if(direction=="higher_is_better")-scores else scores,available,method="radix")][1L]
        }
      }
      if(e$record_status!="PRESERVED_SOURCE_RECORD")pick<-NULL
      r<-c(e[c("sample_id","event_ref","event_domain","event_id","event_type","contig","pos","end","ref","alt")],
        sc[setdiff(names(sc),c("candidate_ids","predictions","prediction_index","sample_id"))])
      r$associated_candidate_ids<-as.list(sort(ids,method="radix"));r$associated_origin_ids<-as.list(sort(oids,method="radix"))
      r$selection_policy<-if(sc$source=="Native")"existing_native_rank_within_sample_class_policy_context_v1" else "exact_analysis_model_run_task_metric_unit_direction_then_candidate_id_v1"
      r$status<-if(!is.null(pick))"SELECTED" else "UNAVAILABLE"
      r$reason<-if(e$record_status!="PRESERVED_SOURCE_RECORD")"SOURCE_EVENT_RECORD_UNAVAILABLE" else if(!length(cids))"NO_ASSOCIATED_SOURCE_CANDIDATE_IN_EXPORT_SCOPE" else if(!length(ids))"NO_ASSOCIATED_CANDIDATE_IN_THIS_SCOPE" else "NO_EVALUABLE_RANKED_CANDIDATE_IN_THIS_SCOPE"
      r$best_candidate_id<-if(is.null(pick))NA_character_ else pick
      if(!is.null(pick)) {
        c<-candidates[[pick]];n<-nr[[pick]];own_o<-sort(intersect(oids,report_chars(c$origin_ids)),method="radix")
        if(!length(own_o))stop("Representative has no Event-associated Origin")
        preferred<-n$priority_origin_id
        oid<-if(!is.null(preferred)&&!is.na(preferred)&&preferred %in% own_o)preferred else own_o[1L]
        o<-origins[[oid]]
        r$best_peptide_sequence<-c$peptide_sequence;r$best_peptide_length<-nchar(c$peptide_sequence);r$best_HLA<-c$mhc_key;r$best_origin_id<-oid
        r$gene_symbol<-o$gene_symbol;r$genes<-o$genes_json;r$transcript_id<-o$transcript_id;r$transcript_version<-o$transcript_version;r$protein_id<-o$protein_id
        r$native_grade<-n$final_grade;r$native_rank<-n$rank_within_sample_class;r$native_rank_status<-n$rank_status
        r$native_policy_version<-n$policy_version;r$native_priority_origin_id<-n$priority_origin_id
        r$best_origin_is_native_priority_origin<-!is.null(preferred)&&!is.na(preferred)&&identical(oid,preferred)
        r$native_grade_scope<-"persisted_candidate_global_grade; not recomputed for the Event-specific Origin"
        r$origin_selection_policy<-"native_priority_origin_if_Event_associated_else_lexical_associated_origin_v1"
        ol <- Filter(function(link) isTRUE(link$is_source), report_gather(origin_event_index, oid))
        r$joint_source_event_refs<-as.list(sort(unique(vapply(ol,`[[`,"","event_ref")),method="radix"))
        r$compound_source_context<-length(r$joint_source_event_refs)>1L;r$independent_causation_claimed<-FALSE
        if(sc$source=="External") {
          selected<-Filter(function(p)identical(p$prediction_status,"evaluated")&&is.finite(p$raw_score),sc$prediction_index[[pick]])[[1L]]
          r$external_score<-selected$raw_score;r$external_original_score_text<-selected$original_score_text;r$prediction_status<-selected$prediction_status
        } else r$prediction_status<-n$primary_prediction_status
        r$reason<-"Representative only; every alternative remains exported"
      }
      emit(r)
      if (!is.null(pick)) selected_count <- selected_count + 1L
    }
    if (!is.null(summarize)) summarize(i, e$sample_id, selected_count, own_scopes)
  }
  offset <- 0L
  visit_events(function(page) {
    links <- report_lookup(event_index, vapply(page, `[[`, "", "event_ref"))
    linked_candidates <- report_event_candidate_lookup(origin_link_index, links)
    for (i in seq_along(page)) consider(page[[i]], offset + i, links[[i]], linked_candidates)
    offset <<- offset + length(page)
  })
  best
}

report_construct <- function(graph, native, runs = list(), external = list(), raw_evidence = NULL,
    yield_plan = NULL, candidate_id = NULL, external_channels = NULL, reference = NULL,
    endpoint = NULL, assay = NULL, defer_raw = FALSE,
    emit_table = function(name, table) table, emit_origins = NULL, emit_evidence = NULL,
    emit_rows = NULL, link_store = NULL, candidate_links = NULL) {
  with_raw <- function(row, raw = row) report_with_raw(row, raw, defer_raw)
  indexed_links <- is.function(graph$candidate_pages)
  if (indexed_links && is.null(candidate_links)) stop("Indexed candidate report needs a link store")
  link_count <- if (indexed_links) sum(lengths(lapply(graph$candidates, `[[`, "origin_ids")))
    else length(graph$links)
  original_counts <- list(events = runtime_event_count(graph$events), origins = length(graph$origins),
    candidates = length(graph$candidates), candidate_origin_links = link_count)
  cids <- vapply(graph$candidates, `[[`, "", "candidate_id")
  if (anyDuplicated(cids)) stop("Duplicate candidate identity")
  if (!is.null(candidate_id)) {
    validate_filter(candidate_id, "candidate_id")
    if (any(!candidate_id %in% cids)) stop("Requested candidate_id is absent from saved graph")
    graph$candidates <- Filter(function(c) c$candidate_id %in% candidate_id, graph$candidates)
    if (indexed_links) {
      oids <- report_chars(lapply(graph$candidates, `[[`, "origin_ids"))
    } else {
      graph$links <- Filter(function(l) l$candidate_id %in% candidate_id, graph$links)
      oids <- unique(vapply(graph$links, `[[`, "", "origin_id"))
    }
    graph$origins <- Filter(function(o) o$origin_id %in% oids, graph$origins)
  }
  cids <- vapply(graph$candidates, `[[`, "", "candidate_id")
  origins <- stats::setNames(graph$origins, vapply(graph$origins, `[[`, "", "origin_id"))
  candidates <- stats::setNames(graph$candidates, cids)
  if (any(!vapply(graph$links, `[[`, "", "candidate_id") %in% cids) ||
      any(!vapply(graph$links, `[[`, "", "origin_id") %in% names(origins)))
    stop("Unresolved candidate/Origin linkage")
  if (anyDuplicated(names(origins))) stop("Duplicate Origin identity")
  origin_by_id <- list2env(origins, hash = TRUE, parent = emptyenv())
  candidate_by_id <- list2env(candidates, hash = TRUE, parent = emptyenv())
  if (indexed_links) {
    candidate_store <- report_measure("report_candidate_origin_index", candidate_links(candidates, origins))
    on.exit(candidate_store$close(), add = TRUE)
    origin_link_index <- candidate_store$lookup
  } else {
    candidate_link_index<-report_index(graph$links,"candidate_id")
    origin_link_index<-report_index(graph$links,"origin_id")
    for (c in candidates) {
      own <- candidate_link_index[[c$candidate_id]]
      actual <- vapply(own, `[[`, "", "origin_id")
      if (anyDuplicated(actual) || !setequal(actual, report_chars(c$origin_ids))) stop("Candidate/Origin linkage mismatch")
      for (id in actual) {
        o <- origin_by_id[[id]]
        if (is.null(o) || !identical(o$sample_id,c$sample_id) || !identical(o$peptide_sequence,c$peptide_sequence))
          stop("Candidate/Origin sample or peptide identity mismatch")
      }
    }
  }
  catalog <- report_measure("report_catalog", report_catalog(graph, link_store))
  event_links <- catalog$links
  event_link_index <- if (is.null(link_store)) report_index(event_links, "event_ref")
    else link_store$index("event_ref", full = FALSE)
  origin_event_index <- if (is.null(link_store)) report_index(event_links, "origin_id")
    else link_store$index("origin_id", full = FALSE)
  indexed_native <- inherits(native, "neo_report_native_view")
  if (indexed_native) {
    # The eligible Core schema has no somatic-priority rank fields.
    ni <- new.env(hash = TRUE, parent = emptyenv())
    if (is.null(emit_rows)) stop("Indexed Native projection requires streamed reporting")
  } else {
    native <- report_rows(native)
    native <- native[vapply(native, `[[`, "", "candidate_id") %in% cids]
    if (anyDuplicated(vapply(native, `[[`, "", "candidate_id"))) stop("Native result identity ambiguous")
    ni <- external_value_index(vapply(native, `[[`, "", "candidate_id"), native)
  }
  stream_predictions <- !is.null(emit_rows) && !length(external) && is.null(yield_plan)
  predictions <- if (stream_predictions) list() else
    report_measure("report_prediction_projection", report_prediction_rows(graph, runs, external))
  warnings <- character()
  if (!is.null(yield_plan)) {
    if (!inherits(yield_plan,"neo_experimental_yield")) stop("yield_plan must be an existing neo_experimental_yield result")
    yp <- report_rows(yield_plan$pair_evidence)
    for (p in yp) {
      ids <- report_chars(p$all_candidate_ids)
      if (!length(ids) || any(!ids %in% cids)) stop("Yield candidate lies outside export scope")
      for (id in ids) {
        c <- candidate_by_id[[id]]
        if (!identical(c$sample_id,p$sample_id) || !identical(c$peptide_sequence,p$peptide_sequence) || !identical(c$mhc_key,p$mhc_key))
          stop("Yield peptide/HLA/sample identity mismatch")
        if (!setequal(report_chars(c$origin_ids),report_chars(p$all_origin_ids))) stop("Yield Origin provenance is incomplete or mismatched")
      }
    }
    if (is.null(reference) && isTRUE(yield_plan$reference$available)) {
      a <- yield_plan$reference$artifact
      if (!is.null(a$path) && file.exists(a$path)) {
        if (!identical(external_sha(a$path),a$sha256)) stop("Yield experimental reference changed")
        reference <- a$path
      } else {
        reference <- yield_plan$reference$data
        reference$records <- lapply(reference$records,function(r) {
          if(!is.null(r$source_mhc_key))r$mhc_key<-r$source_mhc_key
          if(!is.null(r$source_peptide_sequence))r$peptide_sequence<-r$source_peptide_sequence
          r
        })
      }
    }
    if (is.null(endpoint)) endpoint <- yield_plan$evidence_policy$endpoint
    if (is.null(assay)) assay <- yield_plan$evidence_policy$assay
  }
  pairs <- report_frame(lapply(candidates,function(c)c[c("candidate_id","sample_id","peptide_sequence","mhc_key")]),
    c("candidate_id","sample_id","peptide_sequence","mhc_key"))
  if(nrow(pairs)) evidence <- neo_yield_evidence(pairs,reference,endpoint,assay,
    min_records=if(is.null(yield_plan))100L else yield_plan$evidence_policy$min_records,
    min_patients=if(is.null(yield_plan))3L else yield_plan$evidence_policy$min_patients) else {
    evidence <- pairs; evidence$evidence_category <- character();evidence$evidence_status<-character()
    evidence$b_subtypes<-I(list());evidence$matches<-I(list())
  }
  if (!is.null(yield_plan) && isTRUE(yield_plan$reference$available) && isTRUE(attr(evidence,"reference")$available)) {
    er<-attr(evidence,"reference")$data;yr<-yield_plan$reference$data
    if(!identical(er$id,yr$id)||!identical(er$version,yr$version)||!identical(report_hash(er$records),report_hash(yr$records))||!identical(endpoint,yield_plan$evidence_policy$endpoint)||!identical(assay,yield_plan$evidence_policy$assay))
      stop("Report reference/endpoint/assay differs from the supplied yield plan")
    a<-attr(evidence,"reference")$artifact;b<-yield_plan$reference$artifact
    if(!is.null(a$path)&&!is.null(b$path)&&!identical(a$sha256,b$sha256))stop("Reference content differs from supplied yield plan")
  }
  evrows <- report_rows(evidence)
  ei <- external_value_index(vapply(evrows, `[[`, "", "candidate_id"), evrows)
  candidate_row <- function(c, n = ni[[c$candidate_id]], include_native = TRUE, compact_spool = FALSE) {
    r<-c;e<-ei[[c$candidate_id]]
    r$peptide_unit_id<-report_peptide_ref(c$sample_id,c$peptide_sequence)
    r$native_grade<-n$final_grade;r$native_rank<-n$rank_within_sample_class;r$native_rank_status<-n$rank_status
    r$native_policy_version<-n$policy_version;r$native_priority_origin_id<-n$priority_origin_id
    if (include_native) r$native_public_result <- if (compact_spool)
      structure(report_json(n), class = "neo_report_json_text") else n
    r$evidence_category<-e$evidence_category;r$evidence_status<-e$evidence_status;r$B_subtypes<-e$b_subtypes
    r$A_experimental_status<-e$A_status;r$B1_experimental_status<-e$B1_status;r$B2_experimental_status<-e$B2_status
    r$experimental_matches<-e$matches;r$hla_tested_units<-e$hla_tested_units;r$hla_verified_patients<-e$hla_verified_patients
    r$reference_endpoint<-endpoint;r$reference_assay<-assay
    rd<-attr(evidence,"reference")$data
    r$experimental_reference_id<-rd$id;r$experimental_reference_version<-rd$version;r$experimental_reference_provenance<-rd$provenance
    if (compact_spool) report_with_raw(r, c) else with_raw(r,c)
  }
  prediction_metadata_fields <- c("native_grade", "native_rank", "native_rank_status",
    "native_policy_version", "evidence_category", "evidence_status", "B_subtypes",
    "A_experimental_status", "B1_experimental_status", "B2_experimental_status",
    "experimental_reference_id", "experimental_reference_version", "reference_endpoint",
    "reference_assay")
  prediction_candidate_fields <- c("sample_id", "peptide_sequence", "mhc_key", "hla_class",
    "peptide_unit_id", "origin_ids", prediction_metadata_fields)
  candidate_rows <- if (is.null(emit_rows)) lapply(candidates, candidate_row)
  ci <- external_value_index(cids, if (is.null(emit_rows)) candidate_rows else
    lapply(candidates, function(c) {
      n <- if (indexed_native) list(final_grade = report_scalar(c$final_grade)) else ni[[c$candidate_id]]
      row <- candidate_row(c, n, include_native = FALSE)
      row[intersect(prediction_candidate_fields, names(row))]
    }))
  prediction_row <- function(p, i) {
    c<-ci[[p$candidate_id]]
    p$prediction_record_id<-paste0("report-prediction:",report_hash(list(index=i,record=p)))
    p$sample_id<-c$sample_id;p$peptide_sequence<-c$peptide_sequence;p$peptide_length<-nchar(c$peptide_sequence)
    p$mhc_key<-c$mhc_key;p$hla_class<-c$hla_class;p$peptide_unit_id<-c$peptide_unit_id;p$origin_ids<-c$origin_ids
    for (f in prediction_metadata_fields) p[f] <- c[f]
    with_raw(p,p$source_record)
  }
  if (!stream_predictions) predictions <- lapply(seq_along(predictions), function(i)
    prediction_row(predictions[[i]], i))
  visit_best <- function(emit = NULL, summarize = NULL)
    report_best(catalog$visit, graph, candidate_by_id, origin_by_id, ni, predictions, external_channels,
      event_link_index, origin_link_index, origin_event_index, emit, summarize)
  best_required <- c("event_ref", "event_id", "scope_id", "source", "status", "best_candidate_id")
  if (is.null(emit_rows)) {
    best <- visit_best()
    best_event_index <- report_index(best, "event_ref")
  } else {
    # The scopes for an Event depend only on its sample. Preserve their order
    # once per sample and retain one selected count per Event for its summary.
    selected <- integer(catalog$count)
    scope_ids <- new.env(hash = TRUE, parent = emptyenv())
    best_table <- emit_rows("event_best_by_channel", function(emit) {
      visit_best(emit, function(i, sample, count, scopes) {
        selected[[i]] <<- count
        key <- report_scope_sample_key(sample)
        if (is.null(scope_ids[[key]]))
          scope_ids[[key]] <- as.list(vapply(scopes, `[[`, "", "scope_id"))
      })
    }, best_required)
  }
  event_row <- function(e) {
    fields <- e[setdiff(names(e), "raw")]
    if (inherits(graph$events, "neo_export_event_store")) {
      raw <- report_json(e$raw)
      c(fields, list(original_event_record = structure(raw, class = "neo_report_json_text"),
        source_record_json = raw))
    } else with_raw(c(fields, list(original_event_record = e$raw)), e$raw)
  }
  event_summary <- function(e, i = NULL, ol = report_gather(event_link_index, e$event_ref),
      linked_candidates = report_event_candidate_lookup(origin_link_index, list(ol))) {
    so<-unique(vapply(Filter(function(l)isTRUE(l$is_source),ol),`[[`,"","origin_id"))
    co<-unique(vapply(Filter(function(l)!isTRUE(l$is_source),ol),`[[`,"","origin_id"))
    ls<-linked_candidates(so);lc<-linked_candidates(co)
    cs<-sort(unique(ls),method="radix")
    ps<-unique(vapply(mget(so, origin_by_id, inherits = FALSE),`[[`,"","peptide_sequence"))
    if (is.null(i)) {
      reps <- best_event_index[[e$event_ref]]
      n_selected <- sum(vapply(reps, function(r) identical(r$status, "SELECTED"), TRUE))
      representative_ids <- as.list(vapply(reps, `[[`, "", "scope_id"))
    } else {
      n_selected <- selected[[i]]
      representative_ids <- scope_ids[[report_scope_sample_key(e$sample_id)]]
    }
    c(e[setdiff(names(e),"raw")],list(n_distinct_peptides=length(ps),n_candidate_peptides=length(unique(vapply(
      mget(cs, candidate_by_id, inherits = FALSE),`[[`,"","peptide_sequence"))),
      n_pmhc_candidates=length(cs),n_origins=length(so),n_candidate_origin_links=length(ls),n_context_candidates=length(unique(lc)),
      candidate_ids=as.list(cs),origin_ids=as.list(sort(so,method="radix")),context_origin_ids=as.list(co),
      compound_origin_count=length(unique(vapply(Filter(function(l)l$origin_id %in% so&&isTRUE(l$compound_source_context),ol),`[[`,"","origin_id"))),
      n_selected_representative_scopes=n_selected,
      representative_scope_ids=representative_ids,
      status=if(e$record_status!="PRESERVED_SOURCE_RECORD")"SOURCE_RECORD_UNAVAILABLE" else if(length(cs))"ASSOCIATED_CANDIDATES_RETAINED" else if(length(lc))"CONTEXT_ONLY_NOT_CAUSATIVE" else "NO_CANDIDATE_IN_EXPORT_SCOPE",
      source_association_policy="declared joint generation source set; not independent per-Event causation"))
  }
  origin_refs <- function(links, source) as.list(vapply(
    Filter(function(l) identical(isTRUE(l$is_source), source), links), `[[`, "", "event_ref"))
  origin_row <- function(o, ol = report_gather(origin_event_index, o$origin_id),
      candidate_ids = report_candidates_by_origin(origin_link_index, o$origin_id)[[1L]]) {
    r<-o
    r$peptide_unit_id<-report_peptide_ref(o$sample_id,o$peptide_sequence)
    r$report_source_event_refs<-origin_refs(ol, TRUE)
    r$report_context_event_refs<-origin_refs(ol, FALSE)
    r$source_event_mapping_status<-if(length(ol))"DECLARED_LINKS_RETAINED" else "NO_DECLARED_SOURCE_EVENT"
    r$compound_source_context<-length(r$report_source_event_refs)>1L
    r$report_candidate_ids<-as.list(candidate_ids)
    r$molecular_evidence_join<-"source_event_ids -> molecular_event_evidence.event_id; measurements are not collapsed across a compound Origin"
    with_raw(r,o)
  }
  peptide_key <- function(row) report_key(row$sample_id, row$peptide_sequence)
  groups <- split(origins, vapply(origins, peptide_key, ""))
  keys <- vapply(candidates, peptide_key, "")
  candidate_groups <- split(candidates, keys)
  peptide_candidates <- external_value_index(names(candidate_groups), candidate_groups)
  peptide_origins <- external_value_index(names(groups), groups)
  peptide_keys <- c(names(groups), setdiff(unique(keys), names(groups)))
  peptide_row <- function(key, links = report_gather(origin_event_index, oids)) {
    oo <- peptide_origins[[key]]
    cs <- peptide_candidates[[key]]
    first <- if (length(oo)) oo[[1L]] else cs[[1L]]
    oids <- vapply(oo, `[[`, "", "origin_id")
    r<-list(peptide_unit_id=report_peptide_ref(first$sample_id,first$peptide_sequence),sample_id=first$sample_id,peptide_sequence=first$peptide_sequence,
      peptide_length=nchar(first$peptide_sequence),synthesized_peptide_unit="unique_sequence_per_sample",
      candidate_ids=as.list(sort(vapply(cs,`[[`,"","candidate_id"),method="radix")),origin_ids=as.list(sort(oids,method="radix")),
      alternative_HLAs=as.list(sort(unique(vapply(cs,`[[`,"","mhc_key")),method="radix")),
      source_event_refs=as.list(sort(report_chars(origin_refs(links, TRUE)),method="radix")),
      context_event_refs=as.list(sort(report_chars(origin_refs(links, FALSE)),method="radix")),
      gene_symbols=as.list(sort(unique(report_chars(lapply(oo,`[[`,"gene_symbol"))),method="radix")),
      transcript_associations=lapply(oo,function(o)o[intersect(c("origin_id","transcript_id","transcript_version","protein_id","genes_json"),names(o))]),
      planning_status="NOT_REQUESTED_FOR_THIS_PEPTIDE",primary_HLA_proxy=NA_character_,assumed_or_empirical_rate=NA_real_)
    if(!is.null(yield_plan)) {
      y<-yield_plan$units[yield_plan$units$sample_id==first$sample_id&yield_plan$units$peptide_sequence==first$peptide_sequence,,drop=FALSE]
      if(nrow(y)==1L&&identical(yield_plan$summary$unit,"peptide")) {
        r$planning_status<-"SINGLE_HLA_PROXY_FROM_UNCHANGED_YIELD_PLAN";r$primary_HLA_proxy<-y$mhc_key[[1L]]
        r$primary_candidate_id<-y$candidate_id[[1L]];r$score_bin<-y$score_bin[[1L]]
        r$assumed_or_empirical_rate<-y$probability[[1L]];r$probability_interpretation<-y$probability_status[[1L]]
        r$evidence_category<-y$evidence_category[[1L]];r$B_subtypes<-y$b_subtypes[[1L]]
        r$planning_profile_id<-yield_plan$profile$data$id;r$planning_profile_version<-yield_plan$profile$data$version
        r$profile_provenance<-yield_plan$profile$data$provenance;r$profile_artifact<-yield_plan$profile$artifact
        r$primary_HLA_rule<-y$primary_HLA_rule[[1L]]
      } else if(nrow(y))r$planning_status<-"ASSAY_UNIT_PLAN_SEE_UNCHANGED_YIELD_TABLES"
    }
    r
  }
  prediction_index <- if (!is.null(yield_plan)) report_index(predictions, "candidate_id")
  prediction_links<-list()
  if(!is.null(yield_plan)) for(p in report_rows(yield_plan$pair_evidence)) {
    ids<-report_chars(p$all_candidate_ids)
    for(id in ids) {
      same<-Filter(function(e) identical(e$candidate_id,id)&&identical(e$record_kind,"measurement")&&
        all(vapply(setdiff(yield_channel_fields(),"source"),function(f) {
          target<-if(f=="raw_score")p$raw_score else p[[f]]
          identical(e[[f]],target)
        },TRUE))&&identical(e$source,p$source),prediction_index[[id]])
      evaluated<-isTRUE(p$yield_evaluated)
      if(length(same)&&evaluated&&!any(vapply(same,function(e)identical(as.numeric(e$raw_score),as.numeric(p$raw_score)),TRUE)))
        stop("Yield score differs from persisted selected model/run/channel")
      if(!length(same)&&evaluated)warnings<-c(warnings,"YIELD_PREDICTION_NOT_BOUND_TO_SELECTED_PERSISTED_ANALYSES")
      for(e in if(length(same))same else list(NULL))prediction_links[[length(prediction_links)+1L]]<-list(candidate_id=id,
        prediction_record_id=if(is.null(e))NA_character_ else e$prediction_record_id,
        analysis_id=if(is.null(e))NA_character_ else e$analysis_id,
        status=if(is.null(e))"SOURCE_CHANNEL_NOT_IN_SELECTED_ANALYSES" else "PERSISTED_CHANNEL_AND_SCORE_VERIFIED")
    }
  }
  tables <- list()
  add_table <- function(name, frame) tables[[name]] <<- emit_table(name, frame)
  add_row_table <- function(name, rows, required, project_row = identity, resident = FALSE) {
    if (is.null(emit_rows)) add_table(name, report_frame(lapply(rows, project_row), required))
    else tables[[name]] <<- emit_rows(name, function(emit) {
      for (row in rows) emit(project_row(row))
    }, required, replay = if (resident) function(indices) lapply(rows[indices], project_row))
  }
  required_events <- c("event_ref", "event_domain", "event_id", "sample_id")
  if (is.null(emit_rows)) add_row_table("events", catalog$events, required_events, event_row)
  else tables$events <- emit_rows("events", function(emit) {
    catalog$visit(function(page) for (row in page) emit(event_row(row)), raw = TRUE)
  }, required_events)
  summary_required <- c("event_ref", "event_id", "n_pmhc_candidates")
  if (is.null(emit_rows)) {
    add_row_table("event_summary", catalog$events, summary_required, event_summary)
    add_row_table("event_best_by_channel", best, best_required)
  } else {
    tables$event_summary <- emit_rows("event_summary", function(emit) {
      offset <- 0L
      catalog$visit(function(page) {
        links <- report_lookup(event_link_index, vapply(page, `[[`, "", "event_ref"))
        lookup <- report_event_candidate_lookup(origin_link_index, links)
        for (i in seq_along(page)) emit(event_summary(page[[i]], offset + i, links[[i]], lookup))
        offset <<- offset + length(page)
      })
    }, summary_required)
    tables$event_best_by_channel <- best_table
  }
  required_peptides <- c("peptide_unit_id", "sample_id", "peptide_sequence")
  if (is.null(link_store))
    add_row_table("peptide_summary", peptide_keys, required_peptides, peptide_row, resident = TRUE)
  else tables$peptide_summary <- emit_rows("peptide_summary", function(emit) {
    if (length(peptide_keys)) for (first in seq.int(1L, length(peptide_keys), by = 128L)) {
      keys <- peptide_keys[seq.int(first, min(first + 127L, length(peptide_keys)))]
      own <- lapply(keys, function(key) vapply(peptide_origins[[key]], `[[`, "", "origin_id"))
      ids <- unique(unlist(own, use.names = FALSE))
      groups <- report_lookup(origin_event_index, ids)
      for (i in seq_along(keys))
        emit(peptide_row(keys[[i]], unname(unlist(groups[match(own[[i]], ids)], recursive = FALSE))))
    }
  }, required_peptides)
  required_candidates <- c("candidate_id", "sample_id", "peptide_sequence", "mhc_key")
  if (indexed_native) {
    tables$pmhc_candidates <- emit_rows("pmhc_candidates", function(emit) {
      project_page <- function(page, core_rows = NULL) {
        if (!is.null(candidate_id)) {
          page <- Filter(function(row) !is.null(candidate_by_id[[row$candidate_id]]), page)
          if (!is.null(core_rows))
            core_rows <- Filter(function(row) !is.null(candidate_by_id[[row$candidate_id]]), core_rows)
        }
        if (!length(page)) return(invisible(NULL))
        page <- native$project(page, function(ids)
          unname(mget(ids, origin_by_id, inherits = FALSE)), core_rows)
        for (i in seq_along(page$merged))
          emit(candidate_row(page$merged[[i]], page$native[[i]], compact_spool = TRUE))
      }
      if (is.function(graph$candidate_pages)) graph$candidate_pages(project_page)
      else if (length(candidates)) for (first in seq.int(1L, length(candidates), by = 128L)) {
        project_page(candidates[seq.int(first, min(first + 127L, length(candidates)))])
      }
    }, required_candidates)
  } else if (is.null(emit_rows)) add_table("pmhc_candidates", report_frame(candidate_rows, required_candidates))
  else add_row_table("pmhc_candidates", candidates, required_candidates, candidate_row, resident = TRUE)
  required_predictions <- c("prediction_record_id", "candidate_id", "source", "analysis_id",
    "raw_score", "prediction_status")
  if (!stream_predictions) add_table("pmhc_predictions", report_frame(predictions, required_predictions))
  else tables$pmhc_predictions <- emit_rows("pmhc_predictions", function(emit) {
    ordinal <- 0L
    report_visit_predictions(graph, runs, external, function(p) {
      ordinal <<- ordinal + 1L
      emit(prediction_row(p, ordinal))
    })
  }, required_predictions)
  required_origins <- c("origin_id", "sample_id", "peptide_sequence")
  if (is.null(emit_origins)) add_table("origins", report_frame(lapply(origins, origin_row), required_origins))
  else tables$origins <- emit_origins(origins, origin_row, required_origins,
    if (!is.null(link_store)) function(page) {
      ids <- vapply(page, `[[`, "", "origin_id")
      unname(Map(origin_row, page, report_lookup(origin_event_index, ids),
        report_candidates_by_origin(origin_link_index, ids)))
    })
  if (indexed_links) tables$candidate_origin_links <- candidate_store$write()
  else add_row_table("candidate_origin_links", graph$links, c("candidate_id","origin_id","sample_id"), resident = TRUE)
  required_links <- c("origin_id","event_ref","event_domain","event_id","link_role","is_source")
  if (is.null(link_store)) add_row_table("origin_event_links", event_links, required_links, resident = TRUE)
  else tables$origin_event_links <- emit_rows("origin_event_links", link_store$visit, required_links,
    replay = link_store$replay)
  add_row_table("candidate_peptide_links", candidates, c("candidate_id","sample_id","peptide_unit_id"),
    function(c) list(candidate_id=c$candidate_id,sample_id=c$sample_id,
      peptide_unit_id=report_peptide_ref(c$sample_id,c$peptide_sequence)), resident = TRUE)
  if (evidence_is_index(raw_evidence) && !is.null(emit_evidence)) {
    tables$molecular_event_evidence <- emit_evidence(raw_evidence)
  } else {
    records <- evidence_materialize(raw_evidence, "event_evidence")$event_evidence
    add_table("molecular_event_evidence", report_frame(lapply(records,with_raw),"event_id"))
  }
  add_table("expression_evidence", report_frame(lapply(raw_evidence$expression_evidence,with_raw),c("sample_id","transcript_id")))
  add_table("source_observations", report_frame(lapply(external_annotation_records(graph,"source","observations"),with_raw),"source_event_id"))
  add_table("long_read_observations", report_frame(lapply(external_annotation_records(graph,"long_read","observations"),with_raw),"long_read_source_event_id"))
  visit_statuses <- function(emit) {
    for (run in runs) prediction_visit(run, "statuses", function(rows) {
      for (status in rows) {
        row <- status
        row$run_id <- run$run_id
        row$provider <- run$provider
        emit(with_raw(row, status))
      }
    })
  }
  status_fields <- c("run_id", "provider", "candidate_id", "status", "reason")
  if (is.null(emit_rows)) {
    statuses <- list()
    visit_statuses(function(row) statuses[[length(statuses) + 1L]] <<- row)
    add_table("native_run_statuses", report_frame(statuses, status_fields))
  } else tables$native_run_statuses <- emit_rows("native_run_statuses", visit_statuses, status_fields)
  if(!is.null(yield_plan)) {
    for(n in c("units","pair_evidence","curve","targets","summary"))
      add_table(paste0("experimental_yield_",n), yield_plan[[n]])
    add_table("experimental_yield_prediction_links", report_frame(prediction_links,
      c("candidate_id","prediction_record_id","analysis_id","status")))
  }
  selection <- list(candidates = cids, origins = names(origins),
    source_refs = if (!is.null(candidate_id)) {
      if (is.null(link_store)) report_chars(origin_refs(event_links, TRUE)) else link_store$source_refs()
    })
  list(tables=tables, selection=selection, metadata=list(original_project_graph_counts=original_counts,
    scope=list(candidate_ids=if(is.null(candidate_id))"ALL" else as.list(sort(unique(candidate_id),method="radix")),
      Event_policy="all original Event nodes retained, with export-scope counts",Origin_policy=if(is.null(candidate_id))"all Origins including orphans" else "all Origins linked to selected candidates"),
    warnings=as.list(unique(warnings)),unmapped_origin_ids=as.list(catalog$origins_without_declared_events),
    reference=if(is.null(attr(evidence,"reference")))list(status="UNAVAILABLE") else {
      rr<-attr(evidence,"reference");if(!is.null(rr$data))rr$data$records<-NULL;rr
    },
    yield=if(is.null(yield_plan))list(status="NOT_REQUESTED") else list(status="SUPPLIED_UNCHANGED",
      profile=yield_plan$profile,evidence_policy=yield_plan$evidence_policy,assumptions=yield_plan$assumptions,warnings=yield_plan$warnings,
      source_digest=digest::digest(yield_plan,algo="sha256")),
    policies=list(native="existing evaluated Native rank; separate sample/class/policy/context scopes; no regrading",
      external="separate analysis/provider/version/model/run/task/metric/kind/semantics/unit/direction/sample/class scopes; raw score direction then candidate ID",
      origin="native priority Origin if Event-associated, else lexical associated Origin; global candidate Grade is never assigned as an Event-specific Origin Grade",
      compound="joint declared generation source sets; never claim independent per-Event causation",list_cells="JSON with null/empty arrays preserved; source_record_json is authoritative original record")))
}

report_measure <- function(stage, code, detail = list()) {
  run_progress_stage(NULL, stage, code,
    path = getOption("Neoantimon2.report_progress"), detail = detail)
}

report_sort_fields <- function(fields) intersect(c("sample_id", "event_domain", "event_id", "scope_id",
  "peptide_sequence", "candidate_id", "origin_id", "analysis_id", "prediction_record_id"), fields)

report_sort_table <- function(name, data) {
  if (!nrow(data) || !ncol(data) || startsWith(name, "experimental_yield_")) return(data)
  fields <- report_sort_fields(names(data))
  if (!length(fields) || any(vapply(data[fields], is.list, TRUE))) return(data)
  ord <- do.call(order, c(lapply(data[fields], as.character), list(method = "radix", na.last = TRUE)))
  lazy <- inherits(data$source_record_json, "neo_report_raw_column")
  data <- data[ord, , drop = FALSE]
  if (lazy) class(data$source_record_json) <- c("AsIs", "neo_report_raw_column")
  data
}

report_frame_kinds <- function(frame) vapply(frame, function(col) {
  if (inherits(col, "neo_report_raw_column")) "raw" else if (is.list(col)) "list"
  else if (is.numeric(col)) "numeric" else if (is.logical(col)) "logical" else "character"
}, "")

report_write_table <- function(x, path, format = "tsv") {
  kinds <- report_frame_kinds(x)
  report_write_batches(nrow(x), kinds, function(rows) lapply(x, `[`, rows), path, format)
}

report_write_origins <- function(origins, project_row, required, path, format) {
  projected <- c(peptide_unit_id = "character", report_source_event_refs = "list",
    report_context_event_refs = "list", source_event_mapping_status = "character",
    compound_source_context = "logical", report_candidate_ids = "list",
    molecular_evidence_join = "character", source_record_json = "raw")
  fields <- external_fields(origins, c(required, names(projected)))
  kinds <- stats::setNames(vapply(fields, function(field) {
    if (field %in% names(projected)) return(projected[[field]])
    report_column_kind(lapply(origins, `[[`, field), field)
  }, ""), fields)
  sort_fields <- report_sort_fields(fields)
  order <- if (any(kinds[sort_fields] %in% c("list", "raw"))) seq_along(origins) else
    do.call(base::order, c(lapply(sort_fields, function(field) as.character(
      report_column(lapply(origins, `[[`, field), kinds[[field]]))), list(method = "radix", na.last = TRUE)))
  report_write_batches(length(origins), kinds, function(indices) {
    rows <- lapply(origins[order[indices]], project_row)
    stats::setNames(lapply(fields, function(field)
      report_column(lapply(rows, `[[`, field), kinds[[field]])), fields)
  }, path, format)
}

report_write_indexed_origins <- function(view, ids, project_row, required, path, format,
                                         project_page = function(rows) lapply(rows, project_row)) {
  with_merged_runtime_origins(view, function(get, visit) {
    replay <- function(indices) project_page(get(ids[indices]))
    produce <- if (identical(ids, view$ids)) function(emit) visit(function(page) {
      for (row in project_page(page)) emit(row)
    }) else function(emit) {
      if (length(ids)) for (start in seq.int(1L, length(ids), by = 256L)) {
        indices <- seq.int(start, min(start + 255L, length(ids)))
        for (row in replay(indices)) emit(row)
      }
    }
    report_spool_rows(produce, required, path, format, replay)
  })
}

report_write_evidence <- function(raw, path, format) {
  # Infer the same table-wide kinds through one sequential pass. Leading
  # batches with only NULL measurements cannot determine the column type.
  kinds <- list()
  evidence_apply(raw, "event_evidence", function(batch) {
    fields <- external_fields(batch, character())
    for (field in fields) {
      values <- lapply(batch, `[[`, field)
      if (all(lengths(values) == 0L) && all(vapply(values, is.null, TRUE))) next
      kind <- report_column_kind(values, field)
      old <- kinds[[field]]
      kinds[[field]] <<- if (is.null(old) || identical(old, kind)) kind else
        if ("list" %in% c(old, kind)) "list" else "character"
    }
  })
  samples <- evidence_keys(raw, "event_evidence", "sample_id")
  events <- evidence_keys(raw, "event_evidence", "event_id")
  if (!length(events)) return(report_write_table(report_frame(list(), "event_id"), path, format))
  # All Event records use the same schema, including explicit NULL fields.
  # Retain fields whose values were always missing just like report_frame().
  reader <- evidence_accessor(raw, "event_evidence")
  on.exit(reader$close(), add = TRUE)
  fields <- external_fields(list(reader$at(1L)), c(names(kinds), "source_record_json"))
  kinds$source_record_json <- "raw"
  kinds <- stats::setNames(vapply(fields, function(field) {
    value <- kinds[[field]]
    if (is.null(value)) "character" else value
  }, ""), fields)
  order <- order(samples, events, method = "radix", na.last = TRUE)
  report_write_batches(length(events), kinds, function(indices) {
    records <- lapply(order[indices], function(i) report_with_raw(reader$at(i), defer = TRUE))
    stats::setNames(lapply(fields, function(field)
      report_column(lapply(records, `[[`, field), kinds[[field]])), fields)
  }, path, format)
}

report_write_batches <- function(n, kinds, get_columns, path, format, batch_size = NULL) {
  encode <- function(col) {
    if (inherits(col, "neo_report_raw_column")) return(vapply(col, function(v)
      if (is.null(v)) NA_character_ else report_json(v[[1L]]), ""))
    if(is.list(col))return(vapply(col,report_json,""))
    if(is.numeric(col)) {
      values <- sprintf("%.17g", col)
      values[is.na(col)] <- NA_character_
      return(values)
    }
    if(is.logical(col))return(ifelse(is.na(col),NA_character_,ifelse(col,"true","false")))
    as.character(col)
  }
  size <- if (is.null(batch_size)) getOption("Neoantimon2.record_batch", 4096L) else batch_size
  started <- proc.time()
  progress <- getOption("Neoantimon2.report_progress")
  output <- path
  if (format == "tsv-gzip") {
    output <- gzfile(path, "wb", compression = report_storage(format)$compression_level)
    on.exit(if (inherits(output, "connection")) try(close(output), silent = TRUE))
  }
  # Subset each column without dropping the lazy JSON representation.
  starts <- seq.int(1L, max(1L, n), by = size)
  for (start in starts) {
    end <- min(n, start + size - 1L)
    rows <- if (end >= start) seq.int(start, end) else integer()
    detail <- list(table = basename(path), rows = length(rows), row_end = end)
    enc <- report_measure("report_tsv_encode", Map(function(part, kind) {
      if (kind == "raw") class(part) <- "neo_report_raw_column"
      encode(part)
    }, get_columns(rows), kinds), detail)
    report_measure("report_tsv_write", {
      flat <- as.data.frame(enc,check.names=FALSE,stringsAsFactors=FALSE)
      utils::write.table(flat,output,sep="\t",quote=TRUE,qmethod="double",row.names=FALSE,na="",
        append = start > 1L, col.names = start == 1L)
    }, detail)
    run_progress(progress, "report_serialization", "UPDATE", started,
      c(detail, list(bytes = unname(file.info(path)$size))))
  }
  if (format == "tsv-gzip") {
    report_measure("report_tsv_close",
      withCallingHandlers(close(output), warning = function(w) stop(conditionMessage(w))),
      list(table = basename(path), rows = n))
    output <- path
  }
  detail <- list(table = basename(path), rows = n)
  sha <- report_measure("report_table_hash", external_sha(path), detail)
  encodings <- c(raw = "string", list = "JSON", json_text = "JSON",
    numeric = "JSON_number", logical = "boolean", character = "string")
  list(file=basename(path),rows=n,sha256=sha,bytes=unname(file.info(path)$size),
    columns=lapply(names(kinds),function(f)list(name=f,encoding=unname(encodings[kinds[[f]]]))))
}

#' Complete read-only Event/peptide/pMHC/Origin reporting
#' @param project A completed local neo_project. Ordinary multi-sample projects
#'   and core/source/long-read namespaces are supported. For longitudinal aggregate
#'   handles, report the underlying sample projects individually.
#' @param dir New directory outside all source project/repository/input paths;
#'   NULL returns the reporting tables in memory only.
#' @param analyses Explicit list of existing external analysis handles or IDs.
#'   No analyses are discovered, imported or executed automatically.
#' @param candidate_id Optional exact candidate IDs for a bounded report. All
#'   original Events remain visible; Origins/links are bounded to these candidates.
#' @param yield_plan Optional existing neo_experimental_yield object, retained
#'   unchanged, including all alternative HLA pairs.
#' @param external_channels Optional list of named exact channel selectors for
#'   representatives only. NULL reports each distinct selected-analysis channel
#'   separately. Long predictions always retain every selected-analysis record.
#' @param reference,endpoint,assay Optional explicit experimental reference and
#'   exact evidence scope, or reuse the reference already supplied in yield_plan.
#' @param format File storage format. `"tsv"` preserves the default output;
#'   `"tsv-gzip"` writes reversible gzip-compressed TSV files and requires `dir`.
#' @return A neo_report_bundle list with tables, versioned manifest and optional path.
#' @export
neo_report_bundle <- function(project, dir = NULL, analyses = list(), candidate_id = NULL,
    yield_plan = NULL, external_channels = NULL, reference = NULL, endpoint = NULL, assay = NULL,
    format = "tsv") {
  report_bundle(project, dir, analyses, candidate_id, yield_plan, external_channels,
    reference, endpoint, assay, format = format)
}

report_bundle <- function(project, dir = NULL, analyses = list(), candidate_id = NULL,
    yield_plan = NULL, external_channels = NULL, reference = NULL, endpoint = NULL, assay = NULL,
    snapshot = report_measure("report_read_snapshot", read_runtime_snapshot(project)),
    raw = report_measure("report_read_evidence", input_evidence_open(project)),
    native = NULL,
    runs = report_measure("report_read_predictions", somatic_prediction_runs(project, indexed = !return_tables)),
    return_tables = TRUE, format = "tsv") {
  format <- report_format(format)
  if (is.null(dir) && format != "tsv") stop("A target is required for a compressed report")
  if(longitudinal_aggregate(project))stop("Report underlying longitudinal sample projects individually; aggregate export is not supported in result-report-0.1.0")
  if (!return_tables && is.null(dir)) stop("A target is required for a streamed report")
  if (!is.null(dir)) {
    yield_text(dir,"Reporting target directory")
    target<-resolve_path(dir)
    forbidden<-c(project$path,project$config$paths$repository,
      vapply(project$inputs,`[[`,"","resolved_path"),
      vapply(Filter(function(r)!is.null(r$resolved_path),project$resources),`[[`,"","resolved_path"))
    forbidden<-forbidden[!is.na(forbidden)&nzchar(forbidden)]
    if(any(vapply(forbidden,function(p)within_path(target,resolve_path(p))||within_path(resolve_path(p),target),TRUE)))
      stop("Reporting output must not overlap source project/repository/inputs/references")
    if(file.exists(target))stop("Reporting target already exists; use a fresh directory")
    dir.create(dirname(target),recursive=TRUE,showWarnings=FALSE)
    tmp<-tempfile(".report-",tmpdir=dirname(target));if(!dir.create(tmp))stop("Cannot create report staging directory")
    on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  }
  emit_table <- if (return_tables) function(name, table) table else function(name, table) {
    table <- report_measure("report_frame", table, list(table = name))
    table <- report_measure("report_sort", report_sort_table(name, table), list(table = name))
    report_write_table(table, report_table_path(tmp, name, format), format)
  }
  indexed_native <- is.null(native) && !return_tables && report_native_view_allowed(project, snapshot)
  source <- source_read(project, materialize_hypotheses = return_tables ||
    longitudinal_aggregate(project), report_projection = indexed_native)
  if (indexed_native) {
    native <- report_measure("report_read_native", report_native_view(project, snapshot, source, raw, runs))
    on.exit(native$close(), add = TRUE)
  } else if (is.null(native)) {
    native <- report_measure("report_read_native", results_from_snapshot(project, snapshot, raw = raw, runs = runs))
  }
  graph<-report_measure("report_read_graph",
    external_graph(project, snapshot, raw, include_core_peptides = FALSE, report_extensions = TRUE,
      source = source, display = !indexed_native))
  if(!is.list(analyses))stop("analyses must be an explicit list of existing analysis handles or IDs")
  external<-lapply(analyses,function(a)external_analysis_read(a,project))
  ids<-vapply(external,function(a)a$manifest$analysis_id,"")
  if(anyDuplicated(ids))stop("Select each external analysis once")
  if(length(ids))external<-external[order(ids,method="radix")]
  emit_rows <- if (!return_tables && (indexed_native ||
      max(runtime_event_count(graph$events), length(graph$origins), sum(vapply(runs, function(run)
        prediction_count(run, "evidence") + prediction_count(run, "snv_pairs"), 0))) >= 10000L))
    function(name, produce, required, replay = NULL) report_measure("report_spooled_table",
      report_spool_rows(produce, required, report_table_path(tmp, name, format), format, replay),
      list(table = name))
  link_store <- if (indexed_native) report_link_store(tmp)
  if (!is.null(link_store)) on.exit(link_store$close(), add = TRUE)
  out<-report_measure("report_construct", report_construct(graph,native,runs,external,
    if (is.null(raw)) somatic_read_sidecar(project, materialize = FALSE)$raw else raw,
    yield_plan,candidate_id,external_channels,reference,endpoint,assay,
    defer_raw = !return_tables, emit_table = emit_table,
    emit_origins = if (!is.null(graph$origin_view)) function(origins, project_row, required, project_page)
      report_measure("report_indexed_origin_batches", report_write_indexed_origins(
        graph$origin_view, names(origins), project_row, required, report_table_path(tmp, "origins", format), format,
        if (is.null(project_page)) function(rows) lapply(rows, project_row) else project_page))
    else if (!return_tables && length(graph$origins) >= 10000L)
      function(origins, project_row, required, project_page) report_measure("report_origin_batches",
        report_write_origins(origins, project_row, required, report_table_path(tmp, "origins", format), format)),
    emit_evidence = if (!return_tables) function(raw)
      report_measure("report_evidence_batches",
        report_write_evidence(raw, report_table_path(tmp, "molecular_event_evidence", format), format)),
    emit_rows = emit_rows, link_store = link_store,
    candidate_links = if (indexed_native) function(candidates, origins)
      report_candidate_link_store(candidates, origins, tmp, format)))
  if (!is.null(link_store)) link_store$close()
  out$tables <- report_measure("report_construct_additional_tables", {
    tables <- out$tables
    selection <- out$selection
    if (any(vapply(runs, function(run) prediction_has(run, "snv_pairs"), TRUE))) {
      required <- c("candidate_id", "origin_id", "status", "reason", "mutant_sequence",
        "wild_type_sequence", "mhc_key", "prediction_run_id")
      if (is.null(emit_rows)) {
        pairs <- unlist(lapply(runs, prediction_collect, field = "snv_pairs", prototype = list(NULL)), recursive = FALSE)
        pairs <- pairs[vapply(pairs, `[[`, "", "candidate_id") %in% selection$candidates]
        tables$snv_prediction_pairs <- emit_table("snv_prediction_pairs", report_frame(pairs, required))
      } else {
        member <- external_value_index(selection$candidates, rep(list(TRUE), length(selection$candidates)))
        tables$snv_prediction_pairs <- emit_rows("snv_prediction_pairs", function(emit) {
          for (run in runs) prediction_visit(run, "snv_pairs", function(rows) {
            for (pair in rows) if (isTRUE(member[[pair$candidate_id]])) emit(pair)
          })
        }, required)
      }
    }
    declared_source <- Filter(function(i) i$input_role %in%
      c("somatic_sv_vcf", "transcript_scan", "nucleic_acid_fragment"), project$inputs)
    if (length(declared_source)) {
      required <- c("source_event_id", "transcript_structure_id", "status")
      hypotheses <- graph$annotations$source$hypotheses
      keep <- function(h) is.null(candidate_id) ||
        report_event_ref("source", h$source_event_id) %in% selection$source_refs
      if (inherits(hypotheses, "neo_source_hypothesis_store")) {
        produce <- function(emit) {
          n <- source_hypothesis_visit(hypotheses, function(rows) {
            for (row in rows) if (keep(row)) emit(external_plain(row))
            FALSE
          })
          if (n != hypotheses$count) stop("Source hypothesis inventory mismatch")
        }
        path <- report_table_path(tmp, "source_hypotheses", format)
        size <- external_export_page_size(hypotheses$max_record_bytes)
        tables$source_hypotheses <- source_hypothesis_connection(hypotheses, function(db) {
          replay <- if (is.null(candidate_id)) function(ordinal)
            lapply(source_hypothesis_get(db, ordinal), external_plain)
          report_spool_rows(produce, required, path, format, replay, batch_size = size)
        })
      } else {
        hypotheses <- external_annotation_records(graph, "source", "hypotheses")
        tables$source_hypotheses <- emit_table("source_hypotheses",
          report_frame(Filter(keep, hypotheses), required))
      }
    }
    if (length(peptide_fasta_inputs(project))) {
      supplied <- peptide_read(project, c("statuses", "origins"))
      status <- Filter(function(s) !is.null(s$input_id) &&
        (is.null(candidate_id) || s$origin_id %in% selection$origins), supplied$statuses)
      origin_index <- external_value_index(vapply(supplied$origins, `[[`, "", "origin_id"), supplied$origins)
      status <- lapply(status, function(s) {
        s$peptide_sequence <- origin_index[[s$origin_id]]$peptide_sequence
        s
      })
      tables$supplied_peptide_status <- emit_table("supplied_peptide_status", report_frame(status,
        c("origin_id", "input_id", "record_id", "peptide_sequence", "peptide_length", "status", "reason")))
    }
    if (any(vapply(external, function(a) !is.null(a$payload$reference_percentiles), TRUE))) {
      # One derived row per measurement; candidate IDs retain fan-out associations.
      selected_ids <- selection$candidates
      calibration <- unlist(lapply(external, function(a) lapply(Filter(function(r)
        any(unlist(r$candidate_ids) %in% selected_ids), a$payload$reference_percentiles),
        function(r) c(list(analysis_id = a$manifest$analysis_id), r))), recursive = FALSE)
      tables$external_reference_percentiles <- emit_table("external_reference_percentiles", report_frame(calibration,
        c("analysis_id", "evidence_id", "candidate_ids", "reference_percentile", "status", "reason")))
    }
    tables
  })
  manifest<-c(list(contract=report_version(),schema_version="0.1.0",
    package_version=as.character(utils::packageVersion("Neoantimon2")),
    peptide_scope=peptide_scope_summary(peptide_policy(project$config$peptides)),
    project_run_id=project$run_id,project_analysis_id=project$analysis_id,
    source_manifest=list(path=manifest_file(project$path),sha256=external_sha(manifest_file(project$path))),
    external_analyses=lapply(external,function(a)list(analysis_id=a$manifest$analysis_id,
      manifest=a$manifest,path=a$path,policy=a$payload$policy)),
    native_run_metadata=lapply(runs,function(r)r[intersect(c("run_id","provider","task","predictor_version","model_version","model_identity","capability"),names(r))]),
    explicit_external_selectors=external_channels),out$metadata)
  if (return_tables) out$tables <- report_measure("report_sort", {
    tables <- out$tables
    for (n in names(tables)) tables[[n]] <- report_sort_table(n, tables[[n]])
    tables
  })
  if (is.null(dir)) return(structure(list(tables=out$tables,manifest=manifest,path=NULL),class="neo_report_bundle"))
  if (format != "tsv") manifest$storage <- report_storage(format)
  manifest$tables <- if (!return_tables) unname(out$tables) else
    lapply(names(out$tables), function(n)
      report_write_table(out$tables[[n]], report_table_path(tmp, n, format), format))
  report_measure("report_manifest", {
    manifest$report_id<-paste0("report-bundle:",report_hash(manifest))
    writeLines(report_json(manifest),file.path(tmp,"manifest.json"),useBytes=TRUE)
    jsonlite::read_json(file.path(tmp,"manifest.json"))
  })
  report_measure("report_verify_hashes", {
    report_check_storage(manifest, format)
    for(t in manifest$tables)if(!identical(external_sha(file.path(tmp,t$file)),t$sha256))stop("Reporting integrity failure")
    source_store <- graph$origin_view$source
    if (!is.null(source_store) && !identical(external_sha(source_store$path), source_store$checksum))
      stop("Source Origin store changed during reporting")
  })
  if(!file.rename(tmp,target))stop("Cannot store report atomically")
  result <- list(path = target, tables = if (return_tables) out$tables else NULL, manifest = manifest)
  if (indexed_native) result$candidate_summary <- native$summary()
  structure(result, class = "neo_report_bundle")
}
