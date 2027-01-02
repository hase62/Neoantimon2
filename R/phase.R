# T007 interprets source assertions. All side labels are local to a block.
phase_hash <- function(x) digest::digest(charToRaw(canonical_bytes(x)),
  algo = "sha256", serialize = FALSE)

phase_format <- function(source) {
  raw <- source$raw_format
  if (is.null(raw)) return(list())
  tryCatch(event_vcf_format(raw), error = function(e) list())
}

phase_genotype <- function(token, alt_count) {
  if (is.null(token) || identical(token, ".") || !nzchar(token))
    return(list(state = "MISSING", alleles = NULL))
  if (grepl("[/|]", token) && grepl("[/]", token) && grepl("[|]", token))
    return(list(state = "MALFORMED", alleles = NULL))
  sep <- if (grepl("|", token, fixed = TRUE)) "|" else if (grepl("/", token, fixed = TRUE)) "/" else NULL
  parts <- if (is.null(sep)) token else strsplit(token, sep, fixed = TRUE)[[1L]]
  if (length(parts) != 2L || any(!grepl("^[0-9]+$", parts)))
    return(list(state = "NON_DIPLOID_OR_INCOMPLETE", alleles = NULL))
  alleles <- suppressWarnings(as.numeric(parts))
  if (any(!is.finite(alleles)) || any(alleles > alt_count) || any(alleles > 2147483647))
    return(list(state = "INVALID_INDEX", alleles = NULL))
  list(state = if (identical(sep, "|")) "PHASED" else "UNPHASED",
       alleles = as.integer(alleles))
}

phase_side <- function(alleles, selected) {
  hits <- which(alleles == selected)
  if (!length(hits)) "ABSENT" else if (length(hits) == 2L) "BOTH"
  else if (hits == 1L) "LEFT" else "RIGHT"
}

phase_source_assertions <- function(row, source) {
  if (!identical(source$format, "VCF") || is.null(row$contig)) return(list())
  fmt <- phase_format(source)
  alt_count <- length(source$original$alts)
  selected <- source$selected_alt_index
  if (is.null(selected) || length(selected) != 1L || selected < 1L || selected > alt_count)
    return(list(list(status = "INVALID_INDEX", input_id = source$input_id)))
  gt <- phase_genotype(fmt$GT, alt_count)
  pgt <- phase_genotype(fmt$PGT, alt_count)
  has_pid <- !is.null(fmt$PID) && nzchar(fmt$PID) && fmt$PID != "."
  has_ps <- !is.null(fmt$PS) && nzchar(fmt$PS) && fmt$PS != "."
  record_key <- paste0("record:", phase_hash(list(input_id = source$input_id,
    original = source$original, raw_format = source$raw_format)))
  base <- list(input_id = source$input_id, source_record = record_key,
    caller = source$caller,
    selected_alt_index = as.integer(selected), raw_gt = fmt$GT,
    raw_ps = fmt$PS, raw_pid = fmt$PID, raw_pgt = fmt$PGT)
  if (identical(source$gt_phase_supported, FALSE))
    return(list(c(base, list(status = "NON_DIPLOID_OR_INCOMPLETE",
      genotype_state = "UNKNOWN", mechanism = NULL, block_id = NULL, local_side = NULL))))
  invalid_pgt <- has_pid && !is.null(fmt$PGT) && pgt$state != "PHASED"
  incompatible <- has_pid && pgt$state == "PHASED" && !is.null(gt$alleles) &&
    !identical(sort(gt$alleles), sort(pgt$alleles))
  opposite <- has_pid && pgt$state == "PHASED" && gt$state == "PHASED" &&
    !identical(gt$alleles, pgt$alleles)
  if (invalid_pgt || incompatible || opposite)
    return(list(c(base, list(status = "CONFLICT", genotype_state = "UNKNOWN",
      mechanism = NULL, block_id = NULL, local_side = NULL))))
  make <- function(genotype, mechanism, tag) {
    side <- phase_side(genotype$alleles, selected)
    scope <- if (is.null(tag)) record_key else tag
    namespace <- list(input_id = source$input_id, patient_id = row$patient_id,
      sample_id = row$sample_id, vcf_sample = source$sample_id,
      contig = row$contig, mechanism = mechanism)
    block_id <- paste0("block:", phase_hash(c(namespace, list(scope = scope))))
    c(base, list(status = "INTERPRETABLE", genotype_state = side,
      mechanism = mechanism, block_id = block_id, local_side =
        if (side %in% c("LEFT", "RIGHT")) side else NULL,
      namespace = paste0("namespace:", phase_hash(namespace)), block_label = tag))
  }
  out <- list()
  if (gt$state == "PHASED") out[[length(out) + 1L]] <- make(gt, "GT_PS", if (has_ps) fmt$PS else NULL)
  if (has_pid && pgt$state == "PHASED") out[[length(out) + 1L]] <- make(pgt, "PGT_PID", fmt$PID)
  if (length(out)) return(out)
  state <- if (gt$state == "UNPHASED") "UNPHASED" else gt$state
  list(c(base, list(status = state, genotype_state = if (is.null(gt$alleles))
    "UNKNOWN" else phase_side(gt$alleles, selected), mechanism = NULL,
    block_id = NULL, local_side = NULL)))
}

phase_marker_key <- function(row) phase_hash(list(patient_id = row$patient_id,
  sample_id = row$sample_id, assembly = row$genome_assembly,
  contig = row$contig, pos = row$pos, ref = row$ref, alt = row$alt))

phase_assertion_key <- function(x) canonical_bytes(x[c("input_id", "source_record",
  "selected_alt_index", "mechanism", "block_id", "local_side", "status")])

phase_sort <- function(xs, key) {
  if (!length(xs)) return(list())
  xs[order(vapply(xs, key, ""), method = "radix")]
}

phase_conflicted_assertions <- function(assertions) {
  if (any(vapply(assertions, function(a) identical(a$status, "CONFLICT"), TRUE))) return(TRUE)
  usable <- Filter(function(a) identical(a$status, "INTERPRETABLE"), assertions)
  if (length(usable) < 2L) return(FALSE)
  groups <- split(usable, vapply(usable, `[[`, "", "input_id"))
  any(vapply(groups, function(group) {
    states <- unique(vapply(group, `[[`, "", "genotype_state"))
    if (any(states %in% c("BOTH", "ABSENT")) &&
        any(states %in% c("LEFT", "RIGHT"))) return(TRUE)
    by_block <- split(group, vapply(group, `[[`, "", "block_id"))
    any(vapply(by_block, function(block)
      length(unique(vapply(block, `[[`, "", "genotype_state"))) > 1L, TRUE))
  }, TRUE))
}

phase_marker_groups <- function(rows, assertions = NULL) {
  ids <- vapply(seq_along(rows), function(i) {
    row <- rows[[i]]
    current <- if (is.null(assertions)) row$event_details_json$phase_assertions else phase_assertion_get(assertions, i)
    if (any(vapply(current, function(a) a$status %in% c("CONFLICT", "INTERPRETABLE"), TRUE)))
      phase_marker_key(row) else ""
  }, "")
  keep <- which(nzchar(ids))
  split(keep, ids[keep])
}

phase_marker_anchors <- function(rows, marker, assertions = NULL) {
  observed <- unlist(lapply(seq_along(rows), function(i) {
    row <- rows[[i]]
    current <- if (is.null(assertions)) row$event_details_json$phase_assertions else assertions[[i]]
    usable <- Filter(function(a) a$status %in% c("CONFLICT", "INTERPRETABLE"), current)
    lapply(usable, function(a) list(marker = marker, event_id = row$event_id,
      block_id = a$block_id, input_id = a$input_id, side = a$local_side,
      source_record = a$source_record, mechanism = a$mechanism,
      state = if (a$status == "CONFLICT") "CONFLICT" else a$genotype_state))
  }), recursive = FALSE, use.names = FALSE)
  input <- vapply(observed, `[[`, "", "input_id")
  state <- vapply(observed, `[[`, "", "state")
  first <- match(input, input)
  conflict <- unique(first[state != state[first]])
  sided <- vapply(observed, function(a) !is.null(a$side), TRUE)
  observed[sided & state %in% c("LEFT", "RIGHT") & !first %in% conflict]
}

# Cross two eligible classes only after excluding identical blocks. Groups
# are traversed once and every eligible anchor pair retains its own evidence.
phase_anchor_pairs <- function(by_class, emit) {
  if (length(by_class) < 2L ||
      length(unique(unlist(lapply(by_class, names), use.names = FALSE))) < 2L)
    return(invisible(NULL))
  for (i in seq_len(length(by_class) - 1L)) for (j in seq.int(i + 1L, length(by_class))) {
    left <- by_class[[i]]; right <- by_class[[j]]
    for (a in names(left)) for (b in names(right)) {
      if (identical(a, b)) next
      for (x in left[[a]]) for (y in right[[b]]) emit(x, y, a, b)
    }
  }
  invisible(NULL)
}

phase_evidence_by_edge <- function(rows, markers, tick, assertions = NULL) {
  by_edge <- new.env(hash = TRUE, parent = emptyenv())
  n <- 0L
  # Spilled assertions are consumed in first-Event order to avoid random page
  # reads. Edge and anchor output is sorted independently below.
  marker_order <- if (inherits(assertions, "neo_phase_assertions"))
    order(vapply(markers, `[[`, 0L, 1L), method = "radix") else seq_along(markers)
  for (position in seq_along(marker_order)) {
    i <- marker_order[[position]]
    tick(position, list(markers_processed = position - 1L, anchor_evidence = n))
    candidates <- markers[[i]]
    group <- phase_marker_anchors(rows[candidates], names(markers)[[i]],
      phase_assertion_subset(assertions, candidates))
    if (length(group) < 2L) next
    inputs <- split(group, vapply(group, `[[`, "", "input_id"))
    by_block <- function(x) split(x, vapply(x, `[[`, "", "block_id"))
    emit <- function(a, b, left, right, kind = "SHARED_MARKER") {
      pair <- sort(c(left, right), method = "radix")
      key <- paste(pair, collapse = "/")
      n <<- n + 1L
      if (n %% 128L == 0L)
        tick(n, list(markers_processed = position - 1L, anchor_evidence = n))
      anchor <- list(source_block = pair[[1L]], target_block = pair[[2L]],
        orientation = if (identical(a$side, b$side)) "SAME" else "FLIPPED",
        evidence = kind, marker = a$marker,
        anchor_event_ids = as.list(sort(unique(c(a$event_id, b$event_id)), method = "radix")),
        source_records = as.list(sort(c(a$source_record, b$source_record), method = "radix")))
      # Most edges have one anchor. Allocate a growable bucket only when
      # several markers or mechanisms actually share the edge.
      bucket <- by_edge[[key]]
      if (is.null(bucket)) by_edge[[key]] <- anchor else if (is.environment(bucket))
        bucket$anchors[[length(bucket$anchors) + 1L]] <- anchor
      else {
        entry <- new.env(hash = FALSE, parent = emptyenv())
        entry$anchors <- list(bucket, anchor)
        by_edge[[key]] <- entry
      }
    }
    if (length(inputs) > 1L) phase_anchor_pairs(lapply(inputs, by_block), emit)
    for (input in inputs) {
      if (length(input) < 2L) next
      mechanism <- vapply(input, `[[`, "", "mechanism")
      if (all(mechanism == mechanism[[1L]])) next
      records <- split(seq_along(input), vapply(input, `[[`, "", "source_record"))
      for (record in records) {
        if (length(record) < 2L) next
        groups <- split(input[record], mechanism[record])
        if (length(groups) > 1L) phase_anchor_pairs(lapply(groups, by_block),
          function(a, b, left, right) emit(a, b, left, right, "SOURCE_ASSERTION"))
      }
    }
  }
  list(groups = by_edge, anchor_count = n)
}

phase_orientations <- function(rows, project = NULL, assertions = NULL) {
  markers <- run_progress_stage(project, "phase_marker_grouping", phase_marker_groups(rows, assertions),
    detail = function(result) list(markers = length(result), rows_indexed = sum(lengths(result))))
  evidence <- run_progress_stage(project, "phase_anchor_evidence",
    phase_evidence_by_edge(rows, markers, run_progress_tick(project, "phase_anchor_evidence"), assertions),
    detail = function(result) list(anchor_evidence = result$anchor_count))
  if (!evidence$anchor_count) return(list())
  markers <- NULL
  edges <- run_progress_stage(project, "phase_edge_grouping", {
    groups <- evidence$groups
    edges <- lapply(ls(groups, sorted = FALSE), function(key) {
      bucket <- groups[[key]]
      group <- if (is.environment(bucket)) phase_sort(bucket$anchors, canonical_bytes) else list(bucket)
      rm(list = key, envir = groups)
      orientations <- unique(vapply(group, `[[`, "", "orientation"))
      list(kind = "block_orientation", source_block = group[[1L]]$source_block,
        target_block = group[[1L]]$target_block,
        orientation = if (length(orientations) == 1L) orientations[[1L]] else "CONFLICT",
        evidence = group[[1L]]$evidence, anchors = group)
    })
    phase_sort(unname(edges), function(x) paste(x$source_block, x$target_block))
  }, detail = function(result) list(edges = length(result)))
  evidence <- NULL
  run_progress_stage(project, "phase_conflict_resolution", {
    source <- vapply(edges, `[[`, "", "source_block")
    target <- vapply(edges, `[[`, "", "target_block")
    nodes <- unique(c(source, target))
    wanted <- match(vapply(edges, `[[`, "", "orientation"), c("SAME", "FLIPPED")) - 1L
    bad <- .Call(neo_phase_conflicts, match(source, nodes), match(target, nodes),
      wanted, length(nodes))
    shared <- vapply(edges, function(e) identical(e$evidence, "SHARED_MARKER"), TRUE)
    for (i in which(bad & shared)) edges[[i]]$orientation <- "CONFLICT"
    edges
  }, detail = function(result) list(blocks = length(nodes), edges = length(result),
    conflicts = sum(vapply(result, function(e) e$orientation == "CONFLICT", TRUE))))
}

phase_event_assertions <- function(row) {
  assertions <- unlist(lapply(row$event_details_json$source_records,
    function(source) phase_source_assertions(row, source)), recursive = FALSE)
  phase_sort(assertions, phase_assertion_key)
}

phase_event_annotation <- function(row, assertions) {
  row$event_details_json$phase_assertions <- assertions
  usable <- Filter(function(a) identical(a$status, "INTERPRETABLE") &&
    !identical(a$genotype_state, "ABSENT"), assertions)
  conflict <- phase_conflicted_assertions(assertions)
  row["phase_status"] <- list(if (row$event_type == "SEQUENCE") "NOT_APPLICABLE"
    else if (conflict) "NOT_EVALUABLE"
    else if (length(usable)) "EVALUATED" else "NOT_PROVIDED")
  blocks <- sort(unique(vapply(usable, `[[`, "", "block_id")), method = "radix")
  namespaces <- sort(unique(vapply(usable, `[[`, "", "namespace")), method = "radix")
  row["phase_set"] <- list(if (length(blocks) == 1L) blocks else NULL)
  row["phase_namespace"] <- list(if (length(namespaces) == 1L) namespaces else NULL)
  if (conflict) row <- phase_uncertain_warning(row)
  row
}

phase_uncertain_warning <- function(row) {
  row$event_warning_codes <- as.list(sort(unique(c(
    unlist(row$event_warning_codes), "PHASE_UNCERTAIN")), method = "radix"))
  row
}

phase_assertion_projection <- function(rows, project) {
  total <- 0
  tick <- run_progress_tick(project, "phase_assertion_generation")
  run_progress_stage(project, "phase_assertion_generation", if (phase_assertion_should_spool(rows))
    phase_assertion_spool(rows, tick) else lapply(seq_along(rows), function(i) {
    assertions <- phase_event_assertions(rows[[i]])
    total <<- total + length(assertions)
    tick(i, list(events_processed = i, assertions = total))
    assertions
  }), detail = function(result) list(events = length(rows),
    assertions = if (inherits(result, "neo_phase_assertions")) result$total else total))
}

phase_edge_assignments <- function(edges, rows) {
  if (!length(edges)) return(list())
  least_anchor <- vapply(edges, function(edge) sort(unique(unlist(
    lapply(edge$anchors, `[[`, "anchor_event_ids"))), method = "radix")[[1L]], "")
  owners <- match(least_anchor, vapply(rows, `[[`, "", "event_id"))
  if (anyNA(owners)) stop("Phase edge anchor missing")
  split(seq_along(edges), owners)
}

phase_event_links <- function(row, edges) {
  row$phase_links_json <- phase_sort(c(row$phase_links_json, edges),
    function(x) paste(x$source_block, x$target_block))
  if (any(vapply(row$phase_links_json, function(x) identical(x$orientation, "CONFLICT"), TRUE)))
    row <- phase_uncertain_warning(row)
  row
}

phase_event_projection <- function(rows, project = NULL) {
  assertions <- phase_assertion_projection(rows, project)
  completed <- FALSE
  on.exit(if (!completed) phase_assertion_close(assertions), add = TRUE)
  edges <- phase_orientations(rows, project, assertions)
  owned <- run_progress_stage(project, "phase_edge_ownership",
    phase_edge_assignments(edges, rows), detail = list(events = length(rows), edges = length(edges)))
  result <- list(assertions = assertions, edges = edges,
    ownership = external_value_index(names(owned), unname(owned)))
  completed <- TRUE
  result
}

phase_project_event <- function(row, i, projection) {
  identity <- c("event_id", "event_key", "canonical_event", "event_role", "contig", "pos", "ref", "alt")
  original <- row[identity]
  row <- phase_event_annotation(row, phase_assertion_get(projection$assertions, i))
  row <- phase_event_links(row, projection$edges[projection$ownership[[as.character(i)]]])
  if (!identical(original, row[identity])) stop("Phase resolution changed event identity")
  row
}

phase_apply_projection <- function(input, projection) {
  on.exit(phase_assertion_close(projection$assertions), add = TRUE)
  rows <- input$events
  input$events <- NULL
  for (i in seq_along(rows)) rows[[i]] <- phase_project_event(rows[[i]], i, projection)
  rows
}

phase_resolve_events <- function(rows, project = NULL) {
  if (!length(rows)) return(rows)
  projection <- phase_event_projection(rows, project)
  on.exit(phase_assertion_close(projection$assertions), add = TRUE)
  result <- lapply(seq_along(rows), function(i) phase_project_event(rows[[i]], i, projection))
  run_progress_stage(project, "phase_validation", validate_table(result, "events"),
    detail = list(events = length(result)))
  result
}

# A large Event checkpoint already bound the original unique IDs. Projection
# cannot change the primary key. Each emitted row is validated against the schema.
phase_write_projected <- function(rows, path, project = NULL) {
  if (!is.null(names(rows))) stop("Table must be array of records")
  contract <- schema_contract()
  def <- contract$tables$events
  fields <- vapply(def$fields, `[[`, "", "name")
  primary <- unlist(def$primary_key, use.names = FALSE)
  keys <- if (identical(primary, "event_id")) vapply(rows, `[[`, "", "event_id") else
    vapply(rows, function(row) canonical_bytes(unname(row[primary])), "")
  if (identical(primary, "event_id")) {
    keys <- stringi::stri_trans_nfc(enc2utf8(keys))
    if (anyNA(keys)) stop("Invalid UTF-8")
  }
  if (anyDuplicated(keys)) stop("events: duplicate primary key")
  projection <- phase_event_projection(rows, project)
  completed <- FALSE
  on.exit(if (!completed) phase_assertion_close(projection$assertions), add = TRUE)
  tick <- run_progress_tick(project, "phase_json_write")
  atomic_json(list(), path, fragments = function(emit, encode, leaf_bytes) {
    json_write_array_batches(function(accept) {
      for (start in seq.int(1L, length(rows), by = 128L)) {
        end <- min(start + 127L, length(rows))
        page <- lapply(seq.int(start, end), function(i) {
          row <- phase_project_event(rows[[i]], i, projection)
          validate_record(row, def, contract, paste0("events[", i, "]"), fields)
          row
        })
        accept(page)
        tick(end, list(events_processed = end, events = length(rows)))
      }
    }, emit, encode, leaf_bytes)
  })
  completed <- TRUE
  invisible(projection)
}

# Internal T008 handoff: derive a relation without materializing all pairs.
phase_relation_index <- function(rows) {
  # Only relations use this graph. Keep anchor proofs on the Event records
  # rather than building endpoint lists of the full proof records again.
  count <- sum(vapply(rows, function(row) length(row$phase_links_json), 0L))
  source <- target <- evidence <- character(count)
  flipped <- logical(count)
  n <- 0L
  for (row in rows) {
    for (edge in row$phase_links_json) {
      if (!identical(edge$kind, "block_orientation") || edge$orientation == "CONFLICT") next
      n <- n + 1L
      source[[n]] <- edge$source_block
      target[[n]] <- edge$target_block
      evidence[[n]] <- edge$evidence
      flipped[[n]] <- edge$orientation == "FLIPPED"
    }
  }
  edges <- seq_len(n)
  if (n != count) {
    source <- source[edges]
    target <- target[edges]
    evidence <- evidence[edges]
    flipped <- flipped[edges]
  }
  nodes <- unique(c(source, target))
  left <- match(source, nodes)
  right <- match(target, nodes)
  distinct <- left != right
  # Pending paths use the first seen edge. Preserve the original interleaved
  # edge order at every endpoint, including parallel edges and self edges.
  adjacent <- split(c(edges, edges[distinct]),
    factor(c(left, right[distinct]), levels = seq_along(nodes)))
  adjacent <- lapply(adjacent, sort.int, method = "radix")
  structure(list(events = external_value_index(vapply(rows, `[[`, "", "event_id"), rows),
    nodes = external_value_index(nodes, as.list(seq_along(nodes))), adjacent = adjacent,
    left = left, right = right, flipped = flipped, evidence = evidence),
    class = "neo_phase_relation_index")
}

phase_relative_events <- function(rows, first_id, second_id) {
  index <- if (inherits(rows, "neo_phase_relation_index")) rows else phase_relation_index(rows)
  a <- index$events[[first_id]]; b <- index$events[[second_id]]
  if (is.null(a) || is.null(b) || a$patient_id != b$patient_id ||
      a$sample_id != b$sample_id || is.null(a$contig) ||
      !identical(a$contig, b$contig) ||
      identical(a$phase_status, "NOT_EVALUABLE") ||
      identical(b$phase_status, "NOT_EVALUABLE"))
    return(list(relation = "UNKNOWN", evidence = "NONE"))
  candidates <- list()
  walk <- function(from, to) {
    if (from == to) return(list(side = 0L, evidence = "SOURCE_ASSERTION"))
    from <- index$nodes[[from]]
    to <- index$nodes[[to]]
    if (is.null(from) || is.null(to)) return(NULL)
    queue <- list(list(node = from, side = 0L, depth = 0L, evidence = "SOURCE_ASSERTION"))
    seen <- new.env(hash = TRUE, parent = emptyenv())
    seen[[as.character(from)]] <- TRUE
    head <- tail <- 1L
    while (head <= tail) {
      item <- queue[[head]]
      head <- head + 1L
      if (item$node == to) return(list(side = item$side,
        evidence = if (item$depth > 1L) "TRANSITIVE" else item$evidence))
      for (edge in index$adjacent[[item$node]]) {
        node <- if (item$node == index$left[[edge]]) index$right[[edge]] else index$left[[edge]]
        key <- as.character(node)
        if (!is.null(seen[[key]])) next
        seen[[key]] <- TRUE
        tail <- tail + 1L
        queue[[tail]] <- list(node = node,
          side = bitwXor(item$side, as.integer(index$flipped[[edge]])),
          depth = item$depth + 1L, evidence = index$evidence[[edge]])
      }
    }
    NULL
  }
  for (x in a$event_details_json$phase_assertions) for (y in b$event_details_json$phase_assertions) {
    if (is.null(x$local_side) || is.null(y$local_side)) next
    path <- walk(x$block_id, y$block_id)
    if (is.null(path)) next
    relation <- if (bitwXor(bitwXor(as.integer(x$local_side == "RIGHT"),
      as.integer(y$local_side == "RIGHT")), path$side) == 0L)
      "SAME_HAPLOTYPE" else "OPPOSITE_HAPLOTYPE"
    candidates[[length(candidates) + 1L]] <- list(relation = relation,
      evidence = path$evidence)
  }
  if (!length(candidates) || length(unique(vapply(candidates, `[[`, "", "relation"))) != 1L)
    return(list(relation = "UNKNOWN", evidence = "NONE"))
  candidates[[order(vapply(candidates, function(x) match(x$evidence,
    c("SOURCE_ASSERTION", "SHARED_MARKER", "TRANSITIVE")), 0L))[[1L]]]]
}
