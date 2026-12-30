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

phase_marker_groups <- function(rows) {
  ids <- vapply(rows, function(row) {
    assertions <- row$event_details_json$phase_assertions
    if (any(vapply(assertions, function(a) a$status %in% c("CONFLICT", "INTERPRETABLE"), TRUE)))
      phase_marker_key(row) else ""
  }, "")
  keep <- which(nzchar(ids))
  split(keep, ids[keep])
}

phase_marker_anchors <- function(rows, marker) {
  observed <- unlist(lapply(rows, function(row) {
    assertions <- Filter(function(a) a$status %in% c("CONFLICT", "INTERPRETABLE"),
      row$event_details_json$phase_assertions)
    lapply(assertions, function(a) list(marker = marker, event_id = row$event_id,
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

phase_evidence_by_edge <- function(rows, markers, tick) {
  by_edge <- new.env(hash = TRUE, parent = emptyenv())
  n <- 0L
  for (i in seq_along(markers)) {
    tick(i, list(markers_processed = i - 1L, anchor_evidence = n))
    group <- phase_marker_anchors(rows[markers[[i]]], names(markers)[[i]])
    if (length(group) < 2L) next
    inputs <- split(group, vapply(group, `[[`, "", "input_id"))
    by_block <- function(x) split(x, vapply(x, `[[`, "", "block_id"))
    emit <- function(a, b, left, right, kind = "SHARED_MARKER") {
      pair <- sort(c(left, right), method = "radix")
      key <- paste(pair, collapse = "/")
      n <<- n + 1L
      if (n %% 128L == 0L)
        tick(n, list(markers_processed = i - 1L, anchor_evidence = n))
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

phase_orientations <- function(rows, project = NULL) {
  markers <- run_progress_stage(project, "phase_marker_grouping", phase_marker_groups(rows),
    detail = function(result) list(markers = length(result), rows_indexed = sum(lengths(result))))
  evidence <- run_progress_stage(project, "phase_anchor_evidence",
    phase_evidence_by_edge(rows, markers, run_progress_tick(project, "phase_anchor_evidence")),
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

phase_resolve_events <- function(rows, project = NULL) {
  if (!length(rows)) return(rows)
  identity <- c("event_id", "event_key", "canonical_event", "event_role", "contig", "pos", "ref", "alt")
  run_progress_stage(project, "phase_assertion_generation", {
    tick <- run_progress_tick(project, "phase_assertion_generation")
    assertions_total <- 0

    for (i in seq_along(rows)) {
      row <- rows[[i]]
      assertions <- unlist(lapply(row$event_details_json$source_records,
        function(s) phase_source_assertions(row, s)), recursive = FALSE)
      assertions <- phase_sort(assertions, phase_assertion_key)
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
      if (conflict) row$event_warning_codes <- as.list(sort(unique(c(
        unlist(row$event_warning_codes), "PHASE_UNCERTAIN")), method = "radix"))
      if (!identical(rows[[i]][identity], row[identity]))
        stop("Phase resolution changed event identity")
      rows[[i]] <- row
      assertions_total <- assertions_total + length(assertions)
      tick(i, list(events_processed = i, assertions = assertions_total))
    }
    invisible(NULL)
  }, detail = function(result) list(events = length(rows), assertions = assertions_total))
  edges <- phase_orientations(rows, project)
  # Each graph edge is stored once, on its least anchor event ID. The block
  # IDs in the edge target the per-event memberships; no event-pair expansion.
  run_progress_stage(project, "phase_edge_ownership", {
    if (length(edges)) {
      least_anchor <- vapply(edges, function(edge) sort(unique(unlist(
        lapply(edge$anchors, `[[`, "anchor_event_ids"))), method = "radix")[[1L]], "")
      owners <- match(least_anchor, vapply(rows, `[[`, "", "event_id"))
      if (anyNA(owners)) stop("Phase edge anchor missing")
      assignments <- split(seq_along(edges), owners)
      for (key in names(assignments)) {
        i <- as.integer(key)
        rows[[i]]$phase_links_json <- c(rows[[i]]$phase_links_json, edges[assignments[[key]]])
      }
    }
    for (i in seq_along(rows)) {
      rows[[i]]$phase_links_json <- phase_sort(rows[[i]]$phase_links_json,
        function(x) paste(x$source_block, x$target_block))
      if (any(vapply(rows[[i]]$phase_links_json,
        function(x) identical(x$orientation, "CONFLICT"), TRUE))) {
        rows[[i]]$event_warning_codes <- as.list(sort(unique(c(
          unlist(rows[[i]]$event_warning_codes), "PHASE_UNCERTAIN")), method = "radix"))
      }
    }
    invisible(NULL)
  }, detail = list(events = length(rows), edges = length(edges)))
  run_progress_stage(project, "phase_validation", validate_table(rows, "events"),
    detail = list(events = length(rows)))
  rows
}

# Internal T008 handoff: derive a relation without materializing all pairs.
phase_relation_index <- function(rows) {
  edges <- Filter(function(e) identical(e$kind, "block_orientation") && e$orientation != "CONFLICT",
    unlist(lapply(rows, `[[`, "phase_links_json"), recursive = FALSE))
  nodes <- lapply(edges, function(e) unique(c(e$source_block, e$target_block)))
  by_node <- split(rep(seq_along(edges), lengths(nodes)), unlist(nodes))
  structure(list(events = external_value_index(vapply(rows, `[[`, "", "event_id"), rows),
    edges = external_value_index(names(by_node), lapply(by_node, function(i) edges[i]))),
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
    queue <- list(list(node = from, side = 0L, depth = 0L, evidence = "SOURCE_ASSERTION"))
    seen <- new.env(hash = TRUE, parent = emptyenv())
    seen[[from]] <- TRUE
    head <- tail <- 1L
    while (head <= tail) {
      item <- queue[[head]]
      head <- head + 1L
      if (item$node == to) return(list(side = item$side,
        evidence = if (item$depth > 1L) "TRANSITIVE" else item$evidence))
      for (e in index$edges[[item$node]]) {
        node <- if (item$node == e$source_block) e$target_block else e$source_block
        if (!is.null(seen[[node]])) next
        seen[[node]] <- TRUE
        tail <- tail + 1L
        queue[[tail]] <- list(node = node,
          side = bitwXor(item$side, as.integer(e$orientation == "FLIPPED")),
          depth = item$depth + 1L, evidence = e$evidence)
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
