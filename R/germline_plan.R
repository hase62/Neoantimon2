# Keep the entire transcript span, including untranslated exons which a
# stop-loss can expose. Keep all somatic marker loci as possible phase bridges.
germline_plan <- function(bundle, rows, sample_id, bnd = list(), project = NULL) {
  own <- Filter(function(row) identical(row$sample_id, sample_id), rows)
  somatic <- Filter(function(row) identical(row$event_role, "somatic"), own)
  ids <- run_progress_stage(project, "somatic_coding_interval_lookup",
    reconstruction_candidate_ids(bundle, somatic))
  junctions <- Filter(function(row) identical(row$structure$sample_id, sample_id) &&
    identical(row$observed_status, "STRUCTURAL_HYPOTHESIS"), bnd)
  if (length(junctions)) {
    ends <- unlist(lapply(junctions, function(row) row$structure[c("left", "right")]), recursive = FALSE)
    points <- list(contig = vapply(ends, `[[`, "", "contig"),
      strand = vapply(ends, `[[`, "", "strand"), pos = vapply(ends, `[[`, 0, "position"))
    groups <- split(points$pos, paste(points$contig, points$strand))
    ranges <- lapply(groups, function(x) {
      x <- sort(unique(x), method = "radix")
      list(start = x, right = x)
    })
    tx <- bundle$annotation
    keep <- tx$feature == "transcript" & !is.na(tx$transcript_id)
    tx <- tx[keep, , drop = FALSE]
    ids <- union(ids, tx$transcript_id[interval_overlap(ranges,
      paste(tx$seqname, tx$strand), tx$start, tx$end)])
  }
  models <- run_progress_stage(project, "germline_transcript_features",
    Filter(Negate(is.null), reconstruction_models(bundle, ids)))
  windows <- lapply(Filter(function(model) nrow(model$exons) > 0L, models),
    function(model) list(contig = model$contig,
      start = max(1, min(model$exons$start) - 2),
      end = max(model$exons$end, model$stop_segments$end) + 2,
      transcript_id = model$transcript_id))
  anchors <- lapply(Filter(function(row) !is.null(row$contig) && !is.null(row$pos), own),
    function(row) list(contig = row$contig, start = row$pos, end = row$pos,
      event_id = row$event_id))
  query <- germline_query_ranges(c(windows, anchors))
  query$summary <- c(query$summary, list(transcripts = length(ids), anchors = length(anchors)))
  index <- lapply(split(query$regions, query$regions$contig),
    function(region) list(start = region$start, right = region$end))
  list(transcripts = as.list(ids), windows = unname(windows),
    anchors = unname(anchors), index = index, query = query)
}

germline_query_ranges <- function(targets) {
  regions <- data.frame(contig = vapply(targets, `[[`, "", "contig"),
    start = vapply(targets, `[[`, 0, "start"), end = vapply(targets, `[[`, 0, "end"))
  raw <- nrow(regions)
  regions <- unique(regions)
  distinct <- nrow(regions)
  if (distinct) {
    regions <- regions[order(regions$contig, regions$start, regions$end, method = "radix"), ]
    merged <- lapply(split(regions, regions$contig), function(chunk) {
      right <- cummax(chunk$end)
      cut <- c(TRUE, chunk$start[-1L] > utils::head(right, -1L) + 1)
      data.frame(contig = chunk$contig[cut], start = chunk$start[cut],
        end = right[c(cut[-1L], TRUE)])
    })
    regions <- do.call(rbind, unname(merged))
  }
  list(regions = regions, summary = list(raw_intervals = raw, unique_intervals = distinct,
    query_intervals = nrow(regions), covered_bases = sum(regions$end - regions$start + 1)))
}

# Check sorted endpoints once when building the index. R < 4.4 has no
# checkSorted argument, so use its vectorized path without newer arguments.
interval_search <- if (all(c("checkSorted", "checkNA") %in% names(formals(findInterval)))) {
  function(x, start) findInterval(x, start, checkSorted = FALSE, checkNA = FALSE)
} else function(x, start) findInterval(x, start)

interval_overlap <- function(index, contig, start, end) {
  result <- rep(FALSE, length(contig))
  for (key in intersect(unique(contig), names(index))) {
    location <- which(contig == key & is.finite(start) & is.finite(end))
    ranges <- index[[key]]
    i <- interval_search(end[location], ranges$start)
    keep <- i > 0L
    result[location[keep]] <- ranges$right[i[keep]] >= start[location[keep]]
  }
  result
}

germline_plan_overlaps <- function(plan, contig, start, end) {
  if (is.null(plan)) return(rep(TRUE, length(contig)))
  if (length(contig) != 1L) return(interval_overlap(plan$index, contig, start, end))
  ranges <- plan$index[[contig]]
  if (is.null(ranges)) return(FALSE)
  i <- interval_search(end, ranges$start)
  i > 0L && ranges$right[[i]] >= start
}

# A dual encoding can link source-local GT/PS and PGT/PID blocks even
# outside the translated spans. Keep the original marker and assertions.
germline_plan_phase_bridge <- function(format) {
  if (is.null(format$PID) || identical(format$PID, ".") || is.null(format$PGT))
    return(FALSE)
  grepl("|", if (is.null(format$GT)) "" else format$GT, fixed = TRUE) &&
    grepl("|", format$PGT, fixed = TRUE)
}

# Index only marker/block membership during the discovery pass. An
# over-approximation is intentional: the full phase resolver still decides
# genotype compatibility and contradictory orientations from original rows.
germline_phase_marker <- function(contig, pos, ref, alt)
  paste(contig, pos, ref, alt, sep = "\t")

germline_phase_blocks <- function(fmt, input, contig, line) {
  blocks <- character()
  if (!is.null(fmt$GT) && grepl("|", fmt$GT, fixed = TRUE))
    blocks <- c(blocks, if (is.null(fmt$PS) || fmt$PS == ".")
      paste0("GT-line:", line) else paste0("PS:", fmt$PS))
  if (!is.null(fmt$PGT) && grepl("|", fmt$PGT, fixed = TRUE) &&
      !is.null(fmt$PID) && fmt$PID != ".")
    blocks <- c(blocks, paste0("PID:", fmt$PID))
  if (length(blocks)) paste(input, contig, blocks, sep = "\t") else character()
}

germline_phase_closure <- function(project, inputs, reference, plan, somatic) {
  records <- new.env(hash = TRUE, parent = emptyenv())
  seeds <- new.env(hash = TRUE, parent = emptyenv())
  add <- function(marker, blocks, seed) {
    if (!length(blocks)) return()
    records[[marker]] <- union(records[[marker]], blocks)
    if (seed) seeds[[marker]] <- TRUE
  }
  for (row in somatic) {
    if (is.null(row$contig) || is.null(row$pos) || is.null(row$ref) || is.null(row$alt)) next
    marker <- germline_phase_marker(row$contig, row$pos, row$ref, row$alt)
    for (source in row$event_details_json$source_records)
      if (identical(source$format, "VCF"))
        add(marker, germline_phase_blocks(phase_format(source), source$input_id,
          row$contig, source$line), TRUE)
  }
  tick <- run_progress_tick(project, "germline_phase_discovery")
  observed <- 0
  for (input in inputs) {
    event_parse_vcf(project, input, reference, collect_marker = function(normalized, blocks, overlap) {
      marker <- with(normalized, germline_phase_marker(contig, pos, ref, alt))
      add(marker, blocks, overlap || with(normalized, germline_plan_overlaps(plan, contig, pos, end)))
      observed <<- observed + 1
      tick(observed, list(marker_observations = observed, input_id = input$input_id))
    }, discovery_plan = plan)
  }
  seed_keys <- ls(seeds, all.names = TRUE, sorted = FALSE)
  seeds <- NULL

  # Traverse the bipartite graph once. Every marker sharing a selected block
  # is retained, including conflicting assertions and transitive bridges.
  by_marker <- as.list(records, all.names = TRUE)
  by_marker <- by_marker[lengths(by_marker) > 1L | names(by_marker) %in% seed_keys]
  seen_markers <- new.env(hash = TRUE, parent = emptyenv())
  if (!length(by_marker)) return(seen_markers)
  blocks <- unlist(by_marker, use.names = FALSE)
  by_block <- split(rep(names(by_marker), lengths(by_marker)), blocks)
  seen_blocks <- new.env(hash = TRUE, parent = emptyenv())
  frontier <- seed_keys
  while (length(frontier)) {
    for (marker in frontier) seen_markers[[marker]] <- TRUE
    next_blocks <- unique(unlist(by_marker[frontier], use.names = FALSE))
    next_blocks <- next_blocks[!vapply(next_blocks, exists, TRUE,
      envir = seen_blocks, inherits = FALSE)]
    for (block in next_blocks) seen_blocks[[block]] <- TRUE
    frontier <- unique(unlist(by_block[next_blocks], use.names = FALSE))
    frontier <- frontier[!vapply(frontier, exists, TRUE, envir = seen_markers, inherits = FALSE)]
  }
  seen_markers
}
