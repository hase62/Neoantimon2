# Keep the entire transcript span, including untranslated exons which a
# stop-loss can expose. Keep all somatic marker loci as possible phase bridges.
germline_plan <- function(bundle, rows, sample_id, bnd = list()) {
  own <- Filter(function(row) identical(row$sample_id, sample_id), rows)
  somatic <- Filter(function(row) identical(row$event_role, "somatic"), own)
  ids <- reconstruction_candidate_ids(bundle, somatic)
  junctions <- Filter(function(row) identical(row$structure$sample_id, sample_id) &&
    identical(row$observed_status, "STRUCTURAL_HYPOTHESIS"), bnd)
  if (length(junctions)) {
    ends <- unlist(lapply(junctions, function(row) row$structure[c("left", "right")]), recursive = FALSE)
    reference_gtf(bundle$resources$annotation_gtf$resolved_path, visitor = function(x) {
      tx <- x[x$feature == "transcript" & !is.na(x$transcript_id), , drop = FALSE]
      for (end in ends) ids <<- union(ids, tx$transcript_id[which(tx$seqname == end$contig &
        tx$strand == end$strand & tx$start <= end$position & tx$end >= end$position)])
    })
  }
  models <- Filter(Negate(is.null), reconstruction_models(bundle, ids))
  windows <- lapply(Filter(function(model) nrow(model$exons) > 0L, models),
    function(model) list(contig = model$contig,
      start = max(1, min(model$exons$start) - 2),
      end = max(model$exons$end, model$stop_segments$end) + 2))
  anchors <- lapply(Filter(function(row) !is.null(row$contig) && !is.null(row$pos), own),
    function(row) list(contig = row$contig, start = row$pos, end = row$pos))
  locations <- c(windows, anchors)
  index <- lapply(split(locations, vapply(locations, `[[`, "", "contig")),
    function(group) {
      starts <- vapply(group, `[[`, 0, "start")
      ends <- vapply(group, `[[`, 0, "end")
      ord <- order(starts, method = "radix")
      list(start = starts[ord], right = cummax(ends[ord]))
    })
  list(transcripts = as.list(ids), windows = unname(windows),
    anchors = unname(anchors), index = index)
}

germline_plan_overlaps <- function(plan, contig, start, end) {
  if (is.null(plan)) return(TRUE)
  ranges <- plan$index[[contig]]
  if (is.null(ranges)) return(FALSE)
  i <- findInterval(end, ranges$start)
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
  seeds <- character()
  add <- function(marker, blocks, seed) {
    if (!length(blocks)) return()
    records[[marker]] <- union(records[[marker]], blocks)
    if (seed) seeds <<- c(seeds, marker)
  }
  for (row in somatic) {
    if (is.null(row$contig) || is.null(row$pos) || is.null(row$ref) || is.null(row$alt)) next
    marker <- germline_phase_marker(row$contig, row$pos, row$ref, row$alt)
    for (source in row$event_details_json$source_records)
      if (identical(source$format, "VCF"))
        add(marker, germline_phase_blocks(phase_format(source), source$input_id,
          row$contig, source$line), TRUE)
  }
  for (input in inputs) {
    event_parse_vcf(project, input, reference, collect_marker = function(normalized, blocks, overlap) {
      marker <- with(normalized, germline_phase_marker(contig, pos, ref, alt))
      add(marker, blocks, overlap || with(normalized, germline_plan_overlaps(plan, contig, pos, end)))
    }, discovery_plan = plan)
  }

  # Traverse the bipartite graph once. Every marker sharing a selected block
  # is retained, including conflicting assertions and transitive bridges.
  by_marker <- as.list(records, all.names = TRUE)
  by_marker <- by_marker[lengths(by_marker) > 1L | names(by_marker) %in% seeds]
  seen_markers <- new.env(hash = TRUE, parent = emptyenv())
  if (!length(by_marker)) return(seen_markers)
  blocks <- unlist(by_marker, use.names = FALSE)
  by_block <- split(rep(names(by_marker), lengths(by_marker)), blocks)
  seen_blocks <- new.env(hash = TRUE, parent = emptyenv())
  frontier <- unique(seeds)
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
