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
