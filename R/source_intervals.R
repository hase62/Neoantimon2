# Transient, start-sorted interval index. An implicit tree stores the maximum
# end per subtree so interrupted, nested or very long edits are still found.
source_interval_index <- function(keys, start, end) {
  valid <- which(is.finite(start) & is.finite(end) & start <= end & !is.na(keys))
  groups <- split(valid, keys[valid])
  values <- lapply(groups, function(ids) {
    ids <- ids[order(start[ids], method = "radix")]
    ends <- as.double(end[ids])
    list(start = as.double(start[ids]), end = ends, subtree = .Call(neo_interval_max_ends, ends),
      ordinal = ids)
  })
  external_value_index(names(groups), values)
}

source_interval_query <- function(index, key, start, end) {
  ranges <- index[[key]]
  if (is.null(ranges) || !length(start)) return(integer())
  # Older R versions check all starts inside findInterval(). Bound both
  # ends of the query in native code so a one-point search stays sublinear.
  ranks <- .Call(neo_interval_hits, ranges$start, ranges$end, ranges$subtree,
    as.double(start), as.double(end))
  sort(unique(ranges$ordinal[ranks]), method = "radix")
}

source_interval_key <- function(contig, strand) paste0(strand, "/", contig)

source_coordinate_runs <- function(coords) {
  coords <- sort(unique(coords[is.finite(coords)]), method = "radix")
  if (!length(coords)) return(list(start = integer(), end = integer()))
  paired <- diff(as.double(coords)) == 1
  list(start = coords[c(TRUE, !paired)], end = coords[c(!paired, TRUE)])
}

source_background_index <- function(rows, audit) {
  keep <- vapply(rows, function(x) identical(x$event_role, "germline") &&
    !is.null(x$contig) && !is.null(x$pos) && !is.null(x$end), TRUE)
  rows <- unname(rows[keep])
  samples <- split(rows, vapply(rows, `[[`, "", "sample_id"))
  by_sample <- lapply(samples, function(variants) {
    edits <- lapply(variants, function(row) tryCatch(reconstruction_edit_core(row),
      error = identity))
    errors <- which(vapply(edits, inherits, TRUE, "error"))
    start <- vapply(seq_along(variants), function(i) {
      edit <- edits[[i]]
      if (inherits(edit, "error")) return(NA_real_)
      if (is.null(edit)) variants[[i]]$pos else edit$start - as.integer(edit$insertion)
    }, 0)
    end <- vapply(seq_along(variants), function(i) {
      edit <- edits[[i]]
      if (inherits(edit, "error")) return(NA_real_)
      if (is.null(edit)) variants[[i]]$end else max(edit$start, edit$end)
    }, 0)
    # Store the original coordinate types for the serialized hold reason.
    list(rows = variants, edits = edits, errors = errors, index = source_interval_index(
      vapply(variants, `[[`, "", "contig"), start, end))
  })
  audit <- split(audit, vapply(audit, function(x) x$summary$sample_id, ""))
  by_audit <- lapply(audit, function(inputs) lapply(inputs, function(input) {
    unresolved <- unlist(input$unresolved, recursive = FALSE, use.names = FALSE)
    lengths <- lengths(input$unresolved)
    list(summary = input$summary, gaps = input$gaps, unresolved = unresolved,
      index = source_interval_index(rep(names(input$unresolved), lengths),
        vapply(unresolved, `[[`, 0, "start"), vapply(unresolved, `[[`, 0, "end")))
  }))
  list(rows = external_value_index(names(by_sample), by_sample),
    audit = external_value_index(names(by_audit), by_audit),
    event_count = length(rows))
}
