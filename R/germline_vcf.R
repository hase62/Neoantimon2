# Import genotype calls separately from the diploid phase model. A missing
# allele has no alternate assertion, including the unknown side of a partial call.
germline_vcf_import_version <- function() "germline-callability-v5-deferred-alleles"

germline_vcf_gt <- function(gt, alt_count, input_id, line_number, role = "germline") {
  if (is.null(gt)) return(list(status = "GT_ABSENT", called_alts = NULL))
  if (gt %in% c(".", "./.", ".|."))
    return(list(status = "NO_CALL", called_alts = integer()))
  if (gt %in% c("0/0", "0|0"))
    return(list(status = "CALLED_REFERENCE", called_alts = integer()))
  if (alt_count > 0L && gt %in% c("0/1", "1/0", "1/1", "0|1", "1|0", "1|1"))
    return(list(status = "CALLED_ALT", called_alts = 1L))
  fail <- function(reason) stop(reason, " for input ", input_id, " at line ",
    line_number, call. = FALSE)
  if (!grepl("^(?:[0-9]+|[.])(?:[/|](?:[0-9]+|[.]))*$", gt, perl = TRUE))
    fail(paste("Malformed", role, "GT"))
  tokens <- strsplit(gt, "[/|]", perl = TRUE)[[1L]]
  missing <- tokens == "."
  if (all(missing)) return(list(status = "NO_CALL", called_alts = integer()))
  indexes <- suppressWarnings(as.numeric(tokens[!missing]))
  if (any(!is.finite(indexes)) || any(indexes > alt_count))
    fail(paste0(toupper(substring(role, 1L, 1L)), substring(role, 2L),
      " GT allele index exceeds ALT count"))
  alts <- sort(unique(as.integer(indexes[indexes > 0L])))
  if (any(missing)) return(list(status = if (length(alts)) "PARTIAL_WITH_ALT" else
    "PARTIAL_REFERENCE_ONLY", called_alts = integer()))
  status <- if (length(tokens) != 2L) "CALLED_NON_DIPLOID" else
    if (length(alts)) "CALLED_ALT" else "CALLED_REFERENCE"
  list(status = status, called_alts = alts)
}

germline_vcf_gap_end <- function(pos, ref, end, contig_length, input_id, line_number) {
  ref_end <- pos + nchar(ref) - 1L
  stop_at <- if (is.null(end) || identical(end, ".")) ref_end else suppressWarnings(as.numeric(end))
  if (isTRUE(end) || !is.finite(stop_at) || stop_at != floor(stop_at) ||
      stop_at < ref_end || stop_at > min(contig_length, .Machine$integer.max))
    stop("Invalid germline no-call span for input ", input_id, " at line ",
      line_number, call. = FALSE)
  as.integer(stop_at)
}

germline_vcf_audit <- function(input, vcf_sample_id, counts, gaps, contigs) {
  sum_by <- function(tab, field) if (nrow(tab))
    as.list(tapply(tab$Freq, tab[[field]], sum)) else list()
  tab <- if (length(counts)) do.call(rbind, counts) else data.frame(Freq = integer())
  if (length(gaps)) {
    gaps <- do.call(rbind, gaps)
    gaps <- lapply(split(gaps[c("start", "end")], contigs[gaps$contig]), function(x) {
      x <- x[order(x$start, x$end, method = "radix"), , drop = FALSE]
      right <- cummax(x$end)
      # Disjoint ordered intervals permit binary search of overlapping spans.
      cut <- c(TRUE, x$start[-1L] > as.double(utils::head(right, -1L)) + 1)
      list(start = x$start[cut], end = right[c(cut[-1L], TRUE)])
    })
  }
  no_events <- tab[which(tab$outcome != "EVENT"), , drop = FALSE]
  cross <- if (nrow(tab)) lapply(split(tab, tab$filter), sum_by, field = "gt_status") else list()
  list(summary = list(input_id = input$input_id, sample_id = input$sample_id,
    vcf_sample_id = vcf_sample_id, records = sum(tab$Freq),
    filter_counts = sum_by(tab, "filter"), gt_counts = sum_by(tab, "gt_status"),
    gt_by_filter = cross, no_event_records = sum(no_events$Freq),
    no_event_reasons = sum_by(no_events, "outcome"),
    partial_gt_not_evaluated = sum(tab$Freq[tab$gt_status %in%
      c("PARTIAL_REFERENCE_ONLY", "PARTIAL_WITH_ALT")]),
    non_diploid_gt_phase_not_evaluated = sum(tab$Freq[which(tab$gt_status == "CALLED_NON_DIPLOID")]),
    callability_scope = "EXPLICIT_NO_CALL_OR_PARTIAL_GT_RECORDS"), gaps = gaps)
}

germline_vcf_audit_summary <- function(audit) unname(lapply(audit, `[[`, "summary"))

germline_vcf_unresolved <- function(audit, sample, contig, starts, ends) {
  unlist(lapply(audit, function(input) {
    if (!identical(input$summary$sample_id, sample)) return(NULL)
    Filter(function(x) any(starts <= x$end & ends >= x$start, na.rm = TRUE), input$unresolved[[contig]])
  }), recursive = FALSE, use.names = FALSE)
}

# Scope uncertainty to the logical sample and the translated transcript.
# An unknown germline edit can affect splicing or the reading frame beyond
# its own codon, so do not assert a WT for any origin from an affected model.
germline_vcf_transcript_gaps <- function(audit, context) {
  spec <- context$translation$spec
  exons <- spec$exon_segments
  if (!length(audit) || is.null(exons) || !nrow(exons)) return(list())
  boundaries <- phase_window_splice_boundaries(exons)
  starts <- c(exons$start, boundaries - 1L)
  ends <- c(exons$end, boundaries + 2L)
  matched <- Filter(function(input) {
    if (!identical(input$summary$sample_id, context$sample_id)) return(FALSE)
    gaps <- input$gaps[[context$contig]]
    if (is.null(gaps)) return(FALSE)
    i <- findInterval(ends, gaps$start)
    keep <- i > 0L
    any(starts[keep] <= gaps$end[i[keep]])
  }, audit)
  as.list(vapply(matched, function(input) input$summary$input_id, ""))
}
