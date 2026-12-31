event_input_roles <- function() c("somatic_vcf", "germline_vcf", "somatic_maf", "germline_maf", "canonical_events",
  "somatic_annovar", "germline_annovar", "somatic_vep", "germline_vep",
  "sequence_fragment", "sequence_entire_region", "germline_snp_table", "somatic_bnd_table")

event_source_record <- function(input, format, line, original, selected_alt_index = 1L,
                                caller = NULL, raw_info = NULL, raw_format = NULL,
                                projected_info = list(), projected_format = list()) {
  list(input_id = input$input_id, input_role = input$input_role, sample_id = input$sample_id,
       format = format, line = as.integer(line), caller = caller,
       original = original, selected_alt_index = as.integer(selected_alt_index),
       raw_info = raw_info, raw_format = raw_format, projected_info = projected_info,
       projected_format = projected_format)
}

event_row_binding <- function(project, input) {
  sample <- Filter(function(x) identical(x$sample_id, input$sample_id), project$samples)
  if (length(sample) != 1L) stop("Input sample binding is ambiguous")
  contexts <- Filter(function(x) input$sample_id %in% unlist(x$sample_bindings) &&
                       identical(x$source_subject_id, sample[[1L]]$patient_id), project$analysis_context)
  if (length(contexts) != 1L) stop("Input sample/context binding is ambiguous")
  contract <- schema_contract()
  template <- stats::setNames(rep(list(NULL), length(contract$tables$events$fields)),
                  vapply(contract$tables$events$fields, `[[`, "", "name"))
  list(sample = sample[[1L]], context = contexts[[1L]], contract = contract, template = template)
}

event_record_row <- function(project, input, normalized, provenance, role, caller = NULL,
                             deferred = FALSE, binding = event_row_binding(project, input)) {
  ct <- binding$context
  contract <- binding$contract
  row <- binding$template
  identity <- list(event_role = role, contig = normalized$contig,
                   pos = if (is.null(normalized$pos)) NULL else as.integer(normalized$pos),
                   ref = normalized$ref, alt = normalized$alt)
  if (deferred) identity$source_assertion <- normalized$source_assertion
  row$canonical_event <- list(namespace = if (deferred) "t006-deferred-source-v1" else
    "t006-primary-small-variant-v1", identity = identity)
  row$schema_version <- contract$schema_version
  row$analysis_id <- project$analysis_id
  row$analysis_context <- ct$context_id
  row$patient_id <- binding$sample$patient_id
  row$sample_id <- input$sample_id
  row$event_key <- biological_id("event_key", list(genome_assembly = project$config$scientific$genome_assembly,
                                                     canonical_event = row$canonical_event), contract)
  row$event_id <- biological_id("event_id", list(context_id = ct$context_id,
    patient_id = row$patient_id, sample_id = row$sample_id, event_key = row$event_key), contract)
  row$event_type <- normalized$event_type
  row$event_role <- role
  row$genome_assembly <- project$config$scientific$genome_assembly
  row["contig"] <- list(normalized$contig)
  row["pos"] <- list(if (is.null(normalized$pos)) NULL else as.integer(normalized$pos))
  row["end"] <- list(if (is.null(normalized$end)) NULL else as.integer(normalized$end))
  row["ref"] <- list(normalized$ref)
  row["alt"] <- list(normalized$alt)
  if (deferred) {
    row["sv_type"] <- list(normalized$sv_type)
    row["mate_contig"] <- list(normalized$mate_contig)
    row["mate_pos"] <- list(normalized$mate_pos)
  }
  row["caller"] <- list(caller)
  row["caller_filter"] <- list(provenance$original$filter)
  row$original_record_ref <- paste0(input$input_id, ":", provenance$line)
  row$caller_evidence_json <- list()
  row$expression_json <- list()
  row$cn_by_breakpoint_json <- list()
  row$ccf_candidates_json <- list()
  row$phase_links_json <- list()
  row$event_details_json <- list(source_records = list(provenance))
  row$event_warning_codes <- list()
  row$event_detection_status <- "SOURCE_PROVIDED"
  row$reconstruction_status <- if (deferred) "UNSUPPORTED" else "NOT_RUN"
  row$candidate_generation_status <- "NOT_RUN"
  row
}

event_merge_rows <- function(rows) {
  staged <- new.env(parent = emptyenv())
  staged$rows <- rows
  event_merge_staged(staged)
}

event_merge_staged <- function(staged) {
  if (!length(staged$rows)) return(staged$rows)
  ids <- vapply(staged$rows, `[[`, "", "event_id")
  ordered <- order(ids, method = "radix")
  sorted <- ids[ordered]
  starts <- c(1L, which(sorted[-1L] != sorted[-length(sorted)]) + 1L, length(sorted) + 1L)
  count <- length(starts) - 1L
  out <- vector("list", count)
  merge_group <- function(group) {
    row <- group[[1L]]
    records <- row$event_details_json$source_records
    if (length(group) > 1L)
      records <- unlist(lapply(group, function(x) x$event_details_json$source_records),
        recursive = FALSE)
    if (length(records) > 1L) {
      keys <- vapply(records, canonical_bytes, "")
      keep <- order(keys, method = "radix")
      records <- records[keep[!duplicated(keys[keep])]]
    }
    row$event_details_json$source_records <- records
    callers <- sort(unique(vapply(records, function(x) if (is.null(x$caller)) "unknown" else x$caller, "")),
                    method = "radix")
    row["caller"] <- list(if (length(callers) == 1L && callers != "unknown") callers else NULL)
    row["caller_filter"] <- list(if (length(records) == 1L) records[[1L]]$original$filter else NULL)
    row["original_record_ref"] <- list(if (length(records) == 1L)
      paste0(records[[1L]]$input_id, ":", records[[1L]]$line) else NULL)
    row$caller_evidence_json <- lapply(records, function(x) list(input_id = x$input_id,
      caller = if (is.null(x$caller)) "unknown" else x$caller,
      source_record = paste0(x$input_id, ":", x$line)))
    row
  }
  # The input is owned by this stage. Release consumed source rows as
  # merged rows accumulate instead of retaining both complete graphs.
  # Stable radix order retains input precedence for equal Event IDs.
  for (first in seq.int(1L, count, by = 4096L)) {
    last <- min(first + 4095L, count)
    for (i in seq.int(first, last)) {
      indices <- ordered[seq.int(starts[[i]], starts[[i + 1L]] - 1L)]
      out[[i]] <- merge_group(staged$rows[indices])
    }
    staged$rows[ordered[seq.int(starts[[first]], starts[[last + 1L]] - 1L)]] <- list(NULL)
  }
  out
}

event_vcf_meta <- function(line) {
  body <- sub("^##[^=]+=<", "", sub(">$", "", line))
  match <- regmatches(body, gregexpr('(?:^|,)([A-Za-z][A-Za-z0-9_]*)=("[^"]*"|[^,]*)', body,
                                      perl = TRUE))[[1L]]
  out <- list()
  for (m in match) {
    m <- sub("^,", "", m)
    i <- regexpr("=", m, fixed = TRUE)[1L]
    out[[substr(m, 1L, i - 1L)]] <- gsub('^"|"$', "", substring(m, i + 1L))
  }
  out
}

event_check_build_declaration <- function(value, assembly, label) {
  if (is.null(value) || !nzchar(value)) return(invisible(TRUE))
  if (grepl("GRCh37|hg19|b37", value, ignore.case = TRUE))
    stop(label, " contradicts selected reference: ", value)
  patch <- regmatches(value, regexpr("GRCh38[.]p[0-9]+", value, ignore.case = TRUE))
  if (length(patch) && nzchar(patch) && !identical(toupper(patch), toupper(assembly)))
    stop(label, " patch assembly contradicts selected reference: ", value)
  invisible(TRUE)
}

event_vcf_arrays <- function(fields, defs, alt_count, kind) {
  out <- list()
  for (key in names(fields)) {
    number <- defs[[key]]$Number
    if (is.null(number) || !number %in% c("A", "R")) next
    items <- event_vcf_allele_values(fields[[key]], number, alt_count, paste(kind, key))
    if (!is.null(items)) out[[key]] <- list(number = number, items = items)
  }
  out
}

event_vcf_project_arrays <- function(arrays, index) lapply(arrays, function(x) {
  if (x$number == "A") x$items[[index]] else list(ref = x$items[[1L]], alt = x$items[[index + 1L]])
})

event_vcf_info_map <- function(raw) {
  if (is.null(raw) || raw == ".") return(list())
  out <- list()
  for (item in stringi::stri_split_fixed(raw, ";", omit_empty = FALSE)[[1L]]) {
    if (!nzchar(item)) stop("Malformed/duplicate VCF INFO key")
    p <- strsplit(item, "=", fixed = TRUE)[[1L]]
    if (!nzchar(p[[1L]]) || p[[1L]] %in% names(out)) stop("Malformed/duplicate VCF INFO key")
    out[[p[[1L]]]] <- if (length(p) > 1L) paste(p[-1L], collapse = "=") else TRUE
  }
  out
}

event_vcf_allele_values <- function(value, number, alt_count, label) {
  if (!is.character(value) || length(value) != 1L || !nzchar(value))
    stop("Malformed VCF ", label, " allele field")
  expected <- alt_count + if (number == "R") 1L else 0L
  # Preserve the released literal-dot projection when the expected length is
  # one; a whole missing array otherwise has no per-ALT projection.
  if (value == "." && expected > 1L) return(NULL)
  items <- stringi::stri_split_fixed(value, ",", omit_empty = FALSE)[[1L]]
  if (length(items) != expected || any(!nzchar(items)))
    stop("VCF ", label, " Number=", number, " cardinality mismatch")
  items
}

event_vcf_format <- function(raw, keys = NULL) {
  if (is.null(raw)) return(list())
  if (is.null(keys)) keys <- stringi::stri_split_fixed(raw$keys, ":", omit_empty = FALSE)[[1L]]
  values <- stringi::stri_split_fixed(raw$sample, ":", omit_empty = FALSE)[[1L]]
  if (any(!nzchar(keys)) || anyDuplicated(keys) || any(!nzchar(values)) ||
      length(values) > length(keys)) stop("Malformed VCF FORMAT")
  # VCF permits omitted trailing sample fields. Keep raw_format unchanged.
  if (length(values) < length(keys)) values <- c(values, rep(".", length(keys) - length(values)))
  stats::setNames(as.list(values), keys)
}

event_vcf_sample_column <- function(input, header, source = "VCF") {
  if (length(header) == 8L && is.null(input$vcf_sample_id)) return(NA_integer_)
  if (length(header) > 10L && is.null(input$vcf_sample_id))
    stop("Multi-sample VCF requires a single explicit sample input [", input$input_id, "]",
      call. = FALSE)
  sample <- if (is.null(input$vcf_sample_id)) input$sample_id else input$vcf_sample_id
  column <- match(sample, header)
  diagnostic <- if (source == "SV VCF") "SV VCF requires an exact, explicitly bound sample column" else
    "VCF sample does not match authoritative input sample binding"
  if (is.na(column) || column < 10L)
    stop(diagnostic, " [#CHROM sample column, input ",
      input$input_id, "]. Inspect sample_id or vcf_sample_id and binding_reason against the original header.",
      call. = FALSE)
  column
}

event_vcf_alt_class <- function(alt) {
  if (grepl("^[ACGTNacgtn]+$", alt)) return("SEQUENCE")
  if (alt == ".") return("NO_ALT")
  if (alt == "*") return("SPANNING_DELETION")
  if (grepl("^<[^<>,[:space:]]+>$", alt)) return("SYMBOLIC")
  if (grepl("^(?:[ACGTNacgtn]+[.]|[.][ACGTNacgtn]+)$", alt, perl = TRUE))
    return("SINGLE_BREAKEND")
  mate <- "(?:\\[[^\\[\\],[:space:]]+:[0-9]+\\[|\\][^\\[\\],[:space:]]+:[0-9]+\\])"
  if (grepl(paste0("^(?:[ACGTNacgtn]+", mate, "|", mate, "[ACGTNacgtn]+)$"),
      alt, perl = TRUE)) return("BREAKEND")
  "INVALID"
}

event_parse_vcf <- function(project, input, reference, audit = NULL, plan = NULL,
                            collect_snp = NULL, collect_marker = NULL, discovery_plan = NULL,
                            somatic_trace = NULL) {
  if (grepl("\\.[bB][cC][fF]$", input$resolved_path))
    stop("BCF input is unsupported for ", input$input_id,
      "; declare a matching VCF with original record provenance")
  progress_path <- if (!is.null(audit)) run_progress_path(project)
  indexed <- if (!is.null(plan)) run_progress_stage(project, "germline_tabix_query",
    germline_index_query(input, plan))
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  info_defs <- list(); format_defs <- list(); contigs <- list(); sources <- character()
  declared_reference <- NULL; header <- NULL; sample_column <- NA_integer_; line_number <- 0L; rows <- list(); n <- 0L
  caller <- NULL
  germline <- identical(input$input_role, "germline_vcf")
  audited <- !is.null(audit)
  policy <- if (!germline) project$config$somatic_vcf_filter
  binding <- NULL
  last_format <- format_keys <- NULL
  counts <- gaps <- unresolved <- list()
  ref_page <- list(contig = NULL)
  asserted_alleles <- 0
  stage <- if (germline) "germline_vcf_audit" else "somatic_vcf_audit"
  audit_started <- proc.time()
  audit_status <- "FAILED"
  run_progress(progress_path, stage, "STARTED", audit_started, list(input_id = input$input_id))
  on.exit(run_progress(progress_path, stage, audit_status, audit_started,
    list(input_id = input$input_id, records = record_count, asserted_alleles = asserted_alleles,
      materialized_alleles = n, indexed_intervals = indexed$receipt$query_intervals,
      indexed_distinct_records = indexed$receipt$distinct_raw_records)), add = TRUE)
  last_update <- audit_started[["elapsed"]]
  record_count <- 0
  indexed_observations <- 0
  accepted_alleles <- excluded_alleles <- unevaluated_alleles <- 0
  lookup_metrics <- new.env(parent = emptyenv())
  lookup_metrics$hit <- lookup_metrics$miss <- lookup_metrics$multi <- lookup_metrics$direct <- 0
  previous_contig <- NULL
  contig_index <- NA_integer_
  timing <- c(read = 0, tokenization = 0, parser = 0)
  detailed <- identical(Sys.getenv("NEO_WORKFLOW_PROFILE"), "1")
  detail <- c(ref_validation = 0, alt_format_info = 0, genotype_filter = 0,
    index_check = 0, normalization = 0, event_allocation = 0)
  mark <- function(key, start) detail[[key]] <<- detail[[key]] + proc.time()[["elapsed"]] - start
  if (!is.null(somatic_trace)) writeLines(paste(c("source_line", "contig", "position",
    "filter", "gt", "gt_status", "asserted_alt_count", "decision"), collapse = "\t"), somatic_trace)
  repeat {
    started <- proc.time()[["elapsed"]]
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    timing[["read"]] <- timing[["read"]] + proc.time()[["elapsed"]] - started
    if (!length(chunk)) break
    started <- proc.time()[["elapsed"]]
    pieces <- stringi::stri_split_fixed(chunk, "\t", omit_empty = FALSE)
    overlaps <- if (is.null(plan)) rep(TRUE, length(chunk)) else {
      chroms <- vapply(pieces, function(x) if (length(x) >= 4L) x[[1L]] else "", "")
      positions <- suppressWarnings(vapply(pieces, function(x) if (length(x) >= 4L)
        as.numeric(x[[2L]]) else NA_real_, 0))
      ends <- positions + vapply(pieces, function(x) if (length(x) >= 4L)
        nchar(x[[4L]], type = "bytes") - 1L else 0L, 0L)
      germline_plan_overlaps(plan, chroms, positions, ends)
    }
    timing[["tokenization"]] <- timing[["tokenization"]] + proc.time()[["elapsed"]] - started
    started <- proc.time()[["elapsed"]]
    if (audited) {
      filter <- gt_state <- outcome <- character(length(chunk))
      if (germline) gap_contig <- gap_start <- gap_end <- integer(length(chunk))
    }
    if (!is.null(somatic_trace)) trace <- character(length(chunk))
    chunk_line <- 0L
    for (line in chunk) {
      chunk_line <- chunk_line + 1L
      line_number <- line_number + 1L
      if (startsWith(line, "##")) {
        if (startsWith(line, "##contig=<")) {
          d <- event_vcf_meta(line)
          if (is.null(d$ID) || d$ID %in% names(contigs)) stop("Malformed/duplicate VCF contig header")
          contigs[[d$ID]] <- d
        } else if (startsWith(line, "##INFO=<")) {
          d <- event_vcf_meta(line); if (!is.null(d$ID)) info_defs[[d$ID]] <- d
        } else if (startsWith(line, "##FORMAT=<")) {
          d <- event_vcf_meta(line); if (!is.null(d$ID)) format_defs[[d$ID]] <- d
        } else if (startsWith(line, "##reference=")) declared_reference <- substring(line, 13L)
        else if (startsWith(line, "##source=")) sources <- c(sources, substring(line, 10L))
        else if (startsWith(line, "##SomaticSeq=")) sources <- c(sources, paste0("SomaticSeq ", substring(line, 14L)))
        next
      }
      if (startsWith(line, "#CHROM")) {
        if (!is.null(header)) stop("Duplicate VCF column header")
        header <- pieces[[chunk_line]]
        if (length(header) < 8L || !identical(header[1:8],
          c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")))
          stop("Malformed VCF column header")
        if (anyDuplicated(header) || length(header) == 9L ||
            (length(header) >= 10L && header[[9L]] != "FORMAT"))
          stop("Malformed VCF column header")
        sample_column <- event_vcf_sample_column(input, header)
        unique_sources <- unique(sources)
        if (length(unique_sources) == 1L) caller <- unique_sources
        event_check_build_declaration(declared_reference, reference$assembly, "VCF reference declaration")
        for (contig in names(contigs)) {
          d <- contigs[[contig]]; i <- match(contig, reference$fai$contig)
          event_check_build_declaration(d$assembly, reference$assembly, "VCF contig assembly")
          if (!is.na(i) && !is.null(d$length) &&
              (!grepl("^[0-9]+$", d$length) || as.numeric(d$length) != reference$fai$length[i]))
            stop("VCF contig length mismatch: ", contig)
        }
        next
      }
      if (startsWith(line, "#")) next
      fail <- function(reason) stop(reason, " for input ", input$input_id,
        " at line ", line_number, call. = FALSE)
      if (is.null(header)) fail("VCF data before column header")
      fields <- pieces[[chunk_line]]
      if (length(fields) != length(header)) fail("Malformed VCF record")
      if (any(!nzchar(fields))) fail("Malformed VCF record: empty field")
      names(fields) <- header
      pos <- suppressWarnings(as.numeric(fields[["POS"]]))
      if (!grepl("^[0-9]+$", fields[["POS"]]) || !is.finite(pos) ||
          pos != floor(pos) || pos < 1 || pos > 2147483647)
        fail("Invalid VCF POS")
      chrom <- fields[["#CHROM"]]
      if (!identical(chrom, previous_contig)) {
        contig_index <- match(chrom, reference$fai$contig)
        previous_contig <- chrom
      }
      if (is.na(contig_index)) fail(paste0("Contig absent from selected primary reference: ", chrom))
      if (detailed) slice <- proc.time()[["elapsed"]]
      ref <- toupper(fields[["REF"]])
      if (!grepl("^[ACGTN]+$", ref)) fail("Malformed VCF REF")
      ref_length <- nchar(ref)
      ref_end <- pos + ref_length - 1L
      contig_length <- reference$fai$length[[contig_index]]
      if (ref_end > contig_length) fail("VCF REF span outside selected primary reference")
      start <- floor((pos - 1) / 65536) * 65536 + 1
      if (ref_length > 1L) lookup_metrics$multi <- lookup_metrics$multi + 1
      if (ref_end - start < 65536) {
        if (!identical(ref_page$contig, chrom) || ref_page$start != start) {
          lookup_metrics$miss <- lookup_metrics$miss + 1
          ref_page <- list(contig = chrom, start = start, bases = event_reference_fetch(
            reference, chrom, start, min(start + 65535, contig_length)))
        } else lookup_metrics$hit <- lookup_metrics$hit + 1
        offset <- pos - start + 1L
        observed <- substr(ref_page$bases, offset, offset + ref_length - 1L)
      } else {
        lookup_metrics$direct <- lookup_metrics$direct + 1
        observed <- event_reference_fetch(reference, chrom, pos, ref_end)
      }
      if (ref != observed) {
        expected <- strsplit(ref, "", fixed = TRUE)[[1L]]
        actual <- strsplit(observed, "", fixed = TRUE)[[1L]]
        if (any(expected != "N" & expected != actual)) fail(paste0("REF mismatch at ", chrom, ":", pos))
      }
      if (detailed) {
        mark("ref_validation", slice)
        slice <- proc.time()[["elapsed"]]
      }
      raw_alt <- fields[["ALT"]]
      alts <- if (grepl(",", raw_alt, fixed = TRUE))
        stringi::stri_split_fixed(raw_alt, ",", omit_empty = FALSE)[[1L]] else raw_alt
      if (!length(alts) || any(!nzchar(alts)) || ("." %in% alts && length(alts) != 1L))
        fail("Malformed VCF ALT")
      forms <- if (length(alts) == 1L) event_vcf_alt_class(alts) else
        vapply(alts, event_vcf_alt_class, "", USE.NAMES = FALSE)
      if ("INVALID" %in% forms) fail("Unsupported VCF ALT syntax")
      if (!grepl("N", ref, fixed = TRUE) && any(forms == "SEQUENCE" & toupper(alts) == ref))
        fail("No-op REF=ALT allele")
      raw_format <- if (!is.na(sample_column)) list(keys = fields[["FORMAT"]], sample = fields[[sample_column]]) else NULL
      if (!is.null(input$vcf_sample_id)) {
        raw_format$vcf_sample_id <- input$vcf_sample_id
        raw_format$binding_reason <- input$binding_reason
      }
      if (!is.null(raw_format) && !identical(last_format, raw_format$keys)) {
        last_format <- raw_format$keys
        format_keys <- stringi::stri_split_fixed(last_format, ":", omit_empty = FALSE)[[1L]]
      }
      format_values <- tryCatch(event_vcf_format(raw_format, format_keys),
        error = function(e) fail(conditionMessage(e)))
      info_map <- tryCatch(event_vcf_info_map(fields[["INFO"]]),
        error = function(e) fail(conditionMessage(e)))
      alt_count <- if (identical(alts, ".")) 0L else length(alts)
      projections <- tryCatch(list(
        info = event_vcf_arrays(info_map, info_defs, alt_count, "INFO"),
        format = event_vcf_arrays(format_values, format_defs, alt_count, "FORMAT")),
        error = function(e) fail(conditionMessage(e)))
      if (detailed) {
        mark("alt_format_info", slice)
        slice <- proc.time()[["elapsed"]]
      }
      in_span <- overlaps[[chunk_line]]
      indexed_span <- in_span
      if (!is.null(plan) && !is.null(info_map$END) && !isTRUE(info_map$END)) {
        stop_at <- suppressWarnings(as.numeric(info_map$END))
        if (length(stop_at) && is.finite(stop_at) && stop_at >= pos)
          indexed_span <- in_span || germline_plan_overlaps(plan, chrom, pos, stop_at)
      }
      if (!is.null(indexed)) {
        if (indexed_span && is.null(indexed$rows[[germline_record_hash(line)]]))
          stop("Indexed overlap omitted a source record for input ", input$input_id,
            " at line ", line_number, "; verify matching BGZF and TBI/CSI", call. = FALSE)
        if (indexed_span) indexed_observations <- indexed_observations + 1
      }
      if (detailed) {
        mark("index_check", slice)
        slice <- proc.time()[["elapsed"]]
      }
      called_alts <- if (identical(alts, ".")) integer() else seq_along(alts)
      gt <- germline_vcf_gt(format_values$GT, length(called_alts), input$input_id,
        line_number, if (germline) "germline" else "somatic")
      decision <- if (germline) "ACCEPTED" else somatic_vcf_filter_decision(fields[["FILTER"]], policy)
      adopted <- decision == "ACCEPTED"
      if (detailed) mark("genotype_filter", slice)
      if (!germline && audited) {
        asserted_alleles <- asserted_alleles + alt_count
        if (adopted) accepted_alleles <- accepted_alleles + alt_count
        if (decision == "EXCLUDED") excluded_alleles <- excluded_alleles + alt_count
        if (decision == "UNEVALUATED") unevaluated_alleles <- unevaluated_alleles + alt_count
        filter[[chunk_line]] <- fields[["FILTER"]]
        gt_state[[chunk_line]] <- gt$status
        outcome[[chunk_line]] <- decision
        if (!is.null(somatic_trace)) trace[[chunk_line]] <- paste(line_number, chrom, pos,
          fields[["FILTER"]], if (is.null(format_values$GT)) "" else format_values$GT,
          gt$status, alt_count, decision, sep = "\t")
      }
      if (germline) {
        if (!is.null(gt$called_alts)) called_alts <- gt$called_alts
        # ALT=. declares zero alternate alleles. An absent GT with real ALT
        # values still follows the existing source-assertion contract.
        if (identical(alts, ".")) called_alts <- integer()
        if (!is.null(collect_snp)) {
          collect_snp(chrom, pos, ref, alts, format_values, gt$status, line_number,
            fields[["FILTER"]], info_map$END, contig_length)
          next
        }
        asserted_alleles <- asserted_alleles + length(called_alts)
        if (audited) {
          filter[[chunk_line]] <- fields[["FILTER"]]
          gt_state[[chunk_line]] <- gt$status
          outcome[[chunk_line]] <- if (length(called_alts)) "EVENT" else gt$status
          if (gt$status %in% c("NO_CALL", "PARTIAL_REFERENCE_ONLY", "PARTIAL_WITH_ALT")) {
            gap_stop <- germline_vcf_gap_end(pos, ref, info_map$END,
              reference$fai$length[[contig_index]], input$input_id, line_number)
            if (germline_plan_overlaps(plan, chrom, pos, gap_stop)) {
              gap_contig[[chunk_line]] <- contig_index
              gap_start[[chunk_line]] <- as.integer(pos)
              gap_end[[chunk_line]] <- gap_stop
            }
          }
        }
        if (!length(called_alts)) next
      }
      marker_blocks <- if (!is.null(collect_marker))
        germline_phase_blocks(format_values, input$input_id, chrom, line_number)
      if (!is.null(collect_marker) && !length(marker_blocks)) next
      phase_bridge <- !is.null(plan) && is.null(plan$phase_markers) &&
        germline_plan_phase_bridge(format_values)
      for (i in called_alts) {
        form <- forms[[i]]
        alt <- if (form == "SEQUENCE") toupper(alts[[i]]) else alts[[i]]
        is_bnd <- form %in% c("BREAKEND", "SINGLE_BREAKEND")
        reason <- switch(form,
          SEQUENCE = if (grepl("N", ref, fixed = TRUE) || grepl("N", alt, fixed = TRUE))
            "AMBIGUOUS_N_ALLELE",
          SYMBOLIC = "UNRESOLVED_SYMBOLIC_ALLELE",
          SPANNING_DELETION = "UNRESOLVED_SPANNING_DELETION",
          SINGLE_BREAKEND = "UNPAIRED_BREAKEND",
          BREAKEND = "UNRESOLVED_BREAKEND_ALLELE")
        deferred <- !is.null(reason)
        source_overlap <- indexed_span
        # Single-base substitutions cannot move. Other alleles must be
        # normalized before excluding them, without assuming a bounded shift.
        selected_marker <- function(p, r, a)
          !is.null(plan$phase_markers) &&
          exists(germline_phase_marker(chrom, p, r, a), plan$phase_markers, inherits = FALSE)
        if (!source_overlap && !phase_bridge && nchar(ref) == 1L &&
            nchar(alt) == 1L && !deferred && !selected_marker(pos, ref, alt)) next
        if (detailed) slice <- proc.time()[["elapsed"]]
        if (deferred) {
          sv_end <- ref_end
          if (form == "SYMBOLIC" && !is.null(info_map$END) && !identical(info_map$END, ".")) {
            sv_end <- suppressWarnings(as.numeric(info_map$END))
            if (!is.character(info_map$END) || !grepl("^[0-9]+$", info_map$END) ||
                !is.finite(sv_end) || sv_end < ref_end || sv_end > contig_length)
              fail("Invalid symbolic event END")
          }
          mate <- if (form == "BREAKEND") {
            mate_parts <- strsplit(gsub("]", "[", alt, fixed = TRUE), "[", fixed = TRUE)[[1L]]
            target <- mate_parts[[2L]]
            c(sub(":[0-9]+$", "", target), sub("^.*:", "", target))
          } else character()
          if (length(mate)) {
            mate_pos <- suppressWarnings(as.numeric(mate[[2L]]))
            mate_index <- match(mate[[1L]], reference$fai$contig)
            if (is.na(mate_index)) fail("BND mate contig absent from selected primary reference")
            if (!is.finite(mate_pos) || mate_pos != floor(mate_pos) || mate_pos < 1 ||
                mate_pos > reference$fai$length[[mate_index]] || mate_pos > 2147483647)
              fail("BND mate position outside selected primary reference")
            source_overlap <- source_overlap || germline_plan_overlaps(plan, mate[[1L]], mate_pos, mate_pos)
          }
          normalized <- list(contig = chrom, pos = as.integer(pos), end = as.integer(pos + nchar(ref) - 1L),
                             ref = ref, alt = alt, event_type = if (is_bnd) "BND" else "SV",
                             changed = FALSE)
          normalized$end <- as.integer(sv_end)
          normalized$sv_type <- if (is_bnd) "BND" else if (form == "SYMBOLIC")
            gsub("[<>]", "", alt) else form
          normalized$mate_contig <- if (length(mate)) mate[[1L]] else NULL
          normalized$mate_pos <- if (length(mate)) as.integer(mate_pos) else NULL
          # Deferred identity denotes a source assertion. No SV equivalence is
          # claimed across records until T022 establishes structural semantics.
          normalized$source_assertion <- list(input_id = input$input_id,
            source_record_id = fields[["ID"]], info = info_map)
        } else if (!adopted) next
        else if (nchar(ref) == 1L && nchar(alt) == 1L) {
          # The original REF and no-op have already been checked. SNPs cannot slide.
          normalized <- list(contig = chrom, pos = as.integer(pos), end = as.integer(pos),
            ref = ref, alt = alt, event_type = "SNV", changed = FALSE)
        } else normalized <- event_normalize(reference, chrom, pos, ref, alt, source_checked = TRUE)
        if (detailed) mark("normalization", slice)
        if (!adopted) next
        if (!is.null(collect_marker)) {
          collect_marker(normalized, marker_blocks,
            germline_plan_overlaps(discovery_plan, chrom, normalized$pos, normalized$end) ||
              (!is.null(normalized$mate_contig) && germline_plan_overlaps(discovery_plan,
                normalized$mate_contig, normalized$mate_pos, normalized$mate_pos)))
          next
        }
        if (!source_overlap && !phase_bridge &&
            !germline_plan_overlaps(plan, chrom, normalized$pos,
              if (identical(normalized$event_type, "INS")) normalized$pos + 1L else normalized$end) &&
            !selected_marker(normalized$pos, normalized$ref, normalized$alt)) next
        if (detailed) slice <- proc.time()[["elapsed"]]
        original <- list(chrom = chrom, pos = as.integer(pos), id = fields[["ID"]], ref = fields[["REF"]],
          alts = as.list(alts), filter = fields[["FILTER"]], qual = fields[["QUAL"]])
        prov <- event_source_record(input, "VCF", line_number, original, i, caller,
          fields[["INFO"]], raw_format,
          event_vcf_project_arrays(projections$info, i),
          event_vcf_project_arrays(projections$format, i))
        if (!is.null(format_values$AF) && !is.null(format_defs$AF))
          prov$evidence_format_definitions <- list(AF=format_defs$AF)
        prov$declared_reference <- declared_reference
        if (germline) {
          prov$genotype_status <- if (gt$status == "GT_ABSENT") "UNKNOWN_NO_GT" else
            "RAW_GT_PRESENT"
          if (gt$status == "CALLED_NON_DIPLOID") prov$gt_phase_supported <- FALSE
          if (!is.null(plan)) prov$original_record_sha256 <- germline_record_hash(line)
        }
        if (deferred) {
          prov$interpretation <- reason
          if (!germline && !gt$status %in% c("GT_ABSENT", "NO_CALL",
              "PARTIAL_REFERENCE_ONLY", "PARTIAL_WITH_ALT"))
            prov$genotype_excludes_allele <- !i %in% gt$called_alts
        }
        prov$header_sources <- as.list(sources)
        prov$normalization <- list(source = list(pos = as.integer(pos), ref = ref, alt = alt),
                                   canonical = normalized[c("pos", "ref", "alt")], changed = normalized$changed)
        role <- if (startsWith(input$input_role, "somatic")) "somatic" else "germline"
        if (is.null(binding)) binding <- event_row_binding(project, input)
        n <- n + 1L
        rows[[n]] <- event_record_row(project, input, normalized, prov, role, caller, deferred, binding)
        if (detailed) mark("event_allocation", slice)
        if (deferred) {
          rows[[n]]$event_warning_codes <- list("INCOMPLETE_SOURCE")
          if (audited) {
            span <- function(contig, start, end) list(contig = contig, start = start, end = end,
              reason = reason, event_id = rows[[n]]$event_id,
              source_record = rows[[n]]$original_record_ref, selected_alt_index = i)
            unresolved[[length(unresolved) + 1L]] <- span(chrom, pos, normalized$end)
            if (length(mate)) unresolved[[length(unresolved) + 1L]] <- span(mate[[1L]], mate_pos, mate_pos)
          }
        }
      }
    }
    if (audited) {
      keep <- nzchar(gt_state)
      record_count <- record_count + sum(keep)
      if (any(keep)) {
        tab <- as.data.frame(table(filter = filter[keep], gt_status = gt_state[keep],
          outcome = outcome[keep]), stringsAsFactors = FALSE)
        counts[[length(counts) + 1L]] <- tab[tab$Freq > 0L, , drop = FALSE]
      }
      if (germline) {
        keep <- gap_contig > 0L
        if (any(keep)) gaps[[length(gaps) + 1L]] <- data.frame(
          contig = gap_contig[keep], start = gap_start[keep], end = gap_end[keep])
      }
      if (!is.null(progress_path)) {
        now <- proc.time()[["elapsed"]]
        if (now - last_update >= 30) {
          run_progress(progress_path, stage, "UPDATE", audit_started,
            list(input_id = input$input_id, contig = chrom, records = record_count,
              asserted_alleles = asserted_alleles, materialized_alleles = n,
              records_per_sec = record_count / max(now - audit_started[["elapsed"]], 1)))
          last_update <- now
        }
      }
    }
    if (!is.null(somatic_trace)) writeLines(trace[nzchar(trace)], somatic_trace)
    timing[["parser"]] <- timing[["parser"]] + proc.time()[["elapsed"]] - started
  }
  if (is.null(header)) stop("Missing VCF column header")
  sample <- if (!is.na(sample_column)) header[[sample_column]] else NULL
  profile <- list(wall_seconds = as.list(timing), ref_page_hits = lookup_metrics$hit,
    ref_page_misses = lookup_metrics$miss, multibase_ref_records = lookup_metrics$multi,
    ref_validation_reads = lookup_metrics$miss + lookup_metrics$direct)
  if (detailed) profile$detailed_wall_seconds <- as.list(detail)
  if (audited && germline) {
    record <- germline_vcf_audit(input, sample, counts, gaps, reference$fai$contig)
    record$summary$asserted_alleles <- asserted_alleles
    record$summary$materialized_alleles <- n
    if (length(unresolved)) {
      record$unresolved <- split(unresolved, vapply(unresolved, `[[`, "", "contig"))
      record$summary$unresolved_alleles <- sum(vapply(rows,
        function(row) identical(row$reconstruction_status, "UNSUPPORTED"), TRUE))
    }
    record$summary$materialization <- if (is.null(plan)) "ALL_ASSERTED_ALLELES" else
      "SOMATIC_TRANSCRIPT_AND_PHASE_DEPENDENCIES"
    if (!is.null(plan)) record$dependency_plan <- plan[c("transcripts", "windows", "anchors")]
    if (!is.null(plan$phase_markers))
      record$summary$connected_phase_markers <- length(plan$phase_markers)
    record$summary$lookup <- if (is.null(indexed)) list(method = "SOURCE_STREAM") else
      c(list(method = "TABIX_OVERLAP_WITH_SOURCE_AUDIT",
        source_observations = indexed_observations), indexed$receipt)
    record$summary$profile <- profile
    audit[[input$input_id]] <- record
  }
  if (audited && !germline) {
    summary <- germline_vcf_audit(input, sample, counts, list(), character())$summary
    tab <- if (length(counts)) do.call(rbind, counts) else data.frame()
    decisions <- c(ACCEPTED = 0, EXCLUDED = 0, UNEVALUATED = 0)
    if (nrow(tab)) decisions <- vapply(names(decisions),
      function(x) sum(tab$Freq[tab$outcome == x]), 0, USE.NAMES = TRUE)
    audit[[input$input_id]] <- list(summary = list(input_id = input$input_id,
      sample_id = input$sample_id, vcf_sample_id = sample, filter_policy = if (is.null(policy))
        list(mode = "all") else policy, records = record_count, decisions = as.list(decisions),
      filter_counts = summary$filter_counts, gt_counts = summary$gt_counts,
      gt_by_filter = summary$gt_by_filter, asserted_alleles = asserted_alleles,
      accepted_alleles = accepted_alleles, excluded_alleles = excluded_alleles,
      unevaluated_alleles = unevaluated_alleles, materialized_alleles = n, profile = profile))
  }
  audit_status <- "COMPLETED"
  rows
}

event_parse_maf <- function(project, input, reference) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- NULL; rows <- list(); n <- 0L; line_number <- 0L
  required <- c("Chromosome", "Start_Position", "End_Position", "Reference_Allele",
                "Tumor_Seq_Allele1", "Tumor_Seq_Allele2")
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      line_number <- line_number + 1L
      if (startsWith(line, "#") || !nzchar(line)) next
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (is.null(header)) {
        header <- fields
        if (anyDuplicated(header) || length(setdiff(required, header))) stop("Unsupported MAF profile: required columns missing")
        next
      }
      if (length(fields) != length(header)) stop("Malformed MAF row at line ", line_number)
      names(fields) <- header
      chrom <- fields[["Chromosome"]]
      if (!chrom %in% reference$fai$contig) stop("Contig absent from selected primary reference: ", chrom)
      start <- suppressWarnings(as.numeric(fields[["Start_Position"]]))
      end <- suppressWarnings(as.numeric(fields[["End_Position"]]))
      if (any(!is.finite(c(start, end))) || any(c(start, end) != floor(c(start, end))) ||
          start < 1 || end < 0 || start > 2147483647 || end > 2147483647)
        stop("Invalid MAF coordinates at line ", line_number)
      if ("NCBI_Build" %in% header && fields[["NCBI_Build"]] != ".")
        event_check_build_declaration(fields[["NCBI_Build"]], reference$assembly, "MAF build")
      if ("Tumor_Sample_Barcode" %in% header && nzchar(fields[["Tumor_Sample_Barcode"]]) &&
          fields[["Tumor_Sample_Barcode"]] != input$sample_id)
        stop("MAF sample does not match authoritative input sample binding")
      source_ref <- fields[["Reference_Allele"]]
      alleles <- fields[c("Tumor_Seq_Allele1", "Tumor_Seq_Allele2")]
      if (!source_ref %in% c("-") && !grepl("^[ACGT]+$", source_ref)) stop("Malformed MAF REF")
      if (any(!vapply(alleles, function(x) x == "-" || grepl("^[ACGT]+$", x), TRUE)))
        stop("Malformed MAF tumor allele")
      alts <- unique(unname(alleles[alleles != source_ref]))
      if (!length(alts)) stop("MAF no-op tumor alleles")
      if (start > end) stop("MAF Start_Position exceeds End_Position")
      if (source_ref == "-") {
        if (end != start + 1L) stop("MAF insertion requires End_Position = Start_Position + 1")
      } else if (end != start + nchar(source_ref) - 1L) stop("MAF REF length/interval conflict")
      original <- as.list(fields)
      original$filter <- if ("FILTER" %in% header) fields[["FILTER"]] else NULL
      for (i in seq_along(alts)) {
        source_alt <- alts[[i]]
        variant_type <- if (source_ref == "-" || nchar(source_ref) < nchar(source_alt)) "INS" else
          if (source_alt == "-" || nchar(source_ref) > nchar(source_alt)) "DEL" else
            if (nchar(source_ref) > 3L) "ONP" else c("SNP", "DNP", "TNP")[[nchar(source_ref)]]
        declared_type <- if ("Variant_Type" %in% header) fields[["Variant_Type"]] else ""
        if (nzchar(declared_type) && declared_type != "." && declared_type != variant_type)
          stop("MAF Variant_Type contradicts genomic allele at line ", line_number)
        if (source_ref == "-") {
          anchor <- event_reference_fetch(reference, chrom, start, start)
          pos <- start; ref <- anchor; alt <- paste0(anchor, source_alt)
        } else if (source_alt == "-") {
          if (start <= 1L) stop("MAF deletion at contig start has no left anchor")
          anchor <- event_reference_fetch(reference, chrom, start - 1L, start - 1L)
          pos <- start - 1L; ref <- paste0(anchor, source_ref); alt <- anchor
        } else {
          pos <- start; ref <- source_ref; alt <- source_alt
        }
        normalized <- event_normalize(reference, chrom, pos, ref, alt)
        prov <- event_source_record(input, "MAF", line_number, original, i,
          if ("Caller" %in% header && nzchar(fields[["Caller"]])) fields[["Caller"]] else NULL)
        prov$normalization <- list(source = list(start = as.integer(start), end = as.integer(end),
          ref = source_ref, alt = source_alt), canonical = normalized[c("pos", "ref", "alt")],
          changed = normalized$changed || source_ref == "-" || source_alt == "-")
        role <- if (startsWith(input$input_role, "somatic")) "somatic" else "germline"
        n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov, role, prov$caller)
      }
    }
  }
  if (is.null(header)) stop("Missing MAF header")
  rows
}

event_parse_annovar <- function(project, input, reference) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  if (anyDuplicated(header) || length(setdiff(c("Chr", "Start", "End", "Ref", "Alt"), header)))
    stop("Unsupported ANNOVAR table: required columns missing")
  rows <- list(); n <- 0L; line_number <- 1L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      line_number <- line_number + 1L
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stop("Malformed ANNOVAR row at line ", line_number)
      names(fields) <- header
      chrom <- fields[["Chr"]]
      if (!chrom %in% reference$fai$contig) stop("Contig absent from selected primary reference: ", chrom)
      start <- suppressWarnings(as.numeric(fields[["Start"]]))
      end <- suppressWarnings(as.numeric(fields[["End"]]))
      if (any(!is.finite(c(start, end))) || any(c(start, end) != floor(c(start, end))) ||
          start < 1 || end < 0 || start > 2147483647 || end > 2147483647)
        stop("Invalid ANNOVAR coordinates at line ", line_number)
      source_ref <- fields[["Ref"]]; source_alt <- fields[["Alt"]]
      if (source_ref == "0")
        stop("ANNOVAR Ref=0 lacks an independently REF-validatable small-event allele at line ", line_number)
      if (!(source_ref == "-" || grepl("^[ACGT]+$", source_ref)) ||
          !(source_alt == "-" || grepl("^[ACGT]+$", source_alt)) || source_ref == source_alt)
        stop("Malformed ANNOVAR alleles at line ", line_number)
      if (source_ref == "-") {
        if (start != end) stop("ANNOVAR insertion requires Start = End")
        anchor <- event_reference_fetch(reference, chrom, start, start)
        pos <- start; ref <- anchor; alt <- paste0(anchor, source_alt)
      } else if (source_alt == "-") {
        if (end != start + nchar(source_ref) - 1L || start <= 1L)
          stop("ANNOVAR deletion interval conflict")
        anchor <- event_reference_fetch(reference, chrom, start - 1L, start - 1L)
        pos <- start - 1L; ref <- paste0(anchor, source_ref); alt <- anchor
      } else {
        if (end != start + nchar(source_ref) - 1L) stop("ANNOVAR interval/REF conflict")
        pos <- start; ref <- source_ref; alt <- source_alt
      }
      normalized <- event_normalize(reference, chrom, pos, ref, alt)
      original <- as.list(fields); original$filter <- NULL
      prov <- event_source_record(input, "ANNOVAR", line_number, original)
      prov$normalization <- list(source = list(start = as.integer(start), end = as.integer(end),
        ref = source_ref, alt = source_alt), canonical = normalized[c("pos", "ref", "alt")],
        changed = normalized$changed || source_ref == "-" || source_alt == "-")
      role <- if (startsWith(input$input_role, "somatic")) "somatic" else "germline"
      n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov, role)
    }
  }
  rows
}

event_parse_snp_table <- function(project, input, reference, plan = NULL) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  if (anyDuplicated(header) || length(setdiff(c("CHROM", "POS", "REF", "ALT"), header)))
    stop("Unsupported legacy SNP table")
  rows <- list(); n <- 0L; line_number <- 1L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      line_number <- line_number + 1L
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stop("Malformed SNP table row")
      names(fields) <- header
      pos <- suppressWarnings(as.numeric(fields[["POS"]]))
      if (!is.finite(pos) || pos != floor(pos) || pos < 1 || pos > 2147483647)
        stop("Invalid SNP table POS")
      alts <- strsplit(fields[["ALT"]], ",", fixed = TRUE)[[1L]]
      if (!length(alts) || any(!grepl("^[ACGT]+$", alts))) stop("Malformed SNP table ALT")
      original <- as.list(fields)
      original$filter <- if ("FILTER" %in% header) fields[["FILTER"]] else NULL
      for (i in seq_along(alts)) {
        normalized <- event_normalize(reference, fields[["CHROM"]], as.integer(pos),
          fields[["REF"]], alts[[i]])
        if (!germline_plan_overlaps(plan, normalized$contig, normalized$pos, normalized$end)) next
        prov <- event_source_record(input, "legacy_SNP_table", line_number, original, i)
        prov$genotype_status <- "UNKNOWN_NO_SAMPLE_GT"
        prov$normalization <- list(source = list(pos = as.integer(pos), ref = fields[["REF"]],
          alt = alts[[i]]), canonical = normalized[c("pos", "ref", "alt")], changed = normalized$changed)
        n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov, "germline")
      }
    }
  }
  rows
}

event_parse_bnd_table <- function(project, input, reference) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  required <- c("Chr", "Start", "End", "Ref", "Alt", "mateID")
  if (anyDuplicated(header) || length(setdiff(required, header)))
    stop("Unsupported legacy BND table")
  rows <- list(); n <- 0L; line_number <- 1L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      line_number <- line_number + 1L
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stop("Malformed BND table row")
      names(fields) <- header
      pos <- suppressWarnings(as.numeric(fields[["Start"]]))
      end <- suppressWarnings(as.numeric(fields[["End"]]))
      if (!is.finite(pos) || pos != floor(pos) || pos < 1 || pos > 2147483647 ||
          !identical(pos, end) || nchar(fields[["Ref"]]) != 1L)
        stop("Invalid BND table local coordinates")
      chrom <- fields[["Chr"]]; ref <- fields[["Ref"]]; alt <- fields[["Alt"]]
      event_validate_ref(reference, chrom, as.integer(pos), ref)
      pieces <- strsplit(gsub("]", "[", alt, fixed = TRUE), "[", fixed = TRUE)[[1L]]
      parts <- strsplit(pieces[grepl(":", pieces, fixed = TRUE)], ":", fixed = TRUE)
      if (length(parts) != 1L || length(parts[[1L]]) != 2L ||
          !grepl("^[0-9]+$", parts[[1L]][[2L]]) ||
          !(grepl("[", alt, fixed = TRUE) || grepl("]", alt, fixed = TRUE)))
        stop("Malformed BND table mate syntax")
      mate_index <- match(parts[[1L]][[1L]], reference$fai$contig)
      mate_pos <- suppressWarnings(as.numeric(parts[[1L]][[2L]]))
      if (is.na(mate_index)) stop("BND mate contig absent from selected primary reference")
      if (!is.finite(mate_pos) || mate_pos < 1 || mate_pos > 2147483647 ||
          mate_pos > reference$fai$length[[mate_index]]) stop("BND mate position outside selected primary reference")
      original <- as.list(fields); original$filter <- NULL
      normalized <- list(contig = chrom, pos = as.integer(pos), end = as.integer(end),
        ref = ref, alt = alt, event_type = "BND", changed = FALSE, sv_type = "BND",
        mate_contig = parts[[1L]][[1L]], mate_pos = as.integer(mate_pos),
        source_assertion = list(input_id = input$input_id, mateID = fields[["mateID"]],
          source_record = original))
      prov <- event_source_record(input, "legacy_BND_table", line_number, original)
      n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov, "somatic", deferred = TRUE)
    }
  }
  rows
}

event_parse_sequence <- function(project, input) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  fragment <- identical(input$input_role, "sequence_fragment")
  required <- if (fragment) c("label", "sequence") else c("label", "input_nm_id", "reading_frame")
  allowed <- c(required, "group_id", "reference_nm_id", "reference_gene_symbol", "source_annotation", "sequence")
  if (anyDuplicated(header) || length(setdiff(required, header)) || length(setdiff(header, allowed)))
    stop("Unsupported legacy sequence source table")
  rows <- list(); n <- 0L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stop("Malformed legacy sequence row")
      names(fields) <- header
      if (!nzchar(fields[["label"]])) stop("Missing sequence label")
      if (fragment && !grepl("^[A-Za-z*]+$", fields[["sequence"]])) stop("Malformed sequence fragment")
      if (!fragment && (!nzchar(fields[["input_nm_id"]]) ||
          !fields[["reading_frame"]] %in% c("1", "2", "3")))
        stop("Invalid entire-region source")
      original <- as.list(fields); original$source_mode <- if (fragment) "fragment" else "entire-region"
      original$filter <- NULL
      prov <- event_source_record(input, "legacy_sequence_TSV", n + 2L, original)
      normalized <- list(contig = NULL, pos = NULL, end = NULL, ref = NULL, alt = NULL,
                         event_type = "SEQUENCE")
      row <- event_record_row(project, input, normalized, prov, "source", deferred = TRUE)
      row$canonical_event <- list(namespace = "t006-legacy-sequence-source-v1", identity = list(
        source_mode = original$source_mode, input_id = input$input_id, label = fields[["label"]],
        source_record = original))
      row["genome_assembly"] <- list(NULL)
      row["pos"] <- list(NULL); row["end"] <- list(NULL)
      row$event_key <- biological_id("event_key", list(genome_assembly = NULL,
        canonical_event = row$canonical_event), schema_contract())
      row$event_id <- biological_id("event_id", list(context_id = row$analysis_context,
        patient_id = row$patient_id, sample_id = row$sample_id, event_key = row$event_key), schema_contract())
      n <- n + 1L; rows[[n]] <- row
    }
  }
  rows
}

event_parse_vep <- function(project, input, reference) {
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- readLines(con, n = 1L, warn = FALSE)
  line_number <- length(header)
  while (length(header) && startsWith(header, "##")) {
    header <- readLines(con, n = 1L, warn = FALSE)
    line_number <- line_number + length(header)
  }
  fields <- strsplit(sub("^#", "", header), "\t", fixed = TRUE)
  header <- unlist(fields, use.names = FALSE)
  required <- c("Uploaded_variation", "Location", "Allele", "Consequence")
  if (anyDuplicated(header) || length(setdiff(required, header)))
    stop("Unsupported VEP table: required columns missing")
  rows <- list(); n <- 0L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      line_number <- line_number + 1L
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stop("Malformed VEP row at line ", line_number)
      names(fields) <- header
      location <- strsplit(fields[["Location"]], ":", fixed = TRUE)[[1L]]
      if (length(location) != 2L || !grepl("^[0-9]+(-[0-9]+)?$", location[[2L]]) ||
          !grepl("^(-|[ACGT]+)$", fields[["Allele"]]))
        stop("VEP source cannot be mapped to a genomic sequence assertion at line ", line_number)
      chrom <- location[[1L]]
      bounds <- suppressWarnings(as.numeric(strsplit(location[[2L]], "-", fixed = TRUE)[[1L]]))
      if (length(bounds) == 1L) bounds <- rep(bounds, 2L)
      start <- bounds[[1L]]; end <- bounds[[2L]]
      if (any(!is.finite(bounds)) || any(bounds > 2147483647) || start < 1 || end < 0 ||
          !(start <= end || start == end + 1L))
        stop("Invalid VEP Location at line ", line_number)
      # VEP's legacy table has no genomic REF. Resolve it from the selected
      # reference, and retain that fact separately from the source columns.
      source_alt <- fields[["Allele"]]
      if (start == end + 1L) {
        if (end < 1L || source_alt == "-") stop("Invalid VEP insertion assertion")
        anchor <- event_reference_fetch(reference, chrom, as.integer(end), as.integer(end))
        pos <- end; ref <- anchor; alt <- paste0(anchor, source_alt)
      } else if (source_alt == "-") {
        if (start <= 1L) stop("VEP deletion at contig start has no left anchor")
        anchor <- event_reference_fetch(reference, chrom, as.integer(start - 1L), as.integer(start - 1L))
        sequence <- event_reference_fetch(reference, chrom, as.integer(start), as.integer(end))
        pos <- start - 1L; ref <- paste0(anchor, sequence); alt <- anchor
      } else {
        pos <- start
        ref <- event_reference_fetch(reference, chrom, as.integer(start), as.integer(end))
        alt <- source_alt
      }
      normalized <- event_normalize(reference, chrom, as.integer(pos), ref, alt)
      original <- as.list(fields); original$filter <- NULL
      prov <- event_source_record(input, "VEP", line_number, original)
      prov$reference_allele_origin <- "selected_T005_reference_not_source_column"
      prov$normalization <- list(source = list(location = fields[["Location"]], alt = source_alt),
        canonical = normalized[c("pos", "ref", "alt")],
        changed = normalized$changed || start == end + 1L || source_alt == "-")
      role <- if (startsWith(input$input_role, "somatic")) "somatic" else "germline"
      n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov, role)
    }
  }
  rows
}

event_parse_canonical <- function(project, input, reference) {
  # Input-only TSV profile: every T002 field is a column; structured cells are JSON.
  # This does not define final public result serialization.
  con <- reference_connection(input$resolved_path); on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  contract <- schema_contract(); fields <- contract$tables$events$fields
  allowed <- vapply(fields, `[[`, "", "name")
  if (anyDuplicated(header) || length(setdiff(allowed, header)) || length(setdiff(header, allowed)))
    stop("Canonical event TSV must contain exactly T002 event columns")
  defs <- stats::setNames(fields, allowed); rows <- list(); n <- 0L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(chunk)) break
    for (line in chunk) {
      values <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(values) != length(header)) stop("Malformed canonical TSV row")
      names(values) <- header
      row <- stats::setNames(rep(list(NULL), length(allowed)), allowed)
      for (key in allowed) {
        value <- values[[key]]; type <- defs[[key]]$type
        if (value == "\\N") next
        row[key] <- list(switch(type,
          object = jsonlite::fromJSON(value, simplifyVector = FALSE),
          array = jsonlite::fromJSON(value, simplifyVector = FALSE),
          json = jsonlite::fromJSON(value, simplifyVector = FALSE),
          integer = as.integer(value), number = as.numeric(value),
          boolean = if (value == "true") TRUE else if (value == "false") FALSE else stop("Invalid boolean"),
          value))
      }
      validate_table(list(row), "events", contract)
      if (!identical(row$event_key, biological_id("event_key",
            row[c("genome_assembly", "canonical_event")], contract)) ||
          !identical(row$event_id, biological_id("event_id", list(context_id = row$analysis_context,
            patient_id = row$patient_id, sample_id = row$sample_id,
            event_key = row$event_key), contract))) stop("Canonical TSV source ID mismatch")
      sample <- Filter(function(x) identical(x$sample_id, input$sample_id), project$samples)
      if (length(sample) != 1L || !identical(row$sample_id, input$sample_id) ||
          !identical(row$patient_id, sample[[1L]]$patient_id) ||
          !identical(row$genome_assembly, reference$assembly)) stop("Canonical event input binding mismatch")
      if (!row$event_type %in% c("SNV", "MNV", "INS", "DEL", "INDEL"))
        stop("Canonical TSV profile supports sequence-resolved small events only")
      normalized <- event_normalize(reference, row$contig, row$pos, row$ref, row$alt)
      if (normalized$changed || !identical(normalized$event_type, row$event_type) ||
          !identical(normalized$end, row$end)) stop("Canonical TSV event is not normalized")
      if (!row$event_role %in% c("somatic", "germline"))
        stop("Canonical TSV profile requires somatic or germline event role")
      expected <- list(namespace = "t006-primary-small-variant-v1", identity = list(
        event_role = row$event_role, contig = normalized$contig, pos = normalized$pos,
        ref = normalized$ref, alt = normalized$alt))
      if (!identical(canonical_bytes(row$canonical_event), canonical_bytes(expected)))
        stop("Canonical TSV canonical_event disagrees with normalized allele")
      original <- list(source_analysis_id = row$analysis_id,
        source_analysis_context = row$analysis_context, source_patient_id = row$patient_id,
        source_sample_id = row$sample_id, source_canonical_event = row$canonical_event,
        source_event_id = row$event_id,
        source_event_key = row$event_key, source_details = row$event_details_json,
        chrom = row$contig, pos = row$pos, ref = row$ref,
        alts = list(row$alt), filter = row$caller_filter)
      prov <- event_source_record(input, "canonical_T002_TSV", n + 2L,
                                  original, caller = row$caller)
      prov$normalization <- list(source = list(pos = row$pos, ref = row$ref, alt = row$alt),
        canonical = normalized[c("pos", "ref", "alt")], changed = FALSE)
      n <- n + 1L; rows[[n]] <- event_record_row(project, input, normalized, prov,
                                                 row$event_role, row$caller)
    }
  }
  validate_table(rows, "events", contract)
  rows
}

event_import_project <- function(project, audit = NULL, scoped = FALSE, bnd = list(),
                                 somatic_audit = NULL, fingerprint = NULL, bundle = NULL) {
  if (!length(project$inputs)) stop("Real event run requires event input; no-input production is not implemented in T004")
  roles <- vapply(project$inputs, `[[`, "", "input_role")
  if (any(!roles %in% c(event_input_roles(), source_input_roles(), long_read_roles(), recognition_roles(), presentation_roles(), longitudinal_roles(), "peptide_fasta")))
    stop("Production input stage for this role is not implemented in T004/T006")
  inputs <- Filter(function(x) x$input_role %in% event_input_roles(), project$inputs)
  if (!length(inputs)) return(list())
  if (is.null(bundle)) bundle <- run_progress_stage(project, "event_reference_bundle",
    reference_bundle(project, retain_indexes = TRUE))
  reference <- event_reference_open(bundle); on.exit(event_reference_close(reference))
  staged <- new.env(parent = emptyenv())
  staged$rows <- list()
  somatic_samples <- vapply(Filter(function(input) startsWith(input$input_role, "somatic_"),
    project$inputs), `[[`, "", "sample_id")
  if (scoped) {
    late <- vapply(inputs, function(input) input$input_role %in%
      c("germline_vcf", "germline_snp_table"), TRUE)
    inputs <- c(inputs[!late], inputs[late])
  }
  plans <- new.env(hash = TRUE, parent = emptyenv())
  for (input in inputs) {
    current <- integrity_record(input$resolved_path, project$config$checksum, input$integrity$declared)
    if (!identical(current, input$integrity)) stop("Event source changed since project binding: ", input$input_id)
  }
  for (input in inputs) {
    plan <- NULL
    sample <- input$sample_id
    if (scoped && input$input_role %in% c("germline_vcf", "germline_snp_table") &&
        sample %in% somatic_samples) {
      plan <- plans[[sample]]
      if (is.null(plan)) {
        own <- Filter(function(row) identical(row$sample_id, sample), staged$rows)
        normals <- Filter(function(source) identical(source$sample_id, sample) &&
          source$input_role == "germline_vcf", inputs)
        build_plan <- function(trace = NULL) {
          plan <- run_progress_stage(project, "germline_dependency_plan",
            germline_plan(bundle, own, sample, bnd, project))
          if (length(normals) > 1L)
            plan$phase_markers <- run_progress_stage(project, "germline_phase_discovery",
              germline_phase_closure(project, normals, reference, plan, own))
          plan
        }
        plan <- if (is.null(fingerprint)) build_plan() else event_cache_step(project,
          fingerprint, list(stage = "germline_dependency_plan", id = sample), build_plan)
        plans[[sample]] <- plan
      }
    }
    parse_vcf <- function() {
      somatic <- input$input_role == "somatic_vcf"
      target <- if (somatic) somatic_audit else audit
      build <- function(trace) {
        isolated <- if (!is.null(target)) new.env(parent = emptyenv())
        items <- event_parse_vcf(project, input, reference, isolated, plan, somatic_trace = trace)
        list(rows = items, audit = isolated[[input$input_id]])
      }
      record <- if (is.null(fingerprint)) build(NULL) else event_cache_step(project, fingerprint,
        list(stage = if (somatic) "somatic_vcf_audit" else "germline_vcf_audit", id = input$input_id),
        build, trace = somatic && !is.null(somatic_audit))
      if (!is.null(target)) target[[input$input_id]] <- record$audit
      record$rows
    }
    parsed <- switch(input$input_role,
      somatic_vcf = parse_vcf(),
      germline_vcf = parse_vcf(),
      somatic_maf = event_parse_maf(project, input, reference),
      germline_maf = event_parse_maf(project, input, reference),
      canonical_events = event_parse_canonical(project, input, reference),
      somatic_annovar = event_parse_annovar(project, input, reference),
      germline_annovar = event_parse_annovar(project, input, reference),
      somatic_vep = event_parse_vep(project, input, reference),
      germline_vep = event_parse_vep(project, input, reference),
      sequence_fragment = event_parse_sequence(project, input),
      sequence_entire_region = event_parse_sequence(project, input),
      germline_snp_table = event_parse_snp_table(project, input, reference, plan),
      somatic_bnd_table = event_parse_bnd_table(project, input, reference))
    staged$rows <- c(staged$rows, parsed)
    parsed <- NULL
  }
  run_progress_stage(project, "event_provenance_merge", event_merge_staged(staged))
}
