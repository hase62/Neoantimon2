# A retained low-coordinate flank is traversed forward when leaving a
# breakend and backward when entering it. Insertions below are stored in
# the direction of traversal from the local record to its mate.
source_bnd_alt <- function(alt, ref) {
  m <- regexec("^([ACGT]*)([][])([^][,:]+):([1-9][0-9]*)\\2([ACGT]*)$", alt,
    perl = TRUE)
  p <- regmatches(alt, m)[[1L]]
  if (!length(p) || nzchar(p[[2L]]) == nzchar(p[[6L]])) return(NULL)
  local_low <- nzchar(p[[2L]])
  bases <- if (local_low) p[[2L]] else p[[6L]]
  if (!(if (local_low) startsWith(bases, ref) else endsWith(bases, ref))) return(NULL)
  insertion <- if (local_low) substring(bases, 2L) else
    substr(bases, 1L, nchar(bases) - 1L)
  list(contig = p[[4L]], position = suppressWarnings(as.integer(p[[5L]])),
    local_low = local_low, mate_low = p[[3L]] == "]",
    insertion = if (local_low || !nzchar(insertion)) insertion else
      reconstruction_reverse_complement(insertion))
}

source_bnd_rows <- function(input, reference) {
  lines <- reference_lines(input$resolved_path)
  headers <- which(startsWith(lines, "#CHROM\t"))
  if (length(headers) != 1L) stop("Expected one SV VCF column header")
  h <- headers[[1L]]
  header <- strsplit(lines[[h]], "\t", fixed = TRUE)[[1L]]
  fixed <- c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  if (length(header) < 8L || !identical(header[1:8], fixed))
    stop("Malformed SV VCF column header")
  sample <- if (is.null(input$vcf_sample_id)) input$sample_id else input$vcf_sample_id
  column <- match(sample, header)
  if (length(header) == 8L && !is.null(input$vcf_sample_id))
    stop("Declared SV VCF sample column is absent")
  if (length(header) != 8L && (length(header) < 10L || header[[9L]] != "FORMAT" ||
      anyDuplicated(header) || is.na(column) || column < 10L ||
      (length(header) > 10L && is.null(input$vcf_sample_id))))
    stop("SV VCF requires an exact, explicitly bound sample column")
  meta <- lines[seq_len(h - 1L)]
  declarations <- grep("^##reference=", meta, value = TRUE)
  for (line in declarations)
    event_check_build_declaration(substring(line, 13L), reference$assembly, "SV VCF reference")
  for (line in grep("^##contig=<", meta, value = TRUE)) {
    d <- event_vcf_meta(line)
    if (is.null(d$ID)) stop("Malformed SV VCF contig header")
    event_check_build_declaration(d$assembly, reference$assembly, "SV VCF contig assembly")
    i <- match(d$ID, reference$fai$contig)
    if (!is.na(i) && !is.null(d$length) &&
        (!grepl("^[0-9]+$", d$length) || as.numeric(d$length) != reference$fai$length[[i]]))
      stop("SV VCF contig length mismatch: ", d$ID)
  }
  caller_header <- grep("^##(source|SAVANA|savana)", meta, value = TRUE)
  savana <- any(grepl("savana", caller_header, ignore.case = TRUE))
  provider <- if (savana) "SAVANA" else "paired_breakend_vcf"
  hash <- digest::digest(file = input$resolved_path, algo = "sha256", serialize = FALSE)
  rows <- lapply(seq_along(lines)[seq_along(lines) > h], function(i) {
    f <- strsplit(lines[[i]], "\t", fixed = TRUE)[[1L]]
    if (length(f) != length(header) || any(!nzchar(f))) stop("Malformed SV VCF row ", i)
    info <- event_vcf_info_map(f[[8L]])
    gt <- if (is.na(column)) NULL else event_vcf_format(list(keys = f[[9L]],
      sample = f[[column]]))$GT
    list(line = i, contig = f[[1L]], pos = suppressWarnings(as.integer(f[[2L]])),
      id = f[[3L]], ref = f[[4L]], alt = f[[5L]], filter = f[[7L]], info = info,
      gt = gt, raw = as.list(stats::setNames(f, header)), raw_line = lines[[i]])
  })
  ids <- split(seq_along(rows), vapply(rows, `[[`, "", "id"))
  valid <- function(r) {
    type <- if (is.null(r$info$SVTYPE)) r$info$SV_TYPE else r$info$SVTYPE
    if (grepl("^<", r$alt) || (!is.null(type) && !identical(type, "BND")))
      return("UNSUPPORTED_SV_TYPE")
    if (startsWith(r$alt, ".") || endsWith(r$alt, "."))
      return("UNPAIRED_BREAKEND")
    if (r$filter != "PASS") return("FILTER_EXCLUDED")
    if (!is.null(r$info$IMPRECISE) || any(vapply(r$info[c("CIPOS", "CIEND")],
        function(x) !is.null(x) && !identical(x, "0,0"), TRUE)))
      return("IMPRECISE_BREAKEND")
    if (!is.null(r$gt) && (!grepl("^[01]([/|][01])*$", r$gt) || !grepl("1", r$gt)))
      return("GENOTYPE_ALT_NOT_CONFIRMED")
    reads <- r$info$TUMOUR_READ_SUPPORT
    if (!is.null(reads) && (!is.character(reads) || !grepl("^[0-9]+$", reads) ||
        as.numeric(reads) < 1)) return("INSUFFICIENT_TUMOR_SUPPORT")
    if (!is.null(r$info$CLASS) && !identical(r$info$CLASS, "SOMATIC"))
      return("CLASSIFICATION_EXCLUDED")
    if (is.na(r$pos) || r$pos < 1L || !grepl("^[ACGT]$", r$ref))
      return("INVALID_REFERENCE_ANCHOR")
    contig <- match(r$contig, reference$fai$contig)
    if (is.na(contig) || r$pos > reference$fai$length[[contig]])
      return("BREAKEND_OUTSIDE_REFERENCE")
    if (event_reference_fetch(reference, r$contig, r$pos, r$pos) != r$ref)
      return("REFERENCE_ANCHOR_MISMATCH")
    NULL
  }
  record <- function(a, b = NULL, structure = NULL, reason = NULL) {
    artifact <- list(input_id = input$input_id, sha256 = hash)
    lines <- c(a$line, b$line)
    raw <- lapply(Filter(Negate(is.null), list(a, b)), function(r)
      list(line = r$line, fields = r$raw, info = r$info, raw_line = r$raw_line))
    obs <- source_id("source_observation_id", list(artifact = artifact, lines = as.list(lines)))
    if (is.null(structure)) structure <- list(sample_id = input$sample_id,
      reference_build = reference$assembly, source_type = "breakend",
      contig = a$contig, position = a$pos)
    list(source_type = structure$source_type,
      source_event_id = if (is.null(reason)) source_id("bnd_fusion_event_id", structure) else
        source_id("unresolved_breakend_id", list(observation = obs)),
      structure = structure, observation_id = obs, provider = provider,
      provider_version = input$version, caller_header = as.list(caller_header),
      source_record_id = a$id, mate_record_id = b$id,
      vcf_sample_id = if (!is.na(column)) sample else NULL,
      binding_reason = input$binding_reason,
      support = list(tumor_reads = a$info$TUMOUR_READ_SUPPORT,
        normal_reads = a$info$NORMAL_READ_SUPPORT, tumor_af = a$info$TUMOUR_AF,
        normal_af = a$info$NORMAL_AF),
      provider_classification = a$info$CLASS, provider_filters = a$filter,
      raw_fields = raw, artifact = artifact,
      mapping_status = if (is.null(reason)) "PENDING" else reason,
      observed_status = if (is.null(reason)) "STRUCTURAL_HYPOTHESIS" else reason,
      tumor_specificity = "normal_not_evaluated")
  }
  lapply(rows, function(a) {
    reason <- valid(a)
    if (!is.null(reason)) return(record(a, reason = reason))
    mate <- a$info$MATEID
    if (a$id != "." && length(ids[[a$id]]) != 1L)
      return(record(a, reason = "DUPLICATE_BREAKEND_ID"))
    if (a$id == "." || !is.character(mate) || mate == "." || grepl(",", mate) ||
        is.null(ids[[mate]])) return(record(a, reason = "UNPAIRED_BREAKEND"))
    if (length(ids[[mate]]) != 1L) return(record(a, reason = "AMBIGUOUS_MATE"))
    b <- rows[[ids[[mate]]]]
    reason <- valid(b)
    if (!is.null(reason)) return(record(a, b, reason = paste0("MATE_", reason)))
    p <- source_bnd_alt(a$alt, a$ref)
    q <- source_bnd_alt(b$alt, b$ref)
    if (is.null(p) || is.null(q)) return(record(a, b, reason = "UNSUPPORTED_BREAKEND_ALT"))
    if (a$id == b$id || !identical(b$info$MATEID, a$id) ||
        p$contig != b$contig || q$contig != a$contig ||
        !identical(p$position, b$pos) || !identical(q$position, a$pos) ||
        p$mate_low != q$local_low || q$mate_low != p$local_low)
      return(record(a, b, reason = "INCONSISTENT_MATE"))
    reverse <- if (nzchar(q$insertion)) reconstruction_reverse_complement(q$insertion) else ""
    if (!identical(p$insertion, reverse))
      return(record(a, b, reason = "INCONSISTENT_INSERTION"))
    structure <- list(sample_id = input$sample_id, reference_build = reference$assembly,
      source_type = "fusion", evidence_type = "STRUCTURAL_HYPOTHESIS",
      left = list(contig = a$contig, position = a$pos, strand = if (p$local_low) "+" else "-"),
      right = list(contig = b$contig, position = b$pos, strand = if (q$local_low) "-" else "+"),
      genes = list(list(name = "UNRESOLVED"), list(name = "UNRESOLVED")),
      insertion = p$insertion)
    record(a, b, structure)
  })
}
