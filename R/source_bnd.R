# A retained low-coordinate flank is traversed forward when leaving a
# breakend and backward when entering it. Insertions below are stored in
# the direction of traversal from the local record to its mate.
source_bnd_alt <- function(alt, ref, severus = FALSE) {
  alphabet <- if (severus) "ACGTN" else "ACGT"
  position <- if (severus) "(0|[1-9][0-9]*)" else "([1-9][0-9]*)"
  m <- regexec(paste0("^([", alphabet, "]*)([][])([^][,:]+):", position,"\\2([", alphabet, "]*)$"), alt,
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

# Severus 1.7 writes interbase BAM boundaries. The retained lower flank
# ends at the boundary's 1-based position. The higher flank starts one later.
source_bnd_anchor <- function(row, alt, reference, severus) {
  pos <- row$pos
  if (severus && !alt$local_low && !is.na(pos)) pos <- pos + 1
  contig <- match(row$contig, reference$fai$contig)
  if (is.na(contig) || is.na(pos) || pos < 1 || pos > reference$fai$length[[contig]])
    return(list(reason = "BREAKEND_OUTSIDE_REFERENCE"))
  base <- event_reference_fetch(reference, row$contig, pos, pos)
  if (!grepl("^[ACGT]$", base)) return(list(reason = "UNRESOLVED_REFERENCE_ANCHOR"))
  if (row$ref != base && !(severus && row$ref == "N"))
    return(list(reason = "REFERENCE_ANCHOR_MISMATCH"))
  list(contig = row$contig, reported_position = row$pos, reported_ref = row$ref,
    position = as.integer(pos), reference_base = base, reference_build = reference$assembly,
    coordinate_basis = if (severus) "SEVERUS_INTERBASE" else "VCF_ANCHOR")
}

source_severus_insertion <- function(a, b, p, q) {
  # The writer copies the same read-derived INSSEQ into both mates, without
  # tying the read traversal to the ordered endpoints. Only an invariant
  # sequence has a determined orientation from these records alone.
  values <- lapply(list(a$info, b$info), function(info) {
    length <- info$INSLEN
    sequence <- info$INSSEQ
    if (is.null(length) && is.null(sequence)) return(list(length = 0L, sequence = ""))
    if (!is.character(length) || !grepl("^[1-9][0-9]*$", length))
      return(list(reason = "INVALID_SEVERUS_INSERTION_LENGTH"))
    length <- suppressWarnings(as.integer(length))
    if (is.na(length)) return(list(reason = "INVALID_SEVERUS_INSERTION_LENGTH"))
    if (is.null(sequence) || identical(sequence, "."))
      return(list(reason = "INSERTION_SEQUENCE_UNAVAILABLE"))
    if (!is.character(sequence) || !grepl("^[ACGT]+$", sequence) || nchar(sequence) != length)
      return(list(reason = "INVALID_SEVERUS_INSERTION_SEQUENCE"))
    list(length = length, sequence = sequence)
  })
  if (nzchar(p$insertion) || nzchar(q$insertion))
    return(list(reason = "UNSUPPORTED_SEVERUS_ALT_INSERTION"))
  for (value in values) if (!is.null(value$reason)) return(value)
  if (!identical(values[[1L]], values[[2L]]))
    return(list(reason = "INCONSISTENT_INSERTION"))
  sequence <- values[[1L]]$sequence
  if (nzchar(sequence) && sequence != reconstruction_reverse_complement(sequence))
    return(list(reason = "SEVERUS_INSERTION_ORIENTATION_UNRESOLVED"))
  list(sequence = sequence)
}

# The 1.5 writer emits STRANDS in _1/_2 order on both records and
# reverses the mixed-direction ALT branches. Verify the original encoding
# before converting the ordered interbase directions to canonical anchors.
source_severus15_pair <- function(a, b, p, q) {
  if (!grepl("_[12]$", a$id) || !grepl("_[12]$", b$id) ||
      identical(substring(a$id, nchar(a$id)), substring(b$id, nchar(b$id))) ||
      !identical(sub("_[12]$", "", a$id), sub("_[12]$", "", b$id))) return(NULL)
  strands <- a$info$STRANDS
  if (is.null(strands) || !grepl("^[+-]{2}$", strands) ||
      !identical(strands, b$info$STRANDS)) return(NULL)
  sides <- strsplit(strands, "", fixed = TRUE)[[1L]] == "+"
  if (endsWith(a$id, "_2")) sides <- rev(sides)
  encoded <- if (sides[[1L]] == sides[[2L]]) sides else !sides
  if (!identical(c(p$local_low, p$mate_low), encoded) ||
      !identical(c(q$local_low, q$mate_low), rev(encoded))) return(NULL)
  p$local_low <- q$mate_low <- sides[[1L]]
  q$local_low <- p$mate_low <- sides[[2L]]
  list(local = p, mate = q)
}

# The classifier writes its mode in the INFO definition, independently of
# the SAVANA caller version. A model path is descriptive, not a prerequisite.
source_savana_classification <- function(meta, version, savana) {
  if (!savana) return("other_caller")
  sources <- grep("^##source=", meta, value = TRUE)
  official <- grep("^##source=SAVANAv[0-9]", sources, value = TRUE)
  if (!length(official)) return("compatibility")
  if (length(sources) != 1L) return("ambiguous_caller")
  if (length(version) == 1L && nzchar(version) &&
      !identical(official, paste0("##source=SAVANAv", version)))
    return("version_mismatch")
  if (!identical(official, "##source=SAVANAv1.3.5")) return("compatibility")

  defs <- lapply(grep("^##INFO=<", meta, value = TRUE), event_vcf_meta)
  classes <- Filter(function(d) identical(d[["ID"]], "CLASS"), defs)
  if (length(classes) != 1L) return("unknown")
  d <- classes[[1L]]
  if (!identical(d[["Number"]], "1") || !identical(d[["Type"]], "String"))
    return("unknown")
  description <- d[["Description"]]
  if (is.null(description)) return("unknown")
  if (identical(description, "Variant class prediction using PacBio filters")) return("pacbio")
  if (startsWith(description, "Variant class prediction from model ") &&
      endsWith(description, " (after filtering for low AF or support)")) return("model")
  if (startsWith(description, "Variant class prediction from legacy strict/lenient filters"))
    return("legacy")
  if (startsWith(description, "Variant class as defined in params JSON")) return("custom_params")
  "unknown"
}

source_bnd_class_reason <- function(value, mode) {
  if (mode == "version_mismatch") return("SAVANA_VERSION_MISMATCH")
  if (mode == "ambiguous_caller") return("SAVANA_CALLER_AMBIGUOUS")
  if (mode == "other_caller" && is.null(value)) return(NULL)
  if (mode %in% c("legacy", "custom_params", "unknown"))
    return("SAVANA_CLASSIFICATION_MODE_UNSUPPORTED")
  allowed <- if (mode == "model") c("PREDICTED_SOMATIC", "RESCUED_SOMATIC") else "SOMATIC"
  if (!is.character(value) || !value %in% allowed) return("CLASSIFICATION_EXCLUDED")
  NULL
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
  if (length(header) == 9L || anyDuplicated(header) ||
      (length(header) >= 10L && header[[9L]] != "FORMAT"))
    stop("Malformed SV VCF column header")
  column <- event_vcf_sample_column(input, header, "SV VCF")
  sample <- header[column]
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
  severus_header <- grep("^##source=Severus", caller_header, value = TRUE)
  severus <- length(severus_header) > 0L
  version <- sub("^v", "", input$version)
  if (severus && (length(version) != 1L || !version %in% c("1.5", "1.7") ||
      !identical(severus_header, paste0("##source=Severus_v", version))))
    stop("Severus requires a supported 1.5 or 1.7 source header matching the declared caller version",
      " for input ", input$input_id, ". Preserve the caller's original VCF and version.",
      call. = FALSE)
  if (severus && (is.na(column) || is.null(input$vcf_sample_id)))
    stop("Severus requires explicit selection of the tumor VCF column and its binding reason")
  savana <- any(grepl("savana", caller_header, ignore.case = TRUE))
  provider <- if (severus) "Severus" else if (savana) "SAVANA" else "paired_breakend_vcf"
  classification_mode <- source_savana_classification(meta, version, savana && !severus)
  hash <- digest::digest(file = input$resolved_path, algo = "sha256", serialize = FALSE)
  rows <- lapply(seq_along(lines)[seq_along(lines) > h], function(i) {
    fail <- function(reason) stop(reason, " for input ", input$input_id,
      " at line ", i, call. = FALSE)
    f <- stringi::stri_split_fixed(lines[[i]], "\t", omit_empty = FALSE)[[1L]]
    if (length(f) != length(header) || any(!nzchar(f))) fail("Malformed SV VCF row")
    if (!grepl("^[0-9]+$", f[[2L]]) || is.na(suppressWarnings(as.integer(f[[2L]]))))
      fail("Invalid SV VCF POS")
    if (!grepl("^[ACGTNacgtn]+$", f[[4L]])) fail("Malformed SV VCF REF")
    alts <- stringi::stri_split_fixed(f[[5L]], ",", omit_empty = FALSE)[[1L]]
    forms <- vapply(alts, event_vcf_alt_class, "", USE.NAMES = FALSE)
    if ("INVALID" %in% forms || ("NO_ALT" %in% forms && length(forms) != 1L))
      fail("Malformed SV VCF ALT")
    info <- tryCatch(event_vcf_info_map(f[[8L]]), error = function(e) fail(conditionMessage(e)))
    format <- if (is.na(column)) NULL else event_vcf_format(list(keys = f[[9L]],
      sample = f[[column]]))
    gt <- format$GT
    germline_vcf_gt(gt, if (identical(forms, "NO_ALT")) 0L else length(forms),
      input$input_id, i, "SV")
    list(line = i, contig = f[[1L]], pos = suppressWarnings(as.integer(f[[2L]])),
      id = f[[3L]], ref = f[[4L]], alt = f[[5L]], filter = f[[7L]], info = info,
      forms = forms, gt = gt, format = format, raw = as.list(stats::setNames(f, header)), raw_line = lines[[i]])
  })
  ids <- split(seq_along(rows), vapply(rows, `[[`, "", "id"))
  valid <- function(r) {
    type <- if (is.null(r$info$SVTYPE)) r$info$SV_TYPE else r$info$SVTYPE
    if (length(r$forms) > 1L) return("MULTIALLELIC_BREAKEND_UNRESOLVED")
    if (identical(r$forms, "SINGLE_BREAKEND"))
      return("UNPAIRED_BREAKEND")
    if (!identical(r$forms, "BREAKEND") || (!is.null(type) && !identical(type, "BND")))
      return("UNSUPPORTED_SV_TYPE")
    if (r$filter != "PASS") return("FILTER_EXCLUDED")
    if (!is.null(r$info$IMPRECISE) || any(vapply(r$info[c("CIPOS", "CIEND")],
        function(x) !is.null(x) && !identical(x, "0,0"), TRUE)))
      return("IMPRECISE_BREAKEND")
    if (!is.null(r$gt) && (!grepl("^[01]([/|][01])*$", r$gt) || !grepl("1", r$gt)))
      return("GENOTYPE_ALT_NOT_CONFIRMED")
    reads <- r$info$TUMOUR_READ_SUPPORT
    if (!is.null(reads) && (!is.character(reads) || !grepl("^[0-9]+$", reads) ||
        as.numeric(reads) < 1)) return("INSUFFICIENT_TUMOR_SUPPORT")
    reason <- source_bnd_class_reason(r$info[["CLASS"]], classification_mode)
    if (!is.null(reason)) return(reason)
    if (severus) {
      if (is.null(r$info$PRECISE)) return("BREAKEND_PRECISION_UNDECLARED")
      if (is.null(r$gt)) return("GENOTYPE_ALT_NOT_CONFIRMED")
      counts <- r$format[c("DR", "DV")]
      if (!all(vapply(counts, function(x) is.character(x) && grepl("^[0-9]+$", x) &&
          is.finite(as.numeric(x)), TRUE))) return("INVALID_SEVERUS_READ_SUPPORT")
      if (as.numeric(counts$DV) < 1) return("INSUFFICIENT_TUMOR_SUPPORT")
      fractions <- c(r$format$VAF, strsplit(if (is.null(r$format$hVAF)) "" else
        r$format$hVAF, ",", fixed = TRUE)[[1L]])
      fractions <- suppressWarnings(as.numeric(fractions))
      if (length(fractions) != 4L || any(!is.finite(fractions) | fractions < 0 | fractions > 1))
        return("INVALID_SEVERUS_ALLELE_FRACTION")
    }
    if (is.na(r$pos) || r$pos < if (severus) 0L else 1L)
      return("INVALID_REFERENCE_ANCHOR")
    if (!severus && identical(r$ref, "N")) return("UNRESOLVED_REFERENCE_ANCHOR")
    if (!grepl(if (severus) "^[ACGTN]$" else "^[ACGT]$", r$ref))
      return("INVALID_REFERENCE_ANCHOR")
    contig <- match(r$contig, reference$fai$contig)
    if (is.na(contig) || r$pos > reference$fai$length[[contig]])
      return("BREAKEND_OUTSIDE_REFERENCE")
    if (!severus && event_reference_fetch(reference, r$contig, r$pos, r$pos) != r$ref)
      return("REFERENCE_ANCHOR_MISMATCH")
    NULL
  }
  record <- function(a, b = NULL, structure = NULL, reason = NULL, anchors = NULL) {
    artifact <- list(input_id = input$input_id, sha256 = hash)
    lines <- c(a$line, b$line)
    raw <- lapply(Filter(Negate(is.null), list(a, b)), function(r)
      list(line = r$line, fields = r$raw, info = r$info, raw_line = r$raw_line))
    obs <- source_id("source_observation_id", list(artifact = artifact, lines = as.list(lines)))
    if (is.null(structure)) structure <- list(sample_id = input$sample_id,
      reference_build = reference$assembly, source_type = "breakend",
      contig = a$contig, position = a$pos)
    out <- list(source_type = structure$source_type,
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
      provider_classification = a$info[["CLASS"]], provider_filters = a$filter,
      raw_fields = raw, artifact = artifact,
      mapping_status = if (is.null(reason)) "PENDING" else reason,
      observed_status = if (is.null(reason)) "STRUCTURAL_HYPOTHESIS" else reason,
      tumor_specificity = "normal_not_evaluated")
    if (savana && !severus) out$provider_classification_mode <- classification_mode
    if (severus) {
      out$support <- list(tumor_reads = a$format$DV, tumor_ref_reads = a$format$DR,
        tumor_af = a$format$VAF, tumor_haplotype_af = a$format$hVAF,
        tumor_genotype = a$format$GT, mate_sample_format = b$format)
      out$reference_anchors <- anchors
    }
    out
  }
  mate_id <- function(r) if (severus) r$info$MATE_ID else r$info$MATEID
  group_id <- function(r) {
    id <- r$info$EVENT
    if (is.character(id) && length(id) == 1L && nzchar(id) && id != ".") id else ""
  }
  group_size <- table(vapply(rows, group_id, ""))
  lapply(rows, function(a) {
    reason <- valid(a)
    if (!is.null(reason)) return(record(a, reason = reason))
    mate <- mate_id(a)
    if (a$id != "." && length(ids[[a$id]]) != 1L)
      return(record(a, reason = "DUPLICATE_BREAKEND_ID"))
    if (a$id == "." || !is.character(mate) || mate == "." || grepl(",", mate) ||
        is.null(ids[[mate]])) return(record(a, reason = "UNPAIRED_BREAKEND"))
    if (length(ids[[mate]]) != 1L) return(record(a, reason = "AMBIGUOUS_MATE"))
    b <- rows[[ids[[mate]]]]
    groups <- unique(Filter(nzchar, c(group_id(a), group_id(b))))
    if (length(groups) > 1L) return(record(a, b, reason = "INCONSISTENT_BREAKEND_EVENT"))
    if (length(groups) && group_size[[groups[[1L]]]] > 2L)
      return(record(a, b, reason = "COMPLEX_BREAKEND_EVENT_UNRESOLVED"))
    reason <- valid(b)
    if (!is.null(reason)) return(record(a, b, reason = paste0("MATE_", reason)))
    if (classification_mode == "model" &&
        !identical(a$info[["CLASS"]], b$info[["CLASS"]]))
      return(record(a, b, reason = "INCONSISTENT_MATE_CLASSIFICATION"))
    p <- source_bnd_alt(a$alt, a$ref, severus)
    q <- source_bnd_alt(b$alt, b$ref, severus)
    if (is.null(p) || is.null(q)) return(record(a, b, reason = "UNSUPPORTED_BREAKEND_ALT"))
    if (a$id == b$id || !identical(mate_id(b), a$id) ||
        p$contig != b$contig || q$contig != a$contig ||
        !identical(p$position, b$pos) || !identical(q$position, a$pos) ||
        p$mate_low != q$local_low || q$mate_low != p$local_low)
      return(record(a, b, reason = "INCONSISTENT_MATE"))
    if (severus && version == "1.5") {
      oriented <- source_severus15_pair(a, b, p, q)
      if (is.null(oriented)) return(record(a, b, reason = "INCONSISTENT_SEVERUS15_STRANDS"))
      p <- oriented$local
      q <- oriented$mate
    } else if (severus) {
      signs <- function(x) paste0(if (x$local_low) "+" else "-", if (x$mate_low) "+" else "-")
      if (!identical(a$info$STRANDS, signs(p)) || !identical(b$info$STRANDS, signs(q)))
        return(record(a, b, reason = "INCONSISTENT_BREAKEND_STRANDS"))
    }
    left <- source_bnd_anchor(a, p, reference, severus)
    right <- source_bnd_anchor(b, q, reference, severus)
    anchors <- if (severus) list(local = left, mate = right) else NULL
    if (!is.null(left$reason) || !is.null(right$reason))
      return(record(a, b, reason = if (is.null(left$reason)) right$reason else left$reason,
        anchors = anchors))
    if (severus) {
      insertion <- source_severus_insertion(a, b, p, q)
      if (!is.null(insertion$reason))
        return(record(a, b, reason = insertion$reason, anchors = anchors))
      insertion <- insertion$sequence
    } else {
      reverse <- if (nzchar(q$insertion)) reconstruction_reverse_complement(q$insertion) else ""
      if (!identical(p$insertion, reverse))
        return(record(a, b, reason = "INCONSISTENT_INSERTION"))
      insertion <- p$insertion
    }
    structure <- list(sample_id = input$sample_id, reference_build = reference$assembly,
      source_type = "fusion", evidence_type = "STRUCTURAL_HYPOTHESIS",
      left = list(contig = a$contig, position = left$position, strand = if (p$local_low) "+" else "-"),
      right = list(contig = b$contig, position = right$position, strand = if (q$local_low) "-" else "+"),
      genes = list(list(name = "UNRESOLVED"), list(name = "UNRESOLVED")),
      insertion = insertion)
    record(a, b, structure, anchors = anchors)
  })
}
