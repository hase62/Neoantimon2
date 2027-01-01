# Coordinates are one-based genomic bases in transcript orientation. The
# extension never uses caller-provided fusion sequence as sequence authority.
source_model_catalog <- function(bundle, events) {
  events <- Filter(function(e) !e$source_type %in% c("breakend",
    "nucleic_acid_fragment", "transcript_scan"), events)
  annotation <- bundle$annotation
  genes <- unique(unlist(lapply(events, function(e) {
    if (e$source_type == "fusion") vapply(e$structure$genes, function(g)
      if (is.null(g$id)) "" else g$id, "") else e$structure$gene_id
  })))
  ids <- unique(annotation$transcript_id[annotation$gene_id %in% genes])
  ids <- ids[!is.na(ids)]
  named <- unique(unlist(lapply(events, function(e) if (e$source_type == "fusion")
    vapply(e$structure$genes, `[[`, "", "name") else character())))
  if (length(named)) {
    gene_name <- stringi::stri_match_first_regex(annotation$raw_attributes,
      'gene_name "([^"]+)"')[, 2L]
    ids <- union(ids, annotation$transcript_id[gene_name %in% named])
  }
  breakpoints <- unlist(lapply(events, function(event) {
    s <- event$structure
    if (identical(s$evidence_type, "STRUCTURAL_HYPOTHESIS")) list(s$left, s$right)
  }), recursive = FALSE, use.names = FALSE)
  if (length(breakpoints)) {
    keys <- vapply(breakpoints, function(bp) source_interval_key(bp$contig, bp$strand), "")
    positions <- vapply(breakpoints, `[[`, 0, "position")
    by_key <- lapply(split(positions, keys), function(pos) {
      pos <- sort(unique(pos), method = "radix")
      list(start = pos, right = pos)
    })
    tx <- which(annotation$feature == "transcript")
    hits <- interval_overlap(by_key, source_interval_key(annotation$seqname[tx],
      annotation$strand[tx]), annotation$start[tx], annotation$end[tx])
    ids <- union(ids, annotation$transcript_id[tx[hits]])
  }
  ids <- sort(unique(ids[!is.na(ids)]), method = "radix")
  models <- reconstruction_models(bundle, ids)
  Filter(Negate(is.null), models)
}

source_model_sequence <- function(model, bundle, reference,
                                  transcript_catalog = NULL) {
  if (is.null(model$model_reason) && model$contig != "chrM") {
    coordinates <- translation_coordinates(model$exons, model$strand)
    if (!length(coordinates)) return(NULL)
    if (is.null(transcript_catalog)) transcript_catalog <-
      reconstruction_fasta_select(bundle$resources$transcript_fasta$resolved_path,
        model$transcript_id)
    sequence <- transcript_catalog[[model$transcript_id]]
    if (is.null(sequence) || nchar(sequence) != length(coordinates)) return(NULL)
    exonic <- vapply(seq_len(nrow(model$exons)), function(i)
      event_reference_fetch(reference, model$contig, model$exons$start[[i]],
        model$exons$end[[i]]), "")
    order <- if (model$strand == "-") rev(seq_along(exonic)) else seq_along(exonic)
    genome_sequence <- paste0(if (model$strand == "-")
      vapply(exonic[order], reconstruction_reverse_complement, "") else
      exonic[order], collapse = "")
    if (!identical(sequence, genome_sequence))
      stop("Source transcript FASTA/genome mismatch: ", model$transcript_id)
    cds <- translation_coordinates(model$segments, model$strand)
    start <- match(cds[[1L]], coordinates)
    if (is.na(start) || !isTRUE(model$start_codon) ||
        substring(sequence, start, start + 2L) != "ATG") return(NULL)
    sec_aa <- as.integer(bundle$sec$position[bundle$sec$transcript_id ==
      model$transcript_id])
    sec_sites <- lapply(sec_aa, function(aa) {
      p <- start + (aa - 1L) * 3L
      if (p + 2L > length(coordinates)) return(NULL)
      list(coordinates = as.integer(coordinates[p + 0:2]),
        id = paste0("GENCODE_SEC:", model$transcript_id, ":", aa),
        contig = model$contig)
    })
    sec_sites <- Filter(Negate(is.null), sec_sites)
    list(model = model, sequence = sequence, coordinates = coordinates,
      coding_start = as.integer(start), coding_start_coordinate = cds[[1L]],
      sec_sites = sec_sites)
  } else NULL
}

source_gene_matches <- function(model, gene, bundle) {
  if (!is.null(gene$id) && nzchar(gene$id) && gene$id != ".")
    return(identical(model$gene_id, gene$id))
  x <- bundle$annotation$raw_attributes[bundle$annotation$transcript_id ==
    model$transcript_id]
  any(stringi::stri_match_first_regex(x, 'gene_name "([^"]+)"')[, 2L] ==
    gene$name, na.rm = TRUE)
}

source_fusion_structure <- function(event, left, right, bundle) {
  s <- event$structure
  bnd <- identical(s$evidence_type, "STRUCTURAL_HYPOTHESIS")
  if (!bnd && (!source_gene_matches(left$model, s$genes[[1L]], bundle) ||
      !source_gene_matches(right$model, s$genes[[2L]], bundle))) return(NULL)
  if (left$model$contig != s$left$contig || right$model$contig != s$right$contig ||
      left$model$strand != s$left$strand || right$model$strand != s$right$strand)
    return(NULL)
  a <- match(s$left$position, left$coordinates)
  b <- match(s$right$position, right$coordinates)
  insertion <- if (bnd) s$insertion else ""
  junction_basis <- "EXONIC"
  if (bnd && is.na(a) && is.na(b) && !nzchar(insertion)) {
    oriented <- function(bp, coordinates) {
      direction <- if (bp$strand == "+") 1L else -1L
      (coordinates - bp$position) * direction
    }
    left_delta <- oriented(s$left, left$coordinates)
    right_delta <- oriented(s$right, right$coordinates)
    if (!any(left_delta < 0L) || !any(left_delta > 0L) ||
        !any(right_delta < 0L) || !any(right_delta > 0L)) return(NULL)
    a <- max(which(left_delta < 0L))
    b <- min(which(right_delta > 0L))
    junction_basis <- "ANNOTATED_INTRON_BOUNDARIES"
  }
  if (is.na(a) || is.na(b)) return(NULL)
  left_coords <- left$coordinates[seq_len(a)]
  right_coords <- right$coordinates[seq.int(b, length(right$coordinates))]
  n_inserted <- nchar(insertion)
  coords <- c(left_coords, rep(NA_integer_, n_inserted), right_coords)
  sequence <- paste0(substring(left$sequence, 1L, a), insertion,
    substring(right$sequence, b))
  if (identical(sequence, left$sequence) || identical(sequence, right$sequence))
    return(NULL)
  start <- left$coding_start
  retained <- a >= start + 2L &&
    identical(substring(sequence, start, start + 2L), "ATG")
  blocks <- list(list(partner = "5prime", transcript_id = left$model$transcript_id,
    reference_coordinates = as.list(left_coords)))
  if (n_inserted) blocks[[2L]] <- list(partner = "breakend_insertion", sequence = insertion)
  blocks[[length(blocks) + 1L]] <- list(partner = "3prime",
    transcript_id = right$model$transcript_id, reference_coordinates = as.list(right_coords))
  list(sequence = sequence, left_length = as.integer(a), coordinates = as.integer(coords),
    contigs = c(rep(left$model$contig, a), rep(NA_character_, n_inserted),
      rep(right$model$contig, length(right_coords))), coding_start = start,
    retained_start = retained,
    status = if (retained) "RECONSTRUCTED" else "ORF_UNAVAILABLE_START_LOST",
    junction_nt = unique(as.integer(c(a, a + n_inserted))),
    junction_basis = if (bnd) junction_basis else NULL,
    source_resume_nt = if (bnd) as.integer(a + n_inserted + 1L) else NULL,
    novel_nt_intervals = if (n_inserted) list(list(start_nt = a + 1L, end_nt = a + n_inserted,
      sequence = insertion, reference_coordinates = list())) else list(),
    blocks = blocks, source_models = list(left = left, right = right), source_start = b)
}

source_fusion_background <- function(event, structure, rows, audit,
                                     index = source_background_index(rows, audit),
                                     measure = NULL) {
  sample <- event$structure$sample_id
  own <- index$rows[[sample]]
  own_audit <- index$audit[[sample]]
  coordinates <- structure$coordinates
  for (contig in unique(stats::na.omit(structure$contigs))) {
    pos <- coordinates[which(structure$contigs == contig)]
    if (length(own_audit)) {
      ranges <- source_coordinate_runs(pos)
      unresolved <- unlist(lapply(own_audit, function(input) input$unresolved[
        source_interval_query(input$index, contig, ranges$start, ranges$end)]),
        recursive = FALSE, use.names = FALSE)
      if (length(unresolved))
        return(list(reason = "BND_GERMLINE_ALLELE_UNRESOLVED", germline_unresolved = unresolved))
    }
    for (input in own_audit) {
      gap <- input$gaps[[contig]]
      if (is.null(gap)) next
      # Keep the old coordinate-order evidence and most recent gap start.
      i <- if (anyNA(pos)) findInterval(pos, gap$start) else interval_search(pos, gap$start)
      keep <- i > 0L
      hits <- unique(i[keep][pos[keep] <= gap$end[i[keep]]])
      if (length(hits)) return(list(reason = "BND_GERMLINE_CALLABILITY_GAP",
        germline_unresolved = lapply(hits, function(j) list(input_id = input$summary$input_id,
          contig = contig, start = gap$start[[j]], end = gap$end[[j]]))))
    }
  }
  if (!length(own$rows)) return(structure)
  fragments <- list(seq_len(structure$left_length),
    seq.int(if (is.null(structure$source_resume_nt)) structure$left_length + 1L else
      structure$source_resume_nt, length(coordinates)))
  matches <- list()
  for (indices in fragments) {
    contigs <- structure$contigs[indices]
    for (contig in unique(contigs[!is.na(contigs)])) {
      ranges <- source_coordinate_runs(coordinates[indices][which(contigs == contig)])
      hits <- source_interval_query(own$index, contig, ranges$start, ranges$end)
      if (!is.null(measure)) {
        measure$interval_queries <- measure$interval_queries + length(ranges$start)
        measure$fragment_hits <- measure$fragment_hits + length(hits)
      }
      matches[[length(matches) + 1L]] <- hits
    }
  }
  ordinals <- sort(unique(unlist(matches, use.names = FALSE)), method = "radix")
  if (!is.null(measure)) measure$unique_hits <- measure$unique_hits + length(ordinals)
  strands <- c(event$structure$left$strand, event$structure$right$strand)
  edits <- list()
  # Defer an edit error to its old place in the ordered inspection, after
  # callability and before any later variant can hold the hypothesis.
  for (i in sort(unique(c(ordinals, own$errors)), method = "radix")) {
    variant <- own$rows[[i]]
    edit <- own$edits[[i]]
    if (inherits(edit, "error")) stop(edit)
    start <- if (is.null(edit)) variant$pos else edit$start - as.integer(edit$insertion)
    end <- if (is.null(edit)) variant$end else max(edit$start, edit$end)
    for (side in seq_along(fragments)) {
      indices <- fragments[[side]]
      local <- coordinates[indices]
      matching <- which(structure$contigs[indices] == variant$contig &
        local >= start & local <= end)
      if (!length(matching)) next
      held <- function(reason) list(reason = reason, germline_unresolved = list(list(
        event_id = variant$event_id, contig = variant$contig, start = start, end = end)))
      if (is.null(edit)) return(held("BND_GERMLINE_NON_SNP_UNRESOLVED"))
      if (!reconstruction_homozygous(variant))
        return(held("BND_GERMLINE_HAPLOTYPE_UNRESOLVED"))
      projected <- translation_project_rows(list(variant), local, strands[[side]])
      # An indel must be wholly internal to a retained fragment. If its edit
      # touches a join or an exon discontinuity the apparent anchor is unsafe.
      if (is.null(projected) || (edit$delta != 0L &&
          (min(matching) == 1L || max(matching) == length(local) ||
            (edit$insertion && length(matching) != 2L))))
        return(held("BND_GERMLINE_EDIT_BOUNDARY_UNRESOLVED"))
      e <- projected[[1L]]
      offset <- indices[[1L]] - 1L
      e$ref_start <- e$ref_start + offset
      e$ref_end <- e$ref_end + offset
      edits[[length(edits) + 1L]] <- e
    }
  }
  if (!length(edits)) return(structure)
  if (!is.null(measure)) measure$background_apply <- measure$background_apply + 1L
  altered <- translation_apply_map(structure$sequence, edits)
  if (!identical(altered$status, "COMPLETE"))
    return(list(reason = if (altered$status == "REFERENCE_ALLELE_MISMATCH")
      "BND_GERMLINE_REF_MISMATCH" else "BND_GERMLINE_EDIT_CONFLICT"))
  start <- match(structure$coding_start + 0:2, altered$origin)
  if (anyNA(start) || any(diff(start) != 1L) ||
      substring(altered$sequence, start[[1L]], start[[3L]]) != "ATG")
    return(list(reason = "BND_GERMLINE_START_LOST"))
  shift <- function(cut) cut + sum(vapply(altered$edits,
    function(e) if (e$ref_end <= cut) e$delta else 0L, 0L))
  structure$sequence <- altered$sequence
  structure$coordinates <- coordinates[altered$origin]
  structure$contigs <- structure$contigs[altered$origin]
  structure$coding_start <- start[[1L]]
  structure$left_length <- shift(structure$left_length)
  if (length(structure$junction_nt))
    structure$junction_nt <- vapply(structure$junction_nt, shift, 0L)
  if (length(structure$source_resume_nt))
    structure$source_resume_nt <- shift(structure$source_resume_nt - 1L) + 1L
  structure$novel_nt_intervals <- lapply(structure$novel_nt_intervals, function(interval) {
    interval$start_nt <- shift(interval$start_nt - 1L) + 1L
    interval$end_nt <- shift(interval$end_nt)
    interval
  })
  structure$germline_event_ids <- as.list(unique(vapply(edits, `[[`, "", "event_id")))
  structure$germline_edits <- edits
  structure
}

source_splice_structure <- function(event, model, reference) {
  s <- event$structure
  if (model$model$gene_id != s$gene_id || model$model$contig != s$contig ||
      model$model$strand != s$strand ||
      (!is.null(s$transcript_id) && model$model$transcript_id != s$transcript_id))
    return(NULL)
  a <- match(s$donor, model$coordinates)
  b <- match(s$acceptor, model$coordinates)
  extra_left <- integer(); extra_right <- integer()
  step <- if (s$strand == "+") 1L else -1L
  exons <- model$model$exons
  ordered <- if (s$strand == "-") rev(seq_len(nrow(exons))) else seq_len(nrow(exons))
  boundaries <- vapply(ordered, function(i) if (s$strand == "+")
    exons$end[[i]] else exons$start[[i]], 0)
  starts <- vapply(ordered, function(i) if (s$strand == "+")
    exons$start[[i]] else exons$end[[i]], 0)
  if (s$source_type == "alternative_donor" && is.na(a)) {
    for (j in seq_len(length(ordered) - 1L)) {
      begin <- boundaries[[j]] + step
      limit <- starts[[j + 1L]] - step
      if ((limit - begin) * step < 0L) next
      if (s$donor %in% seq.int(begin, limit, by = step)) {
        a <- match(boundaries[[j]], model$coordinates)
        extra_left <- seq.int(begin, s$donor, by = step)
        break
      }
    }
  }
  if (s$source_type == "alternative_acceptor" && is.na(b)) {
    for (j in seq_len(length(ordered) - 1L)) {
      begin <- boundaries[[j]] + step
      limit <- starts[[j + 1L]] - step
      if ((limit - begin) * step < 0L) next
      if (s$acceptor %in% seq.int(begin, limit, by = step)) {
        b <- match(starts[[j + 1L]], model$coordinates)
        extra_right <- seq.int(s$acceptor, limit, by = step)
        break
      }
    }
  }
  if (is.na(a) || is.na(b) || a >= b) return(NULL)
  if (s$source_type == "exon_skip") {
    x <- match(s$donor, boundaries); y <- match(s$acceptor, starts)
    if (is.na(x) || is.na(y) || y <= x + 1L) return(NULL)
  }
  if (s$source_type == "alternative_donor" &&
      !s$acceptor %in% starts) return(NULL)
  if (s$source_type == "alternative_acceptor" &&
      !s$donor %in% boundaries) return(NULL)
  if (s$source_type == "retained_intron") {
    if (b != a + 1L || is.null(s$retained_start) || is.null(s$retained_end) ||
        s$retained_start > s$retained_end) return(NULL)
    expected <- if (s$strand == "+") seq.int(s$donor + 1L, s$acceptor - 1L) else
      seq.int(s$donor - 1L, s$acceptor + 1L)
    if (!identical(sort(expected), seq.int(s$retained_start, s$retained_end))) return(NULL)
    intron <- event_reference_fetch(reference, s$contig, s$retained_start, s$retained_end)
    if (s$strand == "-") intron <- reconstruction_reverse_complement(intron)
    sequence <- paste0(substring(model$sequence, 1L, a), intron,
      substring(model$sequence, b))
    coords <- c(model$coordinates[seq_len(a)], expected,
      model$coordinates[seq.int(b, length(model$coordinates))])
    junctions <- c(a, a + nchar(intron))
  } else {
    if (b == a + 1L && !length(extra_left) && !length(extra_right))
      return(NULL) # unchanged annotated adjacency
    fetch <- function(coords) {
      if (!length(coords)) return("")
      seq <- event_reference_fetch(reference, s$contig, min(coords), max(coords))
      if (s$strand == "-") reconstruction_reverse_complement(seq) else seq
    }
    sequence <- paste0(substring(model$sequence, 1L, a), fetch(extra_left),
      fetch(extra_right), substring(model$sequence, b))
    coords <- c(model$coordinates[seq_len(a)], extra_left, extra_right,
      model$coordinates[seq.int(b, length(model$coordinates))])
    junctions <- a + length(extra_left)
  }
  start <- match(model$coding_start_coordinate, coords)
  retained <- !is.na(start) && start + 2L <= nchar(sequence) &&
    substring(sequence, start, start + 2L) == "ATG"
  upstream <- model$coordinates[seq_len(a)]
  downstream <- model$coordinates[seq.int(b, length(model$coordinates))]
  skipped <- if (b > a + 1L) model$coordinates[seq.int(a + 1L, b - 1L)] else integer()
  inserted <- if (s$source_type == "retained_intron") expected else
    c(extra_left, extra_right)
  # Newly present sequence content, in altered-transcript coordinates.
  # Deletion-only structures have no inserted interval.
  novel_nt_intervals <- if (length(inserted)) list(list(
    start_nt = as.integer(a + 1L), end_nt = as.integer(a + length(inserted)),
    contig = s$contig, strand = s$strand,
    reference_coordinates = as.list(as.integer(inserted)))) else list()
  blocks <- list(list(role = "upstream", transcript_id = model$model$transcript_id,
    contig = s$contig, strand = s$strand,
    reference_coordinates = as.list(as.integer(upstream))))
  if (length(inserted)) blocks[[length(blocks) + 1L]] <- list(
    role = if (s$source_type == "retained_intron") "retained_intron" else
      "alternative_boundary", contig = s$contig, strand = s$strand,
    reference_coordinates = as.list(as.integer(inserted)))
  blocks[[length(blocks) + 1L]] <- list(role = "downstream",
    transcript_id = model$model$transcript_id, contig = s$contig,
    strand = s$strand, reference_coordinates = as.list(as.integer(downstream)))
  list(sequence = sequence, coordinates = as.integer(coords),
    contigs = rep(s$contig, length(coords)),
    coding_start = if (retained) as.integer(start) else NULL,
    retained_start = retained,
    status = if (retained) "RECONSTRUCTED" else "ORF_UNAVAILABLE_START_LOST",
    junction_nt = as.integer(junctions),
    novel_nt_intervals = novel_nt_intervals,
    source_resume_nt = if (s$source_type == "retained_intron")
      as.integer(a + length(expected) + 1L) else
      as.integer(a + length(extra_left) + length(extra_right) + 1L),
    blocks = blocks, skipped_reference_coordinates = as.list(as.integer(skipped)),
    source_models = list(reference = model), source_start = b)
}

source_orf <- function(event, structure, hypothesis_id) {
  if (identical(structure$status, "ORF_UNAVAILABLE_START_LOST"))
    return(list(status = "UNAVAILABLE", reason = structure$status, peptides = list()))
  start <- structure$coding_start
  if (is.null(start) || !structure$retained_start)
    return(list(status = "UNAVAILABLE", reason = "ANNOTATED_START_NOT_RETAINED", peptides = list()))
  sites <- unlist(lapply(structure$source_models, `[[`, "sec_sites"),
    recursive = FALSE)
  sec_positions <- integer(); sec_ids <- character()
  for (site in sites) {
    possible <- which(structure$coordinates == site$coordinates[[1L]] &
      structure$contigs == site$contig)
    for (p in possible) if (p + 2L <= length(structure$coordinates) &&
      identical(as.integer(structure$coordinates[p + 0:2]),
        as.integer(site$coordinates)) &&
      all(structure$contigs[p + 0:2] == site$contig) &&
      (p - start) %% 3L == 0L) {
      sec_positions <- c(sec_positions, as.integer(p))
      sec_ids <- c(sec_ids, site$id)
    }
  }
  spec <- list(sec_tx_positions = sec_positions,
    translation_exception_ids = sec_ids,
    translation_system = "nuclear_standard", start_source = "GTF_START_CODON",
    terminal_completion = "NONE")
  read <- translation_read(structure$sequence, seq_len(nchar(structure$sequence)),
    start, spec)
  if (is.null(read$protein) || !nzchar(read$protein))
    return(list(status = "UNAVAILABLE", reason = read$boundary, peptides = list()))
  junction_nt <- structure$junction_nt
  junction_aa <- as.integer((junction_nt - start + 1L) %/% 3L)
  junction_aa <- junction_aa[junction_aa >= 1L & junction_aa < nchar(read$protein)]
  frame <- if (event$source_type == "fusion") {
    three <- structure$source_models$right
    original <- three$coding_start
    new_three <- if (is.null(structure$source_resume_nt)) structure$left_length + 1L else
      structure$source_resume_nt
    if ((new_three - start - (structure$source_start - original)) %% 3L == 0L)
      "in_frame" else "out_of_frame"
  } else {
    reference <- structure$source_models$reference
    original <- reference$coding_start
    new_three <- structure$source_resume_nt
    if ((new_three - start - (structure$source_start - original)) %% 3L == 0L)
      "in_frame" else "out_of_frame"
  }
  # Only codons that actually translated to residues can contribute novelty.
  # This includes both boundary codons and codons wholly inside an insertion.
  codon_starts <- start + (seq_len(nchar(read$protein)) - 1L) * 3L
  inserted_aa <- integer()
  for (interval in structure$novel_nt_intervals) {
    inserted_aa <- c(inserted_aa, which(codon_starts <= interval$end_nt &
      codon_starts + 2L >= interval$start_nt))
  }
  inserted_aa <- sort(unique(as.integer(inserted_aa)))
  novel <- inserted_aa
  for (j in junction_nt) {
    cut <- as.integer((j - start + 1L) %/% 3L + 1L)
    if ((j - start + 1L) %% 3L != 0L) novel <- c(novel, cut)
    if (frame == "out_of_frame" && cut <= nchar(read$protein)) novel <- c(novel,
      seq.int(max(1L, cut), nchar(read$protein)))
  }
  novel <- sort(unique(novel[novel >= 1L & novel <= nchar(read$protein)]))
  list(status = "TRANSLATED", protein_origin_id = source_id("protein_origin_id",
    list(hypothesis = hypothesis_id, protein = read$protein)),
    orf_hypothesis_id = source_id("orf_hypothesis_id", list(hypothesis = hypothesis_id,
      start = start, policy = "fusion-splice-orf-v1")), protein = read$protein,
    frame_state = frame, termination = read$boundary,
    stop_nt = read$stop_nt, residual_nt = read$residual_nt,
    translation_exception_ids = as.list(read$sec_sites_used),
    junction_aa = as.list(junction_aa), novel_aa = as.list(novel),
    inserted_sequence_aa = as.list(inserted_aa),
    reference_comparison = if (event$source_type == "fusion")
      "parental_source_mapping" else "source_transcript_mapping")
}

source_visit_peptide_windows <- function(orf, policy, emit) {
  if (orf$status != "TRANSLATED") return(invisible(0))
  positions <- unlist(orf$novel_aa)
  inserted_positions <- unlist(orf$inserted_sequence_aa)
  cuts <- unlist(orf$junction_aa)
  contains <- function(values) {
    if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) ||
        any(values != floor(values)))
      return(function(start, end) any(values >= start & values <= end))
    values <- sort(unique(values))
    function(start, end) findInterval(end, values) > findInterval(start - 1, values)
  }
  has_novel <- contains(positions)
  has_inserted <- contains(inserted_positions)
  has_cut <- if (is.numeric(cuts) && !anyNA(cuts) && all(is.finite(cuts)) &&
      all(cuts == floor(cuts))) {
    integer_cuts <- contains(cuts)
    function(start, end) integer_cuts(start, end - 1L)
  } else function(start, end) any(cuts >= start & cuts < end)
  n <- nchar(orf$protein)
  count <- 0
  for (length in peptide_active_lengths(policy)) {
    if (length > n) next
    for (start in seq_len(n - length + 1L)) {
      end <- start + length - 1L
      novel <- has_novel(start, end)
      crosses <- has_cut(start, end)
      inserted <- has_inserted(start, end)
      if (!novel && !crosses) next
      peptide <- substring(orf$protein, start, end)
      peptide_sequence_validate(peptide)
      emit(list(sequence = peptide,
        start_aa = as.integer(start), end_aa = as.integer(end),
        novel_residue = novel, junction_crossing = crosses,
        reference_comparison = if (inserted) "inserted_sequence_no_single_reference" else
          if (crosses) "junction_no_single_reference" else
          if (orf$frame_state == "out_of_frame") "novel_frameshift_no_reference" else
          "unresolved"))
      count <- count + 1
    }
  }
  invisible(count)
}

source_peptide_windows <- function(orf, policy) {
  out <- list()
  source_visit_peptide_windows(orf, policy, function(row)
    out[[length(out) + 1L]] <<- row)
  out
}

# Produce one modeled junction at a time in the catalog's existing order.
source_next_fusion <- function(event, left, right, bundle, tick) {
  force(event)
  force(left)
  force(right)
  force(bundle)
  i <- 1L
  j <- 0L
  function() {
    if (!length(right)) return(NULL)
    while (i <= length(left)) {
      j <<- j + 1L
      tick()
      record <- source_fusion_structure(event, left[[i]], right[[j]], bundle)
      if (j == length(right)) {
        j <<- 0L
        i <<- i + 1L
      }
      if (!is.null(record)) return(record)
    }
    NULL
  }
}

source_next_structure <- function(models, reconstruct) {
  force(models)
  i <- 0L
  function() {
    while (i < length(models)) {
      i <<- i + 1L
      record <- reconstruct(models[[i]])
      if (!is.null(record)) return(record)
    }
    NULL
  }
}
