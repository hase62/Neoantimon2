patient_snp_self_policy <- function() "observed-diploid-coding-snp-v2-local-gaps"

patient_snp_records <- function(project, input, reference) {
  cols <- c("contig", "pos", "ref", "left", "right", "block", "line")
  capacity <- 4096L
  chunks <- list()
  buffer <- vector("list", capacity)
  observed <- new.env(parent = emptyenv())
  gaps <- list()
  n <- 0L
  flush <- function() {
    if (!n) return()
    x <- as.data.frame(do.call(rbind, buffer[seq_len(n)]), stringsAsFactors = FALSE)
    names(x) <- cols
    x$pos <- as.integer(x$pos)
    x$line <- as.integer(x$line)
    chunks[[length(chunks) + 1L]] <<- x
    n <<- 0L
  }
  import <- function(contig, pos, ref, alts, fmt, status, line, filter, end, contig_length) {
    genotype <- phase_genotype(fmt$GT, length(alts))
    reason <- if (!filter %in% c("PASS", ".")) "FILTERED_RECORD" else if (!status %in% c("CALLED_REFERENCE", "CALLED_ALT")) status else
      if (status == "CALLED_REFERENCE") "CALLED_REFERENCE" else "IN_SCOPE"
    bases <- if (identical(reason, "IN_SCOPE")) c(ref, alts)[genotype$alleles + 1L]
    if (identical(reason, "IN_SCOPE") &&
        (length(bases) != 2L || nchar(ref) != 1L || any(!grepl("^[ACGT]$", bases))))
      reason <- "NON_SNP_OR_UNINTERPRETABLE"
    count <- observed[[reason]]
    observed[[reason]] <- if (is.null(count)) 1 else count + 1
    if (!identical(reason, "IN_SCOPE")) {
      if (reason != "CALLED_REFERENCE" || grepl("N", ref, fixed = TRUE)) {
        span <- if (is.null(end) || identical(end, ".")) NULL else end
        gaps[[length(gaps) + 1L]] <<- list(contig = contig, start = pos,
          end = germline_vcf_gap_end(pos, ref, span, contig_length, input$input_id, line),
          line = line, reason = if (reason == "CALLED_REFERENCE") "AMBIGUOUS_N_ALLELE" else reason)
      }
      return()
    }
    event_validate_ref(reference, contig, pos, ref)
    # PS labels are scoped to this single declared input, sample and contig.
    block <- if (identical(genotype$state, "PHASED") && !is.null(fmt$PS) && fmt$PS != "." &&
        (is.null(fmt$PID) || fmt$PID == "." || identical(fmt$GT, fmt$PGT)))
      paste0("ps:", fmt$PS) else paste0("record:", line)
    n <<- n + 1L
    buffer[[n]] <<- c(contig, pos, ref, bases, block, line)
    if (n == capacity) flush()
  }
  event_parse_vcf(project, input, reference, collect_snp = import)
  flush()
  x <- if (length(chunks)) do.call(rbind, chunks) else NULL
  data <- if (is.null(x)) list() else lapply(split(x, x$contig), function(group)
    group[order(group$pos, group$line, method = "radix"), , drop = FALSE])
  gaps <- split(gaps, vapply(gaps, `[[`, "", "contig"))
  list(index = data, counts = as.list(observed, sorted = TRUE), gaps = gaps)
}

patient_snp_transcripts <- function(bundle, index, gaps = list()) {
  ids <- character()
  coordinates <- union(names(index), names(gaps))
  coverage <- lapply(gaps, function(items) {
    first <- vapply(items, `[[`, 0, "start")
    last <- vapply(items, `[[`, 0, "end")
    order <- order(first, method = "radix")
    list(start = first[order], right = cummax(last[order]))
  })
  reference_gtf(bundle$resources$annotation_gtf$resolved_path, visitor = function(x) {
    x <- x[x$feature == "CDS" & !is.na(x$transcript_id) & x$seqname %in% coordinates,
           , drop = FALSE]
    for (contig in unique(x$seqname)) {
      spans <- x[x$seqname == contig, , drop = FALSE]
      positions <- index[[contig]]$pos
      found <- rep(FALSE, nrow(spans))
      if (length(positions)) found <- findInterval(spans$end, positions) >
        findInterval(spans$start - 1L, positions)
      ranges <- coverage[[contig]]
      if (!is.null(ranges)) {
        i <- findInterval(spans$end, ranges$start)
        found[i > 0L] <- found[i > 0L] | ranges$right[i[i > 0L]] >= spans$start[i > 0L]
      }
      ids <<- union(ids, spans$transcript_id[found])
    }
  })
  sort(ids, method = "radix")
}

patient_snp_proteins <- function(model, records, reference) {
  if (!is.null(model$model_reason) || model$incomplete || !model$start_codon ||
      !model$stop_codon || model$contig %in% c("M", "MT", "chrM"))
    return(list(reason = "CDS_MODEL_UNRESOLVED"))
  seg <- model$segments[if (model$strand == "-") rev(seq_len(nrow(model$segments))) else
    seq_len(nrow(model$segments)), , drop = FALSE]
  cdna <- vapply(seq_len(nrow(seg)), function(i)
    event_reference_fetch(reference, model$contig, seg$start[[i]], seg$end[[i]]), "")
  coordinates <- lapply(seq_len(nrow(seg)), function(i) seq.int(seg$start[[i]], seg$end[[i]]))
  if (model$strand == "-") {
    cdna <- vapply(cdna, reconstruction_reverse_complement, "")
    coordinates <- lapply(coordinates, rev)
  }
  expected <- (3L - c(0L, utils::head(cumsum(nchar(cdna)), -1L)) %% 3L) %% 3L
  if (anyNA(seg$phase) || any(as.integer(seg$phase) != expected))
    return(list(reason = "CDS_MODEL_UNRESOLVED"))
  sequence <- paste0(cdna, collapse = "")
  at <- match(records$pos, unlist(coordinates, use.names = FALSE))
  records <- records[!is.na(at), , drop = FALSE]
  at <- at[!is.na(at)]
  if (anyDuplicated(at)) return(list(reason = "OVERLAPPING_SNP_RECORDS"))
  if (model$strand == "-") for (col in c("left", "right", "ref"))
    records[[col]] <- chartr("ACGT", "TGCA", records[[col]])
  if (!identical(substring(sequence, at, at), records$ref))
    return(list(reason = "CDS_SNP_REF_MISMATCH"))
  heterozygous <- records$left != records$right
  groups <- unique(records$block[heterozygous])
  if (length(groups) > 8L) return(list(reason = "SNP_PHASE_STATE_LIMIT"))
  # Whole diploid pairs are invariant under swapping both copies. Fix
  # the orientation of the first block and enumerate remaining blocks.
  states <- if (length(groups) > 1L)
    expand.grid(rep(list(c(FALSE, TRUE)), length(groups) - 1L)) else matrix(FALSE, nrow = 1L, ncol = 0L)
  pairs <- lapply(seq_len(nrow(states)), function(i) {
    reversed <- groups[c(FALSE, unlist(states[i, , drop = FALSE]))]
    flip <- heterozygous & records$block %in% reversed
    left <- ifelse(flip, records$right, records$left)
    right <- ifelse(flip, records$left, records$right)
    vapply(list(left, right), function(alleles) {
      dna <- sequence
      for (j in seq_along(at)) substring(dna, at[[j]], at[[j]]) <- alleles[[j]]
      protein <- reconstruction_translate(dna)
      if (is.null(protein) || !startsWith(protein, "M") || grepl("*", protein, fixed = TRUE))
        return(NA_character_)
      protein
    }, character(1L))
  })
  if (anyNA(unlist(pairs))) return(list(reason = "SNP_CHANGED_OR_UNRESOLVED_ORF"))
  list(pairs = pairs, phase_blocks = length(groups), variant_lines = as.list(records$line))
}

patient_snp_sample <- function(project, candidates, input, bundle, reference) {
  peptides <- sort(unique(vapply(candidates, `[[`, "", "ligand_sequence")), method = "radix")
  reference_hits <- peptide_self_search(peptides, bundle$resources$protein_fasta$resolved_path)
  read <- patient_snp_records(project, input, reference)
  ids <- patient_snp_transcripts(bundle, read$index, read$gaps)
  models <- Filter(Negate(is.null), reconstruction_models(bundle, ids))
  hits <- stats::setNames(lapply(peptides, function(s) list()), peptides)
  unresolved <- stats::setNames(as.list(setdiff(ids, names(models))), setdiff(ids, names(models)))
  if (length(unresolved)) unresolved[] <- rep(list("CDS_MODEL_UNRESOLVED"), length(unresolved))
  replaced <- character()
  local_gaps <- list()
  for (model in models) {
    id <- model$protein_id
    if (!is.na(id)) replaced <- c(replaced, id)
    gaps <- Filter(function(x) any(model$segments$start <= x$end &
      model$segments$end >= x$start), read$gaps[[model$contig]])
    if (length(gaps)) {
      unresolved[[model$transcript_id]] <- "CODING_SEQUENCE_COVERAGE_UNRESOLVED"
      local_gaps[[model$transcript_id]] <- gaps
      next
    }
    translated <- patient_snp_proteins(model, read$index[[model$contig]], reference)
    if (!is.null(translated$reason) || is.na(id)) {
      unresolved[[model$transcript_id]] <- if (is.na(id)) "UNBOUND_PROTEIN_ISOFORM" else translated$reason
      next
    }
    for (peptide in peptides) {
      counts <- vapply(translated$pairs, function(proteins)
        sum(grepl(peptide, proteins, fixed = TRUE)), 0L)
      had_reference <- any(vapply(reference_hits[[peptide]]$matches, function(m)
        identical(m$protein_id, id), TRUE))
      if (any(counts > 0L) || had_reference) {
        state <- if (all(counts > 0L)) "HIT_IN_ALL_MODELED_PHASE_STATES" else
          if (any(counts > 0L)) "POSSIBLE_HIT_BY_PHASE" else "NO_HIT_IN_MODELED_COPIES"
        hits[[peptide]][[id]] <- list(protein_id = id, transcript_id = model$transcript_id,
          status = state, reference_hit = had_reference, copies_min = min(counts),
          copies_max = max(counts), phase_states = length(counts),
          phase_blocks = translated$phase_blocks, source_lines = translated$variant_lines)
      }
    }
  }
  for (peptide in peptides) {
    retained <- Filter(function(row) !row$protein_id %in% replaced, reference_hits[[peptide]]$matches)
    hits[[peptide]] <- list(modeled = hits[[peptide]], reference_only_not_edited = retained)
  }
  list(input_id = input$input_id, sample_id = input$sample_id, observed_gt_counts = read$counts,
    affected_transcripts = as.list(ids), unresolved_transcripts = unresolved,
    coding_coverage_gaps = local_gaps, hits = hits,
    coverage = "OBSERVED_CODING_SNPS_ONLY_UNOBSERVED_OR_NON_SNP_SEQUENCE_UNVERIFIED")
}

patient_snp_self_path <- function(project)
  file.path(project$path, "results", "patient_snp_self.rds")

patient_snp_self_checkpoint <- function(project) {
  found <- Filter(function(x) x$step_id == "patient_snp_self", read_manifest(project$path)$checkpoints)
  if (length(found)) found[[1L]] else NULL
}

patient_snp_self_read <- function(project) {
  cp <- patient_snp_self_checkpoint(project)
  if (is.null(cp) || cp$status != "COMPLETED") stop("Patient SNP self comparison is incomplete")
  verify_checkpoint_outputs(cp, project$path)
  readRDS(patient_snp_self_path(project))
}

patient_snp_self_run <- function(project, candidates) {
  samples <- split(candidates, vapply(candidates, `[[`, "", "sample_id"))
  inputs <- Filter(function(input) startsWith(input$input_role, "germline_") &&
    input$sample_id %in% names(samples), project$inputs)
  sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
  reference_roles <- c("genome_fasta", "genome_fai", "annotation_gtf", "protein_fasta")
  reference <- if (length(samples)) {
    bundle <- reference_bundle(project)
    lapply(bundle$resources[reference_roles], function(x) sha(x$resolved_path))
  }
  normal_sha <- lapply(inputs, function(x) list(input_id = x$input_id,
    sample_id = x$sample_id, sha256 = sha(x$resolved_path)))
  fp <- checkpoint_fingerprints(inputs = list(normal = normal_sha, query = lapply(samples,
    function(rows) as.list(sort(unique(vapply(rows, `[[`, "", "ligand_sequence")), method = "radix")))),
    config = list(policy = patient_snp_self_policy(), analysis_id = project$analysis_id),
    dependencies = list(reference = reference))
  cp <- patient_snp_self_checkpoint(project)
  if (!is.null(cp) && cp$status == "COMPLETED" &&
      checkpoint_reusable(project, "patient_snp_self", fp)) return(invisible(NULL))
  if (is.null(cp)) checkpoint_update(project, "patient_snp_self", fingerprints = fp)
  checkpoint_update(project, "patient_snp_self", "RUNNING", fp)
  tryCatch({
    output <- if (!length(samples)) list() else {
      reference <- event_reference_open(bundle)
      on.exit(event_reference_close(reference))
      lapply(samples, function(rows) {
        sid <- rows[[1L]]$sample_id
        own <- Filter(function(x) x$sample_id == sid, inputs)
        if (length(own) != 1L || own[[1L]]$input_role != "germline_vcf")
          return(list(sample_id = sid, coverage = "ONE_EXPLICIT_GERMLINE_VCF_REQUIRED"))
        patient_snp_sample(project, rows, own[[1L]], bundle, reference)
      })
    }
    target <- patient_snp_self_path(project)
    tmp <- tempfile("patient-snp-self-", tmpdir = dirname(target))
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(output, tmp, version = 3L)
    if (!file.rename(tmp, target)) stop("Cannot publish patient SNP self comparison")
    checkpoint_update(project, "patient_snp_self", "COMPLETED", fp, output_records =
      list(list(path = "results/patient_snp_self.rds", checksum = list(
        algorithm = "sha256", scope = "file", value = sha(target)))))
  }, error = function(e) {
    checkpoint_update(project, "patient_snp_self", "FAILED", fp, error = list(code = runtime_error_code(e)))
    stop(e)
  })
}
