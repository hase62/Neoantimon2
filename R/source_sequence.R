source_sequence_rows <- function(input, bundle) {
  scan <- identical(input$input_role, "transcript_scan")
  columns <- c("record_id", "group_id", if (scan)
    c("transcript_id", "region", "start_nt", "end_nt", "reading_frame") else
    c("sequence", "strand", "reading_frame", "reference_protein_id", "reference_start_aa"))
  rows <- source_table(input$resolved_path, columns, input$input_role)
  ids <- vapply(rows, `[[`, "", "record_id")
  if (anyDuplicated(ids) || any(!nzchar(ids))) stop("Sequence record_id must be unique")
  checksum <- digest::digest(file = input$resolved_path, algo = "sha256", serialize = FALSE)
  lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    if (!nzchar(r$group_id) || r$group_id == ".") stop("Declare sequence group_id")
    type <- input$input_role
    structure <- list(sample_id = input$sample_id, reference_build = bundle$profile$assembly_release,
      source_type = type, declaration = r, reference_release = bundle$profile$annotation_release)
    observation <- list(source_type = type, source_event_id = source_id("sequence_source_id",
      list(structure = structure, input_id = input$input_id)),
      structure = structure, observation_id = source_id("source_observation_id",
        list(input = input$input_id, sha256 = checksum, line = i + 1L)),
      source_record_id = r$record_id, raw_fields = r, provider = "explicit_sequence",
      provider_version = input$version, support = list(),
      artifact = list(input_id = input$input_id, sha256 = checksum),
      observed_status = if (scan) "REFERENCE_SEQUENCE_SCAN" else "SUPPLIED_NUCLEIC_ACID")
    observation
  })
}

source_sequence_resolver <- function(events, bundle) {
  scan <- Filter(function(e) e$source_type == "transcript_scan", events)
  fragments <- Filter(function(e) e$source_type == "nucleic_acid_fragment", events)
  declarations <- function(rows, name) vapply(rows, function(e)
    e$structure$declaration[[name]], "")
  tx_ids <- declarations(scan, "transcript_id")
  proteins <- bundle$proteins
  protein_ids <- union(declarations(fragments, "reference_protein_id"),
    proteins$protein_id[match(tx_ids, proteins$transcript_id)])
  transcripts <- reconstruction_fasta_select(bundle$resources$transcript_fasta$resolved_path,
    unique(tx_ids[declarations(scan, "region") == "TRANSCRIPT"]))
  protein_catalog <- reconstruction_fasta_select(bundle$resources$protein_fasta$resolved_path,
    setdiff(protein_ids, c(".", NA_character_)))
  coordinate <- function(x) {
    if (!grepl("^[1-9][0-9]*$", x)) return(NA_integer_)
    suppressWarnings(as.integer(x))
  }
  read <- function(sequence, start) translation_read(sequence, seq_len(nchar(sequence)),
    start, list(translation_system = "nuclear_standard", start_source = "UNANNOTATED",
      terminal_completion = "NONE", sec_tx_positions = integer()))
  function(event) {
    r <- event$structure$declaration
    scan <- event$source_type == "transcript_scan"
    comparison <- if (scan) "REFERENCE_SCAN" else "REFERENCE_UNCOMPARABLE"
    reference <- NULL
    if (scan && r$region == "CDS") {
      if (!all(c(r$start_nt, r$end_nt, r$reading_frame) == "."))
        stop("CDS scan uses the annotated protein and dot coordinate/frame fields")
      id <- proteins$protein_id[match(r$transcript_id, proteins$transcript_id)]
      sequence <- protein_catalog[[id]]
      if (is.null(sequence)) return(list(status = "REFERENCE_CDS_UNAVAILABLE"))
      translation <- list(protein = sequence, boundary = "ANNOTATED_CDS")
    } else {
      if (!r$reading_frame %in% c("1", "2", "3")) stop("Declare reading_frame from 1 to 3")
      start <- as.integer(r$reading_frame)
      if (scan) {
        if (r$region != "TRANSCRIPT") stop("Scan region must be CDS or TRANSCRIPT")
        tx <- transcripts[[r$transcript_id]]
        if (is.null(tx)) return(list(status = "REFERENCE_TRANSCRIPT_UNAVAILABLE"))
        bounds <- c(coordinate(r$start_nt), coordinate(r$end_nt))
        if (anyNA(bounds) || bounds[[1L]] > bounds[[2L]] || bounds[[2L]] > nchar(tx))
          stop("Invalid transcript scan coordinates")
        sequence <- substring(tx, bounds[[1L]], bounds[[2L]])
      } else {
        sequence <- chartr("U", "T", toupper(r$sequence))
        if (!grepl("^[ACGTN]+$", sequence) || !r$strand %in% c("+", "-"))
          stop("Fragment needs A/C/G/T/U/N and a declared strand")
        if (r$strand == "-") sequence <- reconstruction_reverse_complement(sequence)
      }
      translation <- read(sequence, start)
      if (is.null(translation$protein)) return(list(status = translation$boundary))
      if (!scan && !all(c(r$reference_protein_id, r$reference_start_aa) == ".")) {
        offset <- coordinate(r$reference_start_aa)
        if (r$reference_protein_id == "." || is.na(offset))
          stop("Fragment comparison requires both reference_protein_id and reference_start_aa")
        target <- protein_catalog[[r$reference_protein_id]]
        end <- offset + as.double(nchar(translation$protein)) - 1
        if (!is.null(target) && end <= nchar(target)) {
          reference <- substring(target, offset, end)
          comparison <- if (identical(reference, translation$protein)) "REFERENCE_MATCH" else
            "REFERENCE_DIFFERENT"
        }
      }
    }
    protein <- translation$protein
    if (nzchar(protein)) peptide_sequence_validate(protein)
    list(status = if (nzchar(protein)) "TRANSLATED" else "NO_TRANSLATED_RESIDUES",
      sequence = sequence, protein = protein, termination = translation$boundary,
      transcript_id = r$transcript_id, reference = reference, comparison = comparison,
      differences = if (!is.null(reference) && nzchar(protein)) {
        at <- seq_len(nchar(protein))
        at[substring(protein, at, at) != substring(reference, at, at)]
      } else integer())
  }
}

source_visit_sequence_windows <- function(orf, sequence, policy, emit, batch = 4096L) {
  n <- nchar(orf$protein)
  if (!length(n) || !n || identical(sequence$comparison, "REFERENCE_MATCH")) return(invisible(0))
  if (length(batch) != 1L || is.na(batch) || batch < 1L || batch != floor(batch))
    stop("Invalid source sequence window batch")
  # Membership in the original residue range is the same as the old prefix
  # sums, without an integer vector proportional to the protein length.
  differences <- if (is.null(sequence$reference) || is.null(sequence$differences)) numeric() else if (is.numeric(sequence$differences)) {
    value <- sequence$differences
    sort(unique(value[is.finite(value) & value >= 1 & value <= n & value == floor(value)]))
  } else which(seq_len(n) %in% sequence$differences)
  count <- 0
  for (length in peptide_active_lengths(policy)) {
    if (length > n) next
    # The legacy vectorized substring call rejects a reference comparison
    # without any in-range differences. Keep that error contract unchanged.
    if (!is.null(sequence$reference) && !length(differences))
      stop("invalid substring arguments")
    last <- n - length + 1L
    for (first in seq.int(1L, last, by = batch)) {
      starts <- seq.int(first, min(first + batch - 1L, last))
      ends <- starts + length - 1L
      if (!is.null(sequence$reference)) {
        keep <- findInterval(ends, differences) > findInterval(starts - 1L, differences)
        starts <- starts[keep]
        ends <- ends[keep]
      }
      if (!length(starts)) next
      peptides <- substring(orf$protein, starts, ends)
      for (i in seq_along(starts)) {
        emit(list(sequence = peptides[[i]], start_aa = starts[[i]], end_aa = ends[[i]],
          junction_crossing = FALSE, novel_residue = length(sequence$differences) > 0L,
          reference_comparison = sequence$comparison, wt_sequence = if (!is.null(sequence$reference))
            substring(sequence$reference, starts[[i]], ends[[i]]) else NULL))
        count <- count + 1
      }
    }
  }
  invisible(count)
}

source_sequence_windows <- function(orf, sequence, policy) {
  out <- list()
  source_visit_sequence_windows(orf, sequence, policy, function(row)
    out[[length(out) + 1L]] <<- row)
  out
}
