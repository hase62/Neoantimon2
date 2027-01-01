peptide_exact_matches <- function(keys, path, progress) {
  index <- progress("self_index_build", .Call(neo_peptide_match_index, keys))
  on.exit(.Call(neo_peptide_match_release, index), add = TRUE)
  lengths <- nchar(keys, type = "bytes")
  batches <- list()
  progress("self_reference_scan", reference_fasta_batches(path, function(headers, proteins) {
    ids <- vapply(strsplit(headers, "|", fixed = TRUE), `[[`, "", 1L)
    ascii <- stringi::stri_enc_isascii(proteins)
    rows <- .Call(neo_peptide_match_scan, index, proteins[ascii])
    key <- rows[, 1L]
    record <- which(ascii)[rows[, 2L]]
    end <- rows[, 3L]
    start <- end - lengths[key] + 1L
    # Keep the previous character-coordinate behavior for reference records
    # outside the ASCII peptide alphabet.
    other <- which(!ascii)
    if (length(other)) for (i in other) {
      matching <- which(vapply(keys, function(k) grepl(k, proteins[[i]], fixed = TRUE), TRUE))
      for (k in matching) {
        at <- gregexpr(paste0("(?=", keys[[k]], ")"), proteins[[i]], perl = TRUE)[[1L]]
        at <- as.integer(at[at > 0L])
        key <- c(key, rep.int(k, length(at)))
        record <- c(record, rep.int(i, length(at)))
        start <- c(start, at)
        end <- c(end, at + lengths[[k]] - 1L)
      }
    }
    if (length(key)) batches[[length(batches) + 1L]] <<- data.frame(
      key = key, protein_id = ids[record], header = headers[record], start = start, end = end,
      stringsAsFactors = FALSE)
  }))
  progress("self_hit_order", {
    if (!length(batches)) list() else {
      hits <- do.call(rbind, batches)
      groups <- split(seq_len(nrow(hits)), hits$key)
      lapply(groups, function(rows) sorted_records(lapply(rows, function(i)
        list(protein_id = hits$protein_id[[i]], header = hits$header[[i]],
          start_aa = hits$start[[i]], end_aa = hits$end[[i]]))))
    }
  })
}

peptide_self_search <- function(sequences, path = NULL, reference_identity = NULL,
                                sec_encoding = "UNDECLARED", prior = NULL,
                                progress = function(stage, code) force(code)) {
  sequences <- sort(unique(sequences), method = "radix")
  if (!length(sequences)) return(stats::setNames(list(), character()))
  for (s in sequences) peptide_sequence_validate(s)
  available <- !is.null(path) && file.exists(path)
  checksum <- if (available && length(sequences)) progress("self_reference_checksum",
    digest::digest(file = path, algo = "sha256", serialize = FALSE)) else NULL
  comparator <- "BOUND_REFERENCE_PROTEOME_ALL_ISOFORMS"
  if (is.function(prior)) prior <- prior(sequences)
  overlap <- intersect(sequences, names(prior))
  reusable <- overlap[vapply(prior[overlap], function(x)
    identical(x$reference_checksum, checksum) && identical(x$reference_identity, reference_identity) &&
      identical(x$sec_encoding, sec_encoding) && identical(x$comparator, comparator), TRUE)]
  assess <- setdiff(sequences, reusable)
  states <- if (!available) rep("UNAVAILABLE", length(assess)) else ifelse(
    grepl("U", assess, fixed = TRUE) & sec_encoding != "LITERAL_U",
    "UNRESOLVED_RESIDUE_REPRESENTATION", "EVALUATED")
  keys <- assess[states == "EVALUATED"]
  hits <- if (length(keys)) peptide_exact_matches(keys, path, progress) else list()
  grouped <- stats::setNames(hits, keys[as.integer(names(hits))])
  out <- stats::setNames(lapply(seq_along(assess), function(i) {
    matches <- grouped[[assess[[i]]]]
    if (is.null(matches)) matches <- list()
    list(status = states[[i]], exact_match = if (states[[i]] == "EVALUATED")
      length(matches) > 0L else NULL, matches = matches, reference_identity = reference_identity,
      comparator = comparator, reference_checksum = checksum, sec_encoding = sec_encoding)
  }), assess)
  c(out, prior[reusable])[sequences]
}
