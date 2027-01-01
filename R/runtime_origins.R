runtime_origin_count <- function(origins) {
  if (inherits(origins, "neo_peptide_store")) origins$index$counts[["origins"]] else length(origins)
}

# Keep only one page of decoded records for lookup. The open store has already
# been verified against both the checkpoint and the committed runtime snapshot.
runtime_origin_fields <- function(rows, fields) {
  if (is.null(fields)) rows else lapply(rows, function(row) row[intersect(fields, names(row))])
}

runtime_origin_lookup <- function(db, ids, fields = NULL) {
  ids <- sort(unique(as.character(ids)), method = "radix")
  rows <- vector("list", length(ids))
  if (!length(ids)) return(rows)
  names(rows) <- ids
  for (start in seq.int(1L, length(ids), by = 256L)) {
    page <- ids[seq.int(start, min(start + 255L, length(ids)))]
    stored <- peptide_store_get(db, "origins", page)
    rows[names(stored)] <- external_plain_peptides(runtime_origin_fields(unname(stored), fields))
  }
  rows[!vapply(rows, is.null, TRUE)]
}

runtime_origin_select <- function(origins, ids) {
  if (inherits(origins, "neo_peptide_store")) return(unname(with_peptide_store(origins,
    function(db) runtime_origin_lookup(db, ids))))
  Filter(function(row) row$origin_id %in% ids, origins)
}

runtime_candidate_select <- function(store, ids) {
  with_peptide_store(store, function(db) {
    rows <- list()
    for (start in seq_len(ceiling(length(ids) / 256L))) {
      first <- (start - 1L) * 256L + 1L
      page <- ids[seq.int(first, min(first + 255L, length(ids)))]
      rows <- c(rows, unname(peptide_store_get(db, "candidates", page)))
    }
    external_plain_peptides(rows)
  })
}

# Structural extensions retain their existing winning-row rule. Core records
# live in the verified index; only extension records and the ordered IDs are
# held here. Consumers can visit ordered pages or retrieve selected IDs.
merged_runtime_origins <- function(store, added) {
  ids <- vapply(added, `[[`, "", "origin_id")
  repeated <- which(duplicated(ids) | duplicated(ids, fromLast = TRUE))
  for (positions in split(repeated, ids[repeated])) {
    group <- added[positions]
    if (length(unique(vapply(group, function(o) infra_hash(external_plain(o)), ""))) != 1L)
      external_error("ANNOTATION_CONFLICT", paste("Origin", ids[[positions[[1L]]]]))
  }
  first <- !duplicated(ids)
  added <- if (length(ids)) stats::setNames(external_plain(unname(added[first])), ids[first]) else list()
  with_peptide_store(store, function(db) {
    core_ids <- DBI::dbGetQuery(db, "SELECT id FROM origins ORDER BY id")$id
    shared <- intersect(names(added), core_ids)
    if (length(shared)) for (start in seq.int(1L, length(shared), by = 256L)) {
      page <- shared[seq.int(start, min(start + 255L, length(shared)))]
      core <- runtime_origin_lookup(db, page)
      for (id in page) if (!identical(infra_hash(core[[id]]), infra_hash(added[[id]])))
        external_error("ANNOTATION_CONFLICT", paste("Origin", id))
    }
    list(store = store, added = added[setdiff(names(added), shared)],
      ids = sort(union(core_ids, names(added)), method = "radix"))
  })
}

with_merged_runtime_origins <- function(view, use) {
  with_peptide_store(view$store, function(db) {
    get <- function(ids, fields = NULL) {
      added <- view$added[intersect(ids, names(view$added))]
      core <- runtime_origin_lookup(db, setdiff(ids, names(added)), fields)
      rows <- c(core, runtime_origin_fields(added, fields))
      if (!all(ids %in% names(rows))) stop("Indexed export Origin missing")
      unname(rows[ids])
    }
    visit <- function(consume, fields = NULL) {
      if (length(view$ids)) for (start in seq.int(1L, length(view$ids), by = view$store$index$batch)) {
        end <- min(length(view$ids), start + view$store$index$batch - 1L)
        consume(get(view$ids[seq.int(start, end)], fields))
      }
      invisible(NULL)
    }
    use(get, visit)
  })
}
