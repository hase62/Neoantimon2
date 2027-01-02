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
merged_runtime_origins <- function(store, added, source_store = NULL) {
  ids <- vapply(added, `[[`, "", "origin_id")
  repeated <- which(duplicated(ids) | duplicated(ids, fromLast = TRUE))
  for (positions in split(repeated, ids[repeated])) {
    group <- added[positions]
    if (length(unique(vapply(group, function(o) infra_hash(external_plain(o)), ""))) != 1L)
      external_error("ANNOTATION_CONFLICT", paste("Origin", ids[[positions[[1L]]]]))
  }
  first <- !duplicated(ids)
  added <- if (length(ids)) stats::setNames(external_plain(unname(added[first])), ids[first]) else list()
  source_ids <- if (is.null(source_store)) character() else {
    if (!inherits(source_store, "neo_source_record_store") ||
        !identical(external_sha(source_store$path), source_store$checksum))
      stop("Source Origin store checksum mismatch")
    db <- DBI::dbConnect(RSQLite::SQLite(), source_store$path, flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(db), add = TRUE)
    result <- DBI::dbGetQuery(db, "SELECT id FROM origins ORDER BY id")$id
    if (length(result) != source_store$count) stop("Source Origin inventory mismatch")
    result
  }
  source_lookup <- function(ids) {
    if (!length(ids)) return(list())
    rows <- source_record_get(source_store, ids)$origins
    stats::setNames(external_plain(rows), ids)
  }
  source_batch <- if (is.null(source_store)) 256L else
    external_export_page_size(source_store$max_record_bytes)
  shared_added <- intersect(names(added), source_ids)
  if (length(shared_added)) for (start in seq.int(1L, length(shared_added), by = source_batch)) {
    page <- shared_added[seq.int(start, min(start + source_batch - 1L, length(shared_added)))]
    from_source <- source_lookup(page)
    for (id in page) if (!identical(infra_hash(from_source[[id]]), infra_hash(added[[id]])))
      external_error("ANNOTATION_CONFLICT", paste("Origin", id))
  }
  with_peptide_store(store, function(db) {
    core_ids <- DBI::dbGetQuery(db, "SELECT id FROM origins ORDER BY id")$id
    shared <- intersect(names(added), core_ids)
    if (length(shared)) for (start in seq.int(1L, length(shared), by = 256L)) {
      page <- shared[seq.int(start, min(start + 255L, length(shared)))]
      core <- runtime_origin_lookup(db, page)
      for (id in page) if (!identical(infra_hash(core[[id]]), infra_hash(added[[id]])))
        external_error("ANNOTATION_CONFLICT", paste("Origin", id))
    }
    shared_source <- intersect(source_ids, core_ids)
    if (length(shared_source)) for (start in seq.int(1L, length(shared_source), by = source_batch)) {
      page <- shared_source[seq.int(start, min(start + source_batch - 1L, length(shared_source)))]
      core <- runtime_origin_lookup(db, page)
      from_source <- source_lookup(page)
      for (id in page) if (!identical(infra_hash(core[[id]]), infra_hash(from_source[[id]])))
        external_error("ANNOTATION_CONFLICT", paste("Origin", id))
    }
    list(store = store, added = added[setdiff(names(added), union(shared, shared_added))],
      source = source_store,
      ids = sort(union(union(core_ids, source_ids), names(added)), method = "radix"))
  })
}

with_merged_runtime_origins <- function(view, use) {
  with_peptide_store(view$store, function(db) {
    source_db <- if (!is.null(view$source)) DBI::dbConnect(RSQLite::SQLite(),
      view$source$path, flags = RSQLite::SQLITE_RO) else NULL
    if (!is.null(source_db)) on.exit(DBI::dbDisconnect(source_db), add = TRUE)
    source_batch <- if (is.null(view$source)) 256L else
      external_export_page_size(view$source$max_record_bytes)
    get <- function(ids, fields = NULL) {
      added <- view$added[intersect(ids, names(view$added))]
      core <- runtime_origin_lookup(db, setdiff(ids, names(added)), fields)
      missing <- unique(setdiff(ids, c(names(added), names(core))))
      source <- stats::setNames(vector("list", length(missing)), missing)
      if (length(missing) && !is.null(source_db)) for (start in seq.int(1L, length(missing), by = source_batch)) {
        part <- missing[seq.int(start, min(start + source_batch - 1L, length(missing)))]
        marks <- paste(rep("?", length(part)), collapse = ",")
        page <- DBI::dbGetQuery(source_db, paste0("SELECT id, grp, ordinal, origin ",
          "FROM origins WHERE id IN (", marks, ")"), params = as.list(part))
        if (nrow(page)) {
          decoded <- source_origin_decode(page, view$source$emitted)
          source[page$id] <- external_plain(runtime_origin_fields(decoded, fields))
        }
      }
      source <- source[!vapply(source, is.null, TRUE)]
      rows <- c(core, source, runtime_origin_fields(added, fields))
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
