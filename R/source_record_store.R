# Private staging for Source Origins and their paired provenance. This format
# is not used by the runtime until all downstream consumers support pages.
source_record_file <- function() "intermediate/source_records.sqlite"

source_record_writer <- function(path, budget = wgs_memory_budget()) {
  link <- Sys.readlink(path)
  if (file.exists(path) || dir.exists(path) || (!is.na(link) && nzchar(link)))
    stop("Source record staging path already exists")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  ready <- FALSE
  on.exit(if (!ready) DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  # The database is a disposable staging artifact until closed, hashed and
  # published together with a completed checkpoint by its future caller.
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
  DBI::dbExecute(db, paste("CREATE TABLE origins (id TEXT PRIMARY KEY, grp TEXT NOT NULL,",
    "ordinal INTEGER NOT NULL UNIQUE, origin BLOB NOT NULL, peptide BLOB NOT NULL) WITHOUT ROWID"))
  DBI::dbExecute(db, paste("CREATE TEMP TABLE incoming (id TEXT NOT NULL, grp TEXT NOT NULL,",
    "ordinal INTEGER NOT NULL, origin BLOB NOT NULL, peptide BLOB NOT NULL)"))
  limit <- max(1L, min(128L, budget$record_batch))
  byte_limit <- max(1, budget$byte_batch / 4)
  buffer <- vector("list", limit)
  used <- 0L
  emitted <- bytes <- maximum <- 0
  closed <- FALSE
  flush <- function() {
    if (!used) return(invisible(NULL))
    rows <- buffer[seq_len(used)]
    data <- data.frame(id = vapply(rows, `[[`, "", "id"),
      grp = vapply(rows, `[[`, "", "grp"),
      ordinal = vapply(rows, `[[`, 0, "ordinal"),
      origin = I(lapply(rows, `[[`, "origin")), peptide = I(lapply(rows, `[[`, "peptide")))
    DBI::dbWithTransaction(db, {
      DBI::dbAppendTable(db, "incoming", data)
      # Source's legacy deduplication keeps the first Origin and its paired
      # peptide record, including when later records with that ID differ.
      DBI::dbExecute(db, paste("INSERT OR IGNORE INTO origins",
        "SELECT id, grp, ordinal, origin, peptide FROM incoming ORDER BY ordinal"))
      DBI::dbExecute(db, "DELETE FROM incoming")
    })
    buffer <<- vector("list", limit)
    used <<- 0L
    bytes <<- 0
    invisible(NULL)
  }
  add <- function(origin, peptide) {
    if (closed) stop("Source record writer is closed")
    scalar_text(origin$origin_id, "Source Origin ID")
    scalar_text(origin$sample_peptide_id, "Source sample peptide ID")
    if (!identical(origin$origin_id, peptide$origin_id)) stop("Source Origin/provenance identity mismatch")
    origin_blob <- memCompress(serialize(origin, NULL, version = 3L), "gzip")
    peptide_blob <- memCompress(serialize(peptide, NULL, version = 3L), "gzip")
    size <- as.numeric(utils::object.size(origin)) + as.numeric(utils::object.size(peptide))
    if (used && bytes + size > byte_limit) flush()
    emitted <<- emitted + 1
    used <<- used + 1L
    maximum <<- max(maximum, size)
    bytes <<- bytes + size
    buffer[[used]] <<- list(id = origin$origin_id, grp = origin$sample_peptide_id,
      ordinal = emitted, origin = origin_blob, peptide = peptide_blob)
    if (used == limit) flush()
    invisible(NULL)
  }
  close <- function() {
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    closed <<- TRUE
    invisible(NULL)
  }
  finish <- function() {
    if (closed) stop("Source record writer is closed")
    flush()
    DBI::dbExecute(db, "CREATE UNIQUE INDEX origins_ordinal ON origins(ordinal)")
    DBI::dbExecute(db, "CREATE INDEX origins_group ON origins(grp, ordinal)")
    count <- as.double(DBI::dbGetQuery(db, "SELECT COUNT(*) AS n FROM origins")$n[[1L]])
    close()
    structure(list(version = 1L, count = count, emitted = emitted,
      max_record_bytes = maximum, checksum = external_sha(path)), class = "neo_source_record_store")
  }
  ready <- TRUE
  list(add = add, finish = finish, close = close)
}

source_record_open <- function(store, project = NULL, pending = NULL) {
  scalar_count <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= 0 && x == floor(x)
  if (!inherits(store, "neo_source_record_store") || !identical(store$version, 1L) ||
      !scalar_count(store$count) || !scalar_count(store$emitted) || store$count > store$emitted ||
      !scalar_count(store$max_record_bytes) || length(store$checksum) != 1L ||
      !is.character(store$checksum) || !grepl("^[a-f0-9]{64}$", store$checksum))
    stop("Invalid Source record inventory")
  if (is.null(pending) && (is.null(project) || is.null(project$path)))
    stop("Source record project path is missing")
  path <- if (is.null(pending)) file.path(project$path, source_record_file()) else pending
  if (!file.exists(path) || dir.exists(path) || !identical(external_sha(path), store$checksum))
    stop("Source record checksum mismatch or missing file")
  store$path <- path
  store
}

source_record_decode <- function(page, emitted) {
  origins <- lapply(as.list(page$origin), function(blob) unserialize(memDecompress(blob, "gzip")))
  peptides <- lapply(as.list(page$peptide), function(blob) unserialize(memDecompress(blob, "gzip")))
  if (!identical(vapply(origins, `[[`, "", "origin_id"), page$id) ||
      !identical(vapply(origins, `[[`, "", "sample_peptide_id"), page$grp) ||
      !identical(vapply(peptides, `[[`, "", "origin_id"), page$id) ||
      any(page$ordinal < 1 | page$ordinal > emitted)) stop("Source record index mismatch")
  list(origins = origins, peptides = peptides)
}

# The paired peptide was already checked when the Source checkpoint opened.
# Report Origin pages need not decode and retain it a second time.
source_origin_decode <- function(page, emitted) {
  origins <- lapply(as.list(page$origin), function(blob) unserialize(memDecompress(blob, "gzip")))
  if (!identical(vapply(origins, `[[`, "", "origin_id"), page$id) ||
      !identical(vapply(origins, `[[`, "", "sample_peptide_id"), page$grp) ||
      any(page$ordinal < 1 | page$ordinal > emitted)) stop("Source Origin index mismatch")
  origins
}

source_peptide_decode <- function(page, emitted) {
  rows <- lapply(as.list(page$peptide), function(blob) unserialize(memDecompress(blob, "gzip")))
  if (!identical(vapply(rows, `[[`, "", "origin_id"), page$id) ||
      any(page$ordinal < 1 | page$ordinal > emitted)) stop("Source peptide index mismatch")
  rows
}

source_peptide_visit <- function(view, visit) {
  if (!inherits(view, "neo_source_peptide_view") || !is.function(visit))
    stop("Invalid Source peptide view")
  store <- view$store
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  cursor <- 0
  count <- 0
  batch <- external_export_page_size(store$max_record_bytes)
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT id, ordinal, peptide FROM origins",
      "WHERE ordinal > ? ORDER BY ordinal LIMIT ?"), params = list(cursor, batch))
    if (!nrow(page)) break
    visit(source_peptide_decode(page, store$emitted))
    count <- count + nrow(page)
    cursor <- page$ordinal[[nrow(page)]]
  }
  if (count != store$count) stop("Source peptide inventory mismatch")
  invisible(count)
}

# Only the fields used by Source metadata are retained. Core-only Origin IDs
# are intentionally ignored, as in filtering the complete Source peptide list.
source_peptide_metadata <- function(view, ids, db = NULL) {
  if (!inherits(view, "neo_source_peptide_view")) stop("Invalid Source peptide view")
  ids <- unique(as.character(ids))
  fields <- c("source_event_id", "source_type", "transcript_structure_id", "orf_hypothesis_id")
  if (!length(ids)) return(stats::setNames(rep(list(character()), length(fields)), fields))
  store <- view$store
  if (is.null(db)) {
    db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(db))
  } else if (!DBI::dbIsValid(db)) stop("Source peptide database is closed")
  seen <- stats::setNames(lapply(fields, function(x) new.env(hash = TRUE, parent = emptyenv())), fields)
  values <- stats::setNames(rep(list(list()), length(fields)), fields)
  batch <- external_export_page_size(store$max_record_bytes)
  for (start in seq.int(1L, length(ids), by = batch)) {
    part <- ids[seq.int(start, min(start + batch - 1L, length(ids)))]
    marks <- paste(rep("?", length(part)), collapse = ",")
    page <- DBI::dbGetQuery(db, paste0("SELECT id, ordinal, peptide FROM origins WHERE id IN (", marks, ")"),
      params = as.list(part))
    if (nrow(page)) {
      rows <- source_peptide_decode(page, store$emitted)
      for (field in fields) {
        page_values <- unique(vapply(rows, `[[`, "", field))
        fresh <- vapply(page_values, function(value) {
          key <- if (is.na(value)) "n" else paste0("v", enc2utf8(value))
          if (exists(key, envir = seen[[field]], inherits = FALSE)) return(FALSE)
          assign(key, TRUE, envir = seen[[field]])
          TRUE
        }, TRUE)
        if (any(fresh)) values[[field]][[length(values[[field]]) + 1L]] <- page_values[fresh]
      }
    }
  }
  stats::setNames(lapply(fields, function(field)
    unlist(values[[field]], use.names = FALSE)), fields)
}

source_record_visit <- function(store, visit, by_group = FALSE, group = NULL) {
  if (!inherits(store, "neo_source_record_store") || is.null(store$path))
    stop("Source record store is not open")
  if (!is.null(group)) scalar_text(group, "Source sample peptide ID")
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  order <- if (by_group && is.null(group)) "grp, ordinal" else "ordinal"
  sql <- paste("SELECT id, grp, ordinal, origin, peptide FROM origins",
    if (!is.null(group)) "WHERE grp = ?" else "", "ORDER BY", order)
  cursor <- if (is.null(group)) DBI::dbSendQuery(db, sql) else
    DBI::dbSendQuery(db, sql, params = list(group))
  on.exit(DBI::dbClearResult(cursor), add = TRUE, after = FALSE)
  batch <- external_export_page_size(store$max_record_bytes)
  seen <- 0
  repeat {
    page <- DBI::dbFetch(cursor, n = batch)
    if (!nrow(page)) break
    rows <- source_record_decode(page, store$emitted)
    seen <- seen + nrow(page)
    visit(rows$origins, rows$peptides, page$ordinal)
  }
  if (is.null(group) && seen != store$count) stop("Source record inventory count mismatch")
  invisible(seen)
}

# Bounded ID lookup. Callers visiting larger request sets must page them.
source_record_get <- function(store, ids) {
  if (!inherits(store, "neo_source_record_store") || is.null(store$path))
    stop("Source record store is not open")
  if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids)) || length(ids) > 256L)
    stop("Invalid Source record ID request")
  if (!length(ids)) return(list(origins = list(), peptides = list()))
  db <- DBI::dbConnect(RSQLite::SQLite(), store$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  marks <- paste(rep("?", length(ids)), collapse = ",")
  page <- DBI::dbGetQuery(db, paste0("SELECT id, grp, ordinal, origin, peptide FROM origins WHERE id IN (",
    marks, ")"), params = as.list(ids))
  order <- match(ids, page$id)
  if (anyNA(order)) stop("Source record ID is missing")
  rows <- source_record_decode(page, store$emitted)
  list(origins = rows$origins[order], peptides = rows$peptides[order])
}

# Emit group fragments, never an entire group. A group may be arbitrarily
# larger than one page; the final flag allows a downstream reducer to finish
# it without retaining its Origin or provenance records in memory.
source_record_visit_groups <- function(store, visit) {
  if (!is.function(visit)) stop("Source group visitor must be a function")
  pending <- NULL
  count <- source_record_visit(store, function(origins, peptides, ordinals) {
    keys <- vapply(origins, `[[`, "", "sample_peptide_id")
    runs <- rle(keys)
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L
    for (i in seq_along(ends)) {
      key <- runs$values[[i]]
      first <- is.null(pending) || !identical(pending$key, key)
      if (!is.null(pending)) {
        visit(pending$key, pending$origins, pending$peptides, pending$ordinals,
          pending$first, first)
      }
      take <- seq.int(starts[[i]], ends[[i]])
      pending <<- list(key = key, origins = origins[take], peptides = peptides[take],
        ordinals = ordinals[take], first = first)
    }
  }, by_group = TRUE)
  if (!is.null(pending)) visit(pending$key, pending$origins, pending$peptides,
    pending$ordinals, pending$first, TRUE)
  invisible(count)
}

source_record_validate <- function(store) {
  if (!inherits(store, "neo_source_record_store") || is.null(store$path) ||
      !file.exists(store$path) || !identical(external_sha(store$path), store$checksum))
    stop("Source Origin store checksum mismatch")
  contract <- peptide_contract()
  source_record_visit(store, function(origins, peptides, ordinals) {
    validate_table(origins, "peptide_origins", contract)
    for (i in seq_along(origins)) {
      o <- origins[[i]]
      p <- peptides[[i]]
      if (!identical(o$origin_id, p$origin_id) || !identical(o$peptide_key, p$peptide_key) ||
          !identical(o$peptide_sequence, p$peptide$sequence) ||
          !identical(o$source_antigen_key, p$source_event_id) ||
          !identical(o$haplotype_id, p$transcript_structure_id) ||
          !identical(o$sequence_context_id, p$orf_hypothesis_id))
        stop("Source Origin/provenance linkage mismatch")
    }
  })
  invisible(TRUE)
}
