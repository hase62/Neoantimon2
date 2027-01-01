# The result RDS is either the legacy record or a versioned inventory. An
# indexed run keeps its typed measurements and WT pairs in a read-only SQLite
# file bound to the inventory, beside the unchanged native output files.
predictor_store_fields <- function() c("evidence", "core_evidence", "statuses", "snv_pairs")

predictor_store_selected <- function(prepared) {
  mode <- Sys.getenv("NEO_PREDICTION_STORAGE", "auto")
  if (!mode %in% c("auto", "legacy", "sqlite")) stop("Invalid NEO_PREDICTION_STORAGE")
  linked <- !is.null(prepared$query_store) && !is.null(prepared$query_store$linked_candidates) &&
    prepared$query_store$linked_candidates > 0
  if (linked && mode == "legacy") stop("Linked Candidate predictions require indexed storage")
  if (linked) return(TRUE)
  if (mode != "auto") return(mode == "sqlite")
  predictor_plan_counts(prepared)$candidates + snv_plan_count(prepared$snv_pairs) > max(10000L, wgs_memory_budget()$record_batch)
}

predictor_store_file <- function() "prediction-records.sqlite"

predictor_store_db <- function(path, write = FALSE) {
  db <- DBI::dbConnect(RSQLite::SQLite(), path,
    flags = if (write) RSQLite::SQLITE_RWC else RSQLite::SQLITE_RO)
  tryCatch({
    DBI::dbExecute(db, "PRAGMA cache_size=-16384")
    DBI::dbExecute(db, "PRAGMA temp_store=FILE")
    if (write) DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
    db
  }, error = function(e) {
    DBI::dbDisconnect(db)
    stop(e)
  })
}

predictor_store_writer <- function(db, budget) {
  DBI::dbExecute(db, "CREATE TABLE pages (id INTEGER PRIMARY KEY, payload BLOB NOT NULL)")
  DBI::dbExecute(db, paste("CREATE TABLE records (ordinal INTEGER PRIMARY KEY, field TEXT NOT NULL,",
    "section INTEGER NOT NULL, candidate TEXT, state TEXT, page INTEGER NOT NULL, offset INTEGER NOT NULL,",
    "linked INTEGER NOT NULL)"))
  predictor_link_store_init(db)
  rows <- list()
  bytes <- 0
  page <- 0L
  largest <- 0
  limit <- max(1L, min(256L, budget$record_batch))
  flush <- function() {
    if (!length(rows)) return(invisible(NULL))
    page <<- page + 1L
    payload <- serialize(lapply(rows, `[[`, "record"), NULL)
    largest <<- max(largest, bytes, length(payload))
    data <- data.frame(field = vapply(rows, `[[`, "", "field"),
      section = vapply(rows, `[[`, 0, "section"), candidate = vapply(rows, `[[`, "", "candidate"),
      state = vapply(rows, `[[`, "", "state"), page = page, offset = seq_along(rows),
      linked = vapply(rows, `[[`, 0L, "linked"))
    DBI::dbWithTransaction(db, {
      DBI::dbExecute(db, "INSERT INTO pages (id, payload) VALUES (?, ?)",
        params = list(page, list(memCompress(payload, "gzip"))))
      DBI::dbAppendTable(db, "records", data)
    })
    rows <<- list()
    bytes <<- 0
    invisible(NULL)
  }
  put <- function(field, record, section = 0L, link_source = NULL) {
    id <- if (is.null(record$candidate_id)) NA_character_ else record$candidate_id
    state <- if (is.null(record$status)) NA_character_ else record$status
    if (!is.null(link_source)) {
      if (!identical(field, "evidence") || !is.list(link_source) ||
          !is.list(record$biological_peptide_ids) || length(record$biological_peptide_ids))
        stop("Invalid Prediction linked evidence")
      linked <- predictor_link_intern_pages(db, id, link_source$count, link_source$visit)
    } else linked <- identical(field, "evidence") &&
      predictor_link_intern(db, id, record$biological_peptide_ids)
    if (linked) record$biological_peptide_ids <- list()
    rows[[length(rows) + 1L]] <<- list(field = field, section = section,
      candidate = id, state = state, linked = as.integer(linked), record = record)
    bytes <<- bytes + as.numeric(utils::object.size(record))
    if (length(rows) >= limit || bytes >= budget$byte_batch / 8) flush()
    invisible(NULL)
  }
  index <- function() {
    flush()
    DBI::dbExecute(db, "CREATE INDEX ordered_records ON records(field, section, ordinal)")
    DBI::dbExecute(db, "CREATE INDEX candidate_records ON records(field, candidate, section, ordinal)")
  }
  list(put = put, flush = flush, index = index, largest = function() largest)
}

predictor_store_decoder <- function(db, largest, resolve_links = TRUE) {
  cache <- new.env(hash = TRUE, parent = emptyenv())
  order <- character()
  linked_storage <- DBI::dbExistsTable(db, "evidence_links")
  last_candidate <- NULL
  last_links <- NULL
  limit <- max(1L, min(64L, floor(wgs_memory_budget()$byte_batch / max(1, largest) / 4)))
  get <- function(page) {
    key <- as.character(page)
    if (!is.null(cache[[key]])) return(cache[[key]])
    row <- DBI::dbGetQuery(db, "SELECT payload FROM pages WHERE id = ?", params = list(page))
    if (nrow(row) != 1L) stop("Prediction record page missing")
    data <- unserialize(memDecompress(row$payload[[1L]], "gzip"))
    if (length(order) == limit) {
      rm(list = order[[1L]], envir = cache)
      order <<- order[-1L]
    }
    order <<- c(order, key)
    cache[[key]] <- data
    data
  }
  decode <- function(index) {
    rows <- Map(function(page, offset) get(page)[[offset]], index$page, index$offset)
    extract <- function(key) vapply(rows, function(row)
      if (is.null(row[[key]])) NA_character_ else row[[key]], "")
    if (!identical(extract("candidate_id"), index$candidate) ||
        !identical(extract("status"), index$state)) stop("Prediction record index identity mismatch")
    if (linked_storage) {
      if (is.null(index$linked) || anyNA(index$linked) || any(!index$linked %in% c(0L, 1L)))
        stop("Invalid Prediction link marker")
      for (i in which(index$linked == 1L)) {
        candidate <- rows[[i]]$candidate_id
        if (is.null(candidate) || !is.list(rows[[i]]$biological_peptide_ids) ||
            length(rows[[i]]$biological_peptide_ids)) stop("Prediction link payload mismatch")
        if (resolve_links) {
          if (!identical(last_candidate, candidate)) {
            last_links <<- predictor_link_collect(db, candidate)
            last_candidate <<- candidate
          }
          rows[[i]]$biological_peptide_ids <- last_links
        } else rows[[i]]$biological_peptide_ids <- NULL
      }
    }
    rows
  }
  attr(decode, "linked_storage") <- linked_storage
  decode
}

predictor_store_pages <- function(db, field, visit, largest, resolve_links = TRUE) {
  decode <- predictor_store_decoder(db, largest, resolve_links)
  query <- paste("SELECT section, ordinal, candidate, state, page, offset",
    if (isTRUE(attr(decode, "linked_storage"))) ", linked" else "", "FROM records",
    "WHERE field = ? AND (section, ordinal) > (?, ?) ORDER BY section, ordinal LIMIT 256")
  section <- -1L
  ordinal <- 0L
  count <- 0
  repeat {
    index <- DBI::dbGetQuery(db, query, params = list(field, section, ordinal))
    n <- nrow(index)
    if (!n) break
    visit(decode(index))
    section <- index$section[[n]]
    ordinal <- index$ordinal[[n]]
    count <- count + n
  }
  count
}

predictor_store_lookup <- function(db, field, candidate, decode, shared = FALSE) {
  member <- if (shared) "(candidate = ? OR candidate IS NULL)" else "candidate = ?"
  decode(DBI::dbGetQuery(db, paste("SELECT candidate, state, page, offset",
    if (isTRUE(attr(decode, "linked_storage"))) ", linked" else "", "FROM records",
    "WHERE field = ? AND", member, "ORDER BY section, ordinal"), params = list(field, candidate)))
}

prediction_visit <- function(run, field, visit, resolve_links = TRUE) {
  if (!inherits(run, "neo_prediction_store")) {
    if (length(run[[field]])) visit(run[[field]])
    return(invisible(NULL))
  }
  if (!field %in% names(run$store$counts)) return(invisible(NULL))
  db <- predictor_store_db(run$store$path)
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  if (predictor_store_pages(db, field, visit, run$store$max_page_bytes, resolve_links) != run$store$counts[[field]])
    stop("Prediction record count mismatch: ", field)
  invisible(NULL)
}

prediction_count <- function(run, field) {
  if (inherits(run, "neo_prediction_store") && field %in% names(run$store$counts))
    run$store$counts[[field]] else length(run[[field]])
}

prediction_has <- function(run, field) {
  if (inherits(run, "neo_prediction_store")) field %in% names(run$store$counts)
  else !is.null(run[[field]])
}

prediction_subset <- function(run, field, candidate) {
  if (!inherits(run, "neo_prediction_store"))
    return(Filter(function(row) identical(row$candidate_id, candidate), run[[field]]))
  db <- predictor_store_db(run$store$path)
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  predictor_store_lookup(db, field, candidate, predictor_store_decoder(db, run$store$max_page_bytes))
}

prediction_collect <- function(run, field, transform = identity, prototype = list()) {
  if (!prediction_has(run, field)) return(NULL)
  out <- rep(prototype, length.out = prediction_count(run, field))
  offset <- 0
  prediction_visit(run, field, function(rows) {
    out[offset + seq_along(rows)] <<- transform(rows)
    offset <<- offset + length(rows)
  })
  out
}

prediction_materialize <- function(run) {
  if (!inherits(run, "neo_prediction_store")) return(run)
  meta <- unclass(run)
  meta$store <- NULL
  exported <- names(run$store$counts)
  for (field in exported) meta[[field]] <- prediction_collect(run, field, prototype = list(NULL))
  if ("physical_batch_limit" %in% names(meta)) {
    first <- setdiff(names(meta), c(exported, "physical_batch_limit"))
    meta <- meta[c(first, intersect(exported, predictor_store_fields()[1:3]),
      "physical_batch_limit", intersect(exported, "snv_pairs"))]
  }
  meta
}

predictor_store_open <- function(result, target) {
  if (!inherits(result, "neo_prediction_store")) return(result)
  index <- result$store
  allowed <- predictor_store_fields()
  counts <- index$counts
  natural <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x))
  if (!is.character(index$version) || length(index$version) != 1L || is.na(index$version) ||
      !index$version %in% c("neo_prediction_sqlite_v1", "neo_prediction_sqlite_v2") ||
      !identical(names(counts), allowed[seq_along(counts)]) || length(counts) < 3L ||
      !natural(counts) || length(index$max_page_bytes) != 1L ||
      !natural(index$max_page_bytes) || length(index$sha256) != 1L ||
      !grepl("^[0-9a-f]{64}$", index$sha256)) stop("Invalid prediction store inventory")
  if (identical(index$version, "neo_prediction_sqlite_v2") &&
      (length(index$link_sets) != 1L || !natural(index$link_sets) ||
       length(index$links) != 1L || !natural(index$links))) stop("Invalid prediction link inventory")
  path <- file.path(target, predictor_store_file())
  if (!file.exists(path) || !identical(digest::digest(file = path, algo = "sha256", serialize = FALSE),
      index$sha256)) stop("Prediction record store integrity failure")
  result$store$path <- path
  result
}

predictor_store_normalize <- function(prepared, read_batch, raw_refs, result, temp, progress) {
  path <- file.path(temp, predictor_store_file())
  # A resumable native batch receipt covers its raw files. Rebuild derived
  # rows from verified raw output after interruption.
  if (file.exists(path) && unlink(path) != 0L) stop("Cannot replace incomplete prediction record store")
  db <- predictor_store_db(path, write = TRUE)
  on.exit(if (DBI::dbIsValid(db)) DBI::dbDisconnect(db), add = TRUE)
  writer <- predictor_store_writer(db, wgs_memory_budget())
  progress("prediction_normalize", {
    predictor_normalize(prepared, read_batch, result$run_id, raw_refs, result$model_version,
      raw_paths = TRUE, put = writer$put)
    writer$index()
  })
  fields <- predictor_store_fields()[1:3]
  if (!is.null(prepared$snv_pairs)) {
    decode <- predictor_store_decoder(db, writer$largest(), resolve_links = FALSE)
    progress("prediction_pair_evidence", snv_pair_evidence(prepared$snv_pairs, result,
      get = function(field, candidate) predictor_store_lookup(db, field, candidate, decode), put = writer$put))
    writer$flush()
    DBI::dbExecute(db, paste("DELETE FROM records WHERE field <> 'snv_pairs'",
      "AND candidate GLOB 'snv-wt:*'"))
    DBI::dbExecute(db, "DELETE FROM evidence_links WHERE candidate GLOB 'snv-wt:*'")
    DBI::dbExecute(db, "DELETE FROM link_sets WHERE candidate GLOB 'snv-wt:*'")
    result$candidate_ids <- Filter(function(id) !startsWith(id, "snv-wt:"), result$candidate_ids)
    fields <- predictor_store_fields()
  }
  counts <- stats::setNames(rep(0, length(fields)), fields)
  sizes <- DBI::dbGetQuery(db, "SELECT field, count(*) AS n FROM records GROUP BY field")
  counts[sizes$field] <- as.numeric(sizes$n)
  if (!identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok"))
    stop("Invalid prediction record store")
  links <- DBI::dbGetQuery(db, paste("SELECT (SELECT COUNT(*) FROM link_sets) AS sets,",
    "(SELECT COUNT(*) FROM evidence_links) AS links"))
  predictor_link_validate(db, links$sets[[1L]], links$links[[1L]])
  DBI::dbDisconnect(db)
  result$store <- list(version = "neo_prediction_sqlite_v2", counts = counts,
    max_page_bytes = writer$largest(), link_sets = as.double(links$sets[[1L]]),
    links = as.double(links$links[[1L]]),
    sha256 = digest::digest(file = path, algo = "sha256", serialize = FALSE))
  structure(result, class = "neo_prediction_store")
}

prediction_presence <- function(run, field, candidates, status) {
  if (!length(candidates)) return(logical())
  if (!inherits(run, "neo_prediction_store")) {
    ids <- vapply(run[[field]], function(row) {
      if (identical(row$status, status) && !is.null(row$candidate_id)) row$candidate_id else ""
    }, "")
    return(candidates %in% ids)
  }
  db <- predictor_store_db(run$store$path)
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  found <- rep(FALSE, length(candidates))
  for (first in seq.int(1L, length(found), by = 256L)) {
    index <- seq.int(first, min(first + 255L, length(found)))
    ids <- candidates[index]
    marks <- paste(rep("?", length(ids)), collapse = ",")
    rows <- DBI::dbGetQuery(db, paste0("SELECT DISTINCT candidate FROM records WHERE field = ?",
      " AND state = ? AND candidate IN (", marks, ")"), params = c(list(field, status), as.list(ids)))
    found[index] <- ids %in% rows$candidate
  }
  found
}

prediction_columns <- function(run, field, columns) {
  size <- prediction_count(run, field)
  data <- stats::setNames(lapply(columns, function(column) character(size)), columns)
  offset <- 0
  prediction_visit(run, field, function(rows) {
    idx <- offset + seq_along(rows)
    for (column in columns) data[[column]][idx] <<- vapply(rows, function(row)
      if (is.null(row[[column]])) "" else row[[column]], "")
    offset <<- offset + length(rows)
  }, resolve_links = "biological_peptide_ids" %in% columns)
  data
}
