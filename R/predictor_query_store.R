# The prepared inventory is scratch data. Candidates and provider statuses
# retain their R types, but the allele/peptide join and sorted query order are
# handled in SQLite before any external process is started.
predictor_query_indexed <- function(indexed_source) {
  mode <- Sys.getenv("NEO_PREDICTION_QUERY_STORAGE", "auto")
  if (!mode %in% c("auto", "legacy", "sqlite")) stop("Invalid NEO_PREDICTION_QUERY_STORAGE")
  mode == "sqlite" || (mode == "auto" && indexed_source)
}

# The legacy Core/Source merge keeps the first Candidate's n_origins field
# even when its Origin relation grows. Carry the physical relation count in a
# private attribute rather than silently changing that public field.
predictor_candidate_link_count <- function(candidate) {
  count <- attr(candidate, "neo_link_count", exact = TRUE)
  if (is.null(count)) candidate$n_origins else count
}

predictor_prepare_disk <- function(candidates, provider, task, capability, path, tick = NULL,
                                   candidate_links = NULL) {
  if (!task %in% peptide_prediction_tasks()) stop("Unknown biological prediction task")
  if (!is.null(candidate_links) && !is.function(candidate_links)) stop("Invalid Candidate link visitor")
  if (file.exists(path)) stop("Predictor query inventory already exists")
  db <- predictor_store_db(path, write = TRUE)
  on.exit(DBI::dbDisconnect(db))
  DBI::dbExecute(db, paste("CREATE TABLE candidates (id TEXT PRIMARY KEY, pair TEXT,",
    "allele TEXT, peptide TEXT NOT NULL, identity BLOB NOT NULL, payload BLOB NOT NULL, status BLOB,",
    "linked INTEGER NOT NULL, link_count INTEGER) WITHOUT ROWID"))
  predictor_link_store_init(db)
  identity_keys <- c("candidate_id", "sample_peptide_id", "ligand_sequence", "mhc_key",
    "analysis_context", "sample_id")
  payload_keys <- c(identity_keys, "origin_ids", "species", "hla_class", "hla_allele", "hla_alpha", "hla_beta",
    if (!is.null(candidate_links)) "n_origins")
  allowed <- strsplit(capability$alphabet, "", fixed = TRUE)[[1L]]
  budget <- wgs_memory_budget()
  batch <- min(256L, budget$record_batch)
  byte_limit <- budget$byte_batch / 4
  buffer <- vector("list", batch)
  used <- 0L
  count <- bytes <- maximum <- payload_max <- rejected <- pages <- linked_count <- 0
  flush <- function() {
    if (!used) return(invisible(NULL))
    records <- buffer[seq_len(used)]
    fields <- function(key) vapply(records, `[[`, "", key)
    blobs <- function(key) I(lapply(records, `[[`, key))
    rows <- data.frame(id = fields("id"), pair = fields("pair"), allele = fields("allele"),
      peptide = fields("peptide"), identity = blobs("identity"), payload = blobs("payload"),
      status = blobs("status"), linked = vapply(records, `[[`, 0L, "linked"),
      link_count = vapply(records, `[[`, 0, "link_count"))
    DBI::dbWithTransaction(db, DBI::dbAppendTable(db, "candidates", rows))
    maximum <<- max(maximum, bytes)
    pages <<- pages + 1
    buffer[seq_len(used)] <<- list(NULL)
    used <<- 0L
    bytes <<- 0
    invisible(NULL)
  }
  predictor_visit_candidate_input(candidates, function(rows) for (candidate in rows) {
    peptide_sequence_validate(candidate$ligand_sequence)
    state <- predictor_candidate_status(candidate, capability, provider, task, allowed)
    id <- candidate$candidate_id
    if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id))
      stop("Candidates must have unique canonical IDs")
    linked <- isTRUE(attr(candidate, "neo_linked_origins"))
    if (linked && is.null(candidate_links)) stop("Linked Candidate requires an Origin link visitor")
    if (linked) {
      if (!is.list(candidate$origin_ids) || length(candidate$origin_ids))
        stop("Linked Candidate must not contain an Origin array")
      predictor_link_intern_pages(db, id, predictor_candidate_link_count(candidate),
        function(accept) candidate_links(candidate, accept))
      linked_count <<- linked_count + 1
    }
    allele <- NA_character_
    pair <- NA_character_
    status <- raw()
    if (state$status == "ready") {
      allele <- state$external_allele
      pair <- predictor_pair_key(allele, candidate$ligand_sequence)
    } else {
      rejected <<- rejected + 1
      status <- serialize(c(list(candidate_id = id, peptide_id = candidate$sample_peptide_id,
        presenter = candidate$mhc_key, provider = provider, task = task), state), NULL)
    }
    identity <- serialize(candidate[identity_keys], NULL)
    payload <- serialize(candidate[intersect(payload_keys, names(candidate))], NULL)
    size <- length(identity) + length(payload) + length(status)
    if (used == batch || bytes + size > byte_limit) flush()
    used <<- used + 1L
    count <<- count + 1
    bytes <<- bytes + size
    payload_max <<- max(payload_max, size)
    buffer[[used]] <<- list(id = id, pair = pair, allele = allele, peptide = candidate$ligand_sequence,
      identity = identity, payload = payload, status = status, linked = as.integer(linked),
      link_count = if (linked) as.double(predictor_candidate_link_count(candidate)) else NA_real_)
    if (!is.null(tick) && count %% 128L == 0L) tick(count, list(candidates = count, rejected = rejected))
  })
  flush()
  DBI::dbExecute(db, "CREATE INDEX candidate_pairs ON candidates (pair, id) WHERE pair IS NOT NULL")
  DBI::dbExecute(db, "CREATE INDEX candidate_status ON candidates (id) WHERE pair IS NULL")
  DBI::dbExecute(db, paste("CREATE TABLE queries (allele TEXT NOT NULL, ordinal INTEGER NOT NULL,",
    "pair TEXT NOT NULL UNIQUE, peptide TEXT NOT NULL, PRIMARY KEY (allele, ordinal)) WITHOUT ROWID"))
  DBI::dbExecute(db, paste("INSERT INTO queries SELECT allele,",
    "row_number() OVER (PARTITION BY allele ORDER BY pair), pair, peptide FROM candidates",
    "WHERE id IN (SELECT min(id) FROM candidates WHERE pair IS NOT NULL GROUP BY pair)"))
  totals <- DBI::dbGetQuery(db, "SELECT allele, count(*) AS n FROM queries GROUP BY allele")
  alleles <- sort(totals$allele)
  counts <- stats::setNames(as.numeric(totals$n[match(alleles, totals$allele)]), alleles)
  if (!identical(DBI::dbGetQuery(db, "PRAGMA quick_check")[[1L]], "ok"))
    stop("Invalid predictor query inventory")
  plan <- list(path = path, candidates = count, queries = sum(counts), statuses = rejected,
    pages = pages, linked_candidates = linked_count, max_buffer_bytes = maximum, page_rows = max(1L, min(batch,
      floor(byte_limit / max(1, payload_max)))))
  batches <- lapply(counts, function(n) list(first = 1L, count = n))
  list(provider = provider, task = task, capability = capability, query_store = plan, batches = batches)
}

predictor_visit_candidate_input <- function(input, visit) {
  if (is.function(input)) return(input(visit))
  for (start in seq_len(ceiling(length(input) / 256L))) {
    first <- (start - 1L) * 256L + 1L
    visit(input[seq.int(first, min(first + 255L, length(input)))])
  }
  invisible(NULL)
}

predictor_candidate_canonical <- function(prepared, project) {
  if (is.null(prepared$query_store)) return(canonical_projection(prepared$candidates, project))
  canonical_array_stream(function(visit) {
    store <- prepared$query_store
    db <- predictor_store_db(store$path)
    on.exit(DBI::dbDisconnect(db))
    count <- peptide_store_rows(db, "candidates", "id", function(page) {
      for (record in peptide_store_decode(page$identity)) visit(project(record))
      FALSE
    }, store$page_rows, "id, identity")
    if (count != store$candidates) stop("Predictor query inventory count mismatch")
  })
}

predictor_candidate_ids <- function(prepared) {
  if (is.null(prepared$query_store))
    return(as.list(vapply(prepared$candidates, `[[`, "", "candidate_id")))
  db <- predictor_store_db(prepared$query_store$path)
  on.exit(DBI::dbDisconnect(db))
  as.list(DBI::dbGetQuery(db, "SELECT id FROM candidates ORDER BY id")$id)
}

predictor_visit_query_batch <- function(prepared, batch, db, visit, missing = FALSE) {
  range <- prepared$batches[[batch]]
  clause <- paste("allele = ? AND ordinal BETWEEN ? AND ?",
    if (missing) "AND pair NOT IN (SELECT pair FROM seen)")
  count <- peptide_store_rows(db, "queries", "ordinal", function(page) {
    visit(page)
    FALSE
  }, 4096L, "ordinal, pair, peptide", clause,
  list(predictor_batch_allele(prepared, batch), range$first, range$first + range$count - 1))
  if (!missing && count != range$count) stop("Predictor query batch count mismatch")
  invisible(count)
}

predictor_write_input <- function(prepared, batch, path) {
  if (is.null(prepared$query_store))
    return(writeLines(predictor_input(prepared, batch), path, useBytes = TRUE))
  db <- predictor_store_db(prepared$query_store$path)
  on.exit(DBI::dbDisconnect(db))
  connection <- file(path, "wt")
  on.exit(close(connection), add = TRUE)
  csv <- prepared$provider == "mhcflurry"
  if (csv) writeLines("allele,peptide", connection, useBytes = TRUE)
  allele <- predictor_batch_allele(prepared, batch)
  predictor_visit_query_batch(prepared, batch, db, function(page)
    writeLines(if (csv) paste(allele, page$peptide, sep = ",") else page$peptide,
      connection, useBytes = TRUE))
}

predictor_normalization_reader <- function(prepared, db = NULL) {
  if (is.null(db)) {
    reverse <- list2env(prepared$reverse_map, hash = TRUE, parent = emptyenv())
    seen <- new.env(hash = TRUE, parent = emptyenv())
    last_batch <- NULL
    membership <- NULL
    return(list(
      statuses = function(visit) for (row in prepared$statuses) visit(row),
      candidates = function(pair, visit) for (record in reverse[[pair]]) visit(record),
      state = function(pair, batch, allele) {
        found <- !is.null(reverse[[pair]]) && startsWith(pair, predictor_pair_key(allele, ""))
        if (found && !identical(allele, batch)) {
          if (!identical(last_batch, batch)) {
            keys <- vapply(prepared$batches[[batch]], `[[`, "", "pair_key")
            membership <<- external_value_index(keys, rep(list(TRUE), length(keys)))
            last_batch <<- batch
          }
          found <- isTRUE(membership[[pair]])
        }
        list(member = found, seen = isTRUE(seen[[pair]]))
      },
      mark = function(pair) seen[[pair]] <- TRUE,
      queries = function(batch, visit, missing)
        for (q in prepared$batches[[batch]])
          if (!missing || !isTRUE(seen[[q$pair_key]])) visit(q$pair_key)))
  }
  DBI::dbExecute(db, "CREATE TEMP TABLE seen (pair TEXT PRIMARY KEY) WITHOUT ROWID")
  previous <- list()
  recent <- new.env(hash = TRUE, parent = emptyenv())
  pending <- character()
  candidate_pages <- list()
  budget <- wgs_memory_budget()
  decode_candidates <- function(page) {
    rows <- peptide_store_decode(page$payload)
    if (anyNA(page$linked) || any(!page$linked %in% c(0L, 1L))) stop("Invalid query Candidate link marker")
    for (i in which(page$linked == 1L)) {
      attr(rows[[i]], "neo_linked_origins") <- TRUE
      attr(rows[[i]], "neo_link_count") <- page$link_count[[i]]
    }
    rows
  }
  substitutions <- function(keys) paste(rep("?", length(keys)), collapse = ",")
  flush <- function() {
    if (length(pending))
      DBI::dbExecute(db, "INSERT INTO seen VALUES (?)", params = list(pending))
    recent <<- new.env(hash = TRUE, parent = emptyenv())
    pending <<- character()
  }
  prefetch <- function(keys, batch, allele) {
    flush()
    keys <- unique(keys)
    matches <- DBI::dbGetQuery(db, paste0("SELECT pair, allele, ordinal, ",
      "pair IN (SELECT pair FROM seen) AS seen FROM queries WHERE pair IN (",
      substitutions(keys), ")"), params = as.list(keys))
    range <- prepared$batches[[batch]]
    member <- matches$allele == allele &
      matches$ordinal >= range$first & matches$ordinal < range$first + range$count
    previous <<- external_value_index(matches$pair, lapply(seq_len(nrow(matches)), function(i)
      list(member = member[[i]], seen = matches$seen[[i]] == 1L)))
    eligible <- matches$pair[member & matches$seen == 0L]
    candidate_pages <<- list()
    if (!length(eligible)) return(invisible(NULL))
    # Bound the read-ahead by the actual serialized sizes and row counts.
    # A single heavily shared query falls back to ordered Candidate pages.
    sizes <- DBI::dbGetQuery(db, paste0("SELECT pair, count(*) AS n, sum(length(payload)) AS bytes ",
      "FROM candidates WHERE pair IN (", substitutions(eligible), ") GROUP BY pair"),
      params = as.list(eligible))
    bytes <- budget$byte_batch / 4
    sizes <- sizes[sizes$n <= 1024L & sizes$bytes <= bytes, , drop = FALSE]
    small <- sizes$pair[cumsum(sizes$n) <= 1024L & cumsum(sizes$bytes) <= bytes]
    if (length(small)) {
      rows <- DBI::dbGetQuery(db, paste0("SELECT pair, payload, linked, link_count FROM candidates WHERE pair IN (",
        substitutions(small), ") ORDER BY pair, id"), params = as.list(small))
      candidate_pages <<- split(decode_candidates(rows), rows$pair)
    }
    invisible(NULL)
  }
  list(
    prefetch = prefetch,
    statuses = function(visit) {
      if (isTRUE(prepared$skip_initial_statuses)) return(invisible(NULL))
      peptide_store_rows(db, "candidates", "id", function(page) {
        for (record in peptide_store_decode(page$status)) visit(record)
        FALSE
      }, prepared$query_store$page_rows, "id, status", "pair IS NULL")
    },
    candidates = function(pair, visit) {
      page <- candidate_pages[[pair]]
      if (length(page)) {
        for (record in page) visit(record)
        return(invisible(NULL))
      }
      peptide_store_rows(db, "candidates", "id", function(page) {
        for (record in decode_candidates(page)) visit(record)
        FALSE
      }, prepared$query_store$page_rows, "id, payload, linked, link_count", "pair = ?", list(pair))
    },
    links = function(candidate, visit) predictor_link_visit(db, candidate, visit),
    state = function(pair, batch, allele) {
      state <- previous[[pair]]
      list(member = isTRUE(state$member), seen = isTRUE(state$seen) || isTRUE(recent[[pair]]))
    },
    mark = function(pair) {
      recent[[pair]] <- TRUE
      pending <<- c(pending, pair)
    },
    queries = function(batch, visit, missing) {
      flush()
      candidate_pages <<- list()
      predictor_visit_query_batch(prepared, batch, db, function(page)
        for (pair in page$pair) visit(pair), missing = missing)
    })

}

predictor_batch_candidate_count <- function(prepared, batch) {
  if (is.null(prepared$query_store))
    return(sum(vapply(prepared$batches[[batch]], function(q) length(q$candidate_ids), 0L)))
  db <- predictor_store_db(prepared$query_store$path)
  on.exit(DBI::dbDisconnect(db))
  range <- prepared$batches[[batch]]
  rows <- DBI::dbGetQuery(db, paste("SELECT count(*) AS n FROM queries q",
    "JOIN candidates c ON c.pair = q.pair WHERE q.allele = ? AND q.ordinal BETWEEN ? AND ?"),
    params = list(predictor_batch_allele(prepared, batch), range$first, range$first + range$count - 1))
  as.numeric(rows$n[[1L]])
}

predictor_plan_counts <- function(prepared) {
  store <- prepared$query_store
  if (!is.null(store)) store else list(candidates = length(prepared$candidates),
    queries = length(prepared$queries), statuses = length(prepared$statuses))
}

predictor_plan_measurement <- function(prepared) {
  store <- predictor_plan_counts(prepared)
  c(list(provider = prepared$provider, task = prepared$task, candidate_requests = store$candidates,
    unique_queries = store$queries, batches = length(prepared$batches),
    unsupported_or_unavailable = store$statuses, plan_object_bytes = as.numeric(utils::object.size(prepared))),
    if (!is.null(prepared$query_store)) list(storage = "sqlite", pages = store$pages,
      max_buffer_bytes = store$max_buffer_bytes, spool_bytes = file.size(store$path)))
}

predictor_merge_candidate_pages <- function(core, added) {
  force(core)
  if (!length(added)) return(core)
  # Extension records are already in memory. Keep their original first-seen
  # order and allow each replay of the Core stream to consume its own index.
  ids <- vapply(added, `[[`, "", "candidate_id")
  unique_ids <- unique(ids)
  groups <- split(seq_along(ids), factor(ids, levels = unique_ids))
  merge_one <- function(first, rest) {
    first$origin_ids <- as.list(sort(unique(unlist(c(list(first$origin_ids),
      lapply(added[rest], `[[`, "origin_ids")))), method = "radix"))
    first
  }
  function(visit) {
    index <- external_value_index(names(groups), groups)
    core(function(rows) {
      for (i in seq_along(rows)) {
        id <- rows[[i]]$candidate_id
        rest <- index[[id]]
        if (length(rest)) {
          rows[[i]] <- merge_one(rows[[i]], rest)
          rm(list = id, envir = index)
        }
      }
      visit(rows)
    })
    predictor_visit_candidate_input(unique_ids, function(keys) {
      remaining <- lapply(keys, function(id) {
        rest <- index[[id]]
        if (!length(rest)) return(NULL)
        first <- added[[rest[[1L]]]]
        if (length(rest) > 1L) merge_one(first, rest[-1L]) else first
      })
      visit(Filter(Negate(is.null), remaining))
    })
    invisible(NULL)
  }
}
