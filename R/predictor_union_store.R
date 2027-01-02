# Private, lifetime-scoped merge of Core and extension Candidate providers.
# The first Candidate record wins, while duplicate IDs receive the radix-sorted
# union of their Origin links, exactly as predictor_merge_candidate_pages().
predictor_candidate_union <- function(core, added, added_links, code, core_links = NULL) {
  if (!is.function(code) || (!is.null(added_links) && !is.function(added_links)) ||
      (!is.null(core_links) && !is.function(core_links)))
    stop("Invalid Candidate union provider")
  path <- tempfile("candidate-union-", fileext = ".sqlite")
  db <- predictor_store_db(path, write = TRUE)
  on.exit({
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    unlink(c(path, paste0(path, "-journal")))
  })
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbExecute(db, paste("CREATE TABLE candidates (id TEXT PRIMARY KEY, ordinal INTEGER NOT NULL UNIQUE,",
    "payload BLOB NOT NULL, linked INTEGER NOT NULL, occurrences INTEGER NOT NULL) WITHOUT ROWID"))
  DBI::dbExecute(db, paste("CREATE TABLE links (candidate TEXT NOT NULL, origin TEXT NOT NULL,",
    "PRIMARY KEY(candidate, origin)) WITHOUT ROWID"))
  ordinal <- 0
  add <- function(candidate, is_core) {
    id <- candidate$candidate_id
    if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id))
      stop("Invalid Candidate identity")
    linked <- isTRUE(attr(candidate, "neo_linked_origins"))
    prior <- DBI::dbGetQuery(db, "SELECT ordinal FROM candidates WHERE id = ?", params = list(id))
    if (nrow(prior) && is_core) stop("Duplicate Core Candidate identity")
    DBI::dbWithTransaction(db, {
      if (!nrow(prior)) {
        ordinal <<- ordinal + 1
        DBI::dbAppendTable(db, "candidates", data.frame(id = id, ordinal = ordinal,
          payload = I(list(serialize(candidate, NULL, version = 3L))),
          linked = as.integer(linked), occurrences = 1L))
      } else DBI::dbExecute(db, "UPDATE candidates SET occurrences = occurrences + 1 WHERE id = ?",
        params = list(id))
      stmt <- DBI::dbSendStatement(db, "INSERT OR IGNORE INTO links(candidate, origin) VALUES (?, ?)")
      seen <- 0
      previous <- NULL
      insert <- function(ids, ordered = FALSE) {
        if (!is.character(ids) || anyNA(ids) || any(!grepl("^[ -~]+$", ids)) || length(ids) > 256L)
          stop("Invalid Candidate Origin link page")
        if (!length(ids)) return(invisible(NULL))
        if (ordered && (anyDuplicated(ids) || !identical(ids, sort(ids, method = "radix")) ||
            (!is.null(previous) && !identical(c(previous, ids[[1L]]),
              sort(c(previous, ids[[1L]]), method = "radix"))) || identical(previous, ids[[1L]])))
          stop("Candidate Origin links are not strictly ordered")
        DBI::dbBind(stmt, list(rep(id, length(ids)), ids))
        seen <<- seen + length(ids)
        previous <<- ids[[length(ids)]]
        invisible(NULL)
      }
      tryCatch({
        if (linked) {
          visitor <- if (is_core) core_links else added_links
          if (is.null(visitor) || length(candidate$origin_ids))
            stop("Invalid linked Candidate")
          expected <- predictor_candidate_link_count(candidate)
          if (!is.numeric(expected) || length(expected) != 1L || !is.finite(expected) ||
              expected < 0 || expected != floor(expected)) stop("Invalid Candidate link count")
          visitor(candidate, function(ids) insert(ids, TRUE))
          if (seen != expected) stop("Candidate link count mismatch")
        } else {
          ids <- candidate$origin_ids
          if (!is.list(ids)) stop("Invalid Candidate Origin links")
          if (length(ids)) for (first in seq.int(1L, length(ids), by = 256L)) {
            slice <- ids[seq.int(first, min(first + 255L, length(ids)))]
            if (any(lengths(slice) != 1L)) stop("Invalid Candidate Origin links")
            insert(unlist(slice, use.names = FALSE))
          }
        }
      }, finally = DBI::dbClearResult(stmt))
    })
    invisible(NULL)
  }
  predictor_visit_candidate_input(core, function(rows) for (candidate in rows) add(candidate, TRUE))
  predictor_visit_candidate_input(added, function(rows) for (candidate in rows) add(candidate, FALSE))
  pages <- function(visit) {
    cursor <- 0
    repeat {
      page <- DBI::dbGetQuery(db, paste("SELECT id, ordinal, payload, linked, occurrences,",
        "(SELECT count(*) FROM links l WHERE l.candidate = c.id) AS link_count",
        "FROM candidates c WHERE ordinal > ? ORDER BY ordinal LIMIT 128"), params = list(cursor))
      if (!nrow(page)) break
      rows <- peptide_store_decode(page$payload)
      if (!identical(vapply(rows, `[[`, "", "candidate_id"), page$id)) stop("Candidate union identity mismatch")
      for (i in seq_along(rows)) if (page$linked[[i]] == 1L || page$occurrences[[i]] > 1L) {
        rows[[i]]$origin_ids <- list()
        attr(rows[[i]], "neo_linked_origins") <- TRUE
        attr(rows[[i]], "neo_link_count") <- page$link_count[[i]]
      }
      visit(rows)
      cursor <- page$ordinal[[nrow(page)]]
    }
    invisible(NULL)
  }
  links <- function(candidate, visit) {
    if (!is.function(visit) || !isTRUE(attr(candidate, "neo_linked_origins")))
      stop("Invalid Candidate union link visitor")
    id <- candidate$candidate_id
    registered <- DBI::dbGetQuery(db, paste("SELECT linked, occurrences,",
      "(SELECT count(*) FROM links l WHERE l.candidate = c.id) AS link_count",
      "FROM candidates c WHERE id = ?"), params = list(id))
    if (nrow(registered) != 1L ||
        !(registered$linked[[1L]] == 1L || registered$occurrences[[1L]] > 1L) ||
        registered$link_count[[1L]] != predictor_candidate_link_count(candidate))
      stop("Candidate union link identity mismatch")
    cursor <- NULL
    count <- 0
    repeat {
      rows <- DBI::dbGetQuery(db, paste("SELECT origin FROM links WHERE candidate = ?",
        if (!is.null(cursor)) "AND origin > ?" else "", "ORDER BY origin LIMIT 256"),
        params = c(list(id), if (!is.null(cursor)) list(cursor)))
      if (!nrow(rows)) break
      visit(rows$origin)
      count <- count + nrow(rows)
      cursor <- rows$origin[[nrow(rows)]]
    }
    if (count != predictor_candidate_link_count(candidate)) stop("Candidate union link count mismatch")
    invisible(NULL)
  }
  code(list(candidates = pages, candidate_links = links))
}
