# Private normalized links for indexed Prediction records. Link order is part
# of the legacy record. Non-standard lists remain inline, unchanged.
predictor_link_store_init <- function(db) {
  DBI::dbExecute(db, "CREATE TABLE link_sets (candidate TEXT PRIMARY KEY, n INTEGER NOT NULL) WITHOUT ROWID")
  DBI::dbExecute(db, paste("CREATE TABLE evidence_links (candidate TEXT NOT NULL, ordinal INTEGER NOT NULL,",
    "origin TEXT NOT NULL, PRIMARY KEY (candidate, ordinal)) WITHOUT ROWID"))
  invisible(NULL)
}

predictor_link_slice <- function(values, first, last) {
  part <- values[seq.int(first, last)]
  valid <- vapply(part, function(x) is.character(x) && length(x) == 1L && !is.na(x) &&
    grepl("^[ -~]+$", x), TRUE)
  if (!all(valid)) return(NULL)
  unlist(part, use.names = FALSE)
}

predictor_link_intern <- function(db, candidate, values) {
  if (!is.character(candidate) || length(candidate) != 1L || is.na(candidate) || !nzchar(candidate) ||
      !is.list(values) || !is.null(names(values)) || length(values) <= 256L) return(FALSE)
  n <- length(values)
  for (first in seq.int(1L, n, by = 256L))
    if (is.null(predictor_link_slice(values, first, min(first + 255L, n)))) return(FALSE)
  current <- DBI::dbGetQuery(db, "SELECT n FROM link_sets WHERE candidate = ?", params = list(candidate))
  if (nrow(current)) {
    if (current$n[[1L]] != n) return(FALSE)
    for (first in seq.int(1L, n, by = 256L)) {
      last <- min(first + 255L, n)
      page <- DBI::dbGetQuery(db, paste("SELECT ordinal, origin FROM evidence_links",
        "WHERE candidate = ? AND ordinal BETWEEN ? AND ? ORDER BY ordinal"),
        params = list(candidate, first, last))
      if (nrow(page) != last - first + 1L || any(page$ordinal != seq.int(first, last)) ||
          !identical(page$origin, predictor_link_slice(values, first, last))) return(FALSE)
    }
    return(TRUE)
  }
  DBI::dbWithTransaction(db, {
    DBI::dbExecute(db, "INSERT INTO link_sets (candidate, n) VALUES (?, ?)", params = list(candidate, n))
    statement <- DBI::dbSendStatement(db,
      "INSERT INTO evidence_links (candidate, ordinal, origin) VALUES (?, ?, ?)")
    tryCatch({
      for (first in seq.int(1L, n, by = 256L)) {
        last <- min(first + 255L, n)
        DBI::dbBind(statement, list(rep(candidate, last - first + 1L), seq.int(first, last),
          predictor_link_slice(values, first, last)))
      }
    }, finally = DBI::dbClearResult(statement))
  })
  TRUE
}

# The producer must supply the complete, sorted Candidate/Origin relation.
# No link array is assembled in R. A failed producer leaves no partial set.
predictor_link_intern_pages <- function(db, candidate, expected, visit) {
  if (!is.character(candidate) || length(candidate) != 1L || is.na(candidate) || !nzchar(candidate) ||
      !is.numeric(expected) || length(expected) != 1L || !is.finite(expected) ||
      expected < 0 || expected != floor(expected) || !is.function(visit))
    stop("Invalid Prediction link source")
  current <- DBI::dbGetQuery(db, "SELECT n FROM link_sets WHERE candidate = ?", params = list(candidate))
  exists <- nrow(current) == 1L
  if (exists && current$n[[1L]] != expected) stop("Prediction link source count mismatch")
  DBI::dbWithTransaction(db, {
    if (!exists) DBI::dbExecute(db, "INSERT INTO link_sets (candidate, n) VALUES (?, ?)",
      params = list(candidate, expected))
    statement <- if (!exists) DBI::dbSendStatement(db,
      "INSERT INTO evidence_links (candidate, ordinal, origin) VALUES (?, ?, ?)") else NULL
    count <- 0
    previous <- NULL
    tryCatch({
      visit(function(ids) {
        if (!is.character(ids) || anyNA(ids) || length(ids) > 256L ||
            any(!grepl("^[ -~]+$", ids)) || anyDuplicated(ids) ||
            !identical(ids, sort(ids, method = "radix"))) stop("Invalid Prediction link page")
        if (!length(ids)) return(invisible(NULL))
        boundary <- c(previous, ids[[1L]])
        if (anyDuplicated(boundary) || !identical(boundary, sort(boundary, method = "radix")))
          stop("Prediction link pages are not strictly ordered")
        ordinals <- count + seq_along(ids)
        if (tail(ordinals, 1L) > expected) stop("Prediction link source count mismatch")
        if (exists) {
          page <- DBI::dbGetQuery(db, paste("SELECT ordinal, origin FROM evidence_links",
            "WHERE candidate = ? AND ordinal BETWEEN ? AND ? ORDER BY ordinal"),
            params = list(candidate, ordinals[[1L]], tail(ordinals, 1L)))
          if (nrow(page) != length(ids) || any(page$ordinal != ordinals) ||
              !identical(page$origin, ids)) stop("Prediction link source content mismatch")
        } else DBI::dbBind(statement, list(rep(candidate, length(ids)), ordinals, ids))
        count <<- count + length(ids)
        previous <<- ids[[length(ids)]]
        invisible(NULL)
      })
      if (count != expected) stop("Prediction link source count mismatch")
    }, finally = if (!is.null(statement)) DBI::dbClearResult(statement))
  })
  TRUE
}

predictor_link_visit <- function(db, candidate, visit) {
  if (!is.function(visit)) stop("Prediction link visitor must be a function")
  info <- DBI::dbGetQuery(db, "SELECT n FROM link_sets WHERE candidate = ?", params = list(candidate))
  if (nrow(info) != 1L) stop("Prediction link set is missing")
  expected <- info$n[[1L]]
  count <- 0
  repeat {
    page <- DBI::dbGetQuery(db, paste("SELECT ordinal, origin FROM evidence_links",
      "WHERE candidate = ? AND ordinal > ? ORDER BY ordinal LIMIT 256"),
      params = list(candidate, count))
    if (!nrow(page)) break
    if (any(page$ordinal != count + seq_len(nrow(page))) || anyNA(page$origin))
      stop("Prediction link order or value mismatch")
    visit(page$origin)
    count <- count + nrow(page)
  }
  if (count != expected) stop("Prediction link count mismatch")
  invisible(count)
}

predictor_link_collect <- function(db, candidate) {
  info <- DBI::dbGetQuery(db, "SELECT n FROM link_sets WHERE candidate = ?", params = list(candidate))
  if (nrow(info) != 1L) stop("Prediction link set is missing")
  out <- vector("list", info$n[[1L]])
  offset <- 0
  predictor_link_visit(db, candidate, function(ids) {
    out[offset + seq_along(ids)] <<- as.list(ids)
    offset <<- offset + length(ids)
  })
  out
}

predictor_link_validate <- function(db, expected_sets, expected_links) {
  if (!DBI::dbExistsTable(db, "link_sets") || !DBI::dbExistsTable(db, "evidence_links") ||
      !"linked" %in% DBI::dbListFields(db, "records")) stop("Prediction link inventory missing")
  # The evidence_links primary key orders each Candidate's ordinals. Scan
  # that relation once and reuse its grouped counts and bounds instead of
  # issuing separate COUNT/MIN/MAX subqueries for every Candidate.
  totals <- DBI::dbGetQuery(db, paste(
    "WITH link_summary AS (SELECT candidate, COUNT(*) AS n, MIN(ordinal) AS lo,",
    "MAX(ordinal) AS hi, SUM(CASE WHEN origin = '' OR origin GLOB '*[^ -~]*'",
      "THEN 1 ELSE 0 END) AS bad_values FROM evidence_links GROUP BY candidate) SELECT",
    "(SELECT COUNT(*) FROM link_sets) AS sets,",
    "(SELECT COALESCE(SUM(n),0) FROM link_summary) AS links,",
    "(SELECT COALESCE(SUM(l.n),0) FROM link_summary l LEFT JOIN link_sets s",
      "ON s.candidate = l.candidate WHERE s.candidate IS NULL) AS orphan_links,",
    "(SELECT COALESCE(SUM(bad_values),0) FROM link_summary) AS bad_values,",
    "(SELECT COUNT(*) FROM records r LEFT JOIN link_sets s ON s.candidate = r.candidate",
      "WHERE r.linked NOT IN (0,1) OR (r.linked = 1 AND",
      "(r.field != 'evidence' OR r.candidate IS NULL OR s.candidate IS NULL))) AS bad_records,",
    "(SELECT COUNT(*) FROM link_sets s LEFT JOIN link_summary l ON l.candidate = s.candidate",
      "WHERE s.n < 0 OR s.n != COALESCE(l.n,0) OR",
      "(s.n > 0 AND (1 != l.lo OR s.n != l.hi)) OR",
      "NOT EXISTS (SELECT 1 FROM records r WHERE r.candidate = s.candidate AND r.linked = 1)) AS bad_sets"))
  if (totals$sets[[1L]] != expected_sets || totals$links[[1L]] != expected_links ||
      totals$orphan_links[[1L]] || totals$bad_values[[1L]] || totals$bad_records[[1L]])
    stop("Prediction link inventory mismatch")
  if (totals$bad_sets[[1L]]) stop("Prediction link set mismatch")
  invisible(TRUE)
}
