#!/usr/bin/env Rscript
# Count within-page linked-Origin reuse opportunities on an explicitly marked
# synthetic benchmark database. This read-only audit does not hydrate groups.
# Usage: Rscript profile_peptide_candidate_pages.R SYNTHETIC.sqlite [PAGE_SIZE]
args <- commandArgs(TRUE)
if (length(args) < 1L || length(args) > 2L) stop("Expected SYNTHETIC.sqlite [PAGE_SIZE]")
size <- if (length(args) == 2L) suppressWarnings(as.integer(args[[2L]])) else 256L
if (length(size) != 1L || is.na(size) || size < 1L || size > 4096L) stop("Invalid page size")
db <- DBI::dbConnect(RSQLite::SQLite(), normalizePath(args[[1L]], mustWork = TRUE),
  flags = RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(db), add = TRUE)
if (DBI::dbGetQuery(db, "PRAGMA application_id")[[1L]][[1L]] != 1313165129)
  stop("Refusing to inspect a database without the NEOI synthetic fixture marker")
query <- DBI::dbSendQuery(db, "SELECT payload FROM candidates ORDER BY id")
on.exit(DBI::dbClearResult(query), add = TRUE, after = FALSE)
pages <- candidates <- linked <- repeated <- 0
repeat {
  page <- DBI::dbFetch(query, n = size)
  if (!nrow(page)) break
  groups <- lapply(as.list(page$payload), function(blob)
    attr(unserialize(blob), "neo_peptide_link_group", exact = TRUE))
  groups <- Filter(Negate(is.null), groups)
  if (any(vapply(groups, function(x) !is.character(x) || length(x) != 1L || is.na(x), TRUE)))
    stop("Invalid linked Candidate group")
  groups <- unlist(groups, use.names = FALSE)
  pages <- pages + 1
  candidates <- candidates + nrow(page)
  linked <- linked + length(groups)
  repeated <- repeated + sum(duplicated(groups))
}
cat(jsonlite::toJSON(list(page_size = size, pages = pages, candidates = candidates,
  linked_candidates = linked, repeated_groups_within_page = repeated), auto_unbox = TRUE,
  pretty = TRUE), "\n")
