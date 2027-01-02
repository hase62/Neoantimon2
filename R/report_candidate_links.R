# The SQLite table stores only ordinal pairs. The two small dictionaries
# preserve public IDs and the report's radix order independently of SQLite
# text collation.
report_candidate_link_store <- function(candidates, origins, directory, format) {
  samples <- vapply(candidates, function(row) report_scalar(row$sample_id), "")
  candidate_ids <- vapply(candidates, `[[`, "", "candidate_id", USE.NAMES = FALSE)
  ordered <- order(samples, candidate_ids, method = "radix", na.last = TRUE)
  candidate_ids <- candidate_ids[ordered]
  samples <- samples[ordered]
  origin_ids <- vapply(origins, `[[`, "", "origin_id", USE.NAMES = FALSE)
  origin_order <- order(origin_ids, method = "radix")
  origin_samples <- unname(lapply(origins[origin_order], `[[`, "sample_id"))
  origin_peptides <- unname(lapply(origins[origin_order], `[[`, "peptide_sequence"))
  origin_ids <- origin_ids[origin_order]
  origin_index <- external_value_index(origin_ids, as.list(seq_along(origin_ids)))

  path <- tempfile(".report-candidate-links-", tmpdir = directory, fileext = ".sqlite")
  db <- DBI::dbConnect(RSQLite::SQLite(), path)
  close <- function() {
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    unlink(c(path, paste0(path, "-journal")))
  }
  ready <- FALSE
  on.exit(if (!ready) close())
  DBI::dbExecute(db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbExecute(db, paste("CREATE TABLE edges (candidate INTEGER NOT NULL, origin INTEGER NOT NULL,",
    "PRIMARY KEY (candidate, origin)) WITHOUT ROWID"))
  size <- min(16384L, wgs_memory_budget()$record_batch)
  pending_candidate <- pending_origin <- integer(size)
  used <- 0L
  count <- 0
  flush <- function() {
    if (!used) return(invisible(NULL))
    active <- seq_len(used)
    DBI::dbAppendTable(db, "edges",
      data.frame(candidate = pending_candidate[active], origin = pending_origin[active]))
    count <<- count + used
    used <<- 0L
  }
  started <- proc.time()
  progress <- getOption("Neoantimon2.report_progress")
  DBI::dbWithTransaction(db, {
    for (i in seq_along(ordered)) {
      candidate <- candidates[[ordered[[i]]]]
      ids <- report_chars(candidate$origin_ids)
      if (length(ids) != length(candidate$origin_ids)) stop("Candidate/Origin linkage mismatch")
      # Validate sample and peptide identity before committing any relation.
      for (start in seq_len(ceiling(length(ids) / size))) {
        first <- (start - 1L) * size + 1L
        page <- ids[seq.int(first, min(first + size - 1L, length(ids)))]
        ordinal <- unlist(mget(page, origin_index, ifnotfound = list(NA_integer_), inherits = FALSE),
          use.names = FALSE)
        if (anyNA(ordinal)) stop("Unresolved candidate/Origin linkage")
        if (!identical(origin_samples[ordinal], rep(list(candidate$sample_id), length(ordinal))) ||
            !identical(origin_peptides[ordinal], rep(list(candidate$peptide_sequence), length(ordinal))))
          stop("Candidate/Origin sample or peptide identity mismatch")
        at <- 1L
        while (at <= length(ordinal)) {
          take <- min(size - used, length(ordinal) - at + 1L)
          target <- used + seq_len(take)
          pending_candidate[target] <- i
          pending_origin[target] <- ordinal[seq.int(at, length.out = take)]
          used <- used + take
          at <- at + take
          if (used == size) flush()
        }
      }
      if (i %% 16384L == 0L)
        run_progress(progress, "report_candidate_origin_index", "UPDATE", started,
          list(candidates = i, links = count + used))
    }
    flush()
    DBI::dbExecute(db, "CREATE INDEX edges_by_origin ON edges (origin, candidate)")
  })
  origin_samples <- origin_peptides <- NULL

  lookup <- function(ids) {
    if (!length(ids)) return(list())
    keys <- unique(ids)
    ordinals <- mget(keys, origin_index, ifnotfound = list(NA_integer_), inherits = FALSE)
    values <- vector("list", length(keys))
    for (first in seq.int(1L, length(keys), by = 256L)) {
      at <- seq.int(first, min(first + 255L, length(keys)))
      marks <- paste(rep("?", length(at)), collapse = ",")
      page <- DBI::dbGetQuery(db, paste0("SELECT origin, candidate FROM edges WHERE origin IN (",
        marks, ") ORDER BY origin, candidate"), params = unname(ordinals[at]))
      groups <- split(candidate_ids[page$candidate], page$origin)
      values[at] <- unname(groups[as.character(unlist(ordinals[at]))])
    }
    values[match(ids, keys)]
  }
  write <- function() {
    query <- DBI::dbSendQuery(db, "SELECT candidate, origin FROM edges ORDER BY candidate, origin")
    on.exit(DBI::dbClearResult(query), add = TRUE)
    kinds <- c(candidate_id = "character", origin_id = "character", sample_id = "character")
    rows <- if (count <= .Machine$integer.max) as.integer(count) else count
    report_write_batches(rows, kinds, function(indices) {
      if (!length(indices)) return(stats::setNames(rep(list(character()), length(kinds)), names(kinds)))
      page <- DBI::dbFetch(query, n = length(indices))
      if (nrow(page) != length(indices)) stop("Incomplete Candidate/Origin link replay")
      list(candidate_id = candidate_ids[page$candidate], origin_id = origin_ids[page$origin],
        sample_id = unname(samples[page$candidate]))
    }, report_table_path(directory, "candidate_origin_links", format), format)
  }
  ready <- TRUE
  list(lookup = lookup, write = write, close = close)
}
