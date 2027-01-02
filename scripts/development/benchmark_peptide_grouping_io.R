#!/usr/bin/env Rscript
# Independent synthetic component benchmark; never use a patient store.
# generate SEED_STORE NEW_STORE ROWS GROUPS
# scan STORE legacy|compact OUTPUT_HASH
# validate STORE legacy|compact
args <- commandArgs(TRUE)
if (!length(args)) stop("Expected generate, scan or validate")
library(Neoantimon2)
n <- asNamespace("Neoantimon2")
connect <- function(path, readonly = FALSE) DBI::dbConnect(RSQLite::SQLite(), path,
  flags = if (readonly) RSQLite::SQLITE_RO else RSQLite::SQLITE_RWC)
configure_cache <- function(db) {
  value <- suppressWarnings(as.integer(Sys.getenv("NEO_BENCH_SQLITE_CACHE_MIB", "32")))
  if (length(value) != 1L || is.na(value) || value < 8L || value > 256L)
    stop("NEO_BENCH_SQLITE_CACHE_MIB must be between 8 and 256")
  DBI::dbExecute(db, paste0("PRAGMA cache_size=-", value * 1024L))
  cat("sqlite_main_cache_mib", value, "\n")
}
read_io <- function() {
  if (!file.exists("/proc/self/io")) return(NULL)
  lines <- readLines("/proc/self/io", warn = FALSE)
  stats::setNames(as.numeric(sub("^[^:]+:[[:space:]]*", "", lines)), sub(":.*", "", lines))
}
show_io <- function(label, start, end) {
  if (is.null(start) || is.null(end)) return(invisible(NULL))
  for (key in c("rchar", "wchar", "syscr", "syscw", "read_bytes", "write_bytes"))
    if (key %in% names(start) && key %in% names(end))
      cat(label, key, unname(end[[key]] - start[[key]]), "\n")
}
if (args[[1L]] == "generate") {
  if (length(args) != 5L) stop("generate SEED_STORE NEW_STORE ROWS GROUPS")
  if (file.exists(args[[3L]])) stop("Refusing to replace an existing fixture")
  count <- as.integer(args[[4L]]); groups <- as.integer(args[[5L]])
  if (is.na(count) || count < 1L || is.na(groups) || groups < 2L) stop("Invalid fixture size")
  seed <- connect(args[[2L]], TRUE)
  seed_row <- DBI::dbGetQuery(seed, "SELECT origin,peptide FROM origins ORDER BY rowid LIMIT 1")
  seed_blob <- seed_row$origin[[1L]]
  peptide_setting <- Sys.getenv("NEO_BENCH_INCLUDE_PEPTIDE", "1")
  if (!peptide_setting %in% c("0", "1")) stop("NEO_BENCH_INCLUDE_PEPTIDE must be 0 or 1")
  include_peptide <- identical(peptide_setting, "1")
  peptide_template <- if (include_peptide) unserialize(seed_row$peptide[[1L]]) else NULL
  DBI::dbDisconnect(seed)
  template <- unserialize(seed_blob)
  db <- connect(args[[3L]])
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, "PRAGMA application_id=1313165129") # NEOI: synthetic I/O fixture only
  DBI::dbExecute(db, "PRAGMA journal_mode=MEMORY")
  configure_cache(db)
  DBI::dbExecute(db, paste0("CREATE TABLE origins (id TEXT PRIMARY KEY, grp TEXT, seq TEXT,",
    if (include_peptide) " ordinal INTEGER," else "", " origin BLOB",
    if (include_peptide) ", peptide BLOB" else "", ")"))
  DBI::dbExecute(db, paste("CREATE TABLE grouping_projection (grp TEXT NOT NULL,id TEXT NOT NULL UNIQUE,",
    "seq TEXT,projection BLOB NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  DBI::dbExecute(db, paste("CREATE TABLE candidate_origin_links (grp TEXT NOT NULL,id TEXT NOT NULL,",
    "phase_flag INTEGER NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  DBI::dbExecute(db, "CREATE TABLE candidates (id TEXT PRIMARY KEY,payload BLOB) WITHOUT ROWID")
  batch <- 256L
  started <- proc.time()
  for (start in seq.int(1L, count, by = batch)) {
    index <- seq.int(start, min(start + batch - 1L, count))
    # One group contains one quarter of records. Other groups are interleaved
    # on disk, with distinct IDs and varied real typed Origin/provenance fields.
    group <- ifelse(index %% 4L == 0L, 0L, (index * 7919) %% groups + 1L)
    ids <- sprintf("synthetic-origin-%064d", index)
    group_ids <- sprintf("synthetic-group-%08d", group)
    rows <- lapply(seq_along(index), function(j) {
      o <- template
      o$origin_id <- ids[[j]]; o$sample_peptide_id <- group_ids[[j]]
      o$gene_symbol <- paste0("GENE", index[[j]] %% 97L)
      o$peptide_phase_status <- c("resolved", "phase_invariant", "undetermined", "phase_dependent", "not_applicable")[[1L + index[[j]] %% 5L]]
      o$phase_conditions <- list(list(source = "synthetic", block = index[[j]] %% 113L))
      o$source_metadata_json <- list(source = "synthetic", input_record = index[[j]],
        description = paste0("provenance-", index[[j]], "-", strrep("ACGT", 128L)))
      o
    })
    projections <- lapply(rows, n$peptide_group_projection)
    seqs <- vapply(rows, `[[`, "", "ligand_sequence")
    states <- vapply(projections, `[[`, "", "phase_status")
    n$peptide_store_transaction(db, {
      origins <- data.frame(id = ids, grp = group_ids, seq = seqs,
        origin = I(lapply(rows, serialize, connection = NULL)))
      if (include_peptide) {
        origins$ordinal <- index
        origins$peptide <- I(lapply(seq_along(index), function(j) {
        p <- peptide_template
        p$peptide_id <- ids[[j]]; p$sample_peptide_id <- group_ids[[j]]
        if (length(p$provenance_occurrences))
          p$provenance_occurrences[[1L]]$reconstruction_id <- paste0("synthetic-reconstruction-", index[[j]])
        serialize(p, NULL)
        }))
      }
      n$peptide_store_append(db, "origins", origins)
      n$peptide_store_append(db, "grouping_projection", data.frame(grp = group_ids, id = ids, seq = seqs,
        projection = I(lapply(projections, serialize, connection = NULL))))
      n$peptide_store_append(db, "candidate_origin_links", data.frame(grp = group_ids, id = ids,
        phase_flag = n$peptide_group_flag(states)))
    })
    if (start %% 65536L == 1L) cat("generated", max(index), "of", count, "elapsed", (proc.time()-started)[["elapsed"]], "\n")
  }
  DBI::dbExecute(db, "CREATE INDEX origin_groups ON origins (grp,id)")
  q <- DBI::dbSendQuery(db, "SELECT grp,COUNT(*) AS n FROM candidate_origin_links GROUP BY grp")
  repeat {
    page <- DBI::dbFetch(q, n = 256L)
    if (!nrow(page)) break
    payload <- lapply(seq_len(nrow(page)), function(i) {
      row <- list(candidate_id = paste0("synthetic-candidate-", page$grp[[i]]),
        sample_peptide_id = page$grp[[i]], n_origins = as.integer(page$n[[i]]),
        origin_ids = list(), phase_supporting_origin_ids = list(), phase_conditional_origin_ids = list())
      attr(row, "neo_peptide_link_group") <- page$grp[[i]]
      row
    })
    # RSQLite has one active result per connection; write after fetch completes.
    if (!exists("candidate_pages", inherits = FALSE)) candidate_pages <- list()
    candidate_pages[[length(candidate_pages) + 1L]] <- payload
  }
  DBI::dbClearResult(q)
  for (page in candidate_pages) n$peptide_store_transaction(db, n$peptide_store_append(db, "candidates",
    data.frame(id = vapply(page, `[[`, "", "candidate_id"), payload = n$peptide_store_blobs(page))))
  cat("rows", count, "groups", sum(lengths(candidate_pages)), "peptide_blobs", include_peptide,
    "bytes", file.info(args[[3L]])$size, "\n")
} else if (args[[1L]] == "scan") {
  if (length(args) != 4L || !args[[3L]] %in% c("legacy", "compact")) stop("scan STORE legacy|compact OUTPUT_HASH")
  db <- connect(args[[2L]], TRUE); on.exit(DBI::dbDisconnect(db), add = TRUE)
  configure_cache(db)
  out <- tempfile("grouping-typed-"); stream <- file(out, "wb")
  on.exit({ try(close(stream), silent = TRUE); unlink(out) }, add = TRUE)
  initial_io <- read_io()
  cursor <- NULL; total <- 0; queries <- 0; decode_time <- 0; sql_time <- 0; write_time <- 0
  repeat {
    legacy <- args[[3L]] == "legacy"
    sql <- paste("SELECT grp,id,seq,", if (legacy) "origin FROM origins" else "projection FROM grouping_projection",
      if (length(cursor)) "WHERE (grp,id)>(?,?)" else "", "ORDER BY grp,id LIMIT ?")
    before <- proc.time(); page <- DBI::dbGetQuery(db, sql, params = c(cursor, list(256L)))
    sql_time <- sql_time + (proc.time() - before)[["elapsed"]]; queries <- queries + 1
    if (!nrow(page)) break
    cursor <- list(page$grp[[nrow(page)]], page$id[[nrow(page)]])
    before <- proc.time()
    projected <- lapply(as.list(if (legacy) page$origin else page$projection), function(x) {
      value <- unserialize(x); if (legacy) n$peptide_group_projection(value) else value
    })
    decode_time <- decode_time + (proc.time() - before)[["elapsed"]]
    before <- proc.time()
    serialize(list(grp = page$grp, id = page$id, seq = page$seq, projection = projected), stream, version = 3L)
    write_time <- write_time + (proc.time() - before)[["elapsed"]]
    total <- total + nrow(page)
    if (total %% 65536L == 0L) cat("processed", total, "SQL", queries, "\n")
  }
  close(stream)
  scan_io <- read_io()
  before <- proc.time(); digest <- n$external_sha(out); checksum_time <- (proc.time() - before)[["elapsed"]]
  writeLines(digest, args[[4L]])
  final_io <- read_io()
  cat("mode", args[[3L]], "rows", total, "queries", queries, "sql_wall", sql_time,
    "decode_wall", decode_time, "serialize_wall", write_time, "checksum_wall", checksum_time,
    "typed_sha256", digest, "\n")
  show_io("scan_process_io_delta", initial_io, scan_io)
  show_io("checksum_process_io_delta", scan_io, final_io)
} else if (args[[1L]] == "validate") {
  if (length(args) != 3L || !args[[3L]] %in% c("legacy", "compact")) stop("validate STORE legacy|compact")
  db <- connect(args[[2L]], TRUE); on.exit(DBI::dbDisconnect(db), add = TRUE)
  configure_cache(db)
  DBI::dbExecute(db, "PRAGMA temp_store=FILE")
  initial_io <- read_io(); started <- proc.time()
  tick <- function(i, detail) if (i %% 65536L == 0L)
    cat("validated", i, "part", if (is.null(detail$validation_part)) "links" else detail$validation_part, "\n")
  n$peptide_validate_candidate_links(db, tick = tick, compact = args[[3L]] == "compact")
  elapsed <- proc.time() - started
  show_io("validation_process_io_delta", initial_io, read_io())
  cat("validation_wall", elapsed[["elapsed"]], "cpu", sum(elapsed[c("user.self", "sys.self")]), "\n")
  cat("link validation", args[[3L]], "PASS\n")
} else stop("Unknown operation")
