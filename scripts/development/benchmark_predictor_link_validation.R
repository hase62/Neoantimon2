#!/usr/bin/env Rscript
# Synthetic component benchmark. The input must be a NEOI-marked fixture.
# Usage: Rscript benchmark_predictor_link_validation.R STORE.sqlite BASELINE.R
# BASELINE.R is the historical R/predictor_link_store.R source to compare.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Expected STORE.sqlite BASELINE.R")
library(Neoantimon2)
ns <- asNamespace("Neoantimon2")
old <- new.env(parent = ns)
sys.source(normalizePath(args[[2L]], mustWork = TRUE), envir = old)
db <- DBI::dbConnect(RSQLite::SQLite(), normalizePath(args[[1L]], mustWork = TRUE),
  flags = RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(db), add = TRUE)
if (DBI::dbGetQuery(db, "PRAGMA application_id")[[1L]][[1L]] != 1313165129)
  stop("Refusing a database without the NEOI synthetic fixture marker")
DBI::dbExecute(db, "PRAGMA temp_store=FILE")
DBI::dbExecute(db, "PRAGMA temp.cache_size=-32768")
DBI::dbExecute(db, "CREATE TEMP TABLE link_sets (candidate TEXT PRIMARY KEY,n INTEGER NOT NULL) WITHOUT ROWID")
DBI::dbExecute(db, paste("CREATE TEMP TABLE evidence_links (candidate TEXT NOT NULL,",
  "ordinal INTEGER NOT NULL,origin TEXT NOT NULL,PRIMARY KEY(candidate,ordinal)) WITHOUT ROWID"))
DBI::dbExecute(db, "CREATE TEMP TABLE records (field TEXT,candidate TEXT,linked INTEGER)")
DBI::dbExecute(db, "INSERT INTO link_sets SELECT grp,COUNT(*) FROM candidate_origin_links GROUP BY grp")
DBI::dbExecute(db, "INSERT INTO records SELECT 'evidence',candidate,1 FROM link_sets")
DBI::dbExecute(db, "CREATE INDEX temp.records_candidate ON records(candidate,linked)")
DBI::dbExecute(db, paste("INSERT INTO evidence_links SELECT grp,",
  "row_number() OVER (PARTITION BY grp ORDER BY id),id FROM candidate_origin_links"))
counts <- DBI::dbGetQuery(db, paste("SELECT (SELECT COUNT(*) FROM link_sets) AS sets,",
  "(SELECT COUNT(*) FROM evidence_links) AS links"))
cat("setup sets", counts$sets, "links", counts$links, "\n")
io <- function() {
  if (!file.exists("/proc/self/io")) return(NULL)
  lines <- readLines("/proc/self/io", warn = FALSE)
  stats::setNames(as.numeric(sub("^[^:]+:[[:space:]]*", "", lines)), sub(":.*", "", lines))
}
measure <- function(label, fn) {
  before <- io(); started <- proc.time()
  result <- fn(db, counts$sets[[1L]], counts$links[[1L]])
  elapsed <- proc.time() - started; after <- io()
  cat(label, "wall", elapsed[["elapsed"]], "cpu", sum(elapsed[c("user.self", "sys.self")]))
  if (!is.null(before) && !is.null(after)) for (key in c("rchar", "wchar", "read_bytes", "write_bytes"))
    cat(" ", key, " ", unname(after[[key]] - before[[key]]), sep = "")
  cat("\n"); result
}
stopifnot(measure("baseline", old$predictor_link_validate))
stopifnot(measure("current", ns$predictor_link_validate))
assignment <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
  identical(x[[2L]], as.name("totals")), as.list(body(ns$predictor_link_validate)))
if (length(assignment) != 1L) stop("Cannot identify the current validation SQL")
sql <- eval(assignment[[1L]][[3L]][[3L]])
print(DBI::dbGetQuery(db, paste("EXPLAIN QUERY PLAN", sql)))
DBI::dbBegin(db)
DBI::dbExecute(db, paste("DELETE FROM evidence_links WHERE (candidate,ordinal)=",
  "(SELECT candidate,ordinal FROM evidence_links LIMIT 1)"))
rejected <- function(fn) inherits(try(fn(db, counts$sets[[1L]], counts$links[[1L]]), silent = TRUE), "try-error")
stopifnot(rejected(old$predictor_link_validate), rejected(ns$predictor_link_validate))
DBI::dbRollback(db)
cat("all links validated; removed-link rejected by both\n")
