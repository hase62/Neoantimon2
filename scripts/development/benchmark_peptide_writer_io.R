#!/usr/bin/env Rscript
# Component benchmark only: replay synthetic Origin/Peptide BLOBs through the
# actual old or new writer, using a mocked generator and artificial Candidate
# IDs. It is not a biological project or a standard-CLI WGS benchmark. Input
# must carry benchmark_peptide_grouping_io.R's NEOI marker; output is a new,
# empty disposable directory. Never use patient data.
# Usage: baseline|compact INPUT.sqlite PROJECT.rds BASELINE.R OUTPUT_DIR
# NEO_WRITER_BENCH_ROWS selects how many synthetic rows to replay.
args <- commandArgs(TRUE)
if (length(args)!=5L || !args[[1L]] %in% c('baseline','compact')) stop('baseline|compact INPUT.sqlite PROJECT.rds BASELINE.R OUTPUT_DIR')
library(Neoantimon2)
ns <- asNamespace('Neoantimon2')
input <- DBI::dbConnect(RSQLite::SQLite(), normalizePath(args[[2L]]), flags=RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(input), add=TRUE)
if (DBI::dbGetQuery(input,'PRAGMA application_id')[[1L]][[1L]] != 1313165129) stop('Synthetic fixture marker required')
root <- normalizePath(args[[5L]], mustWork=TRUE)
if (length(list.files(root, all.files=TRUE, no..=TRUE))) stop('output must be empty')
dir.create(file.path(root,'intermediate'))
project <- readRDS(args[[3L]]); project$path <- root
max_rows <- suppressWarnings(as.integer(Sys.getenv('NEO_WRITER_BENCH_ROWS','60000')))
if (length(max_rows)!=1L || is.na(max_rows) || max_rows < 1L) stop('invalid row limit')
source_rows <- function(project,contexts,events,germline_audit,append_pair,append_status) {
  cursor <- 0; seen <- 0
  repeat {
    page <- DBI::dbGetQuery(input, 'SELECT rowid AS k,origin,peptide FROM origins WHERE rowid>? ORDER BY rowid LIMIT ?', params=list(cursor,min(128L,max_rows-seen)))
    if (!nrow(page)) break
    for (i in seq_len(nrow(page))) append_pair(unserialize(page$origin[[i]]), unserialize(page$peptide[[i]]))
    cursor <- page$k[[nrow(page)]]; seen <- seen+nrow(page)
    if (seen>=max_rows) break
  }
  if (seen != max_rows) stop('input fixture too short')
  invisible(NULL)
}
original_candidate <- ns$peptide_candidate
fake_candidate <- function(...) {
  result <- original_candidate(...)
  result$candidate_id <- paste(result$candidate_id,result$sample_peptide_id,sep='|')
  result
}
if (args[[1L]]=='baseline') {
  env <- new.env(parent=ns)
  sys.source(args[[4L]],envir=env)
  build <- env$peptide_store_build
} else build <- ns$peptide_store_build
Sys.setenv(NEO_WORKFLOW_PROGRESS='1')
readio <- function() {
  if (!file.exists('/proc/self/io')) return(NULL)
  z<-readLines('/proc/self/io',warn=FALSE); stats::setNames(as.numeric(sub('^[^:]+:[[:space:]]*','',z)),sub(':.*','',z))
}
io_before<-readio(); started<-proc.time()
result <- testthat::with_mocked_bindings(build(project,list(),list(),NULL,NULL,'UNDECLARED',NULL,
  list(translation_artifact=NULL,self_proteome_checksum=NULL),list(record_batch=256L,byte_batch=32*1024^2,planning_mib=8192),linked_candidates=TRUE),
  peptide_generate=source_rows,peptide_candidate=fake_candidate,.package='Neoantimon2')
io_after<-readio(); elapsed<-proc.time()-started
cat('whole_writer_wall',elapsed[['elapsed']],'cpu',sum(elapsed[c('user.self','sys.self')]),'rows',max_rows,'\n')
for (key in c('rchar','wchar','syscr','syscw','read_bytes','write_bytes'))
  if (!is.null(io_before) && key %in% names(io_after)) cat('whole_writer_io',key,io_after[[key]]-io_before[[key]],'\n')
cat('writer_result',jsonlite::toJSON(result,auto_unbox=TRUE,null='null'),'\n')
