#!/usr/bin/env Rscript
# Phase component stress only: repeat a synthetic Event checkpoint into
# distinct synthetic samples. These duplicated sequences and phase blocks do
# not represent an end-to-end WGS or establish a patient-scale acceptance.
# Usage: MODE EVENT_IMPORT_JSON COPIES OUTPUT_SHA256
# Run memory and sqlite sequentially with the same R/package and fixture.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L, args[[1L]] %in% c('memory','sqlite'))
library(Neoantimon2)
n <- asNamespace('Neoantimon2')
mode <- args[[1L]]; copies <- as.integer(args[[3L]])
stopifnot(!is.na(copies), copies >= 1L, copies <= 1000L)
rows <- n$json_read_records(args[[2L]])
rows <- unlist(lapply(seq_len(copies), function(k) lapply(rows, function(x) {
  x$event_id <- paste0(x$event_id, ':synthetic:', k)
  x$sample_id <- paste0(x$sample_id, ':synthetic:', k)
  x
})), recursive = FALSE, use.names = FALSE)
cat('synthetic_events=',length(rows),' events_size_bytes=',as.numeric(object.size(rows)),'\n',sep='')
unlockBinding('phase_assertion_should_spool', n)
assign('phase_assertion_should_spool', function(rows) mode == 'sqlite', envir=n)
lockBinding('phase_assertion_should_spool', n)
compare <- function() {
  t <- proc.time()
  p <- n$phase_event_projection(rows)
  on.exit(n$phase_assertion_close(p$assertions), add = TRUE)
  cat('phase_projection_seconds=', (proc.time()-t)[['elapsed']], ' edges=',length(p$edges), ' assertion_spool_bytes=', if (inherits(p$assertions, 'neo_phase_assertions')) file.size(p$assertions$path) else 0, '\n',sep='')
  path <- tempfile('phase-comparison-', fileext='.bin')
  on.exit(unlink(path), add = TRUE)
  con <- file(path,'wb')
  on.exit(try(close(con), silent = TRUE), add = TRUE)
  for (i in seq_along(rows)) serialize(n$phase_project_event(rows[[i]],i,p),con,version=3L)
  close(con)
  hash <- digest::digest(file=path,algo='sha256',serialize=FALSE)
  writeLines(hash,args[[4L]])
  cat('typed_sha256=',hash,' bytes=',file.size(path),'\n',sep='')
}
compare()
