#!/usr/bin/env Rscript
# Artificial mapping-component stress, not a complete scientific report.
# Run MODE (memory or sqlite), ORIGIN_COUNT and OUTPUT_SHA256 in independent
# processes under identical limits. Every Origin has two synthetic mappings.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L, args[[1L]] %in% c('memory','sqlite'))
if (file.exists(args[[3L]])) stop('Refusing to overwrite the comparison digest')
library(Neoantimon2)
n <- asNamespace('Neoantimon2'); mode<-args[[1L]]; count<-as.integer(args[[2L]])
stopifnot(count>0L,count<=1000000L)
# Two source mappings per artificial Origin; no biological claims.
make <- function(i) list(origin_id=sprintf('origin-%09d', ((i-1L) %% count)+1L),
 domain=if(i<=count) 'source' else 'long_read',
 id=sprintf('event-%09d',i), field=if(i<=count) 'source.peptides.source_event_id' else 'long_read.peptides.long_read_source_event_id')
path<-tempfile('report-mapping-hash-'); con<-file(path,'wb')
if (mode == 'memory') {
 rows<-lapply(seq_len(count*2L),make)
 index<-n$report_index(rows,'origin_id')
 for(i in seq_len(count)) for(row in index[[sprintf('origin-%09d',i)]]) serialize(row,con,version=3L)
} else {
 folder<-tempfile('report-mapping-');dir.create(folder)
 store<-n$report_link_store(folder)
 for(i in seq_len(count*2L)) store$mapping_append(make(i))
 store$mapping_seal()
 for (first in seq.int(1L,count,by=128L)) {
  ids<-sprintf('origin-%09d',seq.int(first,min(count,first+127L)))
  page<-store$mapping_prefetch(ids)
  if(!setequal(ids,page$present))stop('Origin mapping membership mismatch')
  for(id in ids) {
   if (is.null(page$rows)) store$mapping_visit(id,function(row)serialize(row,con,version=3L))
   else for (row in page$rows[[id]]) serialize(row,con,version=3L)
  }
 }
 store$close();unlink(folder,recursive=TRUE)
}
close(con);hash<-digest::digest(file=path,algo='sha256',serialize=FALSE);writeLines(hash,args[[3L]])
cat('mode=',mode,' origins=',count,' mappings=',count*2L,' typed_sha256=',hash,' bytes=',file.size(path),'\n',sep='');unlink(path)
