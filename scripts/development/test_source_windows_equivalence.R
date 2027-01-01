# Run from the repository root with the candidate package installed.
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
n <- asNamespace("Neoantimon2")
baseline <- "6801d0a25ee5b2e3a674effb130cb3b069f91098"
old <- new.env(parent=n)
for (name in c("source_reconstruction.R", "source_sequence.R")) {
  tmp <- tempfile(fileext=".R")
  status <- system2("git", c("show", paste0(baseline, ":R/", name)), stdout=tmp)
  if (!identical(status, 0L)) stop("Cannot read fixed baseline: ", name)
  sys.source(tmp, old)
  unlink(tmp)
}
policy <- n$peptide_policy(list(class_i_lengths=c(8L,9L,10L),class_ii_lengths=15L))
set.seed(91027)
letters <- strsplit('ACDEFGHIKLMNPQRSTVWY','')[[1L]]
count <- 0L
for (case in seq_len(100L)) {
 size <- sample(8:100,1L)
 protein <- paste(sample(letters,size,replace=TRUE),collapse='')
 changes <- sample.int(size,sample.int(min(size,8L),1L))
 orf <- list(status='TRANSLATED',protein=protein,novel_aa=as.list(changes),
   inserted_sequence_aa=as.list(changes[seq_len(min(2L,length(changes)))]),
   junction_aa=as.list(sample.int(size,3L,replace=TRUE)),frame_state=if(case%%2) 'out_of_frame' else 'in_frame')
 a <- old$source_peptide_windows(orf,policy)
 b <- n$source_peptide_windows(orf,policy)
 stopifnot(identical(a,b))
 visited <- list(); emitted <- n$source_visit_peptide_windows(orf,policy,function(x) visited[[length(visited)+1L]] <<- x)
 stopifnot(identical(a,visited),identical(as.numeric(emitted),as.numeric(length(a))))
 for (with_ref in c(FALSE,TRUE)) {
  item <- list(comparison='REFERENCE_SCAN',differences=changes,reference=if(with_ref) protein else NULL)
  a <- old$source_sequence_windows(orf,item,policy)
  b <- n$source_sequence_windows(orf,item,policy)
  stopifnot(identical(a,b))
  visited <- list(); emitted <- n$source_visit_sequence_windows(orf,item,policy,function(x) visited[[length(visited)+1L]] <<- x,batch=7L)
  stopifnot(identical(a,visited),identical(as.numeric(emitted),as.numeric(length(a))))
 }
 count <- count + 1L
}
cat('randomized typed, ordered equivalence:',count,'cases PASS\n')
