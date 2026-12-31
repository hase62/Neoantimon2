# Component tests deliberately stop before transcript reconstruction/pMHC.
vcf_robust_path <- function(name) test_path('..', 'fixtures', 'vcf-compatibility', name)
vcf_robust_write <- function(rows = 'chrT\t2\t.\tA\tC\t.\tPASS\t.',
                             sample = NULL, meta = character(), header = NULL) {
  if (is.null(header)) header <- paste0('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    if (!is.null(sample)) paste0('\tFORMAT\t', sample) else '')
  path <- tempfile(fileext = '.vcf')
  writeLines(c('##fileformat=VCFv4.2', meta, header, rows), path)
  path
}
vcf_robust_parse <- function(path, role = 'somatic_vcf', sample = 'S1', audit = NULL,
                             fasta = vcf_robust_path('reference.fa')) {
  cfg <- neo_config(env = character(), paths = list(run_root = tempfile('vcf-runs-')),
    scientific = list(genome_assembly = 'GRCh38.p14'))
  p <- neo_project(samples = data.frame(sample_id = sample, patient_id = 'P1'), config = cfg,
    inputs = list(list(input_id = 'vcf', input_role = role, sample_id = sample, path = normalizePath(path, mustWork = TRUE))))
  fai <- read.delim(paste0(fasta, '.fai'), header = FALSE,
    col.names = c('contig','length','offset','line_bases','line_width'))
  con <- file(fasta, 'rb'); on.exit(close(con))
  ref <- list(con = con, fai = fai, assembly = 'GRCh38.p14')
  Neoantimon2:::event_parse_vcf(p, p$inputs[[1L]], ref, audit)
}
vcf_robust_source <- function(row) row$event_details_json$source_records[[1L]]

test_that("multi-base germline REF uses a reference page or a checked boundary read", {
  fasta <- tempfile(fileext = ".fa")
  sequence <- strrep("ACGT", 16386L)
  writeLines(c(">chrT", sequence), fasta)
  writeLines(paste("chrT", nchar(sequence), 6L, nchar(sequence), nchar(sequence) + 1L,
    sep = "\t"), paste0(fasta, ".fai"))
  positions <- c(10L, 12L, 65536L, 65537L)
  ref <- c("CG", "TA", "TA", "AC")
  alt <- c("TT", "CC", "CG", "TT")
  audit <- new.env()
  records <- paste("chrT", positions, "record", ref, alt, ".", "PASS", ".", "GT", "0/1", sep = "\t")
  rows <- vcf_robust_parse(vcf_robust_write(records, sample = "S1"), "germline_vcf",
    audit = audit, fasta = fasta)
  expect_identical(vapply(rows, `[[`, 0L, "pos"), positions)
  expect_identical(vapply(rows, `[[`, "", "ref"), ref)
  expect_identical(vapply(rows, `[[`, "", "alt"), alt)
  expect_equal(audit$vcf$summary$profile$multibase_ref_records, 4)
  expect_equal(audit$vcf$summary$profile$ref_validation_reads, 3)
  for (i in c(2L, 3L)) {
    bad <- records
    bad[[i]] <- paste("chrT", positions[[i]], "record", "GG", alt[[i]], ".", "PASS", ".", "GT", "0/1",
      sep = "\t")
    expect_error(vcf_robust_parse(vcf_robust_write(bad, sample = "S1"), "germline_vcf", fasta = fasta),
      paste0("REF mismatch.*input vcf at line ", i + 2L))
  }
})

test_that("FAI reads retain sequence across CRLF and LF line breaks", {
  for (ending in c("\r\n", "\n")) {
    fasta <- tempfile()
    text <- paste(c(">r", "acgt", "Nacg", "TT", ""), collapse = ending)
    writeBin(charToRaw(text), fasta)
    con <- file(fasta, "rb")
    fai <- data.frame(contig = "r", length = 10L, offset = 2L + nchar(ending),
      line_bases = 4L, line_width = 4L + nchar(ending))
    observed <- Neoantimon2:::event_reference_fetch(list(fai = fai, con = con), "r", 3L, 9L)
    close(con)
    expect_identical(observed, "GTNACGT")
  }
})

test_that('VCF component tests assert hand-derived boundary and normalization alleles', {
  # The final base is read independently from the committed hand-authored FASTA.
  seq <- readLines(vcf_robust_path('reference.fa'))[[2L]]
  n <- nchar(seq)
  rows <- vcf_robust_parse(vcf_robust_write(c('chrT\t1\t.\tC\tA\t.\tPASS\t.',
    paste('chrT',n,'.',substr(seq,n,n),'A','.','PASS','.',sep='\t'),
    'chrT\t3\t.\tA\tAA\t.\tPASS\t.', 'chrT\t2\t.\tAA\tA\t.\tPASS\t.',
    'chrT\t5\t.\tCG\tCT\t.\tPASS\t.', 'chrT\t5\t.\tCG\tTA\t.\tPASS\t.')))
  expect_length(rows, 6L)
  expect_identical(lapply(rows[3:6], function(x) c(x$pos,x$ref,x$alt)),
    list(c('1','C','CA'),c('1','CA','C'),c('6','G','T'),c('5','CG','TA')))
  expect_identical(vapply(rows, `[[`, '', 'event_type'), c('SNV','SNV','INS','DEL','SNV','MNV'))
  expect_true(all(vapply(rows, function(x) x$sample_id=='S1' && x$patient_id=='P1', TRUE)))
})

test_that('multiallelic Number=A/R projections preserve the selected allele, zero and missing', {
  meta <- c('##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
    '##INFO=<ID=AD,Number=R,Type=Integer,Description="AD">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
    '##FORMAT=<ID=VF,Number=A,Type=Float,Description="VF">',
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="PS">')
  rows <- vcf_robust_parse(vcf_robust_write('chrT\t2\tmulti\tA\tC,G\t.\tPASS\tAF=0,.;AD=10,0,.\tGT:AD:VF:PS\t1|2:10,0,.:0,.:22',
    sample='S1',meta=meta), role='germline_vcf')
  expect_identical(vapply(rows, `[[`, '', 'alt'), c('C','G'))
  for (i in seq_along(rows)) {
    s <- vcf_robust_source(rows[[i]])
    expected <- c('0','.')[i]
    expect_identical(s$selected_alt_index, as.integer(i))
    expect_identical(s$projected_info$AF, expected)
    expect_identical(s$projected_info$AD, list(ref='10',alt=expected))
    expect_identical(s$projected_format$AD, list(ref='10',alt=expected))
    expect_identical(s$projected_format$VF, expected)
    a <- Neoantimon2:::phase_source_assertions(rows[[i]],s)[[1L]]
    expect_identical(a$status,'INTERPRETABLE')
    expect_identical(a$block_label,'22')
    expect_identical(a$genotype_state,c('LEFT','RIGHT')[i])
  }
})

test_that('germline GT selection and somatic source assertions retain their separate contract', {
  for (gt in c('0/0','0/1','1/1','1/2','2|1')) {
    rows <- vcf_robust_parse(vcf_robust_write(paste0('chrT\t2\t.\tA\tC,G\t.\tPASS\t.\tGT\t',gt),sample='S1'),role='germline_vcf')
    expected <- switch(gt,'0/0'=character(),'0/1'='C','1/1'='C',c('C','G'))
    expect_identical(vapply(rows, `[[`, '', 'alt'), expected)
  }
  no_gt <- vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC,G\t.\tPASS\t.'))
  expect_length(no_gt,2L)
  for (gt in c('1/3','99999999999999999999'))
    expect_error(vcf_robust_parse(vcf_robust_write(paste0('chrT\t2\t.\tA\tC,G\t.\tPASS\t.\tGT\t',gt),sample='S1'),role='germline_vcf'), 'germline GT|Germline GT')
  for (case in list(c('0/0','UNPHASED','ABSENT'),c('.','MISSING','UNKNOWN'))) {
    rows <- vcf_robust_parse(vcf_robust_write(paste0('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT\t',case[1]),sample='S1'))
    expect_length(rows,1L)
    a <- Neoantimon2:::phase_source_assertions(rows[[1]],vcf_robust_source(rows[[1]]))[[1L]]
    expect_identical(a$status,case[2]); expect_identical(a$genotype_state,case[3])
  }
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0/3',
    sample='S1')), 'Somatic GT allele index exceeds ALT count')
})

test_that('valid omitted trailing FORMAT fields remain explicitly missing', {
  rows <- vcf_robust_parse(vcf_robust_path('short-format.vcf'))
  expect_length(rows,1L)
  s <- vcf_robust_source(rows[[1]])
  expect_identical(s$raw_format$sample,'0/1')
  expect_null(s$projected_format$AD)
  expect_identical(Neoantimon2:::phase_source_assertions(rows[[1]],s)[[1]]$status,'UNPHASED')
  # A missing entire sample field is not a numerical zero or a measured genotype.
  rows <- vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT:AD\t.',sample='S1'))
  s <- vcf_robust_source(rows[[1]])
  expect_null(s$projected_format$AD)
  expect_identical(Neoantimon2:::phase_source_assertions(rows[[1]],s)[[1]]$status,'MISSING')
})

test_that('invalid ALT delimiters and malformed A/R cardinalities are rejected without dropping assertions', {
  expect_error(vcf_robust_parse(vcf_robust_path('trailing-alt.vcf')), 'Malformed VCF ALT')
  meta <- c('##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC,G\t.\tPASS\tAF=0.1',meta=meta)), 'cardinality')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC,G\t.\tPASS\t.\tAD\t10,2',meta=meta,sample='S1')), 'cardinality')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\tAF=0.1;AF=0.2',meta=meta)), 'duplicate VCF INFO')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\tDP=1;')), 'VCF INFO key')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT:GT\t0/1:1/1',sample='S1')), 'FORMAT')
})

test_that('header structure, POS spelling and authoritative sample bindings fail safely', {
  expect_error(vcf_robust_parse(vcf_robust_write(header='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT',rows='chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT')), 'VCF column header')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0/1',sample='OTHER')), 'sample does not match')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t0/1',sample='S1\tS2')), 'Multi-sample VCF')
  expect_error(vcf_robust_parse(vcf_robust_write(c('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    'chrT\t2\t.\tA\tC\t.\tPASS\t.'))), 'Duplicate VCF column header')
  for (pos in c('1.0','1e0','0','-1','2147483648'))
    expect_error(vcf_robust_parse(vcf_robust_write(paste('chrT',pos,'.','C','A','.','PASS','.',sep='\t'))),'VCF POS')
  expect_error(vcf_robust_parse(vcf_robust_write(header='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',rows='chrT\t2\t.\tA\tC\t.\tPASS\t.\tEXTRA')), 'Malformed VCF record')
})

test_that('unsupported sequence syntax and reference discrepancies are explicit rejections', {
  for (alt in c('<NON_REF>bad','A,,C'))
    expect_error(vcf_robust_parse(vcf_robust_write(paste('chrT',2,'.','A',alt,'.','PASS','.',sep='\t'))),'unsupported|Unsupported|Malformed')
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tC\tG\t.\tPASS\t.')),'REF mismatch')
  expect_length(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\t.\t.\tPASS\t.')), 0L)
  expect_error(vcf_robust_parse(vcf_robust_write('T\t2\t.\tA\tC\t.\tPASS\t.')),'Contig absent')
  expect_error(vcf_robust_parse(vcf_robust_write(meta='##reference=GRCh37')),'contradicts selected reference')
  expect_error(vcf_robust_parse(vcf_robust_write(meta='##contig=<ID=chrT,length=999>')),'contig length mismatch')
})

test_that('symbolic and breakend assertions are retained as unsupported reconstruction, not resolved peptides', {
  rows <- vcf_robust_parse(vcf_robust_write(c('chrT\t2\tsv\tA\t<DEL>\t.\tPASS\tEND=4',
    'chrT\t2\tbnd\tA\tA]chrT:5]\t.\tPASS\t.')))
  expect_identical(vapply(rows, `[[`, '', 'event_type'),c('SV','BND'))
  expect_true(all(vapply(rows,function(x)x$reconstruction_status=='UNSUPPORTED',TRUE)))
  expect_error(vcf_robust_parse(vcf_robust_write('chrT\t2\t.\tA\tA]absent:5]\t.\tPASS\t.')),'BND mate contig absent')
})

test_that('plain and gzip inputs preserve content and bad compression fails', {
  plain <- vcf_robust_write(); compressed <- tempfile(fileext='.vcf.gz')
  con <- gzfile(compressed,'wt'); writeLines(readLines(plain),con); close(con)
  a <- vcf_robust_parse(plain); b <- vcf_robust_parse(compressed)
  a[[1L]]$analysis_id <- b[[1L]]$analysis_id <- NULL
  expect_identical(a,b)
  mismatch <- tempfile(fileext='.vcf.gz'); file.copy(plain,mismatch)
  expect_error(vcf_robust_parse(mismatch),'Compression/extension mismatch')
  bytes <- readBin(compressed,'raw',n=file.info(compressed)$size)
  corrupt <- tempfile(fileext='.vcf.gz'); bytes[seq.int(length(bytes)-7L,length(bytes))] <- as.raw(0)
  writeBin(bytes,corrupt)
  expect_error(suppressWarnings(vcf_robust_parse(corrupt)),'compressed VCF|compressed data|compression|CRC|error reading')
})

test_that('INFO/FORMAT order, record order and duplicate occurrence provenance are stable', {
  meta <- c('##INFO=<ID=AF,Number=A,Type=Float,Description="AF">','##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">','##FORMAT=<ID=PS,Number=1,Type=Integer,Description="PS">')
  a <- vcf_robust_parse(vcf_robust_write('chrT\t2\tx\tA\tC\t.\tPASS\tAF=0.2;DP=10\tGT:PS:DP\t0|1:44:10',sample='S1',meta=meta))
  b <- vcf_robust_parse(vcf_robust_write('chrT\t2\tx\tA\tC\t.\tPASS\tDP=10;AF=0.2\tGT:DP:PS\t0|1:10:44',sample='S1',meta=meta))
  expect_identical(a[[1]]$event_id,b[[1]]$event_id)
  expect_identical(vcf_robust_source(a[[1]])$projected_info,vcf_robust_source(b[[1]])$projected_info)
  for (row in c(a,b)) expect_identical(Neoantimon2:::phase_source_assertions(row,vcf_robust_source(row))[[1]]$genotype_state,'RIGHT')
  dup <- vcf_robust_parse(vcf_robust_write(rep('chrT\t2\tx\tA\tC\t.\tPASS\t.',2)))
  merged <- Neoantimon2:::event_merge_rows(dup)
  expect_length(merged,1L)
  expect_length(merged[[1]]$event_details_json$source_records,2L)
})

test_that("staged Event merge releases completed groups without changing provenance precedence", {
  count <- 4100L
  ids <- sprintf("event-%05d", seq_len(count))
  make_row <- function(id, source, label) list(event_id = id, label = label,
    event_details_json = list(source_records = list(list(input_id = source, line = 2L,
      caller = source, original = list(filter = "PASS")))))
  staged <- new.env(parent = emptyenv())
  staged$rows <- c(lapply(rev(ids), make_row, source = "first", label = "first-row"),
    lapply(ids[c(4096L, 1L, 4097L)], make_row, source = "second", label = "later-row"))
  merged <- Neoantimon2:::event_merge_staged(staged)
  expect_identical(vapply(merged, `[[`, "", "event_id"), ids)
  expect_identical(unique(vapply(merged, `[[`, "", "label")), "first-row")
  for (j in c(1L, 4096L, 4097L)) {
    expect_setequal(vapply(merged[[j]]$caller_evidence_json, `[[`, "", "input_id"), c("first", "second"))
    expect_null(merged[[j]]$original_record_ref)
  }
  expect_identical(merged[[4098L]]$original_record_ref, "first:2")
  expect_true(all(vapply(staged$rows, is.null, TRUE)))
})

test_that("mixed DeepVariant germline GTs preserve called ALT records and count missing data", {
  make <- function(gt, filter = "PASS", alt = "C,G", format = "GT:PS",
                   info = ".", pos = 2L) {
    paste("chrT", pos, ".", "A", alt, ".", filter, info, format, gt, sep = "\t")
  }
  header <- c('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="PS">')
  rows <- c(make("0/0:.", "RefCall"), make("./.:.", "RefCall", alt = ".", info = "END=3"),
    make("0|1:22"), make("1|0:22"), make("1/1:."), make("1/2:."),
    make("0/0:."), make(".:."), make(".|.:."), make("0/.:."),
    make("1/.:."), make(".|1:."), make("7", format = "DP"), make("2:."), make("0/1|2:."))
  path <- vcf_robust_write(rows, sample = "S1", meta = header)
  before <- readLines(path)
  audit <- new.env(parent = emptyenv())
  parsed <- vcf_robust_parse(path, "germline_vcf", audit = audit)
  expect_identical(readLines(path), before)
  expect_identical(vapply(parsed, `[[`, "", "alt"), c("C", "C", "C", "C", "G",
    "C", "G", "G", "C", "G"))
  source <- lapply(parsed, vcf_robust_source)
  expect_identical(vapply(source[1:5], function(s) s$raw_format$sample, ""),
    c("0|1:22", "1|0:22", "1/1:.", "1/2:.", "1/2:."))
  expect_identical(vapply(source[1:5], `[[`, 0L, "line"), c(7L, 8L, 9L, 10L, 10L))
  expect_identical(vapply(source[1:5], `[[`, 0L, "selected_alt_index"), c(1L, 1L, 1L, 1L, 2L))
  expect_identical(source[[6L]]$genotype_status, "UNKNOWN_NO_GT")
  states <- Map(function(row, s) Neoantimon2:::phase_source_assertions(row, s)[[1L]],
    parsed, source)
  expect_identical(vapply(states[1:2], `[[`, "", "block_label"), rep("22", 2L))
  expect_identical(vapply(states[4:5], `[[`, "", "status"), rep("UNPHASED", 2L))
  expect_identical(vapply(states[8:10], `[[`, "", "status"),
    rep("NON_DIPLOID_OR_INCOMPLETE", 3L))
  summary <- audit$vcf$summary
  expect_identical(summary$vcf_sample_id, "S1")
  expect_equal(summary$records, 15L)
  expect_equal(summary$filter_counts, list(PASS = 13L, RefCall = 2L))
  expect_equal(summary$gt_by_filter$RefCall, list(CALLED_REFERENCE = 1L, NO_CALL = 1L))
  expect_equal(summary$no_event_records, 8L)
  expect_equal(summary$no_event_reasons, list(CALLED_REFERENCE = 2L, NO_CALL = 3L,
    PARTIAL_REFERENCE_ONLY = 1L, PARTIAL_WITH_ALT = 2L))
  expect_equal(summary$partial_gt_not_evaluated, 3L)
  expect_equal(summary$non_diploid_gt_phase_not_evaluated, 2L)
  expect_identical(audit$vcf$gaps$chrT, list(start = 2L, end = 3L))
  for (gt in c("1/", "./2x", "-1/0", "1//2"))
    expect_error(vcf_robust_parse(vcf_robust_write(make(gt, format = "GT"), sample = "S1"),
      "germline_vcf"), "Malformed germline GT for input vcf at line 3")
  for (args in list(list("3/.", alt = "C,G"), list("1/1", alt = "."))) {
    bad <- vcf_robust_write(do.call(make, c(args, list(format = "GT"))), sample = "S1")
    expect_error(vcf_robust_parse(bad, "germline_vcf"),
      "Germline GT allele index exceeds ALT count for input vcf at line 3")
  }
  site_only <- vcf_robust_write("chrT\t2\t.\tA\tC,G\t.\tPASS\t.")
  legacy <- vcf_robust_parse(site_only, "germline_vcf")
  expect_length(legacy, 2L)
  expect_identical(vcf_robust_source(legacy[[1L]])$genotype_status, "UNKNOWN_NO_GT")
})
