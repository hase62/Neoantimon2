# Run from a fixed Core checkout. Outputs must be outside all checkouts.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5, args[[2L]] %in% c("old", "new", "reopen"))
checkout <- normalizePath(args[[1L]], mustWork = TRUE)
mode <- args[[2L]]
out <- args[[3L]]
pkgload::load_all(checkout, quiet = TRUE, export_all = FALSE)
stopifnot(length(getNamespaceExports("Neoantimon2")) == 22L)
record <- function(x, path) jsonlite::write_json(x, path, auto_unbox = TRUE,
  dataframe = "rows", digits = NA, null = "null", na = "null", pretty = TRUE)
phase_summary <- function(result) sum(vapply(attr(result, "vaccine_set")$sets,
  function(set) set$selected_count, 0))
if (mode == "reopen") {
  saved <- readRDS(args[[4L]])
  for (s in saved) {
    files <- list.files(s$path, recursive = TRUE, full.names = TRUE)
    before <- tools::md5sum(files)
    p <- neo_project(path = s$path)
    stopifnot(identical(neo_results(p), s$results), identical(neo_origins(p), s$origins),
      identical(neo_explain(p, candidate_id = s$target_ids), s$explain),
      identical(tools::md5sum(files), before))
    ext <- file.path(s$dir, "external-reopen.rds")
    if (file.exists(ext)) {
      external <- readRDS(ext)
      stopifnot(identical(neo_external_results(external$analysis_id, p), external$results))
    }
  }
  record(list(status = "PASS", reopened = names(saved), read_only = TRUE), out)
  quit()
}
spec <- jsonlite::read_json(args[[4L]])
stopifnot(!file.exists(out), dir.create(out, recursive = TRUE))
fixture <- file.path(checkout, "docs/reproducibility/paper/payload/study6/study6")
cases <- jsonlite::read_json(file.path(fixture, "inputs/cases.json"))
names(cases) <- vapply(cases, `[[`, "", "case_id")
mock <- file.path(out, "controlled-netmhcpan")
writeLines(c("#!/bin/sh",
  "if [ \"$1\" = '-h' ]; then echo 'NetMHCpan version 4.2'; exit 0; fi",
  "while [ $# -gt 0 ]; do case \"$1\" in -p) input=$2;shift 2;; -a) allele=$2;shift 2;; *) shift;; esac;done",
  "echo 'Pos HLA Peptide Aff(nM) %Rank_BA'",
  "n=0;while IFS= read -r p;do n=$((n+1));",
  "printf '%s %s %s 120 0.5\\n' \"$n\" \"$allele\" \"$p\";done < \"$input\""), mock)
Sys.chmod(mock, "0755")
roles <- c(genome_fasta="genome.fa", genome_fai="genome.fa.fai", annotation_gtf="annotation.gtf",
  transcript_fasta="transcripts.fa", protein_coding_transcript_fasta="coding.fa", protein_fasta="proteins.fa",
  selenocysteine_metadata="sec.tsv", mane_summary="mane.tsv", mane_gtf="mane.gtf")
run_case <- function(case, target, id = case$case_id, vcf = NULL, dna = TRUE) {
  dir <- file.path(out, id); dir.create(dir)
  if (is.null(vcf)) vcf <- file.path(fixture, case$vcfs[[1L]]$path)
  resources <- lapply(names(roles), function(role) {
    path <- file.path(fixture, case$reference, roles[[role]])
    list(path=path, required=TRUE, type="file", resource_id=if (role=="annotation_gtf")
      "gencode_primary_assembly_all_catalogs_mane_supplemental_v1" else role,
      version=if (startsWith(role,"genome")) "GRCh38.p14" else if (startsWith(role,"mane")) "1.5" else "50",
      source="STUDY6_SYNTHETIC_FIXED_REFERENCE",
      checksum=list(algorithm="sha256", scope="file", value=digest::digest(file=path, algo="sha256", serialize=FALSE)))
  })
  names(resources) <- paste0("reference.", names(roles))
  hla <- c("HLA-A*02:01", "HLA-B*07:02")
  pairs <- expand.grid(seq=unlist(case$targets), hla=hla, stringsAsFactors=FALSE)
  target_keys <- lapply(seq_len(nrow(pairs)), function(i)
    Neoantimon2:::biological_id("candidate_key", list(species="NCBITaxon:9606", hla_class="I",
      ligand_sequence=pairs$seq[[i]], mhc_key=pairs$hla[[i]]), Neoantimon2:::peptide_contract()))
  cfg <- neo_config(env=character(), paths=list(data_root=fixture, input_root=fixture,
      run_root=file.path(dir, "runs")), scientific=list(genome_assembly="GRCh38.p14"),
    resources=resources, checksum="sha256",
    peptides=list(class_i_lengths=as.integer(unlist(case$lengths)[unlist(case$lengths)<15]), class_ii_lengths=15L),
    predictors=list(list(provider="netmhcpan", task="mhc1_binding", executable=mock, options=list())),
    somatic_evidence=if (dna) list() else NULL,
    somatic_priority=list(primary=list(I=list(task="mhc1_binding", metric="BA_rank"))),
    vaccine_set=list(version="vaccine-set-policy-1.0.0", max_peptides=case$max_selected,
      fill_to_capacity=TRUE, allowlist=target_keys))
  project <- function() neo_project(samples=data.frame(sample_id="NV_SAMPLE", patient_id="NV_SUBJECT"),
    config=cfg, hla=list(NV_SUBJECT=c(hla,"HLA-DRA*01:01~HLA-DRB1*01:01")),
    inputs=list(list(input_id=paste(case$case_id,"somatic",sep="-"),
      input_role="somatic_vcf", sample_id="NV_SAMPLE", path=vcf)))
  if (dna) {
    input <- Neoantimon2:::event_import_project(project())
    counts <- lapply(input, function(e) {
      source <- Filter(function(v) identical(v$contig,e$contig) && v$pos==e$pos &&
        v$ref==e$ref && v$alt==e$alt, case$events)
      stopifnot(length(source)==1L)
      alt <- case$dna_counts[[source[[1L]]$event_id]]
      data.frame(event_id=e$event_id,tumor_ref_reads=20-alt,tumor_alt_reads=alt,
        tumor_depth=20,normal_ref_reads=20,normal_alt_reads=0,normal_depth=20)
    })
    dna_file <- file.path(dir, "controlled-dna.tsv")
    write.table(do.call(rbind,counts),dna_file,sep="\t",quote=FALSE,row.names=FALSE)
    cfg$somatic_evidence <- list(sources=list(list(kind="dna_reads", sample_id="NV_SAMPLE",
      path=dna_file, source="STUDY6_SYNTHETIC_COUNTS", source_version="1")))
  }
  p <- neo_run(project())
  r <- neo_results(p); o <- neo_origins(p)
  ids <- r$candidate_id[r$peptide_sequence %in% unlist(case$targets) & r$hla_class=="I"]
  selected <- phase_summary(r)
  stopifnot(identical(sort(unique(r$peptide_sequence[r$candidate_id %in% ids])),
    sort(unlist(target))), length(ids)==2L*length(target))
  explain <- neo_explain(p,candidate_id=ids)
  export <- neo_export_bundle(p)
  record(list(path=p$path, selected=selected, candidate_ids=as.list(sort(ids)),
    sequences=length(unique(o$peptide_sequence)), candidates=nrow(r), origins=nrow(o),
    links=length(export$graph$links)),file.path(dir,"summary.json"))
  record(r[r$candidate_id %in% ids,],file.path(dir,"target-results.json"))
  record(unclass(explain),file.path(dir,"target-explain.json"))
  list(project=p, path=p$path, results=r, origins=o, explain=explain, target_ids=ids,
    selected=selected, export=export, dir=dir)
}
saved <- lapply(names(spec$cases), function(id) {
  expected <- spec$cases[[id]]
  target <- if (mode=="old" && !is.null(expected$old_targets)) expected$old_targets else expected$targets
  s <- run_case(cases[[id]], target)
  stopifnot(s$selected==expected[[mode]])
  message(id, " selected=", s$selected, " target candidates=", length(s$target_ids))
  s
})
names(saved) <- names(spec$cases)
saveRDS(saved,file.path(out,"saved-views.rds"))

if (mode == "new") {
  a <- saved[["CLOSURE-A-conditional-only"]]
  mixed <- saved[["CLOSURE-A-mixed"]]
  b <- saved[["CLOSURE-B-unknown"]]
  target <- function(s) s$results[match(sort(s$target_ids), s$results$candidate_id), ]
  item_origins <- function(s) s$explain$candidates[[1L]]$origins
  target_status <- function(s) unique(target(s)$technical_eligibility)
  # Two transcript Origins from chr1 are DNA inadequate in A-conditional-only.
  for (item in a$explain$candidates) {
    origins <- item$origins
    event <- function(id) Filter(function(e) e$event_id == id, item$events)[[1L]]
    chrB <- Filter(function(o) event(o$source_event_ids[[1L]])$contig=="chrB", origins)[[1L]]
    status <- stats::setNames(
      vapply(item$somatic_evidence$eligibility$origin_results, `[[`, "", "status"),
      vapply(item$somatic_evidence$eligibility$origin_results, `[[`, "", "origin_id"))
    stopifnot(chrB$peptide_phase_status=="phase_invariant",
      chrB$phase_status=="RESOLVED_OR_UNAMBIGUOUS",
      "PHASE_UNCERTAIN" %in% chrB$origin_warning_codes, status[[chrB$origin_id]]=="eligible",
      sum(status=="ineligible")==2L, length(chrB$phase_causal_event_ids)==1L,
      length(chrB$phase_unresolved_event_ids)==1L,
      event(chrB$phase_causal_event_ids[[1L]])$pos==4L,
      event(chrB$phase_unresolved_event_ids[[1L]])$pos==83L)
  }
  stopifnot(identical(sort(a$target_ids),sort(mixed$target_ids)),
    identical(target_status(a),"eligible"), all(target(a)$primary_rank==0.5),
    all(target(a)$final_grade=="B"),
    identical(target(a)$final_grade,target(mixed)$final_grade),
    identical(target(a)$rank_within_sample_class,target(mixed)$rank_within_sample_class))
  for (item in b$explain$candidates) {
    expected <- spec$unknown_conditions[[item$result$peptide_sequence]]
    stopifnot(item$result$peptide_phase_status=="phase_dependent",
      item$result$technical_eligibility=="not_evaluated", item$result$primary_rank==0.5,
      item$vaccine_selection$status=="unselected", length(item$result$phase_supporting_origin_ids)==0L)
    for (o in item$origins) {
      positions <- vapply(Filter(function(e) e$event_id %in% unlist(o$phase_causal_event_ids),
        item$events), `[[`, 0L,"pos")
      stopifnot(identical(sort(positions),as.integer(unlist(expected$causal_positions))),
        o$phase_conditions[[1L]]$relation==expected$relation,
        length(o$phase_conditions[[1L]]$event_ids)==2L,
        any(vapply(o$phase_context,function(p) p$relation=="UNKNOWN",TRUE)))
    }
  }
  for (id in c("CLOSURE-B-cis","CLOSURE-B-trans")) {
    z <- target(saved[[id]])
    stopifnot(all(z$peptide_phase_status=="resolved"), all(lengths(z$phase_conditions)==0L),
      all(z$technical_eligibility=="eligible"), all(z$primary_rank==0.5))
  }

  export <- b$export
  q <- read.delim(file.path(export$path,"pmhc_queries.tsv"),stringsAsFactors=FALSE)
  wanted <- q$peptide_sequence %in% names(spec$unknown_conditions)
  stopifnot(sum(wanted)==6L)
  ids <- target(b)$candidate_id
  predictions <- data.frame(schema_version="1.0.0", peptide_sequence=q$peptide_sequence[wanted],
    scope="peptide_hla",mhc_key=q$mhc_key[wanted],task="external:phase_replay",provider="PHASE-CONTROL",
    predictor_version="1",model_version="fixture-1",run_id="fixed",metric="controlled_score",
    metric_kind="raw_score",metric_semantics="raw",score="0.6",score_direction="higher_is_better",
    unit="unitless",status="evaluated",reason="",source_row=paste0("CONTROL:",seq_len(sum(wanted))))
  prediction_path <- file.path(b$dir,"external.tsv")
  write.table(predictions,prediction_path,sep="\t",quote=TRUE,row.names=FALSE)
  analysis <- neo_analyze_external(b$project,prediction_path,policy=list(mode="evidence_only"))
  report <- neo_report_bundle(b$project,dir=file.path(b$dir,"report"),analyses=list(analysis),
    candidate_id=ids)
  cands <- report$tables$pmhc_candidates
  pmhc <- report$tables$pmhc_predictions
  ext <- pmhc[pmhc$source=="External" & pmhc$record_kind=="measurement",]
  stopifnot(setequal(ext$candidate_id,ids),all(ext$raw_score==0.6),
    all(cands$peptide_phase_status=="phase_dependent"),all(lengths(cands$phase_conditions)==1L))
  # The two standardized exports use saved fields for both JSON and TSV.
  tsv <- read.delim(file.path(report$path,"pmhc_candidates.tsv"),check.names=FALSE)
  native_tsv <- read.delim(file.path(b$path,"results/candidates.tsv"),check.names=FALSE)
  native_json <- jsonlite::read_json(file.path(b$path,"results/candidates.json"))
  graph_json <- jsonlite::read_json(file.path(export$path,"annotations.json"))
  stopifnot(all(tsv$peptide_phase_status=="phase_dependent"),
    all(native_tsv$peptide_phase_status[match(ids,native_tsv$candidate_id)]=="phase_dependent"))
  for (id in ids) {
    js <- Filter(function(c)c$candidate_id==id,native_json)[[1L]]
    g <- Filter(function(c)c$candidate_id==id,graph_json$candidates)[[1L]]
    tr <- tsv[match(id,tsv$candidate_id),]
    stopifnot(identical(js$phase_conditions,g$phase_conditions),
      identical(js$phase_conditions,jsonlite::fromJSON(tr$phase_conditions,simplifyVector=FALSE)))
  }
  source(file.path(checkout,"inst/examples/report-html.R"))
  suppressWarnings(write_neo_report_html(b$project,file.path(b$dir,"private.html"),
    analyses=list(analysis),candidate_id=ids,privacy="private",confirm_private=TRUE))
  write_neo_report_html(b$project,file.path(b$dir,"share.html"),analyses=list(analysis),candidate_id=ids)
  suppressWarnings(write_neo_report_html(a$project,file.path(a$dir,"private.html"),
    candidate_id=a$target_ids,privacy="private",confirm_private=TRUE))
  # A changed phase condition for the same saved project/candidate changes
  # review evidence, regardless of changes to ranking or prediction values.
  altered <- report$tables
  relation <- altered$pmhc_candidates$phase_conditions[[1L]][[1L]]$relation
  altered$pmhc_candidates$phase_conditions[[1L]][[1L]]$relation <-
    if (relation == "cis") "trans" else "cis"
  seed <- Neoantimon2:::review_payload(report$tables,report$manifest)
  changed <- Neoantimon2:::review_payload(altered,report$manifest)
  stopifnot(identical(seed$project_identity,changed$project_identity),
    seed$evidence[[1L]]$evidence_sha256!=changed$evidence[[1L]]$evidence_sha256)
  updated_path <- file.path(b$dir, "phase-evidence-change.html")
  initial <- paste(readLines(file.path(b$dir, "private.html"), warn = FALSE), collapse = "\n")
  open <- '<script id="report-data" type="application/json">'
  a_pos <- stringi::stri_locate_first_fixed(initial, open)[1L, 2L] + 1L
  rest <- stringi::stri_sub(initial, a_pos)
  z_pos <- stringi::stri_locate_first_fixed(rest, "</script>")[1L, 1L]
  stopifnot(!anyNA(c(a_pos, z_pos)))
  payload <- jsonlite::fromJSON(substr(rest, 1L, z_pos - 1L), simplifyVector = FALSE)
  changed_id <- altered$pmhc_candidates$candidate_id[[1L]]
  ix <- match(changed_id, vapply(payload$tables$pmhc_candidates, `[[`, "", "candidate_id"))
  before_phase <- Neoantimon2:::review_payload(payload$tables, report$manifest)
  payload$tables$pmhc_candidates[[ix]]$phase_conditions <- altered$pmhc_candidates$phase_conditions[[1L]]
  after_phase <- Neoantimon2:::review_payload(payload$tables, report$manifest)
  hash <- function(seed) vapply(seed$evidence, `[[`, "", "evidence_sha256")
  changed_indices <- which(hash(before_phase) != hash(after_phase))
  stopifnot(length(changed_indices)==1L,
    after_phase$evidence[[changed_indices]]$candidate_id==changed_id)
  at <- match(changed_id, vapply(payload$review$evidence, `[[`, "", "candidate_id"))
  payload$review$evidence[[at]] <- after_phase$evidence[[changed_indices]]
  writeLines(paste0(substr(initial, 1L, a_pos - 1L), Neoantimon2:::html_report_json(payload),
    stringi::stri_sub(rest, z_pos)), updated_path, useBytes = TRUE)
  record(list(candidate_id = changed_id), file.path(b$dir, "phase-evidence-change.json"))
  if (length(args)==5L) {
    old <- readRDS(args[[5L]])
    for (id in names(saved)) {
      join <- intersect(old[[id]]$target_ids,saved[[id]]$target_ids)
      stopifnot(setequal(join,old[[id]]$target_ids))
    }
  }
  saveRDS(list(analysis_id=analysis$analysis_id,project_path=b$path,
    results=neo_external_results(analysis)),file.path(b$dir,"external-reopen.rds"))

  variant_input <- function(name, input, transform) {
    lines <- readLines(file.path(fixture,input))
    h <- startsWith(lines,"#")
    path <- file.path(out,paste0(name,".vcf"))
    writeLines(c(lines[h],transform(lines[!h])),path)
    path
  }
  case <- cases[["CLOSURE-B-unknown"]]
  vcf <- case$vcfs[[1L]]$path
  expected <- spec$cases[["CLOSURE-B-unknown"]]$targets
  same_phase <- function(s) {
    cols <- c("candidate_id","peptide_phase_status","phase_conditions",
      "phase_supporting_origin_ids","phase_conditional_origin_ids")
    stopifnot(identical(unname(as.list(target(s)[cols])),unname(as.list(target(b)[cols]))),
      identical(sort(s$origins$origin_id),sort(b$origins$origin_id)),s$selected==0L)
  }
  same_phase(run_case(case,expected,"unknown-without-PS",
    variant_input("unknown-without-PS",vcf,function(x)sub("0/1$","0|1",x))))
  same_phase(run_case(case,expected,"unknown-reversed",
    variant_input("unknown-reversed",vcf,rev)))
  no_dna <- run_case(case,expected,"unknown-no-DNA-policy",dna=FALSE)
  stopifnot(no_dna$selected==0L,all(target(no_dna)$peptide_phase_status=="phase_dependent"))
  down <- cases[["CLOSURE-A-conditional-only"]]
  keep_chrB <- variant_input("downstream-no-DNA-policy", down$vcfs[[1L]]$path,
    function(x)x[startsWith(x,"chrB\t")])
  no_dna <- run_case(down,list("MKACDFGH"),"downstream-no-DNA-policy",keep_chrB,dna=FALSE)
  stopifnot(no_dna$selected==2L,all(target(no_dna)$peptide_phase_status=="phase_invariant"))
  fail <- case; fail$dna_counts$e5_A_C <- 0L
  bad <- run_case(fail,expected,"cis-DNA-failure")
  cis <- target(bad)
  stopifnot(bad$selected==0L,all(cis$technical_eligibility[cis$peptide_sequence=="MTACDFGH"]=="ineligible"))
  independent <- case; independent$reference <- down$reference
  independent$events <- c(case$events,list(down$events[[2L]]))
  independent$dna_counts$chrB_4_G_A <- 8L
  extra <- run_case(independent,expected,"independent-Origin",
    variant_input("independent-Origin",vcf,function(x)c(x,"chrB\t4\tchrB_4_G_A\tG\tA\t.\tPASS\t.\tGT\t0/1")))
  z <- target(extra)
  stopifnot(extra$selected==2L,all(z$technical_eligibility[z$peptide_sequence=="MKACDFGH"]=="eligible"),
    all(lengths(z$phase_supporting_origin_ids[z$peptide_sequence=="MKACDFGH"])==1L),
    all(lengths(z$phase_conditional_origin_ids[z$peptide_sequence=="MKACDFGH"])==2L))
  # Same target survives in the singleton context, but the alternate
  # placement can change the translation boundary or reading frame.
  for (kind in c("upstream-start-loss","upstream-frameshift")) {
    start <- kind=="upstream-start-loss"
    row <- list(event_id="u",contig="chr1",pos=if(start)1L else 3L,
      ref=if(start)"A" else "G",alt=if(start)"C" else "GT")
    e <- case
    e$events <- c(list(row),case$events[1L])
    e$targets <- list("MKACDFGH"); e$dna_counts$u <- 8L
    first <- paste(row$contig,row$pos,row$event_id,row$ref,row$alt,".","PASS",".","GT","0/1",sep="\t")
    s <- run_case(e,e$targets,kind,variant_input(kind,vcf,function(x)c(first,x[[1L]])))
    stopifnot(s$selected==0L,all(target(s)$peptide_phase_status=="undetermined"),
      all(vapply(item_origins(s),function(o)nzchar(o$peptide_phase_reason),TRUE)))
  }
  record(list(status="PASS", new_cases=names(spec$cases), control_native_rank=0.5,
    additional_cases=names(jsonlite::read_json(file.path(checkout,"scripts/development/phase-aware-selection/additional-expected.json"))$counterexamples),
    exports=list(native_tsv_json=TRUE,graphs=TRUE,report=TRUE,html=TRUE,review_hash=TRUE)),
    file.path(out,"acceptance.json"))
}
