test_that("exact self search preserves all source rows, overlap and representation", {
  path <- tempfile(fileext = ".fa")
  headers <- c("P1|v1", "P1|v1", "P1|v2", "P2", "P3", "P4", "P5")
  proteins <- c("AAAAUAA", "AAAAUAA", "AAAU", "AU", "CAA", "aaA", "\u00e9AAA")
  writeLines(c(">P1|v1", "AA", "AAU", "AA", unlist(Map(function(h, p)
    c(paste0(">", h), p), headers[-1L], proteins[-1L]))), path, useBytes = TRUE)
  # The previous matcher used R's native FASTA reading and regex coordinates.
  proteins[[length(proteins)]] <- tail(readLines(path), 1L)
  search <- Neoantimon2:::peptide_self_search
  keys <- c("AA", "AAA", "AU", "UAA", "AUC", "AA", "AC")
  expected <- function(key) {
    rows <- unlist(lapply(seq_along(proteins), function(i) {
      indices <- gregexpr(paste0("(?=", key, ")"), proteins[[i]], perl = TRUE)[[1L]]
      lapply(as.integer(indices[indices > 0L]), function(at) list(
        protein_id = sub("\\|.*$", "", headers[[i]]), header = headers[[i]], start_aa = at,
        end_aa = at + nchar(key) - 1L))
    }), recursive = FALSE)
    Neoantimon2:::sorted_records(rows)
  }
  literal <- search(keys, path, "resource", "LITERAL_U")
  expect_identical(names(literal), sort(unique(keys), method = "radix"))
  for (key in names(literal)) {
    expect_identical(literal[[key]]$matches, expected(key))
    expect_identical(literal[[key]]$exact_match, length(expected(key)) > 0L)
  }
  expect_identical(literal$AUC$matches, list())
  expect_identical(search(character(), path), stats::setNames(list(), character()))
  expect_identical(search("AA")$AA$status, "UNAVAILABLE")
  expect_error(search("aa", path), "translated_peptide")
  called <- character()
  time <- function(stage, code) {
    value <- force(code)
    called <<- c(called, stage)
    value
  }
  expect_identical(search(keys, path, "resource", "LITERAL_U", literal, time), literal)
  expect_identical(called, "self_reference_checksum")
  called <- character()
  expect_false(search("WC", path, progress = time)$WC$exact_match)
  expect_identical(tail(called, 1L), "self_hit_order")
  undeclared <- search(keys, path, "resource", prior = literal)
  expect_identical(undeclared$AU$status, "UNRESOLVED_RESIDUE_REPRESENTATION")
  expect_identical(undeclared$AU$exact_match, NULL)
  writeLines(c(">changed", "AAAA"), path)
  changed <- search(keys, path, "resource", "LITERAL_U", literal)
  expect_false(identical(changed$AA$reference_checksum, literal$AA$reference_checksum))
  expect_identical(changed$UAA$exact_match, FALSE)
  expect_true(all(vapply(changed$AA$matches, function(row) row$protein_id == "changed", TRUE)))
})

test_that("an explicit Class controls window enumeration before self or HLA", {
  normalize <- Neoantimon2:::peptide_policy
  enumerate <- Neoantimon2:::peptide_enumerate
  context <- peptide_test_long()
  declaration <- list(class_i_lengths = c(8L, 9L), class_ii_lengths = c(9L, 13L))
  both <- enumerate(context, normalize(declaration))$peptides
  expect_gt(length(both), 0L)
  for (class in c("I", "II")) {
    only <- enumerate(context, normalize(c(declaration, list(classes = class))))$peptides
    subset <- Filter(function(p) class %in% unlist(p$classes), both)
    subset <- lapply(subset, function(p) { p$classes <- list(class); p })
    expect_identical(only, subset)
  }
  expect_identical(enumerate(context, normalize(c(declaration, list(classes = c("II", "I")))))$peptides, both)
  expect_error(neo_config(peptides = list(classes = "III")), "Invalid peptide classes")
  expect_error(neo_config(peptides = list(classes = "I"),
    predictors = list(list(provider = "netmhciipan", task = "mhc2_binding"))),
    "outside peptides.classes")
})

test_that("supplied peptide Origins remain visible across explicit Class scopes", {
  path <- tempfile(fileext = ".fa")
  writeLines(c(">nine", "ACDEFGHIK", ">fifteen", "ACDEFGHIKLMNPQR"), path)
  run <- function(classes, hla) {
    config <- neo_config(env = character(), paths = list(run_root = tempfile()),
      peptides = list(classes = classes, class_i_lengths = 9L, class_ii_lengths = 15L))
    input <- list(input_id = "provided", input_role = "peptide_fasta", sample_id = "s", path = path)
    neo_run(neo_project(config = config, samples = data.frame(sample_id = "s", patient_id = "p"),
      hla = hla, inputs = list(input)))
  }
  hla <- list(p = c("HLA-A*02:01", "HLA-DRA*01:01~HLA-DRB1*01:01"))
  for (class in c("I", "II")) {
    p <- run(class, hla)
    candidates <- neo_results(p)
    expect_identical(candidates$hla_class, class)
    expect_equal(nrow(neo_origins(p)), 2L)
    artifact <- readRDS(Neoantimon2:::peptide_stage_path(p))
    expect_identical(names(artifact$self_matches), candidates$peptide_sequence)
    expect_identical(neo_report_bundle(p)$manifest$peptide_scope$classes, list(class))
    reopened <- neo_project(path = p$path)
    expect_identical(neo_results(reopened), candidates)
  }
  without_hla <- run("I", NULL)
  expect_equal(nrow(neo_origins(without_hla)), 2L)
  expect_equal(nrow(neo_results(without_hla)), 0L)
})

test_that("unresolved source interval lookup retains mate sides and source order", {
  rows <- list(
    list(id = "mate", sample_id = "one", contig = "chr2", pos = 200, end = 200,
      mate_contig = "chr1", mate_pos = 90),
    list(id = "local", sample_id = "one", contig = "chr1", pos = 50, end = 88),
    list(id = "separate", sample_id = "two", contig = "chr1", pos = 90, end = 90))
  index <- Neoantimon2:::peptide_deferred_index(rows)
  find <- Neoantimon2:::peptide_deferred_rows
  expect_identical(find(index, "one", "chr1", c(88, 90), c(88, 90)), rows[1:2])
  expect_identical(find(index, "one", "chr1", 91, 92), list())
  expect_identical(find(index, "two", "chr1", 90, 90), rows[3])
})
