test_that("exact self search preserves all source rows, overlap and representation", {
  path <- tempfile(fileext = ".fa")
  headers <- c("P1|v1", "P1|v1", "P1|v2", "P2", "P3", "P4", "P5")
  proteins <- c("AAAAUAA", "AAAAUAA", "AAAU", "AU", "CAA", "aaA", "éAAA")
  writeLines(c(">P1|v1", "AA", "AAU", "AA", unlist(Map(function(h, p)
    c(paste0(">", h), p), headers[-1L], proteins[-1L]))), path)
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
    called <<- c(called, stage)
    force(code)
  }
  expect_identical(search(keys, path, "resource", "LITERAL_U", literal, time), literal)
  expect_identical(called, "self_reference_checksum")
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
