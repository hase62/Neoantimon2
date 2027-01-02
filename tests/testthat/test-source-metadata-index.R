test_that("Source event indices preserve the complete ordered filter result", {
  ns <- asNamespace("Neoantimon2")
  observations <- list(first = list(source_event_id = "b", value = 1L),
    missing = list(source_event_id = NA_character_, value = 2L),
    duplicate = list(source_event_id = "b", value = 3L),
    literal = list(source_event_id = "NA", value = 4L),
    empty = list(source_event_id = "", value = 5L),
    utf8 = list(source_event_id = enc2utf8("遺伝子"), value = 6L))
  extension <- list(observations = observations,
    canonical_events = lapply(observations, function(x) c(x, list(structure = list(source_type = "other")))))
  index <- ns$source_metadata_index(extension, list(byte_batch = 8 * 1024^2))
  expect_true(is.list(index))
  for (ids in list(character(), "b", c("b", "b", "absent"), NA_character_, "NA",
      c("", "遺伝子", NA_character_))) {
    for (field in names(index)) {
      expected <- Filter(function(x) x$source_event_id %in% ids, extension[[field]])
      expect_identical(ns$source_metadata_matching(extension[[field]], ids, index[[field]]), expected)
    }
  }
  expect_false(ns$source_metadata_index(extension, list(byte_batch = 256)))
  expect_false(ns$source_metadata_index(extension,
    list(byte_batch = 8 * 1024^2, cgroup_resident_headroom_mib = 0)))
  invalid <- extension
  invalid$observations[[1L]]$source_event_id <- NULL
  expect_false(ns$source_metadata_index(invalid, list(byte_batch = 8 * 1024^2)))
})

test_that("indexed Source metadata is identical to its full scan", {
  ns <- asNamespace("Neoantimon2")
  peptide <- function(origin, event) list(origin_id = origin, source_event_id = event,
    source_type = "fusion", transcript_structure_id = paste0("structure-", event),
    orf_hypothesis_id = paste0("orf-", event))
  observation <- function(event, reads) list(source_event_id = event, support = list(junction_reads = reads))
  event <- function(id) list(source_event_id = id, structure = list(source_type = "fusion",
    genes = list(list(name = "A"), list(name = "B")),
    left = list(contig = "1", position = 10L, strand = "+"),
    right = list(contig = "2", position = 20L, strand = "-")))
  extension <- list(peptides = list(peptide("o1", "b"), peptide("o2", "a")),
    observations = list(observation("a", 1L), observation("b", 2L), observation("a", 3L)),
    canonical_events = list(event("b"), event("a")),
    hypotheses = list(list(source_event_id = "a"), list(source_event_id = "b")))
  candidate <- list(origin_ids = list("o2", "o1", "o2"))
  index <- ns$source_metadata_index(extension, list(byte_batch = 8 * 1024^2))
  for (include in c(FALSE, TRUE))
    expect_identical(ns$source_result_metadata(extension, candidate, include, metadata_index = index),
      ns$source_result_metadata(extension, candidate, include))
})
