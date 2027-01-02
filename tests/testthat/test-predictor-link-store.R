test_that("Prediction link staging preserves order, duplicates and incompatible lists", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  n$predictor_link_store_init(db)
  ids <- as.list(c(sprintf("origin-%04d", 513:1), "origin-0001"))
  expect_true(n$predictor_link_intern(db, "candidate", ids))
  expect_true(n$predictor_link_intern(db, "candidate", ids))
  expect_identical(n$predictor_link_collect(db, "candidate"), ids)
  page_sizes <- integer()
  seen <- character()
  expect_equal(n$predictor_link_visit(db, "candidate", function(page) {
    page_sizes <<- c(page_sizes, length(page)); seen <<- c(seen, page)
  }), length(ids))
  expect_identical(as.list(seen), ids)
  expect_true(all(page_sizes <= 256L))
  different <- ids; different[[257L]] <- "changed"
  expect_false(n$predictor_link_intern(db, "candidate", different))
  expect_identical(n$predictor_link_collect(db, "candidate"), ids)
  nonstandard <- ids; nonstandard[[1L]] <- "由来"
  expect_false(n$predictor_link_intern(db, "unicode", nonstandard))
  expect_false(n$predictor_link_intern(db, "small", ids[1:3]))
  expect_error(n$predictor_link_collect(db, "missing"), "missing")
  DBI::dbExecute(db, "DELETE FROM evidence_links WHERE candidate = 'candidate' AND ordinal = 10")
  expect_error(n$predictor_link_collect(db, "candidate"), "order|count")
})

test_that("Prediction page storage preserves divergent Origin lists and old pages", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  writer <- n$predictor_store_writer(db, list(record_batch = 4L, byte_batch = 1024 * 1024))
  ids <- as.list(sprintf("origin-%04d", seq_len(513L)))
  first <- list(candidate_id = "candidate", status = "evaluated", biological_peptide_ids = ids)
  second <- first; second$biological_peptide_ids[[257L]] <- "different"
  writer$put("evidence", first)
  writer$put("evidence", second)
  writer$put("evidence", first)
  writer$index()
  result <- list()
  n$predictor_store_pages(db, "evidence", function(rows) result <<- c(result, rows), writer$largest())
  expect_identical(result, list(first, second, first))
  expect_equal(DBI::dbGetQuery(db, "SELECT SUM(linked) AS n FROM records")$n[[1L]], 2)
  expect_true(n$predictor_link_validate(db, 1, 513))
  DBI::dbExecute(db, "UPDATE evidence_links SET origin = ? WHERE ordinal = 1", params = list("由来"))
  expect_error(n$predictor_link_validate(db, 1, 513), "inventory mismatch")
  DBI::dbExecute(db, "UPDATE evidence_links SET origin = ? WHERE ordinal = 1", params = list(ids[[1L]]))
  expect_true(n$predictor_link_validate(db, 1, 513))

  old <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(old), add = TRUE)
  DBI::dbExecute(old, "CREATE TABLE pages (id INTEGER PRIMARY KEY, payload BLOB NOT NULL)")
  DBI::dbExecute(old, paste("CREATE TABLE records (ordinal INTEGER PRIMARY KEY, field TEXT NOT NULL,",
    "section INTEGER NOT NULL, candidate TEXT, state TEXT, page INTEGER NOT NULL, offset INTEGER NOT NULL)"))
  blob <- memCompress(serialize(list(first), NULL), "gzip")
  DBI::dbExecute(old, "INSERT INTO pages VALUES (1, ?)", params = list(list(blob)))
  DBI::dbExecute(old, "INSERT INTO records VALUES (1, 'evidence', 0, 'candidate', 'evaluated', 1, 1)")
  legacy <- list()
  n$predictor_store_pages(old, "evidence", function(rows) legacy <<- c(legacy, rows), length(blob))
  expect_identical(legacy, list(first))
})

test_that("Prediction evidence accepts complete link pages without an Origin array", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  writer <- n$predictor_store_writer(db, list(record_batch = 4L, byte_batch = 1024 * 1024))
  ids <- sprintf("origin-%04d", seq_len(513L))
  visits <- 0L
  source <- list(count = length(ids), visit = function(accept) {
    for (first in seq.int(1L, length(ids), by = 128L)) {
      visits <<- visits + 1L
      accept(ids[seq.int(first, min(first + 127L, length(ids)))])
    }
  })
  skeleton <- list(candidate_id = "candidate", status = "evaluated", biological_peptide_ids = list())
  writer$put("evidence", skeleton, link_source = source)
  writer$put("evidence", skeleton, link_source = source)
  expect_gt(visits, 2L)
  incomplete <- list(count = 2L, visit = function(accept) accept("origin-0001"))
  other <- skeleton; other$candidate_id <- "incomplete"
  expect_error(writer$put("evidence", other, link_source = incomplete), "count mismatch")
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM link_sets WHERE candidate = 'incomplete'")$n[[1L]], 0)
  duplicate <- list(count = 2L, visit = function(accept) accept(c("origin-0001", "origin-0001")))
  expect_error(writer$put("evidence", other, link_source = duplicate), "link page")
  conflicting <- source
  conflicting$visit <- function(accept) accept(sprintf("other-%04d", seq_len(128L)))
  expect_error(writer$put("evidence", skeleton, link_source = conflicting), "content mismatch")
  empty <- skeleton; empty$candidate_id <- "empty"
  writer$put("evidence", empty, link_source = list(count = 0L, visit = function(accept) invisible(NULL)))
  writer$index()
  expect_true(n$predictor_link_validate(db, 2, length(ids)))
  observed <- list()
  n$predictor_store_pages(db, "evidence", function(rows) observed <<- c(observed, rows), writer$largest())
  full <- skeleton; full$biological_peptide_ids <- as.list(ids)
  expect_identical(observed, list(full, full, empty))
})

test_that("grouped Prediction link validation rejects distinct corruptions", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  n$predictor_link_store_init(db)
  DBI::dbExecute(db, "CREATE TABLE records (field TEXT,candidate TEXT,linked INTEGER)")
  DBI::dbExecute(db, "INSERT INTO link_sets VALUES ('a',3),('empty',0)")
  DBI::dbExecute(db, "INSERT INTO records VALUES ('evidence','a',1),('evidence','empty',1)")
  DBI::dbExecute(db, "INSERT INTO evidence_links VALUES ('a',1,'o1'),('a',2,'o2'),('a',3,'o3')")
  expect_true(n$predictor_link_validate(db, 2, 3))
  expect_error(n$predictor_link_validate(db, 2, 4), "inventory mismatch")
  mutations <- list(
    list("UPDATE evidence_links SET ordinal=5 WHERE candidate='a' AND ordinal=2", "link set mismatch"),
    list("UPDATE evidence_links SET origin='' WHERE candidate='a' AND ordinal=1", "inventory mismatch"),
    list("UPDATE evidence_links SET origin='遺伝子' WHERE candidate='a' AND ordinal=1", "inventory mismatch"),
    list("UPDATE evidence_links SET candidate='orphan' WHERE candidate='a' AND ordinal=1", "inventory mismatch"),
    list("UPDATE link_sets SET n=-1 WHERE candidate='a'", "link set mismatch"),
    list("UPDATE link_sets SET n=2 WHERE candidate='a'", "link set mismatch"),
    list("DELETE FROM records WHERE candidate='empty'", "link set mismatch"),
    list("UPDATE records SET field='statuses' WHERE candidate='a'", "inventory mismatch"),
    list("UPDATE records SET linked=2 WHERE candidate='a'", "inventory mismatch"))
  for (mutation in mutations) {
    DBI::dbBegin(db)
    DBI::dbExecute(db, mutation[[1L]])
    expect_error(n$predictor_link_validate(db, 2, 3), mutation[[2L]])
    DBI::dbRollback(db)
    expect_true(n$predictor_link_validate(db, 2, 3))
  }
})
