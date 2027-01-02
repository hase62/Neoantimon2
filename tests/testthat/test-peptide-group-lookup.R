test_that("v4 group lookup streams all keys and detects equal-count corruption", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
    "(grp TEXT NOT NULL,id TEXT NOT NULL,seq TEXT,projection BLOB NOT NULL,",
    "PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  ids <- c(sprintf("id-%04d", 1:24), paste0("oversized-", strrep("x", 5000)), "多言語")
  groups <- c(rep("shared", 20), rep("without-candidates", 6))
  blob <- serialize(list(fixture = TRUE), NULL)
  for (i in seq_along(ids)) DBI::dbExecute(db,
    "INSERT INTO grouping_projection VALUES (?,?,?,?)",
    params = list(groups[[i]], ids[[i]], "PEPTIDE", list(blob)))
  expect_equal(n$peptide_build_group_lookup(db, 2048), length(ids))
  expect_true(n$peptide_validate_group_lookup(db, length(ids)))
  actual <- DBI::dbGetQuery(db, "SELECT grp,id FROM origin_group_lookup ORDER BY grp,id")
  expected <- DBI::dbGetQuery(db, "SELECT grp,id FROM grouping_projection ORDER BY grp,id")
  expect_identical(actual, expected)
  DBI::dbExecute(db, "DELETE FROM origin_group_lookup WHERE grp='shared' AND id='id-0001'")
  DBI::dbExecute(db, "INSERT INTO origin_group_lookup VALUES ('shared','wrong-id')")
  expect_error(n$peptide_validate_group_lookup(db), "content mismatch")
  DBI::dbExecute(db, "DELETE FROM origin_group_lookup WHERE id='wrong-id'")
  expect_error(n$peptide_validate_group_lookup(db), "inventory mismatch")
})

test_that("v4 empty lookup and invalid budget are explicit", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
    "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  expect_error(n$peptide_build_group_lookup(db, 0), "budget")
  expect_equal(n$peptide_build_group_lookup(db, 1024), 0)
  expect_true(n$peptide_validate_group_lookup(db, 0))
})

test_that("v4 fast key pages check their reported size bound", {
  n <- asNamespace("Neoantimon2")
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
    "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  DBI::dbExecute(db, "INSERT INTO grouping_projection VALUES (?,?)",
    params = list("fixture", strrep("a", 100)))
  for (cursor in c(FALSE, TRUE)) {
    plan <- DBI::dbGetQuery(db, paste("EXPLAIN QUERY PLAN", n$peptide_group_lookup_page_sql(cursor)),
      params = c(list(1024, 1024), if (cursor) list("fixture", "a") else NULL))$detail
    expect_false(any(grepl("USE TEMP B-TREE", plan, fixed = TRUE)))
    if (cursor) expect_true(any(grepl("SEARCH", plan, fixed = TRUE)))
  }
  expect_error(n$peptide_build_group_lookup(db, 8 * 1024^2, max_key_bytes = 1), "key size mismatch")
  expect_equal(DBI::dbGetQuery(db, "SELECT COUNT(*) AS n FROM origin_group_lookup")$n[[1L]], 0)
  DBI::dbExecute(db, "DROP TABLE origin_group_lookup")
  expect_equal(n$peptide_build_group_lookup(db, 8 * 1024^2, max_key_bytes = 107), 1)
  expect_true(n$peptide_validate_group_lookup(db, 1))
})

test_that("one-way lookup verification requires matching unique binary keys", {
  n <- asNamespace("Neoantimon2")
  for (schema in c(
      "(grp TEXT NOT NULL,id TEXT NOT NULL)",
      "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(id,grp)) WITHOUT ROWID",
      "(grp TEXT COLLATE NOCASE NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID",
      "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp DESC,id)) WITHOUT ROWID")) {
    db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
    DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection", schema))
    DBI::dbExecute(db, paste("CREATE TABLE origin_group_lookup",
      "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
    DBI::dbExecute(db, "INSERT INTO grouping_projection VALUES ('a','b')")
    DBI::dbExecute(db, "INSERT INTO origin_group_lookup VALUES ('a','b')")
    expect_error(n$peptide_validate_group_lookup(db, 1), "key schema mismatch")
    DBI::dbDisconnect(db)
  }
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
    "(grp TEXT NOT NULL,id TEXT NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  DBI::dbExecute(db, paste("CREATE TABLE origin_group_lookup",
    "(grp TEXT NOT NULL,id TEXT COLLATE NOCASE NOT NULL,PRIMARY KEY(grp,id)) WITHOUT ROWID"))
  DBI::dbExecute(db, "INSERT INTO grouping_projection VALUES ('a','b')")
  DBI::dbExecute(db, "INSERT INTO origin_group_lookup VALUES ('a','b')")
  expect_error(n$peptide_validate_group_lookup(db, 1), "key schema mismatch")
})
