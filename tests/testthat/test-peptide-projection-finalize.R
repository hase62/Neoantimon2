test_that("group projections retain first Origins and use bounded ordered batches", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL)"))
  first <- list(phase_status = "resolved", gene_symbol = "A",
    phase_conditions = list(list(rank = 1L, note = NA_character_)))
  second <- list(phase_status = "undetermined", gene_symbol = NULL,
    phase_conditions = list(list(rank = 1, note = "x")))
  values <- list(
    list(id = "id-z", grp = "g-2", seq = "AAAA", value = first),
    list(id = "id-a", grp = "g-1", seq = "BBBB", value = second),
    list(id = "id-z", grp = "g-0", seq = "CCCC", value = second))
  for (x in values) DBI::dbExecute(db,
    "INSERT OR IGNORE INTO grouping_pending VALUES (?,?,?,?)",
    params = list(x$id, x$grp, x$seq, list(serialize(x$value, NULL))))
  root <- tempfile("projection-finalize-")
  dir.create(file.path(root, "intermediate"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  result <- withr::with_envvar(c(NEO_WORKFLOW_PROGRESS = "1"),
    Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = root),
      byte_limit = 1, max_projection_bytes = 1000, max_projection_key_bytes = 100))
  expect_equal(result$projection_records, 2)
  expect_equal(result$projection_batches, 2)
  expect_equal(result$projection_batch_records, 1L)
  page <- DBI::dbGetQuery(db,
    "SELECT grp,id,seq,projection FROM grouping_projection ORDER BY grp,id")
  expect_identical(page$grp, c("g-1", "g-2"))
  expect_identical(page$id, c("id-a", "id-z"))
  expect_identical(page$seq, c("BBBB", "AAAA"))
  expect_identical(lapply(as.list(page$projection), unserialize), list(second, first))
  expect_equal(DBI::dbGetQuery(db, paste("SELECT count(*) AS n FROM sqlite_temp_master",
    "WHERE type='table' AND name='grouping_pending'"))$n[[1L]], 0)
})

test_that("empty group projections finalize without a fictitious record", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL)"))
  result <- Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = NULL),
    byte_limit = 1024, max_projection_bytes = 0, max_projection_key_bytes = 0)
  expect_equal(result$projection_records, 0)
  expect_equal(result$projection_batches, 0)
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_projection")$n[[1L]], 0)
})
