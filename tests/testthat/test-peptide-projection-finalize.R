test_that("group projections retain first Origins and use bounded ordered batches", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
    "payload_bytes INTEGER NOT NULL)"))
  first <- list(phase_status = "resolved", gene_symbol = "A",
    phase_conditions = list(list(rank = 1L, note = NA_character_)))
  second <- list(phase_status = "undetermined", gene_symbol = NULL,
    phase_conditions = list(list(rank = 1, note = "x")))
  values <- list(
    list(id = "id-z", grp = "g-2", seq = "AAAA", value = first),
    list(id = "id-a", grp = "g-1", seq = "BBBB", value = second),
    list(id = "id-z", grp = "g-0", seq = "CCCC", value = second))
  for (x in values) {
    payload <- serialize(x$value, NULL)
    DBI::dbExecute(db, "INSERT OR IGNORE INTO grouping_pending VALUES (?,?,?,?,?)",
      params = list(x$id, x$grp, x$seq, list(payload), length(payload) + nchar(x$seq, type = "bytes")))
  }
  root <- tempfile("projection-finalize-")
  dir.create(file.path(root, "intermediate"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  result <- withr::with_envvar(c(NEO_WORKFLOW_PROGRESS = "1"),
    Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = root),
      byte_limit = 1, max_projection_bytes = 1000, max_projection_key_bytes = 100))
  expect_equal(result$projection_records, 2)
  expect_equal(result$projection_batches, 2)
  expect_equal(result$projection_batch_records, 1L)
  expect_equal(result$projection_oversized_records, 2)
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
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
    "payload_bytes INTEGER NOT NULL)"))
  result <- Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = NULL),
    byte_limit = 1024, max_projection_bytes = 0, max_projection_key_bytes = 0)
  expect_equal(result$projection_records, 0)
  expect_equal(result$projection_batches, 0)
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_projection")$n[[1L]], 0)
})

test_that("one oversized projection does not shrink every later batch", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
    "payload_bytes INTEGER NOT NULL)"))
  payloads <- rep(list(as.raw(rep(1L, 64L))), 20L)
  payloads[[2L]] <- as.raw(rep(2L, 10000L))
  for (i in seq_along(payloads)) DBI::dbExecute(db,
    "INSERT INTO grouping_pending VALUES (?,?,?,?,?)",
    params = list(sprintf("id-%03d", i), "one-group", "AAAA", list(payloads[[i]]),
      length(payloads[[i]]) + 4L))
  result <- Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = NULL),
    byte_limit = 4096, max_projection_bytes = 10000, max_projection_key_bytes = 32)
  expect_equal(result$projection_records, length(payloads))
  expect_equal(result$projection_oversized_records, 1)
  expect_lt(result$projection_batches, length(payloads))
  expect_gt(result$projection_max_batch_records, 1)
  actual <- DBI::dbGetQuery(db, "SELECT projection FROM grouping_projection ORDER BY grp,id")
  expect_identical(as.list(actual$projection), payloads)
})

test_that("incorrect projection sizes roll back the current batch", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT PRIMARY KEY, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
    "payload_bytes INTEGER NOT NULL)"))
  payload <- as.raw(rep(1L, 64L))
  DBI::dbExecute(db, "INSERT INTO grouping_pending VALUES (?,?,?,?,?)",
    params = list("id-a", "g", "AAAA", list(payload), 68L))
  DBI::dbExecute(db, "INSERT INTO grouping_pending VALUES (?,?,?,?,?)",
    params = list("id-b", "g", "AAAA", list(payload), 1L))
  expect_error(Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = NULL),
    byte_limit = 4096, max_projection_bytes = 64, max_projection_key_bytes = 8),
    "inventory or size mismatch")
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_projection")$n[[1L]], 0)
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_pending")$n[[1L]], 2)
})

test_that("duplicate IDs in different groups are rejected before publication", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
    "(id TEXT NOT NULL, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
    "payload_bytes INTEGER NOT NULL)"))
  blob <- serialize(list(status = "fixture"), NULL)
  for (group in c("g-1", "g-2")) DBI::dbExecute(db,
    "INSERT INTO grouping_pending VALUES (?,?,?,?,?)",
    params = list("same-id", group, "AAAA", list(blob), length(blob) + 4L))
  expect_error(Neoantimon2:::peptide_finalize_grouping_projection(db, list(path = NULL),
    byte_limit = 4096, max_projection_bytes = length(blob), max_projection_key_bytes = 20),
    "UNIQUE constraint failed")
  expect_equal(DBI::dbGetQuery(db, "SELECT count(*) AS n FROM grouping_pending")$n[[1L]], 2)
})

test_that("missing pending projections fail before group construction", {
  db <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(db), add = TRUE)
  DBI::dbExecute(db, "CREATE TABLE origins (id TEXT PRIMARY KEY)")
  DBI::dbExecute(db, "CREATE TEMP TABLE grouping_pending (id TEXT NOT NULL)")
  DBI::dbExecute(db, "INSERT INTO origins VALUES ('one'),('two')")
  DBI::dbExecute(db, "INSERT INTO grouping_pending VALUES ('one')")
  expect_error(Neoantimon2:::peptide_validate_projection_source_inventory(db),
    "projection source inventory mismatch")
  DBI::dbExecute(db, "INSERT INTO grouping_pending VALUES ('two')")
  expect_invisible(Neoantimon2:::peptide_validate_projection_source_inventory(db))
})
