#!/usr/bin/env Rscript
# Explain the writer's SQL using the SQLite engine linked by RSQLite.
# Usage: Rscript profile_peptide_grouping_sql.R EXISTING_SYNTHETIC_STORE.sqlite
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Supply one existing synthetic Peptide SQLite store")
path <- normalizePath(args[[1L]], mustWork = TRUE)
db <- DBI::dbConnect(RSQLite::SQLite(), path, flags = RSQLite::SQLITE_RO)
on.exit(DBI::dbDisconnect(db), add = TRUE)
fixture_projection <- nrow(DBI::dbGetQuery(db, paste("SELECT name FROM sqlite_master",
  "WHERE type='table' AND name='grouping_projection'"))) == 1L
if (!fixture_projection) DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection",
  "(grp TEXT NOT NULL, id TEXT NOT NULL UNIQUE, seq TEXT, projection BLOB NOT NULL,",
  "PRIMARY KEY (grp,id)) WITHOUT ROWID"))
DBI::dbExecute(db, paste("CREATE TEMP TABLE snapshot_origin_relations",
  "(grp TEXT NOT NULL, id TEXT NOT NULL, payload BLOB NOT NULL, PRIMARY KEY (grp,id)) WITHOUT ROWID"))
DBI::dbExecute(db, "CREATE TEMP TABLE candidate_group_counts (grp TEXT PRIMARY KEY,n INTEGER NOT NULL) WITHOUT ROWID")
DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
  "(id TEXT NOT NULL,grp TEXT NOT NULL,seq TEXT,projection BLOB NOT NULL,",
  "payload_bytes INTEGER NOT NULL)"))
DBI::dbExecute(db, "CREATE INDEX temp.grouping_pending_order ON grouping_pending (grp,id,payload_bytes)")
DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_projection_explain",
  "(grp TEXT NOT NULL,id TEXT NOT NULL,seq TEXT,projection BLOB NOT NULL,",
  "PRIMARY KEY (grp,id)) WITHOUT ROWID"))
DBI::dbExecute(db, paste("CREATE TEMP TABLE projection_incoming_explain",
  "(id TEXT,grp TEXT,seq TEXT,ordinal INTEGER,projection BLOB)"))
DBI::dbExecute(db, "CREATE TEMP TABLE projection_origin_explain (id TEXT PRIMARY KEY,ordinal INTEGER)")
plans <- list(
  legacy_group_page = list(paste("SELECT grp,id,seq,origin FROM origins",
    "WHERE (grp,id)>(?,?) ORDER BY grp,id LIMIT ?"), list("", "", 256L)),
  compact_group_page = list(paste("SELECT grp,id,seq,projection FROM grouping_projection",
    "WHERE (grp,id)>(?,?) ORDER BY grp,id LIMIT ?"), list("", "", 256L)),
  projection_finalize_page = list(paste("SELECT grp,id,payload_bytes FROM grouping_pending",
    "WHERE (grp,id)>(?,?) ORDER BY grp,id LIMIT ?"), list("", "", 256L)),
  # The target is an equivalent empty TEMP table so the input fixture remains read-only.
  projection_finalize_insert = list(paste("INSERT INTO grouping_projection_explain",
    "SELECT grp,id,seq,projection FROM grouping_pending WHERE (grp,id)>(?,?) AND",
    "(grp,id)<=(?,?) AND payload_bytes=length(projection) +",
    "coalesce(length(CAST(seq AS BLOB)),0) ORDER BY grp,id"), list("", "", "z", "z")),
  projection_ingest_accepted = list(paste("INSERT INTO grouping_pending",
    "SELECT i.id,i.grp,i.seq,i.projection,length(i.projection) +",
    "coalesce(length(CAST(i.seq AS BLOB)),0) FROM projection_incoming_explain i",
    "JOIN projection_origin_explain o ON o.id=i.id AND o.ordinal=i.ordinal ORDER BY i.ordinal"), list()),
  representative = list("SELECT id,origin FROM origins WHERE id IN (?,?,?)", list("", "", "")),
  legacy_link_validation = list(paste("SELECT l.grp,l.id,l.phase_flag,o.grp,o.origin",
    "FROM candidate_origin_links l LEFT JOIN origins o ON o.id=l.id",
    "WHERE (l.grp,l.id)>(?,?) ORDER BY l.grp,l.id LIMIT 256"), list("", "")),
  compact_link_validation = list(paste("SELECT l.grp,l.id,l.phase_flag,o.grp,o.projection",
    "FROM candidate_origin_links l LEFT JOIN grouping_projection o ON o.grp=l.grp AND o.id=l.id",
    "WHERE (l.grp,l.id)>(?,?) ORDER BY l.grp,l.id LIMIT 256"), list("", "")),
  physical_origin_validation = list(paste("SELECT o.rowid,o.id,o.grp,o.origin,p.id,p.projection",
    "FROM origins o LEFT JOIN grouping_projection p ON p.grp=o.grp AND p.id=o.id",
    "WHERE o.rowid>? ORDER BY o.rowid LIMIT 256"), list(0)),
  legacy_snapshot_origins = list("SELECT id,grp,origin FROM origins WHERE id>? ORDER BY id LIMIT ?", list("", 256L)),
  physical_snapshot_origins = list(paste("SELECT rowid AS row_no,id,grp,origin FROM origins",
    "WHERE rowid>? ORDER BY rowid LIMIT ?"), list(0, 256L)),
  snapshot_relation_page = list(paste("SELECT id,payload FROM snapshot_origin_relations",
    "WHERE grp=? AND id>? ORDER BY id LIMIT ?"), list("", "", 256L)),
  candidate_group_count_scan = list("SELECT grp,COUNT(*) FROM candidate_origin_links GROUP BY grp", list()),
  candidate_group_count_lookup = list("SELECT grp,n FROM candidate_group_counts WHERE grp IN (?,?,?)", list("", "", "")),
  group_inventory = list("SELECT count(*) FROM (SELECT grp FROM grouping_projection GROUP BY grp)", list())
)
cat("SQLite", DBI::dbGetQuery(db, "SELECT sqlite_version() AS version")$version[[1L]],
  "group projection", if (fixture_projection) "populated synthetic table" else "empty temporary schema", "\n")
for (name in names(plans)) {
  sql <- plans[[name]][[1L]]; params <- plans[[name]][[2L]]
  cat("\n[", name, "]\n", sql, "\n", sep = "")
  plan <- if (length(params)) DBI::dbGetQuery(db, paste("EXPLAIN QUERY PLAN", sql), params = params) else
    DBI::dbGetQuery(db, paste("EXPLAIN QUERY PLAN", sql))
  print(plan, row.names = FALSE)
}
