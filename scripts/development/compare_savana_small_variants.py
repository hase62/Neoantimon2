#!/usr/bin/env python3
"""Compare the unaffected Origin projection of two SAVANA reacceptance reports."""
import argparse
import csv
import gzip
import json
import sqlite3
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

from compare_wgs_reports import SPECS, conditions, proof, require, verified_inventory


@contextmanager
def rows(inventory, table):
    path, spec = inventory[table]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        columns = [column["name"] for column in spec["columns"]]
        require(reader.fieldnames == columns, f"Invalid columns: {table}")
        yield reader


def load_projection(db, side, inventory):
    def insert(table, row, skip=()):
        keys, values = map(str.split, SPECS[table])
        key = json.dumps([row[k] for k in keys], separators=(",", ":"))
        record = {k: row.get(k) for k in values if k not in skip}
        db.execute("INSERT INTO projection VALUES (?,?,?,?)", (side, table, key, proof(record)))

    def selected(kind, value):
        return db.execute("SELECT 1 FROM selected WHERE side=? AND kind=? AND id=?",
                          (side, kind, value)).fetchone() is not None

    with rows(inventory, "origins") as stream:
        for row in stream:
            # Only altered small-variant origins are within the invariant scope.
            # Use core source links below to distinguish fusion/long-read Origins.
            if row.get("origin_type") in {"fusion", "long_read", "readthrough"}:
                continue
            db.execute("INSERT INTO possible VALUES (?,?,?)",
                       (side, row["origin_id"], json.dumps(row, separators=(",", ":"))))

    with rows(inventory, "origin_event_links") as stream:
        for row in stream:
            if row["event_domain"] != "core" or row["is_source"].lower() not in {"true", "1"}:
                continue
            if db.execute("SELECT 1 FROM possible WHERE side=? AND id=?",
                          (side, row["origin_id"])).fetchone():
                db.execute("INSERT OR IGNORE INTO selected VALUES (?,?,?)",
                           (side, "origin", row["origin_id"]))
                insert("origin_event_links", row)
    for (row,) in db.execute("""SELECT p.record FROM possible p JOIN selected s
            ON p.side=s.side AND p.id=s.id WHERE p.side=? AND s.kind='origin'""", (side,)):
        insert("origins", json.loads(row))
    with rows(inventory, "candidate_origin_links") as stream:
        for row in stream:
            if selected("origin", row["origin_id"]):
                insert("candidate_origin_links", row)
                db.execute("INSERT OR IGNORE INTO selected VALUES (?,?,?)",
                           (side, "candidate", row["candidate_id"]))
    with rows(inventory, "snv_prediction_pairs") as stream:
        for row in stream:
            if selected("origin", row["origin_id"]):
                insert("snv_prediction_pairs", row)
    with rows(inventory, "pmhc_predictions") as stream:
        for row in stream:
            if selected("candidate", row["candidate_id"]):
                # An additional fusion Origin can legitimately share this pMHC.
                insert("pmhc_predictions", row, skip=("origin_ids",))
    for kind in ("origin", "candidate"):
        require(db.execute("SELECT 1 FROM selected WHERE side=? AND kind=? LIMIT 1",
                           (side, kind)).fetchone(), f"Empty invariant {kind} projection")
    for name in ("pmhc_predictions", "snv_prediction_pairs"):
        require(db.execute("SELECT 1 FROM projection WHERE side=? AND family=? LIMIT 1",
                           (side, name)).fetchone(), f"No saved {name} in invariant projection")


def differences(db):
    return {
        str(side): dict(db.execute("""SELECT a.family, count(*) FROM projection a
            LEFT JOIN projection b ON b.side=? AND a.family=b.family AND a.key=b.key
            WHERE a.side=? AND (b.key IS NULL OR a.digest<>b.digest) GROUP BY a.family""",
                                  (1-side, side))) for side in (0, 1)
    }


def compare(args):
    a, ar, ai = verified_inventory(args.baseline_report, args.baseline_project)
    b, br, bi = verified_inventory(args.report, args.project)
    require(conditions(a, ar) == conditions(b, br), "Input, reference or predictor conditions differ")
    with tempfile.TemporaryDirectory(prefix="savana-origin-", dir=args.scratch) as temp:
        with sqlite3.connect(Path(temp) / "comparison.sqlite3") as db:
            db.executescript("""
                CREATE TABLE possible(side, id, record, PRIMARY KEY(side,id));
                CREATE TABLE selected(side, kind, id, PRIMARY KEY(side,kind,id));
                CREATE TABLE projection(side,family,key,digest,PRIMARY KEY(side,family,key));
            """)
            load_projection(db, 0, ai)
            load_projection(db, 1, bi)
            changes = differences(db)
    return {"small_variant_science": "MISMATCH" if any(changes.values()) else "MATCH",
            "report_ids": [a["report_id"], b["report_id"]], "differences": changes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("baseline-report", "baseline-project", "report", "project", "scratch"):
        parser.add_argument("--" + field, required=True, type=Path)
    csv.field_size_limit(sys.maxsize)
    try:
        result = compare(parser.parse_args())
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error, csv.Error) as exc:
        print(json.dumps({"small_variant_science": "INVALID_OR_INCOMPLETE",
                          "error": str(exc)}))
        return 2
    print(json.dumps(result))
    return 0 if result["small_variant_science"] == "MATCH" else 1


if __name__ == "__main__":
    sys.exit(main())
