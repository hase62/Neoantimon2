#!/usr/bin/env python3
"""Regression for held SNV pairs and long report records."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

import compare_wgs_report_records as records
import compare_wgs_reports as reports


def comparison_db():
    db = sqlite3.connect(":memory:")
    db.executescript("""
      CREATE TABLE item(side, family, key, digest, extra, PRIMARY KEY(side,family,key));
      CREATE TABLE records(side,digest,n,PRIMARY KEY(side,digest));
      CREATE TABLE prediction_ids(side,id,PRIMARY KEY(side,id));
    """)
    return db


class ComparatorTests(unittest.TestCase):
    def test_held_pairs(self):
        with comparison_db() as db:
            for side in (0, 1):
                db.executemany("INSERT INTO item VALUES(?,?,?,?,?)", (
                    (side, family, reports.token(key), b"", reports.token(extra))
                    for family, key, extra in (
                        ("pmhc_candidates", ["C"], ["S", "PEPTIDE", "HLA-A"]),
                        ("origins", ["O"], ["S", "PEPTIDE"]),
                        ("candidate_origin_links", ["C", "O"], ["S"]))))
            _, fields = reports.SPECS["snv_prediction_pairs"]
            row = {field: "" for field in fields.split()}
            row.update(candidate_id="C", origin_id="O", provider="netmhcpan", sample_id="S",
                       mhc_key="HLA-A", mutant_sequence="PEPTIDE", status="NOT_EVALUABLE",
                       reason="CONDITIONAL_WT", mutant_reasons="null", wild_type_reasons="null")
            counts = Counter()
            for side in (0, 1):
                for i in range(19698):
                    # Same held state, with distinct pair keys.
                    reports.accept_row(db, side, "snv_prediction_pairs", dict(row, task=str(i)), counts)
            a = db.execute("SELECT key,digest FROM item WHERE side=0 EXCEPT SELECT key,digest FROM item WHERE side=1").fetchall()
            self.assertEqual(a, [])
            self.assertEqual(counts["snv_pairs:NOT_EVALUABLE"], 2 * 19698)
            for i, value in enumerate(("", "[]", None)):
                positive = dict(row, task=f"positive-{i}", mutant_reasons=value)
                if value is None:
                    del positive["mutant_reasons"]
                reports.accept_row(db, 0, "snv_prediction_pairs", positive, counts)
            negatives = [
                {"mutant_reasons": '["FAILED_MODEL"]'}, {"wild_type_reasons": '"null"'},
                {"mutant_reasons": "["}, {"mutant_BA_nM": "0"}, {"wild_type_status": "SUCCESS"},
                {"status": "SUCCESS", "mutant_reasons": "[]"}, {"status": "PARTIAL_SUCCESS"},
            ]
            for i, update in enumerate(negatives):
                with self.subTest(update=update), self.assertRaises(ValueError):
                    reports.accept_row(db, 0, "snv_prediction_pairs",
                                       dict(row, task=f"negative-{i}", **update), counts)
            metrics = dict.fromkeys(reports.PAIR_SCORES, "0")
            success = dict(row, task="success", status="SUCCESS", wild_type_sequence="PEPTIDA",
                           mutant_status="SUCCESS", wild_type_status="SUCCESS", **metrics)
            reports.accept_row(db, 0, "snv_prediction_pairs", success, counts)
            with self.assertRaises(ValueError):
                reports.accept_row(db, 0, "snv_prediction_pairs",
                                   dict(success, task="wt-missing", wild_type_sequence=""), counts)
            reports.accept_row(db, 0, "snv_prediction_pairs",
                               dict(row, task="partial", status="PARTIAL_SUCCESS",
                                    mutant_BA_nM="15", wild_type_reasons='["TOOL_FAILED"]'), counts)
            old = db.execute("SELECT digest FROM item WHERE side=0 AND family='snv_prediction_pairs' AND key=?",
                             (reports.token(["C", "O", "netmhcpan", "0"]),)).fetchone()
            db.execute("DELETE FROM item WHERE side=1 AND family='snv_prediction_pairs' AND key=?",
                       (reports.token(["C", "O", "netmhcpan", "0"]),))
            reports.accept_row(db, 1, "snv_prediction_pairs",
                               dict(row, task="0", reason="OTHER_WT_CAUSE"), counts)
            new = db.execute("SELECT digest FROM item WHERE side=1 AND family='snv_prediction_pairs' AND key=?",
                             (reports.token(["C", "O", "netmhcpan", "0"]),)).fetchone()
            self.assertNotEqual(old, new)

    def test_long_record(self):
        columns = [{"name": "id", "encoding": "string"}, {"name": "details", "encoding": "JSON"}]
        spec = {"columns": columns, "rows": 1}
        value = ('由来\tSource\n"Record"' * 230000) + "end"
        text = json.dumps({"payload": value}, ensure_ascii=False)
        self.assertGreater(len(text.encode("utf-8")), 3 * 1024**2)
        with tempfile.TemporaryDirectory() as directory, comparison_db() as db:
            paths = [Path(directory) / "a.tsv", Path(directory) / "b.tsv.gz"]

            def write(path, row):
                opener = gzip.open if path.suffix == ".gz" else open
                with opener(path, "wt", encoding="utf-8", newline="") as stream:
                    writer = csv.writer(stream, delimiter="\t")
                    writer.writerow(["id", "details"])
                    writer.writerow(row)

            for side, path in enumerate(paths):
                write(path, ['id\t\n"quoted"', text])
                records.read_rows(db, side, "test", path, spec, {})
            count = db.execute("SELECT COUNT(DISTINCT digest) FROM records").fetchone()[0]
            self.assertEqual(count, 1)
            write(paths[1], ['id\t\n"quoted"', text.replace("end", "changed")])
            db.execute("DELETE FROM records WHERE side=1")
            records.read_rows(db, 1, "test", paths[1], spec, {})
            self.assertEqual(db.execute("SELECT COUNT(DISTINCT digest) FROM records").fetchone()[0], 2)
            for row in (["id", text[:-1]], ["id", text, "extra"], ["id"], ["id", "[NaN]"]):
                write(paths[1], row)
                with self.assertRaises(ValueError):
                    records.read_rows(db, 1, "test", paths[1], spec, {}, store_records=False)

    def test_prediction_id_uniqueness(self):
        with tempfile.TemporaryDirectory() as directory, comparison_db() as db:
            path = Path(directory) / "predictions.tsv"
            identity = "report-prediction:" + "0" * 64
            path.write_text(f"prediction_record_id\n{identity}\n{identity}\n")
            spec = {"columns": [{"name": "prediction_record_id", "encoding": "string"}], "rows": 2}
            with self.assertRaisesRegex(ValueError, "Duplicate prediction report ID"):
                records.read_rows(db, 0, "pmhc_predictions", path, spec, {})


if __name__ == "__main__":
    unittest.main(verbosity=2)
