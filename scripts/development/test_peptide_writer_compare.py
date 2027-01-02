#!/usr/bin/env python3
"""Focused integrity tests for the read-only synthetic writer comparator."""
import sqlite3
import tempfile
import unittest
from pathlib import Path

from compare_peptide_grouping_io import compare
from compare_peptide_writer_io import open_store


class WriterCompareTests(unittest.TestCase):
    def test_detects_payload_and_sqlite_type_changes(self):
        left, right = sqlite3.connect(":memory:"), sqlite3.connect(":memory:")
        self.addCleanup(left.close)
        self.addCleanup(right.close)
        for db in (left, right):
            db.execute("CREATE TABLE test_rows (id INTEGER, payload)")
            db.execute("INSERT INTO test_rows VALUES (?,?)", (1, b"same"))
        self.assertEqual(compare(left, right, "test_rows", "id")["status"], "MATCH")
        right.execute("UPDATE test_rows SET payload=?", (b"changed",))
        with self.assertRaisesRegex(ValueError, "differs"):
            compare(left, right, "test_rows", "id")
        right.execute("UPDATE test_rows SET payload=?", ("same",))
        with self.assertRaisesRegex(ValueError, "differs"):
            compare(left, right, "test_rows", "id")

    def test_rejects_incomplete_store_and_never_opens_for_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "synthetic.sqlite"
            with sqlite3.connect(path) as db:
                db.execute("CREATE TABLE origins (id TEXT)")
            with self.assertRaisesRegex(ValueError, "complete"):
                open_store(path)
            with sqlite3.connect(path) as db:
                for table in ("candidates", "candidate_origin_links", "occurrences",
                              "occurrence_reconstructions", "sequences", "self", "statuses"):
                    db.execute(f"CREATE TABLE {table} (id TEXT)")
            db = open_store(path)
            try:
                with self.assertRaises(sqlite3.OperationalError):
                    db.execute("INSERT INTO origins VALUES ('should-fail')")
            finally:
                db.close()


if __name__ == "__main__":
    unittest.main()
