#!/usr/bin/env python3
"""Compare typed rows in two disposable synthetic Peptide writer stores.

The benchmark writer publishes a checksummed database and does not modify it
to add a fixture marker. Supply only outputs of benchmark_peptide_writer_io.R;
both inputs are opened read-only. Compare their index metadata and checksums
separately with R. No patient data is required for this development benchmark.
"""
import argparse
import json
import sqlite3
from pathlib import Path

from compare_peptide_grouping_io import compare


def open_store(path):
    connection = sqlite3.connect(path.resolve(strict=True).as_uri() + "?mode=ro", uri=True)
    tables = {row[0] for row in connection.execute(
        "SELECT name FROM sqlite_master WHERE type = 'table'")}
    required = {"origins", "candidates", "candidate_origin_links", "occurrences",
                "occurrence_reconstructions", "sequences", "self", "statuses"}
    if not required.issubset(tables):
        connection.close()
        raise ValueError("Not a complete synthetic Peptide writer store")
    return connection


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    left, right = open_store(args.baseline), open_store(args.candidate)
    try:
        queries = {
            "origins": ("rowid", "rowid,*"),
            "candidates": ("id", "*"),
            "candidate_origin_links": ("grp,id", "*"),
            "occurrences": ("id,ordinal", "*"),
            "occurrence_reconstructions": ("id,reconstruction", "*"),
            "sequences": ("seq", "*"),
            "self": ("seq", "*"),
            "statuses": ("ordinal", "*"),
        }
        print(json.dumps({name: compare(left, right, name, *query)
                          for name, query in queries.items()}, indent=2))
    finally:
        left.close()
        right.close()


if __name__ == "__main__":
    main()
