#!/usr/bin/env python3
"""Compare all candidate and link rows in two synthetic grouping benchmarks."""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path


def open_readonly(path):
    db = sqlite3.connect(path.resolve(strict=True).as_uri() + "?mode=ro", uri=True)
    if db.execute("PRAGMA application_id").fetchone()[0] != 1313165129:
        db.close()
        raise ValueError("Input is not a marked synthetic I/O fixture")
    return db


def compare(left, right, table, keys, columns="*"):
    query = "SELECT " + columns + " FROM " + table + " ORDER BY " + keys
    a, b = left.execute(query), right.execute(query)
    count = 0
    digest = hashlib.sha256()
    while True:
        x, y = a.fetchmany(256), b.fetchmany(256)
        if (len(x) != len(y) or any(len(a) != len(b) or
                any(type(u) is not type(v) or u != v for u, v in zip(a, b))
                for a, b in zip(x, y))):
            raise ValueError(f"{table} differs at or after row {count}")
        if not x:
            return {"rows": count, "sha256": digest.hexdigest(), "status": "MATCH"}
        for row in x:
            for value in row:
                raw = value if isinstance(value, bytes) else str(value).encode("utf-8")
                digest.update(type(value).__name__.encode("ascii") + b"\0")
                digest.update(len(raw).to_bytes(8, "big")); digest.update(raw)
        count += len(x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("compact", type=Path)
    args = parser.parse_args()
    left, right = open_readonly(args.baseline), open_readonly(args.compact)
    try:
        result = {
            "origins": compare(left, right, "origins", "rowid", "rowid,*"),
            "candidates": compare(left, right, "candidates", "id"),
            "candidate_origin_links": compare(left, right, "candidate_origin_links", "grp,id"),
        }
        print(json.dumps(result, indent=2))
    finally:
        left.close(); right.close()


if __name__ == "__main__":
    main()
