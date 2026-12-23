#!/usr/bin/env python3
"""Require verified case A before case B, with a run-bound reviewed SV exception."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check(root):
    a = load(root / "acceptance-adjudication.json")
    if a.get("case") != "A" or a.get("execution_integrity") != "VERIFIED" or a.get("input_provenance") != "VERIFIED":
        raise ValueError("A requires verified execution, accounting, and matching input provenance")
    if a.get("scientific_regression") == "MATCH":
        return "VERIFIED_EXACT_MATCH"
    if a.get("scientific_regression") != "REVIEW_REQUIRED":
        raise ValueError("A comparison unavailable or invalid")
    strict_path = root / "science-comparison.json"
    strict = load(strict_path)
    projection = load(root / "savana-small-variants.json")
    review = load(root / "savana-sv-review.json")
    if strict.get("science") != "MISMATCH" or strict.get("configured_condition_differences"):
        raise ValueError("Expected a valid strict comparison with identical configured conditions")
    ids = [strict.get("baseline_report_id"), strict.get("run_report_id")]
    if not all(ids) or projection.get("report_ids") != ids or projection.get("small_variant_science") != "MATCH":
        raise ValueError("Missing or mismatched invariant Origin comparison")
    if review.get("report_ids") != ids or review.get("strict_sha256") != hashlib.sha256(strict_path.read_bytes()).hexdigest():
        raise ValueError("SV review is not bound to this comparison")
    if not review.get("reviewer") or not review.get("reviewed_utc") or review.get("unexplained_count") != 0:
        raise ValueError("Explicit and complete SV review required")
    evidence = review.get("evidence_sha256")
    path = root / "savana-sv-differences.tsv"
    if not evidence or hashlib.sha256(path.read_bytes()).hexdigest() != evidence:
        raise ValueError("Missing or changed per-difference SV evidence")
    with path.open(encoding="utf-8", newline="") as stream:
        entries = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = ("difference_id", "old_observation", "raw_class", "new_decision",
                  "mate", "junction", "hypothesis", "origin", "candidate", "score", "evidence")
        if not set(fields) <= set(entries.fieldnames or []):
            raise ValueError("Incomplete SV reconciliation columns")
        seen = set()
        for row in entries:
            if any(not row[field] for field in fields) or row["difference_id"] in seen:
                raise ValueError("Incomplete or duplicate SV reconciliation entry")
            seen.add(row["difference_id"])
    if not seen or len(seen) != review.get("explained_count"):
        raise ValueError("SV review and reconciliation counts disagree")
    return "VERIFIED_REVIEWED_SAVANA_DELTA"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_a", type=Path)
    try:
        print(check(parser.parse_args().case_a))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        parser.exit(2, f"{exc}\n")
