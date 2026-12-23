#!/usr/bin/env python3
"""Count SV observations and candidate-bearing Origins from a complete report."""
import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def table(root, manifest, name, required):
    filenames = {item["file"] for item in manifest["tables"]}
    choices = filenames & {f"{name}.tsv", f"{name}.tsv.gz"}
    if len(choices) != 1:
        raise ValueError(f"Missing or ambiguous report table: {name}")
    path = root / choices.pop()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not required <= set(rows.fieldnames or []):
            # An empty table may only declare its minimal schema.
            if next(rows, None) is not None:
                raise ValueError(f"Unexpected columns in {name}")
        yield rows


def audit(root):
    manifest = json.loads((root / "manifest.json").read_text())
    groups = defaultdict(lambda: {name: set() for name in
        ("observations", "accepted_observations", "mate_pairs", "junctions", "oriented_junctions", "hypotheses",
         "origins_reaching_candidates", "candidates")})
    event_groups = defaultdict(set)
    with table(root, manifest, "source_observations",
               {"artifact", "provider", "observation_id", "source_event_id", "observed_status"}) as rows:
        for row in rows:
            if row["provider"] not in {"SAVANA", "Severus", "paired_breakend_vcf"}:
                continue
            artifact = json.loads(row["artifact"])
            key = (row["provider"], artifact["input_id"], row.get("provider_classification", ""),
                   row.get("provider_filters", ""), row["observed_status"])
            group = groups[key]
            group["observations"].add(row["observation_id"])
            if row["observed_status"] == "STRUCTURAL_HYPOTHESIS":
                group["accepted_observations"].add(row["observation_id"])
                group["oriented_junctions"].add(row["source_event_id"])
                group["mate_pairs"].add(tuple(sorted((row["source_record_id"], row["mate_record_id"]))))
                structure = json.loads(row["structure"])
                left, right = (structure[side] for side in ("left", "right"))
                a = (left["contig"], left["position"], left["strand"])
                b = (right["contig"], right["position"], right["strand"])
                flip = {"+": "-", "-": "+"}
                sequence = structure["insertion"]
                reverse = sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
                group["junctions"].add(min((a, b, sequence),
                    ((b[0], b[1], flip[b[2]]), (a[0], a[1], flip[a[2]]), reverse)))
                event_groups[row["source_event_id"]].add(key)

    with table(root, manifest, "source_hypotheses", {"source_event_id", "status"}) as rows:
        for row in rows:
            for key in event_groups.get(row["source_event_id"], ()):
                groups[key]["hypotheses"].add((row["source_event_id"],
                    row.get("transcript_structure_id", ""), row["status"]))

    origin_groups = defaultdict(set)
    with table(root, manifest, "origin_event_links", {"origin_id", "event_id", "event_domain", "is_source"}) as rows:
        for row in rows:
            if row["event_domain"] == "source" and row["is_source"].lower() in {"true", "1"}:
                matched = event_groups.get(row["event_id"])
                if matched:
                    origin_groups[row["origin_id"]].update(matched)

    with table(root, manifest, "candidate_origin_links", {"candidate_id", "origin_id"}) as rows:
        for row in rows:
            for key in origin_groups.get(row["origin_id"], ()):
                groups[key]["origins_reaching_candidates"].add(row["origin_id"])
                groups[key]["candidates"].add(row["candidate_id"])

    return [dict(zip(("caller", "input_id", "class", "filter", "reason"), key)) |
            {field: len(values) for field, values in group.items()}
            for key, group in sorted(groups.items())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    try:
        print(json.dumps(audit(args.report), indent=2))
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
