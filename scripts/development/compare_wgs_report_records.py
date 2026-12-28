#!/usr/bin/env python3
"""Compare every standard report column, including mixed Class I/II runs."""

import argparse
import csv
import gzip
import json
import re
import sqlite3
import tempfile
from pathlib import Path

from compare_wgs_reports import allow_large_csv_fields, proof, require, token, verified_inventory


def asset_view(rows, key):
    fields = ("input_role", "sample_id", "vcf_sample_id", "version", "type", "resource_id")
    result = {}
    for record in rows:
        identity = record[key]
        observed = record["integrity"]["observed"]
        require(identity not in result and observed and observed["algorithm"] == "sha256",
                "Missing or duplicate source identity")
        result[identity] = (observed, {field: record[field] for field in fields if field in record})
    return result


def predictor_roles(report):
    roles = {}
    for key, row in (report.get("native_run_metadata") or {}).items():
        capability = row["capability"]
        model_files = capability["model_identity"]["files"]
        require(key == row["run_id"] and capability.get("executable_checksum") and model_files,
                "Missing prediction identity")
        role = token((row["provider"], row["task"], row["predictor_version"], row.get("model_version"),
                      capability["executable_checksum"],
                      sorted((f["relative_path"], f["sha256"]) for f in model_files)))
        require(role not in roles.values(), "Ambiguous provider/task/model identity")
        roles[key] = role
    return roles


def scientific_configuration(report, run, roles):
    cfg = run["config"]
    policy = {key: cfg.get(key) for key in ("scientific", "peptides", "somatic_evidence",
                                           "somatic_priority", "somatic_vcf_filter", "patient_snp_self")}
    return (asset_view(run["input_records"], "input_id"),
            asset_view(run["resource_records"], "logical_name"), run["samples"], run["hla"],
            report["peptide_scope"], run["run_manifest"]["analysis_contexts"], policy,
            [r.get("options") for r in cfg.get("predictors", [])], sorted(roles.values()))


def normalized_value(value, identities):
    if isinstance(value, dict):
        return {k: normalized_value(v, identities) for k, v in value.items()}
    if isinstance(value, list):
        return [normalized_value(v, identities) for v in value]
    if isinstance(value, str):
        if value in identities:
            return identities[value]
        prefix = "intermediate/prediction_runs/"
        if value.startswith(prefix):
            run, separator, rest = value[len(prefix):].partition("/")
            if separator and run in identities:
                return prefix + identities[run] + separator + rest
    return value


def reject_json_constant(value):
    raise ValueError("Nonfinite JSON literal: " + value)


def read_rows(db, side, table, path, spec, identities, store_records=True):
    reader = gzip.open if path.suffix == ".gz" else open
    columns = [field["name"] for field in spec["columns"]]
    encoded = {field["name"] for field in spec["columns"] if field["encoding"] == "JSON"}
    encoded.add("source_record_json")
    n = 0
    allow_large_csv_fields()
    with reader(path, "rt", encoding="utf-8", newline="") as handle:
        records = csv.DictReader(handle, delimiter="\t", strict=True)
        require(records.fieldnames == columns and len(columns) == len(set(columns)),
                "Report header differs from its manifest: " + table)
        for row in records:
            n += 1
            require(None not in row and None not in row.values(), "Wrong report record width: " + table)
            if table == "pmhc_predictions":
                # This ID hashes the original run ID and report input ordinal.
                # Compare every underlying field and preserve multiplicities.
                identity = row.pop("prediction_record_id")
                require(re.fullmatch(r"report-prediction:[a-f0-9]{64}", identity),
                        "Malformed prediction report ID")
                inserted = db.execute("INSERT OR IGNORE INTO prediction_ids VALUES (?,?)", (side, identity))
                require(inserted.rowcount == 1, "Duplicate prediction report ID")
            decoded = {k: json.loads(v, parse_constant=reject_json_constant) if k in encoded and v else v for k, v in row.items()}
            if store_records:
                record = normalized_value(decoded, identities)
                db.execute("INSERT INTO records VALUES (?,?,1) ON CONFLICT(side,digest) DO UPDATE SET n=n+1",
                           (side, proof(record)))
    require(n == spec["rows"], "Record count differs from its manifest: " + table)


def compare(paths, scratch):
    left, right = [verified_inventory(*paths[i:i+2]) for i in (0, 2)]
    roles = [predictor_roles(side[0]) for side in (left, right)]
    require(scientific_configuration(*left[:2], roles[0]) == scientific_configuration(*right[:2], roles[1]),
            "Source, sample, policy or predictor identity differs")
    require(left[2].keys() == right[2].keys(), "Report inventories differ")
    keys = {role: f"predictor-{i}" for i, role in enumerate(sorted(roles[0].values()), 1)}
    identities = [{view[1]["run_id"]: "project-run", **{k: keys[v] for k, v in role.items()}}
                  for view, role in zip((left, right), roles)]
    summary = {}
    with tempfile.TemporaryDirectory(prefix="report-records-", dir=scratch) as work:
        with sqlite3.connect(Path(work) / "records.db") as db:
            db.execute("CREATE TABLE records(side INTEGER,digest BLOB,n INTEGER,PRIMARY KEY(side,digest)) WITHOUT ROWID")
            db.execute("CREATE TABLE prediction_ids(side INTEGER,id TEXT,PRIMARY KEY(side,id)) WITHOUT ROWID")
            for table, (a, a_spec) in left[2].items():
                b, b_spec = right[2][table]
                require(a_spec["columns"] == b_spec["columns"] and a_spec["rows"] == b_spec["rows"],
                        "Report schema or row count differs: " + table)
                if a_spec["sha256"] == b_spec["sha256"]:
                    read_rows(db, 0, table, a, a_spec, identities[0], store_records=False)
                    summary[table] = "IDENTICAL_BYTES"
                    continue
                require(table != "pmhc_predictions" or "experimental_yield_prediction_links" not in left[2],
                        "Use a dedicated yield-plan comparison for prediction IDs referenced by yield tables")
                db.execute("DELETE FROM records")
                for side, path, spec in ((0, a, a_spec), (1, b, b_spec)):
                    read_rows(db, side, table, path, spec, identities[side])
                different = db.execute("SELECT count(*) FROM (SELECT digest FROM records GROUP BY digest "
                                       "HAVING sum(CASE WHEN side=0 THEN n ELSE -n END)<>0)").fetchone()[0]
                require(not different, f"{different} normalized record hashes differ: {table}")
                summary[table] = "IDENTICAL_RECORDS"
    return dict(science="MATCH", columns="all except report-generated prediction ID", tables=summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline_report", type=Path)
    parser.add_argument("baseline_project", type=Path)
    parser.add_argument("candidate_report", type=Path)
    parser.add_argument("candidate_project", type=Path)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(compare((args.baseline_report, args.baseline_project, args.candidate_report,
                             args.candidate_project), args.scratch), indent=2))
