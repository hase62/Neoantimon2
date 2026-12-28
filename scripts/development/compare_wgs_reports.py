#!/usr/bin/env python3
"""Read-only, disk-indexed comparison for like-for-like NetMHCpan 4.2f WGS runs."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import sys
import tempfile

CONTRACT = "result-report-0.1.0"
METRICS = {
    "BA_nM": ("mhc1_binding", "nM"), "BA_rank": ("mhc1_binding", "percent"),
    "EL_score": ("mhc1_presentation", "unitless"), "EL_rank": ("mhc1_presentation", "percent"),
}
PAIR_SCORES = {f"{side}_{metric}" for side in ("mutant", "wild_type") for metric in METRICS}
PAIR_REASONS = {"mutant_reasons", "wild_type_reasons"}
PAIR_STATUSES = {"mutant_status", "wild_type_status"}
PAIR_EVALUATION = PAIR_REASONS | PAIR_STATUSES
CORE_TABLES = {
    "pmhc_candidates", "origins", "events", "candidate_origin_links",
    "origin_event_links", "pmhc_predictions", "snv_prediction_pairs",
    "source_observations", "long_read_observations", "molecular_event_evidence",
}
SPECS = {
    "pmhc_candidates": ("candidate_id", "candidate_key sample_id patient_id analysis_context "
        "peptide_sequence ligand_sequence mhc_key hla_class n_origins origin_ids final_grade grading_status "
        "peptide_phase_status phase_supporting_origin_ids phase_conditional_origin_ids phase_conditions"),
    "origins": ("origin_id", "sample_id peptide_sequence ligand_sequence source_event_ids context_event_ids "
        "origin_type origin_identity source_domain transcript_id protein_id peptide_start_aa peptide_end_aa "
        "sequence_certainty peptide_phase_status phase_conditions wt_peptide_sequence wt_definition wt_comparison_status"),
    "events": ("event_ref", "event_id event_domain event_type event_role sample_id contig pos end ref alt "
        "record_status original_location"),
    "candidate_origin_links": ("candidate_id origin_id", "sample_id"),
    "origin_event_links": ("origin_id event_ref link_role source_field", "sample_id event_id event_domain "
        "is_source source_event_sample_id source_record_status source_set_event_refs"),
    "pmhc_predictions": ("candidate_id metric task unit provider predictor_version model_version",
        "sample_id mhc_key peptide_sequence prediction_scope prediction_status raw_score original_score_text "
        "score_direction metric_semantics origin_ids reason"),
    "snv_prediction_pairs": ("candidate_id origin_id provider task",
        "sample_id mhc_key predictor_version status reason mutant_sequence wild_type_sequence mutant_status "
        "wild_type_status mutant_reasons wild_type_reasons somatic_event_ids germline_context_ids "
        "wild_type_basis wild_type_mapping " + " ".join(f"{kind}_{m}" for kind in ("mutant", "wild_type") for m in METRICS)),
    "source_observations": ("observation_id", "source_event_id provider provider_version source_type "
        "source_record_id observed_status structure support raw_fields"),
    "source_hypotheses": ("source_event_id transcript_structure_id status observation_ids transcript_ids altered_transcript_id",
        "altered_transcript orf"),
    "long_read_observations": ("long_read_source_event_id long_read_observation_id", "provider model"),
    "molecular_event_evidence": ("event_id sample_id", "event_key source_event_role tumor normal rna cn loh purity ccf"),
}
# Extension and evidence fields appear only when present in the report's input scope.
OPTIONAL_FIELDS = {"origins": {"transcript_id", "protein_id", "phase_conditions", "context_event_ids"},
                   "molecular_event_evidence": {"event_key", "source_event_role", "tumor", "normal",
                                                "rna", "cn", "loh", "purity", "ccf"},
                   "source_hypotheses": {"altered_transcript_id", "transcript_ids", "altered_transcript", "orf"},
                   "source_observations": {"provider_version", "structure", "support", "raw_fields"},
                   "long_read_observations": {"provider", "model"}}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def token(values):
    return json.dumps(values, ensure_ascii=False, separators=(",", ":"), sort_keys=True)


def proof(values):
    return hashlib.sha256(token(values).encode("utf-8")).digest()


def ids(raw):
    # A manifest produced by jsonlite distinguishes arrays and null. Both an
    # empty container and a missing optional field contribute zero edges.
    xs = json.loads(raw) if raw else None
    if xs is None:
        return []
    require(isinstance(xs, list) and all(isinstance(x, str) and x for x in xs)
            and len(set(xs)) == len(xs), "Invalid or duplicate ID inside an array")
    return xs


def finite(x):
    return bool(x) and Decimal(x).is_finite()


def nonempty(row, fields):
    return all(row.get(k) for k in fields.split())


def verified_inventory(directory, project):
    m = load(directory / "manifest.json")
    require(m["contract"] == CONTRACT, "Unsupported report contract")
    source = project / "manifest" / "run.json"
    require(sha(source) == m["source_manifest"]["sha256"], "Source manifest hash mismatch")
    run = load(source)
    require(m["project_run_id"] == run["run_id"], "Report and project run differ")
    storage = m.get("storage")
    compressed = storage is not None
    require(not compressed or storage == {"schema_version": "result-report-storage-1.0.0",
        "format": "tsv-gzip", "compression_level": 1}, "Unsupported storage format")
    suffix = ".tsv.gz" if compressed else ".tsv"
    inventory = {}
    for entry in m["tables"]:
        name = entry["file"]
        require(Path(name).name == name and name.endswith(suffix), "Unexpected report filename")
        logical = name.removesuffix(suffix)
        f = directory / name
        require(logical not in inventory and not f.is_symlink() and f.stat().st_size == entry["bytes"]
                and sha(f) == entry["sha256"], "Report table duplicate or damaged: " + logical)
        inventory[logical] = (f, entry)
    require(CORE_TABLES <= inventory.keys(), "Required report tables missing")
    role = {x["input_role"] for x in run["input_records"]}
    require(not (role & {"somatic_sv_vcf", "transcript_scan", "nucleic_acid_fragment"})
            or "source_hypotheses" in inventory, "Source hypothesis table missing")
    return m, run, inventory


def conditions(report, run):
    def assets(records, identity):
        result = {}
        for row in records:
            key = row[identity]
            h = row["integrity"]["observed"]
            require(key not in result and h and h["algorithm"] == "sha256" and h.get("value"),
                    "Input/reference identity missing or duplicate")
            fields = ("input_role", "sample_id", "vcf_sample_id", "version", "type", "resource_id")
            result[key] = [h, {k: row[k] for k in fields if k in row}]
        return result

    cfg = run["config"]
    source = run["run_manifest"]
    native = list(report["native_run_metadata"].values())
    require(len(native) == 1 and native[0]["provider"] == "netmhcpan"
            and native[0]["predictor_version"] == "4.2f", "Expected a single NetMHCpan 4.2f run")
    cap = native[0]["capability"]
    models = cap["model_identity"]["files"]
    require(cap.get("executable_checksum") and models, "Predictor or model checksum unavailable")
    indexes = []
    for checkpoint in run["checkpoints"]:
        # The normal VCF index also appears as a declared integrity record in
        # workflows that provide it explicitly. Keep configured index records
        # and any index checkpoint output whose digest is registered.
        for item in checkpoint.get("output_records", []):
            file = item.get("path", "")
            if file.endswith((".fai", ".csi", ".tbi")):
                indexes.append((file, item["checksum"]["value"]))
    return {"inputs": assets(run["input_records"], "input_id"),
            "references": assets(run["resource_records"], "logical_name"),
            "registered_index_outputs": sorted(indexes),
            "samples": run["samples"], "hla": run["hla"], "peptide_scope": report["peptide_scope"],
            "scientific": cfg["scientific"], "sample_contexts": source["analysis_contexts"],
            "peptide_policy": cfg["peptides"], "source_policy": cfg.get("somatic_evidence"),
            "prioritization": cfg.get("somatic_priority"),
            "variant_filters": cfg.get("somatic_vcf_filter", cfg["scientific"].get("somatic_vcf_filter")),
            "predictor_task": native[0]["task"], "predictor_version": native[0]["predictor_version"],
            "predictor_options": [x.get("options") for x in cfg.get("predictors", [])],
            "predictor_executable_sha": cap["executable_checksum"],
            "predictor_model_sha": proof(sorted((f["relative_path"], f["sha256"]) for f in models)).hex()}


# Phase projections from small variants are absent on pure paired-BND
# reports. Never relax them in projects declaring a somatic small-variant input.
CORE_PHASE = {
    "pmhc_candidates": {"peptide_phase_status", "phase_supporting_origin_ids",
                        "phase_conditional_origin_ids", "phase_conditions"},
    "origins": {"peptide_phase_status"},
}


def bnd_only_inputs(run):
    roles = {item["input_role"] for item in run["input_records"]}
    return "somatic_sv_vcf" in roles and all(
        role == "somatic_sv_vcf" or role.startswith("germline_") for role in roles)


def read_tables(db, side, directory, project, need_complete):
    m, run, inventory = verified_inventory(directory, project)
    bnd_only = bnd_only_inputs(run)
    summary = Counter()
    roles = ("pmhc_candidates", "origins", "events", "candidate_origin_links")
    tables = list(roles) + [name for name in inventory if name not in roles]
    for table in tables:
        path, spec = inventory[table]
        count = 0
        read = gzip.open if path.suffix == ".gz" else open
        with read(path, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t", strict=True)
            columns = reader.fieldnames or []
            require(len(set(columns)) == len(columns), "Duplicate TSV columns: " + table)
            if spec.get("columns"):
                require(columns == [col["name"] for col in spec["columns"]], "Manifest column mismatch: " + table)
            if bnd_only and table in CORE_PHASE:
                present = CORE_PHASE[table].intersection(columns)
                require(not present or present == CORE_PHASE[table], "Incomplete phase columns: " + table)
                summary["phase_columns:" + table] = len(present)
            for row in reader:
                count += 1
                require(None not in row and None not in row.values(), "Invalid TSV record width: " + table)
                accept_row(db, side, table, row, summary, bnd_only)
        require(count == spec["rows"], "Logical row count mismatch: " + table)
        summary["table:" + table] = count
    joined = db.execute(
        """SELECT count(*) FROM item WHERE side=? AND family='pmhc_candidates'
           AND (SELECT count(*) FROM metric WHERE metric.side=item.side AND metric.candidate=item.key)=?""",
        (side, len(METRICS))).fetchone()[0]
    summary["candidates_with_all_four_metrics"] = joined
    require(db.execute("SELECT count(*) FROM expected_edge WHERE side=?", (side,)).fetchone()[0] == 0,
            "Origin links missing from report")
    if need_complete:
        require(joined == summary["table:pmhc_candidates"] > 0, "Incomplete four-metric candidate coverage")
    db.commit()
    return summary, conditions(m, run), m


def lookup(db, side, name, key):
    row = db.execute("SELECT extra FROM item WHERE side=? AND family=? AND key=?", (side, name, token([key]))).fetchone()
    require(row is not None, "Unresolved reference to " + name)
    return json.loads(row[0])


def allow_large_csv_fields():
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit //= 2


def pair_reasons(value):
    # Only these two schema columns use JSON. In held rows an omitted value,
    # blank, null and a zero-length reason array mean no evaluation reasons.
    decoded = None if value is None or value == "" else json.loads(value)
    require(decoded is None or (isinstance(decoded, list) and
            all(isinstance(reason, str) and reason for reason in decoded)),
            "Invalid SNV evaluation reasons")
    return decoded


def accept_row(db, side, table, r, summary, bnd_only=False):
    if table not in SPECS:
        return
    key_fields, value_fields = map(str.split, SPECS[table])
    opt = OPTIONAL_FIELDS.get(table, set())
    if bnd_only and table in CORE_PHASE and not CORE_PHASE[table].intersection(r):
        opt = opt | CORE_PHASE[table]
    if table == "snv_prediction_pairs" and r.get("status") != "SUCCESS":
        # Columns are inferred from the report's records. A wholly held set
        # has no evaluation columns, and a partial set can lack a score column.
        opt = opt | PAIR_SCORES
        if r.get("status") == "NOT_EVALUABLE":
            opt = opt | PAIR_EVALUATION
    if bnd_only and table == "origins":
        require(r.get("origin_type") == "fusion", "Unexpected non-fusion Origin in BND-only project")
    require(all(k in r for k in key_fields + value_fields if k not in opt)
            and bool(r[key_fields[0]]), "Missing key or required column: " + table)
    extra = []
    if table == "pmhc_candidates":
        require(nonempty(r, "sample_id peptide_sequence mhc_key") and r["hla_class"] == "I",
                "Unexpected candidate presenter")
        listed = ids(r["origin_ids"])
        require(len(listed) == int(r["n_origins"]) and listed, "Invalid candidate origins")
        extra = [r[k] for k in ("sample_id", "peptide_sequence", "mhc_key")]
        db.executemany("INSERT INTO expected_edge VALUES(?,?,?)",
                       ((side, r["candidate_id"], oid) for oid in listed))
    elif table == "origins":
        extra = [r[k] for k in ("sample_id", "peptide_sequence")]
    elif table == "events":
        extra = [r[k] for k in ("event_domain", "event_id", "sample_id")]
        summary["canonical_events"] += r["event_domain"] == "core" and r["record_status"] == "PRESERVED_SOURCE_RECORD"
    elif table in ("pmhc_predictions", "snv_prediction_pairs", "candidate_origin_links"):
        sample, sequence, hla = lookup(db, side, "pmhc_candidates", r["candidate_id"])
        require(r["sample_id"] == sample, "Candidate sample mismatch")
        if table == "candidate_origin_links":
            require(lookup(db, side, "origins", r["origin_id"]) == [sample, sequence],
                    "Candidate and Origin do not belong together")
            require(db.execute("DELETE FROM expected_edge WHERE side=? AND candidate=? AND origin=?",
                (side, r["candidate_id"], r["origin_id"])).rowcount == 1, "Undeclared or duplicate Origin link")
        else:
            require(r["mhc_key"] == hla, "Candidate HLA mismatch")
        if table == "pmhc_predictions":
            require(r["peptide_sequence"] == sequence, "Prediction peptide mismatch")
            if r["source"] != "Native" or r["record_kind"] != "measurement":
                return
            require(r["provider"] == "netmhcpan" and r["predictor_version"] == "4.2f",
                    "Unexpected prediction provider or version")
            require(r["prediction_status"] == "evaluated" and finite(r["raw_score"]),
                    "Invalid Native measurement")
            if r["metric"] in METRICS:
                require(METRICS[r["metric"]] == (r["task"], r["unit"]), "Unexpected metric task or unit")
                db.execute("INSERT INTO metric VALUES(?,?,?)", (side, token([r["candidate_id"]]), r["metric"]))
        if table == "snv_prediction_pairs":
            require(lookup(db, side, "origins", r["origin_id"]) == [sample, sequence]
                    and r["mutant_sequence"] == sequence and db.execute(
                "SELECT 1 FROM item WHERE side=? AND family='candidate_origin_links' AND key=?",
                (side, token([r["candidate_id"], r["origin_id"]]))).fetchone(), "SNV pair linked to the wrong Origin")
            require(r["status"] in {"NOT_EVALUABLE", "SUCCESS", "PARTIAL_SUCCESS", "UNSUPPORTED", "FAILED"},
                    "Unexpected SNV pair status")
            reasons = [pair_reasons(r.get(k)) for k in PAIR_REASONS]
            if r["status"] == "NOT_EVALUABLE":
                require(r["reason"] and not any(r.get(k) for k in PAIR_SCORES | PAIR_STATUSES)
                        and not any(reasons),
                        "Held SNV pair must have a reason and no evaluation")
            for key in PAIR_SCORES:
                score = r.get(key, "")
                if score or r["status"] == "SUCCESS":
                    require(finite(score), "Invalid or missing SNV score")
            if r["status"] == "SUCCESS":
                require(r["wild_type_sequence"], "SNV WT sequence missing")
            if r["status"] == "PARTIAL_SUCCESS":
                require(any(r.get(k) for k in PAIR_SCORES), "Partial SNV pair has no score")
            summary["snv_pairs:" + r["status"]] += 1
    elif table == "origin_event_links":
        require(lookup(db, side, "origins", r["origin_id"])[0] == r["sample_id"],
                "Origin and event link have different samples")
        event = lookup(db, side, "events", r["event_ref"])
        require(event == [r["event_domain"], r["event_id"], r["source_event_sample_id"]],
                "Origin/event reference mismatch")
    key = token([r.get(k, "") for k in key_fields])
    db.execute("INSERT INTO item VALUES (?,?,?,?,?)",
               (side, table, key, proof([r.get(k, "") for k in value_fields]), token(extra)))


def compare(args):
    # Python's csv parser understands RFC-style quotes and embedded newlines.
    # Keep one decoded record in memory. SQLite holds keyed hashes and joins.
    allow_large_csv_fields()
    with tempfile.TemporaryDirectory(prefix="wgs-report-compare-", dir=args.scratch) as temp:
        with sqlite3.connect(Path(temp) / "records.sqlite3") as db:
            db.executescript("""
              CREATE TABLE item(side INTEGER, family TEXT, key TEXT, digest BLOB, extra TEXT,
                                PRIMARY KEY(side,family,key)) WITHOUT ROWID;
              CREATE TABLE expected_edge(side INTEGER, candidate TEXT, origin TEXT,
                                PRIMARY KEY(side,candidate,origin)) WITHOUT ROWID;
              CREATE TABLE metric(side INTEGER, candidate TEXT, metric TEXT,
                                PRIMARY KEY(side,candidate,metric)) WITHOUT ROWID;
            """)
            a, source_a, manifest_a = read_tables(db, 0, args.baseline_report, args.baseline_project, True)
            b, source_b, manifest_b = read_tables(db, 1, args.report, args.project, True)
            condition_diffs = sorted(k for k in source_a if source_a[k] != source_b[k])
            counts = {"table:pmhc_candidates": args.candidates, "table:origins": args.origins,
                       "canonical_events": args.events, "snv_pairs:SUCCESS": args.pair_success,
                       "snv_pairs:NOT_EVALUABLE": args.pair_not_evaluable}
            count_diffs = {k: [expected, a[k], b[k]] for k, expected in counts.items()
                           if expected is not None and (a[k] != expected or b[k] != expected)}
            differences = {}
            for side, label in ((0, "baseline_missing_or_changed_in_run"),
                                (1, "run_added_or_changed_from_baseline")):
                differences[label] = dict(db.execute("""
                    SELECT a.family, count(*) FROM item a LEFT JOIN item b
                    ON b.side=? AND a.family=b.family AND a.key=b.key
                    WHERE a.side=? AND (b.digest IS NULL OR a.digest!=b.digest) GROUP BY a.family
                    """, (1-side, side)))
            exact = a == b and not condition_diffs and not count_diffs and not any(differences.values())
            return {"science": "MATCH" if exact else "MISMATCH", "baseline": a, "run": b,
                    "configured_condition_differences": condition_diffs, "expected_count_differences": count_diffs,
                    "row_differences": differences, "baseline_report_id": manifest_a["report_id"],
                    "run_report_id": manifest_b["report_id"]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline-report", "baseline-project", "report", "project", "scratch"):
        p.add_argument("--" + name, type=Path, required=True)
    for name in ("candidates", "origins", "events", "pair-success", "pair-not-evaluable"):
        p.add_argument("--" + name, type=int)
    args = p.parse_args()
    inputs = (args.baseline_report, args.baseline_project, args.report, args.project)
    if any(not path.is_dir() for path in inputs):
        print(token({"science": "PENDING_BASELINE_OR_REPORT"}))
        return 2
    try:
        report = compare(args)
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError, sqlite3.Error, csv.Error) as e:
        # Site-local diagnostic. Avoid echoing a candidate, peptide or row.
        print(token({"science": "INVALID_OR_INCOMPLETE", "diagnostic": type(e).__name__ + ": " + str(e)}))
        return 1
    print(json.dumps(report, indent=2))
    return 0 if report["science"] == "MATCH" else 1


if __name__ == "__main__":
    sys.exit(main())
