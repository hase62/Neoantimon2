#!/usr/bin/env python3
"""Replay paired BND export with public synthetic fixtures and optional 4.2f."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path

from test_severus_snv import CLASS_I, authored_vcf, declared, raw_rows
from test_standard_workflow import mock_archive, prediction_snapshot, run_cli, synthetic_config

# Independently expected results for the two writer formats and extra junction.
EXPECTED = {
    "15": (57, 19, 8, 1),
    "15j": (243, 81, 12, 2),
    "17": (474, 158, 18, 3),
    "17j": (660, 220, 22, 4),
    "15m": (252, 84, 12, 2),
    "17m": (669, 223, 22, 4),
}
METRICS = {"BA_nM", "BA_rank", "EL_score", "EL_rank"}


def fixture_inputs(source, evidence):
    normal = evidence / "normal.vcf"
    normal.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38.p14\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "chrF\t8\tbg\tC\tT\t.\tPASS\t.\tGT\t1/1\n")
    savana_shared = (source / "savana-severus-shared.vcf").read_text()
    extra = [line for line in (source / "savana-bnd.vcf").read_text().splitlines()
             if not line.startswith("#") and line.split("\t")[2] in ("A", "B")]
    assert len(extra) == 2
    cases = {}
    for suffix, filename, tumor in (("15", "severus-v15-writer.vcf", "fixture-tumor"),
                                    ("17", "severus_somatic.vcf", "severus-tumor")):
        savana = evidence / ("savana-" + suffix + ".vcf")
        # The 1.5 writer control has an uninserted junction. Keep a second,
        # distinct SAVANA junction in both comparisons.
        shared = savana_shared.replace("ACGT" * 6, "") if suffix == "15" else savana_shared
        savana.write_text(shared + "\n".join(extra) + "\n")
        one = [declared(source / filename, "somatic_sv_vcf", tumor, "1." + suffix[1]),
               declared(normal, "germline_vcf", "NORMAL", "synthetic")]
        both = one + [declared(savana, "somatic_sv_vcf", "fixture-tumor", "synthetic")]
        cases[suffix] = one
        cases[suffix + "j"] = both
        cases[suffix + "m"] = both + [authored_vcf(evidence / ("snv-" + suffix + ".vcf"))]
    return cases


def inventory(path, kind):
    manifest = json.loads((path / "manifest.json").read_text())
    files = {}
    for item in manifest[kind]:
        file = path / item["file"]
        encoded = file.read_bytes()
        assert hashlib.sha256(encoded).hexdigest() == item["sha256"]
        if "bytes" in item:
            assert len(encoded) == item["bytes"]
        files[file.name.removesuffix(".gz")] = gzip.decompress(encoded) if file.suffix == ".gz" else encoded
    assert len(files) == len(manifest[kind])
    return files


def rows(files, name):
    with io.StringIO(files[name + ".tsv"].decode(), newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t", strict=True))


def check_case(repo, output, case, inputs, predictors):
    output.mkdir()
    work = output / "work"
    config = output / "standard.yaml"
    cfg = synthetic_config(repo, work, inputs, predictors, CLASS_I)
    cfg["core"]["peptides"] = {"classes": ["I"], "class_i_lengths": list(range(8, 13))}
    cfg["report"] = {"format": "tsv-gzip"}
    config.write_text(json.dumps(cfg, indent=2) + "\n")
    for action in ("prepare", "preflight", "run"):
        run_cli(repo, output, action, config)
    before = prediction_snapshot(work)
    manifest = (work / "report/manifest.json").read_bytes()
    run_cli(repo, output, "reopen", config)
    assert before == prediction_snapshot(work) and (work / "report/manifest.json").read_bytes() == manifest
    run, reopened = [json.loads((work / ("status-" + x + ".json")).read_text()) for x in ("run", "reopen")]
    for key in ("status", "prediction", "candidates", "origins", "report_id"):
        assert run[key] == reopened[key]
    for status in (run, reopened):
        assert status["result_validation"] == status["report_validation"] == "VERIFIED"
    tables = inventory(work / "report", "tables")
    exports = inventory(work / "project/results/export_bundle", "files")
    assert len(exports) == 10 and len(tables) == (17 if predictors else 16)
    obs, hyps = rows(tables, "source_observations"), rows(tables, "source_hypotheses")
    translated = [x for x in hyps if x["status"] == "TRANSLATED"]
    assert (run["candidates"], run["origins"], len(obs), len(translated)) == EXPECTED[case]
    protein = "MKLGKKPGKPGKP" if case.startswith("15") else "MKLGKTYVRTYVRKPGKPGKP"
    common, = (x for x in translated if json.loads(x["orf"])["protein"] == protein)
    assert len(json.loads(common["altered_transcript"])["germline_event_ids"]) == 1
    providers = {x["provider"] for x in obs if x["source_event_id"] == common["source_event_id"]}
    assert providers == ({"Severus", "SAVANA"} if case.endswith(("j", "m")) else {"Severus"})
    if case.endswith(("j", "m")):
        assert any(x["source_event_id"] != common["source_event_id"]
                   and json.loads(x["orf"])["protein"] == "MKLGKAAAAAAAAMKPGKPGKP" for x in translated)
    candidates = {x["candidate_id"]: x for x in rows(tables, "pmhc_candidates")}
    links = [(x["candidate_id"], x["origin_id"]) for x in rows(tables, "candidate_origin_links")]
    assert len(links) == len(set(links))
    assert set(links) == {(cid, oid) for cid, r in candidates.items() for oid in json.loads(r["origin_ids"])}

    scores, parsed = defaultdict(set), {}
    for row in rows(tables, "pmhc_predictions"):
        if row.get("metric") not in METRICS:
            continue
        cid, metric = row["candidate_id"], row["metric"]
        assert metric not in scores[cid] and row["prediction_status"] == "evaluated"
        detail = json.loads(row["source_record_json"])
        assert detail["predictor_version"] == "4.2f"
        path = work / "project" / detail["raw_output_ref"]
        if path not in parsed:
            parsed[path] = raw_rows(path)
        stored = parsed[path][detail["raw_row_index"] - 1]
        candidate = candidates[cid]
        assert stored["Peptide"] == candidate["peptide_sequence"]
        assert stored.get("MHC", stored.get("HLA")).replace("*", "") == candidate["mhc_key"].replace("*", "")
        value = float(row["raw_score"])
        assert math.isfinite(value) and value == float(stored[detail["predictor_column"]])
        scores[cid].add(metric)
    if predictors:
        assert before and scores.keys() == candidates.keys() and all(x == METRICS for x in scores.values())
    progress = Counter(r["stage"] for p in work.glob("cli-progress-*.jsonl")
                       for r in map(json.loads, p.read_text().splitlines()) if r["status"] == "COMPLETED")
    assert not progress["export_graph_normalize"]
    assert all(progress[k] == 2 for k in ("export_graph_links", "export_extension_annotations_normalize",
                                        "export_added_candidates_normalize", "export_added_origins_normalize"))
    return {"candidates": len(candidates), "origins": run["origins"], "source_observations": len(obs),
            "translated_hypotheses": len(translated), "four_metric_values": 4 * len(scores),
            "tables": len(tables), "export_files": len(exports), "status": run["status"]}


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("evidence", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mock", action="store_true")
    mode.add_argument("--netmhcpan", type=Path, help="local licensed macOS or Linux 4.2f archive")
    parser.add_argument("--case", action="append", choices=EXPECTED)
    args = parser.parse_args()
    repo, evidence = args.repo.resolve(), args.evidence.resolve()
    evidence.mkdir()
    predictors = {}
    if args.mock:
        archive = evidence / "mock-i.zip"
        mock_archive(archive, "netMHCpan", "4.2f", False)
        predictors = {"netmhcpan": {"archive": str(archive)}}
    elif args.netmhcpan:
        predictors = {"netmhcpan": {"archive": str(args.netmhcpan.resolve(strict=True))}}
    os.environ["NEO_WORKFLOW_PROGRESS"] = "1"
    cases = fixture_inputs(repo / "tests/fixtures/source", evidence)
    selected = args.case or ([x for x in cases if not x.endswith("m")] if args.netmhcpan else list(cases))
    result = {}
    for case in selected:
        result[case] = check_case(repo, evidence / case, case, cases[case], predictors)
        print(json.dumps({case: result[case]}), flush=True)
    (evidence / "verification.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
