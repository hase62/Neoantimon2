#!/usr/bin/env python3
"""Verify standard Severus and paired SNV prediction using public synthetic cases."""
import argparse
import json
import math
from pathlib import Path

from test_standard_workflow import (
    mock_archive, prediction_snapshot, report_rows, run_cli, synthetic_config,
)

CLASS_I = ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"]
CLASS_II = "HLA-DRA*01:01~HLA-DRB1*01:01"
EXPECTED = {
    ("MQPGKPGK", "MKPGKPGK"), ("QPGKPGKP", "KPGKPGKP"),
    ("MQPGKPGKP", "MKPGKPGKP"),
}


def declared(path, role, column, version):
    return {"input_id": path.name, "input_role": role, "sample_id": "demo", "path": str(path),
            "vcf_sample_id": column, "version": version,
            "binding_reason": "Explicit same-tumor assignment in the synthetic fixture"}


def authored_vcf(path, conditional=False):
    header = ("##fileformat=VCFv4.2\n##reference=GRCh38.p14\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSNV_TUMOR\n")
    first = "chrF\t4\tsnv\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
    second = "chrF\t5\tconditional\tA\tC\t.\tPASS\t.\tGT\t0/1\n" if conditional else ""
    path.write_text(header + first + second)
    return declared(path, "somatic_vcf", "SNV_TUMOR", "synthetic")


def raw_rows(path):
    header = None
    rows = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) > 3 and fields[0] == "Pos" and fields[2] == "Peptide":
            header = fields
        elif fields and fields[0].isdigit():
            assert header
            rows.append(dict(zip(header, fields)))
    return rows


def verify_pairs(output, hla):
    rows = report_rows(output, "snv_prediction_pairs")
    candidates = {x["candidate_id"]: x for x in report_rows(output, "pmhc_candidates")}
    links = {(x["candidate_id"], x["origin_id"]) for x in report_rows(output, "candidate_origin_links")}
    observations = {}
    raw_keys = set()
    for pair in rows:
        assert pair["status"] == "SUCCESS", pair
        assert (pair["mutant_sequence"], pair["wild_type_sequence"]) in EXPECTED
        assert pair["wild_type_basis"] == "REFERENCE_BASED_NORMAL"
        assert (pair["candidate_id"], pair["origin_id"]) in links
        candidate = candidates[pair["candidate_id"]]
        assert candidate["mhc_key"] == pair["mhc_key"] and candidate["ligand_sequence"] == pair["mutant_sequence"]
        for side in ("mutant", "wild_type"):
            measurements = json.loads(pair[f"{side}_evidence"])
            assert {x["metric"] for x in measurements} == {"BA_nM", "BA_rank", "EL_score", "EL_rank"}
            for measurement in measurements:
                path = measurement["raw_output_ref"]
                if path not in observations:
                    observations[path] = raw_rows(output / "project" / path)
                row = observations[path][measurement["raw_row_index"] - 1]
                assert row["Peptide"] == pair[f"{side}_sequence"]
                vendor_hla = row.get("MHC", row.get("HLA"))
                if pair["mhc_key"] == CLASS_II:
                    assert vendor_hla == "DRB1_0101"
                else:
                    assert vendor_hla.replace("*", "") == pair["mhc_key"].replace("*", "")
                assert pair["prediction_run_id"] in Path(path).parts
                metric = measurement["metric"]
                score = float(pair[f"{side}_{metric}"])
                assert math.isfinite(score) and score == float(row[measurement["predictor_column"]])
                raw_keys.add((path, measurement["raw_row_index"]))
    assert {p["mhc_key"] for p in rows} == set(hla)
    assert len(rows) == 2 * len(CLASS_I) + (1 if CLASS_II in hla else 0)
    return {"complete_pairs": len(rows), "distinct_raw_pair_rows": len(raw_keys),
            "per_hla": {allele: sum(p["mhc_key"] == allele for p in rows) for allele in hla}}


def run_case(repo, work, inputs, predictors, hla, expected=0):
    work.mkdir()
    output = work / "run with spaces"
    config = work / "standard.yaml"
    declaration = synthetic_config(repo, output, inputs, predictors, hla)
    declaration["core"]["peptides"]["class_ii_lengths"] = [9, 15]
    config.write_text(json.dumps(declaration) + "\n")
    for phase in ("prepare", "preflight"):
        run_cli(repo, work, phase, config)
    run_cli(repo, work, "run", config, expected=expected)
    snapshot = prediction_snapshot(output)
    manifest = (output / "report/manifest.json").read_bytes()
    run_cli(repo, work, "reopen", config, expected=expected)
    assert prediction_snapshot(output) == snapshot
    assert (output / "report/manifest.json").read_bytes() == manifest
    status = json.loads((output / "status-run.json").read_text())
    reopened = json.loads((output / "status-reopen.json").read_text())
    assert status["prediction"] == reopened["prediction"]
    assert status["candidates"] == reopened["candidates"] and status["origins"] == reopened["origins"]
    return output, {"candidates": status["candidates"], "origins": status["origins"],
                    "prediction": status["prediction"]["status"],
                    "snv_pairs": status["prediction"]["snv_pairs"], "unchanged_prediction_files": len(snapshot)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("repo", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--netmhcpan", type=Path, help="local licensed 4.2f archive")
    parser.add_argument("--netmhciipan", type=Path, help="existing verified 4.3k installation")
    args = parser.parse_args()
    repo, evidence = args.repo.resolve(), args.evidence.resolve()
    evidence.mkdir()
    source = repo / "tests/fixtures/source"
    severus = declared(source / "severus_somatic.vcf", "somatic_sv_vcf", "severus-tumor", "1.7")
    savana = declared(source / "savana-severus-shared.vcf", "somatic_sv_vcf", "fixture-tumor", "fixture-v1")
    snv = authored_vcf(evidence / "snv.vcf")
    conditional = authored_vcf(evidence / "conditional.vcf", True)
    if args.netmhcpan:
        archive = args.netmhcpan.resolve(strict=True)
    else:
        archive = evidence / "mock i.zip"
        mock_archive(archive, "netMHCpan", "4.2f", False)
    predictors = {"netmhcpan": {"archive": str(archive)}}
    hla = CLASS_I.copy()
    if args.netmhciipan:
        installation = args.netmhciipan.resolve(strict=True)
        predictors["netmhciipan"] = {"executable": str(installation / "netMHCIIpan"),
                                     "model_path": str(installation / "data")}
        hla.append(CLASS_II)

    output, mixed = run_case(repo, evidence / "mixed", [severus, savana, snv], predictors, hla)
    mixed.update(verify_pairs(output, hla))
    observations = report_rows(output, "source_observations")
    providers = {}
    for row in observations:
        if row["observed_status"] == "STRUCTURAL_HYPOTHESIS":
            providers.setdefault(row["source_event_id"], set()).add(row["provider"])
    assert sum(x == {"SAVANA", "Severus"} for x in providers.values()) == 2
    results = {"mixed": mixed}
    if not args.netmhcpan:
        cases = {"severus": [severus], "savana": [savana], "joint": [severus, savana],
                 "conditional": [conditional]}
        candidate_ids = {}
        for name, inputs in cases.items():
            output, summary = run_case(repo, evidence / name, inputs, predictors, hla)
            results[name] = summary
            candidate_ids[name] = {x["candidate_id"] for x in report_rows(output, "pmhc_candidates")}
            if name == "conditional":
                pairs = report_rows(output, "snv_prediction_pairs")
                assert pairs and all(p["status"] == "NOT_EVALUABLE" for p in pairs)
        assert candidate_ids["savana"] <= candidate_ids["severus"] == candidate_ids["joint"]
        output, disabled = run_case(repo, evidence / "disabled-pairs", [snv],
            {"netmhcpan": {"archive": str(archive), "options": {"snv_pairs": False}}}, CLASS_I[:1])
        assert disabled["prediction"] == "SUCCESS"
        assert disabled["snv_pairs"]["status"] == "NOT_REQUESTED"
        assert not (output / "report" / "snv_prediction_pairs.tsv").exists()
        results["disabled-pairs"] = disabled
        archive = evidence / "mock missing WT.zip"
        mock_archive(archive, "netMHCpan", "4.2f", False, omitted=("MKPGKPGK", "KPGKPGKP"))
        output, partial = run_case(repo, evidence / "missing-wt", [snv],
            {"netmhcpan": {"archive": str(archive)}}, CLASS_I[:1], expected=4)
        pairs = report_rows(output, "snv_prediction_pairs")
        assert len(pairs) == 2 and all(
            p["status"] == "PARTIAL_SUCCESS" and p["mutant_status"] == "SUCCESS" and
            p["wild_type_status"] == "FAILED" and "missing_output_row" in p["wild_type_reasons"]
            for p in pairs)
        assert partial["prediction"] == "PARTIAL_SUCCESS"
        results["missing-wt"] = partial
    (evidence / "verification.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
