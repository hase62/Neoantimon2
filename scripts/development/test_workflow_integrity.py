#!/usr/bin/env python3
"""Check configuration, index and reopen integrity with synthetic data."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from test_standard_workflow import report_rows, run_cli, synthetic_config


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vcf(path, sample, rows):
    path.write_text(
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        + "\n".join(rows) + "\n"
    )


def main():
    repo, out = map(lambda path: Path(path).resolve(), sys.argv[1:])
    out.mkdir()
    tumor = out / "tumor.vcf"
    normal = out / "normal.vcf"
    vcf(tumor, "NEO_T", ["chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t0/1"])
    vcf(normal, "NEO_N", [
        "chrF\t6\t.\tA\tG\t.\tPASS\t.\tGT\t1/1",
        "chrD\t4\t.\tA\t<NON_REF>\t.\tPASS\tEND=6\tGT\t0/0",
    ])
    original_input = digest(tumor)
    with (out / "normal.vcf.gz").open("wb") as stream:
        subprocess.run(["bgzip", "-c", str(normal)], stdout=stream, check=True)

    missing = out / "missing.yaml"
    missing.write_text(json.dumps({"work_dir": "absent", "mode": "sequence_only"}))
    for action, args in (("reopen", ()), ("retry-predictions", ("fresh",))):
        result = run_cli(repo, out, action, missing, *args, expected=3)
        assert "An existing project is required" in result.stderr
        assert not (out / "absent").exists()

    signatures = []
    for index in ("tbi", "csi"):
        case = out / index
        case.mkdir()
        work = case / "work"
        compressed = case / "normal.vcf.gz"
        shutil.copyfile(out / "normal.vcf.gz", compressed)
        flags = ["-C"] if index == "csi" else []
        subprocess.run(["tabix", *flags, "-p", "vcf", str(compressed)], check=True)
        entries = [{"input_id": key, "input_role": role, "sample_id": "demo",
                    "path": os.path.relpath(path, case), "vcf_sample_id": sample,
                    "binding_reason": "synthetic selected column"}
                   for key, role, path, sample in (
                       ("somatic", "somatic_vcf", tumor, "NEO_T"),
                       ("normal", "germline_vcf", compressed, "NEO_N"))]
        declaration = synthetic_config(repo, Path("work"), entries, {}, ["HLA-A*02:01"])
        for spec in declaration["core"]["resources"].values():
            spec["path"] = os.path.relpath(spec["path"], case)
        declaration["reference"] = {"cache": "offline-cache"}
        cfg = case / "workflow.yaml"
        resolved = json.dumps(declaration)
        cfg.write_text(resolved)
        for stage in ("prepare", "preflight", "run", "reopen"):
            run_cli(repo, case, stage, cfg)
        after = json.loads((work / "status-reopen.json").read_text())
        audit, = after["germline_import"]
        assert audit["records"] == 2 and audit["materialized_alleles"] == 1
        assert audit["lookup"]["index"] == f"normal.vcf.gz.{index}"
        candidates = report_rows(work, "pmhc_candidates")
        origins = report_rows(work, "origins")
        assert candidates and origins
        signatures.append((
            sorted((r["candidate_id"], r["ligand_sequence"], r["mhc_key"]) for r in candidates),
            sorted((r["origin_id"], r["wt_peptide_sequence"], r["peptide_phase_status"]) for r in origins)
        ))
        audit_path = work / "project/intermediate/germline_import.rds"
        audit_hash = digest(audit_path)
        run_cli(repo, case, "preflight", cfg)
        assert digest(audit_path) == audit_hash

        declaration["inputs"][0]["vcf_sample_id"] = "wrong-column"
        cfg.write_text(json.dumps(declaration))
        rejected = run_cli(repo, case, "preflight", cfg, expected=2)
        assert "mismatch" in rejected.stdout
        cfg.write_text(resolved)

        report = work / "report/pmhc_candidates.tsv"
        original_report = report.read_bytes()
        report.write_bytes(original_report + b"corrupt\n")
        run_cli(repo, case, "reopen", cfg, expected=3)
        rejection = json.loads((work / "status-reopen.json").read_text())
        assert rejection["status"] == "EXECUTION_FAILED"
        assert rejection["error"] == "INTEGRITY_FAILURE: Artifact pmhc_candidates.tsv"
        report.write_bytes(original_report)
        run_cli(repo, case, "reopen", cfg)
        assert digest(audit_path) == audit_hash
    assert signatures[0] == signatures[1]
    assert digest(tumor) == original_input
    (out / "verification.json").write_text(json.dumps({
        "source_sample_change_refused": True, "tampered_report_refused": True,
        "missing_project_left_absent": True,
        "relative_paths_and_offline_cache": True, "tbi_csi_candidates_and_origins_equal": True,
        "repeated_preflight_audit_unchanged": True, "candidates": signatures[0][0],
        "origins": signatures[0][1]
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
