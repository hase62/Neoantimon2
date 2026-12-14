#!/usr/bin/env python3
"""Exercise the public retry command with deterministic synthetic provider output."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import test_standard_workflow as workflow


def hashes(root):
    return {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in root.rglob("*") if path.is_file()}


def main():
    repo, evidence = map(lambda name: Path(name).resolve(), sys.argv[1:])
    evidence.mkdir()
    work = evidence / "work"
    original = evidence / "synthetic.vcf"
    original.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n"
        "chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
    )
    archive = evidence / "mock-class-i.tar.gz"
    selector = 'allele = args[args.index("-a") + 1]'
    workflow.PROVIDER = workflow.PROVIDER.replace(selector, selector + """
import os
with open(os.environ["NEO_TEST_RETRY_CALLS"], "a", encoding="utf-8") as handle:
    handle.write(allele + "\\n")
if os.environ.get("NEO_TEST_RETRY_FAIL") == allele:
    sys.exit(17)
""")
    workflow.mock_archive(archive, "netMHCpan", "4.2f", False)
    config = evidence / "workflow.yaml"
    config.write_text(json.dumps(workflow.synthetic_config(repo, work, [{
        "input_id": "tumor", "input_role": "somatic_vcf", "sample_id": "demo",
        "path": str(original), "vcf_sample_id": "tumor", "binding_reason": "synthetic",
    }], {"netmhcpan": {"archive": str(archive)}}, ["HLA-A*02:01", "HLA-B*07:02"])))
    calls = evidence / "provider-calls.txt"
    base_env = dict(os.environ, NEO_TEST_RETRY_CALLS=str(calls))
    failed = "HLA-B07:02"

    def run(action, *args, code=0, fail=None):
        env = dict(base_env)
        if fail:
            env["NEO_TEST_RETRY_FAIL"] = fail
        result = subprocess.run([str(repo / "scripts/neoantimon2"), action, str(config), *args],
                                text=True, capture_output=True, env=env, cwd=repo)
        label = "-".join((action, *args))
        (evidence / f"{label}.log").write_text(result.stdout + result.stderr)
        assert result.returncode == code, (label, result.returncode, result.stdout, result.stderr)
        return json.loads((work / f"status-{action}.json").read_text())

    for action in ("prepare", "preflight"):
        run(action)
    before_calls = len(calls.read_text().splitlines())
    first = run("run", code=4, fail=failed)
    assert first["status"] == "PARTIAL_SUCCESS", first
    subjects = work / "project" / "intermediate"
    initial = hashes(subjects / "prediction_runs")
    manifest = hashes(work / "project" / "manifest")
    reports = hashes(work / "report")
    assert sorted(calls.read_text().splitlines()[before_calls:]) == ["HLA-A02:01", failed]
    before = len(calls.read_text().splitlines())
    repaired = run("retry-predictions", "again")
    assert repaired["status"] == "SUCCESS", repaired
    assert repaired["retry_receipt"]["batches_reused"] == 1, repaired
    assert calls.read_text().splitlines()[before:] == [failed]
    assert initial == hashes(subjects / "prediction_runs")
    assert manifest == hashes(work / "project" / "manifest") and reports == hashes(work / "report")
    final = hashes(subjects / "prediction-retries" / "again" / "prediction_runs")
    assert any(name.split("/")[-1].startswith("raw-") and digest in initial.values()
               for name, digest in final.items())
    before = len(calls.read_text().splitlines())
    repeated = run("retry-predictions", "again")
    chained = run("retry-predictions", "again-2", "again")
    assert repeated["status"] == chained["status"] == "SUCCESS"
    assert chained["retry_receipt"]["batches_reused"] == 2
    assert len(calls.read_text().splitlines()) == before
    reopened = run("reopen", code=4)
    assert reopened["status"] == "PARTIAL_SUCCESS"
    (evidence / "verification.json").write_text(json.dumps({
        "original_status": first["status"], "retry_status": repaired["status"],
        "reused_batches": 1, "executed_on_retry": [failed], "chained_reused": 2,
        "original_hashes_unchanged": True, "reopen_status": reopened["status"]
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
