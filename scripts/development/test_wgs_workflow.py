#!/usr/bin/env python3
"""Exercise original-VCF selection, writer interruption, and restart."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import time

from test_standard_workflow import run_cli, synthetic_config


def declaration(repo, evidence, name):
    work = evidence / name
    config = synthetic_config(repo, work, [
        {"input_id": i, "input_role": role, "sample_id": "demo", "path": str(evidence / file)}
        for i, role, file in [("tumor", "somatic_vcf", "tumor.vcf"),
                              ("normal", "germline_vcf", "normal.vcf")]
    ], {}, [])
    config["core"]["somatic_vcf_filter"] = {"mode": "pass_only"}
    yaml = evidence / (name + ".yaml")
    yaml.write_text(json.dumps(config) + "\n")
    return yaml, work


def ledger(work):
    records = []
    for path in sorted((work / "project/intermediate").glob("progress-*.jsonl")):
        for line in path.read_text().splitlines():
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError:
                # A live writer may be halfway through the last line.
                pass
    return records


def interrupted(repo, evidence, name, kind):
    yaml, work = declaration(repo, evidence, name)
    with (evidence / f"{name}-interrupted.log").open("w") as stream:
        process = subprocess.Popen([str(repo / "scripts/neoantimon2"), "preflight", str(yaml)],
                                   stdout=stream, stderr=subprocess.STDOUT)
        try:
            deadline = time.monotonic() + 180
            while not any(r["stage"] == "germline_vcf_audit" and r["status"] == "STARTED"
                          for r in ledger(work)):
                assert process.poll() is None, (name, process.returncode)
                assert time.monotonic() < deadline, name
                time.sleep(0.1)
            if kind == signal.SIGTERM:
                lock = run_cli(repo, evidence, "preflight", yaml, expected=2)
                assert "locked" in (lock.stdout + lock.stderr).lower()
            process.send_signal(kind)
            assert process.wait(timeout=10) == -kind
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()
    if kind == signal.SIGKILL:
        sources = work / "project/intermediate/event-sources"
        checked = [path for path in sources.glob("*.json")
                   if json.loads(path.read_text())["key"]["stage"] == "somatic_vcf_audit"]
        receipt, = checked
        payload = receipt.with_suffix(".rds")
        source_bytes = payload.read_bytes()
        payload.write_bytes(source_bytes + b"bad payload")
        invalid = run_cli(repo, evidence, "preflight", yaml, expected=2)
        assert "Declared checksum mismatch" in invalid.stdout
        (evidence / "tampered-source.log").write_text(invalid.stdout + invalid.stderr)
        payload.write_bytes(source_bytes)
    run_cli(repo, evidence, "preflight", yaml)
    status = json.loads((work / "status-preflight.json").read_text())
    assert status["event_count"] == 2
    assert status["somatic_vcf_import"][0]["decisions"] == {
        "ACCEPTED": 1, "EXCLUDED": 1, "UNEVALUATED": 0
    }
    assert status["germline_import"][0]["records"] == 180_001
    reused = sorted({r["stage"] for r in ledger(work) if r["status"] == "REUSED"})
    assert reused == ["germline_dependency_plan", "somatic_vcf_audit"], reused
    run_cli(repo, evidence, "run", yaml)
    report = work / "report" / "origins.tsv"
    contents = report.read_bytes()
    run_cli(repo, evidence, "reopen", yaml)
    assert contents == report.read_bytes()
    assert any(r["stage"] == "event_import_checkpoint" and r["status"] == "REUSED" for r in ledger(work))
    return {"signal": kind.name, "reused": reused, "record_count": 180_001, "event_count": 2}


def input_integrity(repo, evidence):
    yaml, work = declaration(repo, evidence, "input-integrity")
    original = evidence / "tumor.vcf"
    tumor = evidence / "isolated-tumor.vcf"
    tumor.write_bytes(original.read_bytes())
    normal = evidence / "indexed-normal.vcf.gz"
    sample = ("##fileformat=VCFv4.2\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdemo\n"
              "chrF\t4\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\n")
    with normal.open("wb") as target:
        subprocess.run(["bgzip", "-c"], input=sample.encode(), stdout=target, check=True)
    subprocess.run(["tabix", "-C", "-p", "vcf", str(normal)], check=True)
    config = json.loads(yaml.read_text())
    config["inputs"][0]["path"] = str(tumor)
    config["inputs"][1]["path"] = str(normal)
    yaml.write_text(json.dumps(config) + "\n")
    run_cli(repo, evidence, "preflight", yaml)
    index = Path(str(normal) + ".csi")
    old = index.read_bytes()
    subprocess.run(["tabix", "-f", "-C", "-m", "10", "-p", "vcf", str(normal)], check=True)
    assert index.read_bytes() != old
    changed_index = run_cli(repo, evidence, "preflight", yaml, expected=2)
    assert "Checkpoint fingerprint mismatch" in changed_index.stdout
    index.write_bytes(old)
    with tumor.open("a") as f:
        f.write("chrF\t7\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n")
    changed_source = run_cli(repo, evidence, "preflight", yaml, expected=2)
    assert "mismatch" in changed_source.stdout.lower()
    (evidence / "changed-index.log").write_text(changed_index.stdout + changed_index.stderr)
    (evidence / "changed-source.log").write_text(changed_source.stdout + changed_source.stderr)
    assert not (work / "report").exists()
    return {"same_data_changed_csi_rejected": True, "changed_source_rejected": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    evidence = args.evidence.resolve()
    repo = args.repo.resolve()
    evidence.mkdir()
    os.environ["NEO_WORKFLOW_PROGRESS"] = "1"
    header = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t"
              "FORMAT\tdemo\n")
    (evidence / "tumor.vcf").write_text(header + "chrF\t4\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
                                      "chrF\t7\t.\tC\tG\t.\tLowQual\t.\tGT\t0/1\n")
    (evidence / "normal.vcf").write_text(header + "chrF\t4\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n" +
                                       "chrF\t4\t.\tA\t.\t.\tPASS\t.\tGT\t0/0\n" * 180_000)
    matrix = {"interruptions": [interrupted(repo, evidence, "sigterm", signal.SIGTERM),
                               interrupted(repo, evidence, "sigkill", signal.SIGKILL)],
              "integrity": input_integrity(repo, evidence)}
    (evidence / "verification.json").write_text(json.dumps(matrix, indent=2) + "\n")


if __name__ == "__main__":
    main()
