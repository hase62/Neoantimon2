#!/usr/bin/env python3
"""Exercise the public retry command with deterministic synthetic provider output."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import test_standard_workflow as workflow

BASE_PROVIDER = workflow.PROVIDER


def hashes(root):
    return {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in root.rglob("*") if path.is_file()}


def retry_matrix(repo, evidence):
    fixture = evidence / "matrix"
    fixture.mkdir()
    models = fixture / "models"
    models.mkdir()
    model = models / "rank.txt"
    model.write_text("2.0\n")
    provider = fixture / "synthetic-predictor"
    script = BASE_PROVIDER.format(program="netMHCpan", version="4.2f",
                                  file_option="-p", class_ii=False, omitted=(), rank="2.0")
    script = script.replace('allele = args[args.index("-a") + 1]', '''
import json, os
allele = args[args.index("-a") + 1]
with open(os.environ["NEO_RETRY_MATRIX_CALLS"], "a") as log:
    log.write(json.dumps({"allele": allele, "peptides": peptides}) + "\\n")
behavior = os.environ.get("NEO_RETRY_MATRIX_BEHAVIOR")
rank = (pathlib.Path(__file__).parent / "models" / "rank.txt").read_text().strip()
if behavior == "fail":
    sys.exit(17)
''').replace('    if peptide in ():', '''
    if behavior == "omit" and allele == "HLA-B07:02" and index == 1:
        continue
    if peptide in ():''').replace("123.0 2.0", "123.0 {rank}")
    provider.write_text(script)
    provider.chmod(0o700)
    vcf = fixture / "synthetic.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n"
                   "chrF\t10\t.\tG\tC\t.\tPASS\t.\tGT\t0/1\n")

    def case(name, length=8):
        directory = fixture / name
        directory.mkdir()
        work = directory / "work"
        calls = directory / "calls.jsonl"
        cfg = directory / "workflow.yaml"
        predictor = {"executable": str(provider), "model_path": str(models),
                     "options": {"snv_pairs": False}}
        config = workflow.synthetic_config(repo, work, [{
            "input_id": "tumor", "input_role": "somatic_vcf", "sample_id": "demo",
            "path": str(vcf), "vcf_sample_id": "tumor", "binding_reason": "synthetic",
        }], {"netmhcpan": predictor}, ["HLA-A*02:01", "HLA-B*07:02"])
        config["core"]["peptides"]["class_i_lengths"] = [length]
        cfg.write_text(json.dumps(config))

        def run(action, attempt=None, expected=0, behavior=None):
            env = dict(os.environ, NEO_RETRY_MATRIX_CALLS=str(calls))
            env.pop("NEO_RETRY_MATRIX_BEHAVIOR", None)
            if behavior:
                env["NEO_RETRY_MATRIX_BEHAVIOR"] = behavior
            before = len(calls.read_text().splitlines()) if calls.exists() else 0
            args = [str(repo / "scripts/neoantimon2"), action, str(cfg)]
            if attempt:
                args.append(attempt)
            p = subprocess.run(args, cwd=repo, env=env, text=True, capture_output=True)
            (directory / f"{action}-{attempt or 'initial'}.log").write_text(p.stdout + p.stderr)
            assert p.returncode == expected, (name, action, p.returncode, p.stdout, p.stderr)
            invoked = [json.loads(row) for row in calls.read_text().splitlines()[before:]]
            return json.loads((work / f"status-{action}.json").read_text()), invoked

        run("prepare")
        run("preflight")
        return work, run

    missing, run = case("missing-row")
    partial, before = run("run", expected=4, behavior="omit")
    repaired, after = run("retry-predictions", "repair")
    b_batch = [x for x in before if x["allele"] == "HLA-B07:02"]
    assert len(b_batch) == 1 and len(b_batch[0]["peptides"]) > 1
    assert partial["status"] == "PARTIAL_SUCCESS"
    assert repaired["status"] == "SUCCESS" and repaired["retry_receipt"]["batches_reused"] == 1
    assert after == b_batch
    assert run("reopen", expected=4)[0]["status"] == "PARTIAL_SUCCESS"
    original = hashes(missing / "project" / "intermediate" / "prediction_runs")
    assert original
    yaml = missing.parent / "workflow.yaml"
    saved_yaml = yaml.read_text()
    changed_yaml = json.loads(saved_yaml)
    changed_yaml["core"]["resources"]["reference.protein_fasta"]["version"] = "changed"
    yaml.write_text(json.dumps(changed_yaml))
    config_changed, calls = run("retry-predictions", "changed-reference", expected=3)
    assert "Resume identity/fingerprint mismatch" in config_changed["error"]
    assert not calls and not (missing / "project/intermediate/prediction-retries/changed-reference").exists()
    yaml.write_text(saved_yaml)

    _, run_failed = case("all-failed")
    failed, failures = run_failed("run", expected=4, behavior="fail")
    recovered, recovered_calls = run_failed("retry-predictions", "repair")
    assert failed["status"] == "FAILED"
    assert recovered["status"] == "SUCCESS" and failures == recovered_calls
    assert recovered["retry_receipt"]["batches_reused"] == 0
    assert run_failed("reopen", expected=4)[0]["status"] == "FAILED"

    _, run_unsupported = case("unsupported-length", 3)
    unsupported, unsupported_calls = run_unsupported("run", expected=4)
    unsupported_retry, unsupported_retry_calls = run_unsupported("retry-predictions", "unavailable", expected=4)
    assert unsupported["status"] == unsupported_retry["status"] == "UNSUPPORTED"
    assert unsupported_calls == unsupported_retry_calls == []
    assert run_unsupported("reopen", expected=4)[0]["status"] == "UNSUPPORTED"

    model.write_text("3.0\n")
    changed, changed_calls = run("retry-predictions", "changed-model", expected=3)
    assert "Matching prior prediction not found" in changed["error"]
    assert changed_calls == []
    assert not (missing / "project/intermediate/prediction-retries/changed-model").exists()
    assert hashes(missing / "project/intermediate/prediction_runs") == original
    newer, new_run = case("new-model")
    new_status, _ = new_run("run")
    assert new_status["status"] == "SUCCESS"

    def ranks(work):
        return {float(r["raw_score"]) for r in workflow.report_rows(work, "pmhc_predictions")
                if r["metric"] == "BA_rank"}
    assert ranks(missing) == {2.0}
    assert ranks(newer) == {3.0}
    assert new_run("reopen")[0]["status"] == "SUCCESS"
    return {"missing_row_retried_full_allele": len(after[0]["peptides"]),
            "all_failed_retried_alleles": len(recovered_calls), "unsupported_calls": 0,
            "changed_reference_retry_exit": 3, "changed_model_retry_exit": 3,
            "separate_model_rank_before_after": [2.0, 3.0],
            "original_prediction_files_preserved": True}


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
    matrix = retry_matrix(repo, evidence)
    (evidence / "verification.json").write_text(json.dumps({
        "original_status": first["status"], "retry_status": repaired["status"],
        "reused_batches": 1, "executed_on_retry": [failed], "chained_reused": 2,
        "original_hashes_unchanged": True, "reopen_status": reopened["status"], "matrix": matrix
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
