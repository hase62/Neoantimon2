#!/usr/bin/env python3
"""Exercise the standard CLI on synthetic inputs with mock or licensed DTU tools."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
import zipfile

LAUNCHER = b'''#!/bin/tcsh -f
setenv NMHOME /unconfigured
setenv TMPDIR /unconfigured
exec "$NMHOME/mock-provider" $*
'''
PROVIDER = """#!/usr/bin/env python3
import pathlib, sys
args = sys.argv[1:]
print("# {program} version {version}")
if args == ["-h"]:
    sys.exit(0)
assert "-BA" in args
peptides = pathlib.Path(args[args.index("{file_option}") + 1]).read_text().splitlines()
allele = args[args.index("-a") + 1]
if {class_ii}:
    print("Pos MHC Peptide Of Core Score_EL %Rank_EL Score_BA Affinity(nM) %Rank_BA")
else:
    print("Pos HLA Peptide Score_EL %Rank_EL Score_BA Aff(nM) %Rank_BA")
for index, peptide in enumerate(peptides, 1):
    if peptide in {omitted!r}:
        continue
    core = " 0 " + peptide[:9] if {class_ii} else ""
    print(f"{{index}} {{allele}} {{peptide}}{{core}} 0.5 1.2 0.42 123.0 {rank}")
"""

def mock_archive(path, program, version, class_ii, rank="2.0", omitted=()):
    files = {
        program: LAUNCHER,
        "mock-provider": PROVIDER.format(
            program=program, version=version, file_option="-f" if class_ii else "-p",
            class_ii=class_ii, rank=rank, omitted=omitted,
        ).encode(),
        "data/version": f"{program} version {version}\n".encode(),
    }
    if path.suffix == ".zip":
        with zipfile.ZipFile(path, "w") as archive:
            for name, content in files.items():
                member = zipfile.ZipInfo(f"mock/{name}")
                member.create_system = 3
                member.external_attr = (0o100700 if name == "mock-provider" else 0o100600) << 16
                archive.writestr(member, content)
    else:
        with tarfile.open(path, "w:gz") as archive:
            for name, content in files.items():
                member = tarfile.TarInfo(f"mock/{name}")
                member.size = len(content)
                member.mode = 0o700 if name == "mock-provider" else 0o600
                archive.addfile(member, io.BytesIO(content))


def run_cli(repo, evidence, *args, expected=0):
    command = [str(repo / "scripts/neoantimon2"), *map(str, args)]
    result = subprocess.run(command, cwd=repo, text=True, capture_output=True)
    (evidence / f"{args[0]}.log").write_text(result.stdout + result.stderr)
    if result.returncode != expected:
        raise RuntimeError(f"{command}: {result.returncode} != {expected}\n"
                           f"{result.stdout}\n{result.stderr}")
    return result


def synthetic_config(repo, work, inputs, predictors, hla):
    resources = {
        "genome_fasta": "genome.fa", "genome_fai": "genome.fa.fai",
        "annotation_gtf": "annotation.gtf", "transcript_fasta": "transcripts.fa",
        "protein_coding_transcript_fasta": "coding.fa", "protein_fasta": "proteins.fa",
        "selenocysteine_metadata": "sec.tsv", "mane_summary": "mane.tsv", "mane_gtf": "mane.gtf",
    }
    references = {}
    for role, name in resources.items():
        version = "GRCh38.p14" if role.startswith("genome") else "1.5" if role.startswith("mane") else "50"
        data = {"path": str(repo / "tests/fixtures/reconstruction" / name),
                "version": version, "required": True, "source": "independently authored synthetic fixture"}
        if role == "annotation_gtf":
            data["resource_id"] = "gencode_primary_assembly_all_catalogs_mane_supplemental_v1"
        references[f"reference.{role}"] = data
    config = {"work_dir": str(work), "mode": "predict" if predictors else "sequence_only",
              "samples": [{"sample_id": "demo", "patient_id": "synthetic"}],
              "inputs": inputs, "hla": {"synthetic": hla} if hla else {}, "synthetic": True,
              "core": {"resources": references, "scientific": {"genome_assembly": "GRCh38.p14"},
                       "peptides": {"class_i_lengths": [8], "class_ii_lengths": [15]}}}
    if predictors:
        config["predictors"] = predictors
    return config


def report_rows(output, table):
    with (output / "report" / f"{table}.tsv").open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def prediction_snapshot(output):
    """Capture the persisted prediction data without executing any provider."""
    root = output / "project/intermediate/prediction_runs"
    return {
        str(path.relative_to(root)): (path.stat().st_mtime_ns,
                                     hashlib.sha256(path.read_bytes()).hexdigest())
        for path in root.glob("*/*") if path.is_file()
    }


def raw_netmhcpan_rows(path):
    """Read the actual score columns in the 4.2f text format."""
    header = None
    rows = []
    for line in path.read_text().splitlines():
        tokens = line.split()
        if tokens[:3] == ["Pos", "MHC", "Peptide"]:
            header = tokens
        elif tokens and tokens[0].isdigit():
            assert header and len(tokens) >= header.index("Aff(nM)") + 1
            rows.append(dict(zip(header, tokens)))
    assert rows
    return rows


def verify_real_i(output, expected_hla, count):
    candidates = {row["candidate_id"]: row for row in report_rows(output, "pmhc_candidates")}
    origins = {row["origin_id"]: row for row in report_rows(output, "origins")}
    metrics = {"BA_nM": "nM", "BA_rank": "percent", "EL_score": "unitless", "EL_rank": "percent"}
    measured = set()
    raw_tables = {}
    for row in report_rows(output, "pmhc_predictions"):
        if row["metric"] not in metrics:
            continue
        candidate = candidates[row["candidate_id"]]
        assert row["peptide_sequence"] == candidate["ligand_sequence"]
        assert row["mhc_key"] == candidate["mhc_key"]
        assert row["provider"] == "netmhcpan" and row["predictor_version"] == "4.2f"
        assert row["unit"] == metrics[row["metric"]] and math.isfinite(float(row["raw_score"]))
        record = json.loads(row["source_record_json"])
        raw_path = record["raw_output_ref"]
        if raw_path not in raw_tables:
            raw_tables[raw_path] = raw_netmhcpan_rows(output / "project" / raw_path)
        raw = raw_tables[raw_path][record["raw_row_index"] - 1]
        assert raw["Peptide"] == row["peptide_sequence"]
        assert raw["MHC"].replace("*", "") == row["mhc_key"].replace("*", "")
        assert float(raw[record["predictor_column"]]) == float(row["raw_score"])
        key = row["candidate_id"], row["metric"]
        assert key not in measured
        measured.add(key)
    assert len(candidates) == count and len(measured) == count * len(metrics)
    assert {row["mhc_key"] for row in candidates.values()} == set(expected_hla)
    linked = set()
    structural = set()
    molecular = set()
    for row in report_rows(output, "candidate_origin_links"):
        candidate_id = row["candidate_id"]
        assert candidates[candidate_id]["ligand_sequence"] == origins[row["origin_id"]]["peptide_sequence"]
        linked.add(candidate_id)
        if origins[row["origin_id"]]["sequence_certainty"] == "STRUCTURAL_HYPOTHESIS":
            structural.add(candidate_id)
        else:
            molecular.add(candidate_id)
    assert linked == candidates.keys() and structural and molecular
    return {allele: {
        "candidates": sum(row["mhc_key"] == allele for row in candidates.values()),
        "bnd_candidates": sum(candidates[id_]["mhc_key"] == allele for id_ in structural),
        "small_variant_candidates": sum(candidates[id_]["mhc_key"] == allele for id_ in molecular),
    } for allele in expected_hla}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("repo", type=Path)
    parser.add_argument("evidence", type=Path)
    real_mode = parser.add_mutually_exclusive_group()
    real_mode.add_argument("--real-i-archive", type=Path, help="locally obtained NetMHCpan 4.2f archive")
    real_mode.add_argument("--real-ii", type=Path, help="existing verified NetMHCIIpan installation")
    parser.add_argument("--savana-135", action="store_true",
                        help="use the SAVANA 1.3.5 fixture and Class I lengths 8–12")
    arg = parser.parse_args()
    repo, evidence = arg.repo.resolve(), arg.evidence.resolve()
    evidence.mkdir()
    artifact = evidence / "long path with spaces for synthetic archives"
    artifact.mkdir()
    small, empty = artifact / "variants.vcf", artifact / "empty.vcf"
    header = ("##fileformat=VCFv4.2\n##reference=GRCh38.p14\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\tVARIANTS\n")
    # The VCF sample label deliberately differs from the project sample.
    # Both the variant and reference side are on the fixed synthetic chrF.
    small.write_text(header + "chrF\t4\tsmall\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/1\n")
    empty.write_text(header)

    def declared(path, role, column):
        return {"input_id": role, "input_role": role, "sample_id": "demo", "path": str(path),
                "vcf_sample_id": column, "version": "synthetic-v1",
                "binding_reason": "Authored synthetic test binding"}
    fixture = "savana135-model.vcf" if arg.savana_135 else "savana-bnd.vcf"
    bnd = declared(repo / "tests/fixtures/source" / fixture, "somatic_sv_vcf", "fixture-tumor")
    if arg.savana_135:
        bnd["version"] = "1.3.5"
    snv = declared(small, "somatic_vcf", "VARIANTS")
    zero = declared(empty, "somatic_vcf", "VARIANTS")
    class_i = ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"]
    class_ii = ["HLA-DRA*01:01~HLA-DRB1*01:01",
                "HLA-DQA1*05:01~HLA-DQB1*02:01", "HLA-DPA1*01:03~HLA-DPB1*04:01"]

    if arg.real_i_archive:
        tests = [("real-i-mixed", [snv, bnd],
                  {"netmhcpan": {"archive": str(arg.real_i_archive.resolve(strict=True))}},
                  class_i, "SUCCESS")]
    elif arg.real_ii:
        real = {"executable": str(arg.real_ii / "netMHCIIpan"), "model_path": str(arg.real_ii / "data")}
        tests = [("real-ii", [bnd], {"netmhciipan": real}, class_ii, "SUCCESS")]

    else:
        i, ii, partial = artifact / "mock i.zip", artifact / "mock ii.tar.gz", artifact / "mock partial.zip"
        mock_archive(i, "netMHCpan", "4.2f", False)
        mock_archive(ii, "netMHCIIpan", "4.3k", True)
        mock_archive(partial, "netMHCpan", "4.2f", False, "NA")
        # A malformed archive must be refused before any launcher is executed.
        malicious = artifact / "unsafe.zip"
        with zipfile.ZipFile(malicious, "w") as archive:
            archive.writestr("../outside", "synthetic unsafe path test")
        installer = repo / "inst/setup/install_dtu.py"
        probe = subprocess.run([os.environ.get("PYTHON", "python3"), str(installer),
                                "netmhcpan", "4.2f", str(malicious), str(artifact / "unsafe-cache")],
                               text=True, capture_output=True)
        assert probe.returncode == 1 and "Unsafe archive path" in probe.stderr

        i_request, ii_request = {"archive": str(i)}, {"archive": str(ii)}
        tests = [
            ("small-i", [snv], {"netmhcpan": i_request}, class_i, "SUCCESS"),
            ("sv-ii", [bnd], {"netmhciipan": ii_request}, class_ii, "SUCCESS"),
            ("mixed", [bnd, snv], {"netmhcpan": i_request, "netmhciipan": ii_request},
             class_i[:1] + class_ii[:1], "SUCCESS"),
            ("empty", [zero], {"netmhcpan": i_request}, class_i[:1], "NO_CANDIDATES"),
            ("no-hla", [bnd], {}, [], "SEQUENCE_ONLY"),
            ("missing-hla", [bnd], {"netmhciipan": ii_request}, class_i, "INPUT_INSUFFICIENT"),
            ("partial", [snv], {"netmhcpan": {"archive": str(partial)}}, class_i[:1], "PARTIAL_SUCCESS"),
        ]

    records = []
    for name, inputs, predictors, hla, expected in tests:
        work = evidence / name
        work.mkdir()
        config = work / "standard.yaml"
        result_dir = work / "nested result with spaces"
        declaration = synthetic_config(repo, result_dir, inputs, predictors, hla)
        if arg.savana_135:
            declaration["core"]["peptides"]["class_i_lengths"] = list(range(8, 13))
        config.write_text(json.dumps(declaration) + "\n")
        if expected == "PARTIAL_SUCCESS":
            # Prepare must refuse the missing BA rank. Install separately to
            # test the runtime's partial-success behavior with the same tool.
            run_cli(repo, work, "prepare", config, expected=2)
            assert "metric_unavailable" in (work / "prepare.log").read_text()
        else:
            run_cli(repo, work, "prepare", config)
        if expected == "INPUT_INSUFFICIENT":
            run_cli(repo, work, "preflight", config, expected=2)
            status = json.loads((result_dir / "status-preflight.json").read_text())
            assert status["status"] == expected and "HLA" in status["error"]
            records.append({"case": name, "state": expected})
            continue
        run_cli(repo, work, "preflight", config)
        code = 4 if expected == "PARTIAL_SUCCESS" else 0
        run_cli(repo, work, "run", config, expected=code)
        record = json.loads((result_dir / "status-run.json").read_text())
        assert record["status"] == expected, record
        workers = record.get("run_processes")
        if os.environ.get("NEO_WGS_RUN_PROCESSES") == "single":
            assert workers is None
        else:
            assert set(workers) == {"science", "export", "report"}
            assert all(type(pid) is int and pid > 0 for pid in workers.values())
            assert len(set(workers.values())) == 3
        report = result_dir / "report/manifest.json"
        before = report.read_bytes()
        if expected == "SUCCESS":
            scores = report_rows(result_dir, "pmhc_predictions")
            metrics = {"BA_nM", "BA_rank", "EL_score", "EL_rank"}
            actual = {(row["candidate_id"], row["metric"]) for row in scores
                      if row["metric"] in metrics and math.isfinite(float(row["raw_score"]))}
            assert len(actual) == 4 * record["candidates"]
        if any(decl["input_role"] == "somatic_sv_vcf" for decl in inputs):
            source_table = result_dir / "report/source_hypotheses.tsv"
            assert "STRUCTURAL_HYPOTHESIS" in (result_dir / "report/source_observations.tsv").read_text()
            assert "junction_nt" in source_table.read_text()
        real_i = {}
        if arg.real_i_archive:
            real_i["by_hla"] = verify_real_i(result_dir, hla, record["candidates"])
            before_reopen = prediction_snapshot(result_dir)
            assert before_reopen
        else:
            run_cli(repo, work, "run", config, expected=code)
        run_cli(repo, work, "reopen", config, expected=code)
        if arg.real_i_archive:
            assert prediction_snapshot(result_dir) == before_reopen
            real_i["prediction_artifacts_unchanged_on_reopen"] = len(before_reopen)
        reopen = json.loads((result_dir / "status-reopen.json").read_text())
        assert reopen["prediction"] == record["prediction"] and report.read_bytes() == before
        records.append({"case": name, "state": expected, "candidates": record["candidates"],
                        "origins": record["origins"], "prediction": record["prediction"],
                        **real_i})
    result = json.dumps(records, indent=2)
    (evidence / "matrix.json").write_text(result + "\n")
    print(result)


if __name__ == "__main__":
    main()
