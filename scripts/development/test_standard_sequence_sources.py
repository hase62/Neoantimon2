#!/usr/bin/env python3
"""Check the standard fragment and transcript-scan inputs with licensed DTU tools."""

import argparse
import json
import math
from pathlib import Path

from test_standard_workflow import prediction_snapshot, report_rows, synthetic_config, run_cli
from test_severus_snv import raw_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--netmhcpan", required=True, type=Path, help="licensed 4.2f archive")
    parser.add_argument("--netmhciipan", required=True, type=Path, help="configured 4.3k installation")
    args = parser.parse_args()
    repo, root = args.repo.resolve(), args.evidence.resolve()
    archive, class_two = args.netmhcpan.resolve(strict=True), args.netmhciipan.resolve(strict=True)

    root.mkdir()
    fragments = root / "fragment.tsv"
    fragment_aa = "MAKPGKPGKPGKPGKPA"
    codons = dict(M="ATG", A="GCT", K="AAA", P="CCT", G="GGG")
    coding = "".join(codons[x] for x in fragment_aa)
    reverse = coding.translate(str.maketrans("ACTG", "TGAC"))[::-1]
    fragments.write_text(
        "record_id\tgroup_id\tsequence\tstrand\treading_frame\treference_protein_id\treference_start_aa\n"
        "match\tfragment\tAUGAAACCUGGGAAACCUGGGAAACCU\t+\t1\tPF.1\t1\n"
        "changed\tfragment\tATGAAACCTGGGAAACCAGGGAAATTT\t+\t1\tPF.1\t1\n"
        f"reverse\tfragment\t{reverse}\t-\t1\t.\t.\n"
        "ambiguous\tfragment\tNNNNNN\t+\t1\t.\t.\n"
    )
    scans = root / "scan.tsv"
    scans.write_text(
        "record_id\tgroup_id\ttranscript_id\tregion\tstart_nt\tend_nt\treading_frame\n"
        "cds\tscan\tTF.1\tCDS\t.\t.\t.\n"
        "whole\tscan\tTF.1\tTRANSCRIPT\t1\t42\t1\n"
    )
    indel = root / "indel.vcf"
    indel.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38.p14\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\tTUMOR\n"
        "chrW\t6\tindel\tA\tACCC\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    )
    alleles = ["HLA-A*02:01", "HLA-DRA*01:01~HLA-DRB1*01:01"]
    inputs = [
        dict(input_id="fragment", input_role="nucleic_acid_fragment", sample_id="demo", version="synthetic", path=str(fragments)),
        dict(input_id="scan", input_role="transcript_scan", sample_id="demo", version="synthetic", path=str(scans)),
        dict(input_id="indel", input_role="somatic_vcf", sample_id="demo", version="synthetic", path=str(indel),
             vcf_sample_id="TUMOR", binding_reason="The synthetic ALT is declared as tumor-only")
    ]
    output = root / "work"
    config = synthetic_config(repo, output, inputs, {
        "netmhcpan": {"archive": str(archive)},
        "netmhciipan": {"executable": str(class_two / "netMHCIIpan"), "model_path": str(class_two / "data")}
    }, alleles)
    config["core"]["peptides"]["class_i_lengths"] = [8, 9]
    workflow = root / "standard.yaml"
    workflow.write_text(json.dumps(config, indent=2) + "\n")
    for action in ("prepare", "preflight", "run"):
        run_cli(repo, root, action, workflow)
    snapshot = prediction_snapshot(output)
    manifest = (output / "report/manifest.json").read_bytes()
    run_cli(repo, root, "reopen", workflow)
    assert prediction_snapshot(output) == snapshot
    assert (output / "report/manifest.json").read_bytes() == manifest

    origins = report_rows(output, "origins")
    def sequences(status):
        return {row["peptide_sequence"] for row in origins if row["wt_definition"] == status}
    expected_scan = {"MKPGKPGK", "KPGKPGKP", "MKPGKPGKP"}
    expected_fragment = {fragment_aa[start:start+size] for size in (8, 9, 15) for start in range(len(fragment_aa)-size+1)}
    assert expected_scan == sequences("REFERENCE_SCAN"), sequences("REFERENCE_SCAN")
    assert expected_fragment == sequences("REFERENCE_UNCOMPARABLE"), sequences("REFERENCE_UNCOMPARABLE")
    assert any(row["peptide_sequence"] == "KPGKPGKF" and row["wt_peptide_sequence"] == "KPGKPGKP"
               and row["wt_definition"] == "REFERENCE_DIFFERENT" for row in origins)
    assert "MKPPGKPG" in {row["peptide_sequence"] for row in origins}
    assert not sequences("REFERENCE_MATCH")
    observations = report_rows(output, "source_observations")
    hypotheses = report_rows(output, "source_hypotheses")
    assert len(observations) == 6
    assert "AMBIGUOUS_CODON" in {row["status"] for row in hypotheses}
    assert any((json.loads(row["orf"] or "null") or {}).get("reference_comparison") == "REFERENCE_MATCH"
               for row in hypotheses)
    candidates = {row["candidate_id"]: row for row in report_rows(output, "pmhc_candidates")}
    raw = {}
    seen = {}
    for row in report_rows(output, "pmhc_predictions"):
        metric = row["metric"]
        if metric not in ("BA_nM", "BA_rank", "EL_score", "EL_rank"):
            continue
        candidate = candidates[row["candidate_id"]]
        source = json.loads(row["source_record_json"])
        path = source["raw_output_ref"]
        if path not in raw:
            raw[path] = raw_rows(output / "project" / path)
        record = raw[path][source["raw_row_index"] - 1]
        assert record["Peptide"] == candidate["ligand_sequence"] and candidate["mhc_key"] == row["mhc_key"]
        value = float(row["raw_score"])
        assert math.isfinite(value) and value == float(record[source["predictor_column"]])
        seen.setdefault(row["candidate_id"], set()).add(metric)
    assert set(seen) == set(candidates)
    assert all(len(x) == 4 for x in seen.values())
    summary = {"status": "PASS", "candidates": len(candidates), "origins": len(origins),
               "class_i": sum(x["mhc_key"] == alleles[0] for x in candidates.values()),
               "class_ii": sum(x["mhc_key"] == alleles[1] for x in candidates.values()),
               "raw_values": sum(map(len, seen.values())), "source_observations": len(observations),
               "source_hypotheses": len(hypotheses), "unchanged_prediction_files": len(snapshot),
               "reference_scan_sequences": sorted(sequences("REFERENCE_SCAN")),
               "fragment_differences": sorted(sequences("REFERENCE_DIFFERENT")),
               "uncomparable_distinct_windows": len(sequences("REFERENCE_UNCOMPARABLE"))}
    (root / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
