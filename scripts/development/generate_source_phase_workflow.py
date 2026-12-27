#!/usr/bin/env python3
"""Generate a compact, deterministic, synthetic CLI replay with phased SNVs and BNDs."""
import argparse
import json
from pathlib import Path
import random
import shutil

from test_standard_workflow import mock_archive, synthetic_config

CODONS = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                  "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split()))


def declaration(path, identifier, role, version, vcf_sample_id):
    return {"input_id": identifier, "input_role": role, "path": str(path),
            "sample_id": "demo", "version": version, "vcf_sample_id": vcf_sample_id,
            "binding_reason": "Deterministic synthetic fixture"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--loci", type=int, default=650)
    parser.add_argument("--seed", type=int, default=291201)
    args = parser.parse_args()
    repo, root = args.repo.resolve(), args.directory.resolve()
    root.mkdir()
    reference = root / "reference"
    shutil.copytree(repo / "tests/fixtures/reconstruction", reference)
    genome = reference / "genome.fa"
    randomizer = random.Random(args.seed)
    records = []
    genome_parts = []
    annotation = []
    transcripts = []
    proteins = []
    for i in range(args.loci):
        amino = list("M" + "".join(randomizer.choices(sorted(CODONS), k=28)))
        amino[3], amino[13] = "A", "E"
        nt = "".join(CODONS[aa] for aa in amino) + "TAA"
        spacer = "A" * 18
        start = 1 + i * (len(nt) + len(spacer))
        end = start + len(nt) - 1
        records.append((start + 3 * 3 + 2, start + 3 * 13 + 1))
        genome_parts.extend((nt, spacer))
        gene = f"GBENCH{i}.1"
        for isoform in range(3):
            tx, protein = f"TBENCH{i}_{isoform}.1", f"PBENCH{i}_{isoform}.1"
            properties = (f'gene_id "{gene}"; transcript_id "{tx}"; gene_type "protein_coding"; '
                          f'transcript_type "protein_coding"; protein_id "{protein}";')
            for feature, lo, hi, frame in (
                    ("transcript", start, end, "."), ("exon", start, end, "."),
                    ("CDS", start, end - 3, 0), ("start_codon", start, start + 2, 0),
                    ("stop_codon", end - 2, end, 0)):
                annotation.append(
                    f"chrBench\tsynthetic\t{feature}\t{lo}\t{hi}\t.\t+\t{frame}\t{properties}\n")
            transcripts.append(f">{tx}|{gene}|-|-|{tx}|{gene}|{len(nt)}|\n{nt}\n")
            proteins.append(f">{protein}|{tx}|{gene}|-|-|{tx}|{gene}|{len(amino)}\n{''.join(amino)}\n")
    sequence = "".join(genome_parts)
    if sequence:
        offset = genome.stat().st_size + len(">chrBench\n")
        with genome.open("a") as f:
            f.write(f">chrBench\n{sequence}\n")
        with (reference / "genome.fa.fai").open("a") as f:
            f.write(f"chrBench\t{len(sequence)}\t{offset}\t{len(sequence)}\t{len(sequence) + 1}\n")
        for name, block in (("annotation.gtf", annotation), ("transcripts.fa", transcripts),
                            ("coding.fa", transcripts), ("proteins.fa", proteins)):
            with (reference / name).open("a") as f:
                f.writelines(block)

    header = ("##fileformat=VCFv4.2\n##reference=GRCh38.p14\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfixture\n")
    inputs = []
    for name, role in (("tumor", "somatic_vcf"), ("normal-a", "germline_vcf"), ("normal-b", "germline_vcf")):
        path = root / f"{name}.vcf"
        with path.open("w") as f:
            f.write(header)
            for i, (normal, tumor) in enumerate(records, 1):
                pos, ref, alt = (tumor, "A", "T") if name == "tumor" else (normal, "T", "C")
                genotype = "1|0" if name == "normal-b" else "0|1"
                f.write(f"chrBench\t{pos}\t{name}-{i}\t{ref}\t{alt}\t99\tPASS\t.\tGT:PS\t{genotype}:{i}\n")
        inputs.append(declaration(path, name, role, "synthetic", "fixture"))
    for file, caller, version in (("savana135-model.vcf", "SAVANA", "1.3.5"),
                                  ("severus-v15-writer.vcf", "Severus", "1.5")):
        target = root / file
        shutil.copyfile(repo / "tests/fixtures/source" / file, target)
        columns = next(line for line in target.read_text().splitlines() if line.startswith("#CHROM")).split("\t")
        sample = columns[-1]
        inputs.append(declaration(target, caller, "somatic_sv_vcf", version, sample))

    archive = root / "synthetic-netmhcpan.zip"
    mock_archive(archive, "netMHCpan", "4.2f", False)
    for name in ("baseline", "candidate"):
        config = synthetic_config(repo, root / name, inputs,
                                  {"netmhcpan": {"archive": str(archive)}}, ["HLA-A*02:01"])
        for resource in config["core"]["resources"].values():
            resource["path"] = str(reference / Path(resource["path"]).name)
        config["core"]["peptides"]["class_i_lengths"] = list(range(8, 13))
        config["core"]["somatic_vcf_filter"] = {"mode": "pass_only"}
        config["report"] = {"format": "tsv-gzip"}
        (root / f"{name}.json").write_text(json.dumps(config, indent=2) + "\n")


if __name__ == "__main__":
    main()
