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
    parser.add_argument("--isoforms", type=int, default=3)
    parser.add_argument("--phase-block-size", type=int, default=1,
                        help="records per tumor and normal-a phase block")
    parser.add_argument("--normal-b-phase-block-size", type=int, default=1,
                        help="records per normal-b block; different widths form cross-input orientation edges")
    parser.add_argument("--germline-per-locus", type=int, default=0)
    parser.add_argument("--fusions", type=int, default=0)
    parser.add_argument("--class-ii", action="store_true")
    parser.add_argument("--class-i-only", action="store_true",
                        help="set explicit Class I generation scope for the supplemental fixture")
    parser.add_argument("--indel-every", type=int, default=0,
                        help="replace every Nth simulated somatic SNV with a frameshift insertion")
    parser.add_argument("--wt-control-every", type=int, default=0,
                        help="leave every Nth transcript free of germline variants for evaluable SNV WT pairs")
    parser.add_argument("--sequence-templates", type=int, default=0,
                        help="cycle this many synthetic coding templates across distinct loci")
    args = parser.parse_args()
    if args.class_ii and args.class_i_only:
        parser.error("--class-ii and --class-i-only cannot be combined")
    if min(args.loci, args.indel_every, args.wt_control_every, args.sequence_templates) < 0 or min(args.isoforms, args.phase_block_size, args.normal_b_phase_block_size) < 1:
        parser.error("loci must be nonnegative and isoforms and phase block size must be positive")
    if not 0 <= args.germline_per_locus <= 24 or not 0 <= args.fusions <= max(0, args.loci - 1):
        parser.error("specify 0–24 germline variants per locus and fewer fusions than loci")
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
    templates = []

    def template_number(locus):
        return (locus - 1) % args.sequence_templates + 1 if args.sequence_templates else locus

    for i in range(args.loci):
        template = template_number(i + 1)
        if template > len(templates):
            templates.append("M" + "".join(randomizer.choices(sorted(CODONS), k=28)))
        amino = list(templates[template - 1])
        amino[3], amino[13] = "A", "E"
        nt = "".join(CODONS[aa] for aa in amino) + "TAA"
        spacer = "A" * 18
        start = 1 + i * (len(nt) + len(spacer))
        end = start + len(nt) - 1
        records.append((start + 3 * 3 + 2, start + 3 * 13 + 1))
        genome_parts.extend((nt, spacer))
        gene = f"GBENCH{i}.1"
        for isoform in range(args.isoforms):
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
        width = min(len(sequence), 60) if len(sequence) > 1_000_000 else len(sequence)
        with genome.open("a") as f:
            f.write(">chrBench\n")
            for i in range(0, len(sequence), width):
                f.write(sequence[i:i + width] + "\n")
        with (reference / "genome.fa.fai").open("a") as f:
            f.write(f"chrBench\t{len(sequence)}\t{offset}\t{width}\t{width + 1}\n")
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
                template = template_number(i)
                if name != "tumor" and args.wt_control_every and template % args.wt_control_every == 0:
                    continue
                pos, ref, alt = (tumor, "A", "T") if name == "tumor" else (normal, "T", "C")
                if name == "tumor" and args.indel_every and template % args.indel_every == 0:
                    alt = ref + "T"
                genotype = "1|0" if name == "normal-b" else "0|1"
                width = args.normal_b_phase_block_size if name == "normal-b" else args.phase_block_size
                phase = 1 + (i - 1) // width
                extra = []
                if name != "tumor":
                    for coordinate in range(normal + 1, normal + 3 + args.germline_per_locus):
                        if coordinate in (normal, tumor):
                            continue
                        if len(extra) == args.germline_per_locus:
                            break
                        base = sequence[coordinate - 1]
                        extra.append((coordinate, base, "C" if base == "A" else "A"))
                for j, (coordinate, reference_base, alternate) in enumerate([(pos, ref, alt)] + extra):
                    suffix = f"-background-{j}" if j else ""
                    f.write(f"chrBench\t{coordinate}\t{name}-{i}{suffix}\t{reference_base}\t{alternate}"
                            f"\t99\tPASS\t.\tGT:PS\t{genotype}:{phase}\n")
        inputs.append(declaration(path, name, role, "synthetic", "fixture"))
    for file, caller, version in (("savana135-model.vcf", "SAVANA", "1.3.5"),
                                  ("severus-v15-writer.vcf", "Severus", "1.5")):
        target = root / file
        shutil.copyfile(repo / "tests/fixtures/source" / file, target)
        if caller == "SAVANA" and args.fusions:
            with target.open("a") as f:
                for i in range(args.fusions):
                    # Retain the region before the left germline marker and
                    # after the right marker to isolate structural load.
                    left, right = records[i][0] - 2, records[i + 1][0] + 2
                    a, b = sequence[left - 1], sequence[right - 1]
                    event = f"stress-fusion-{i}"
                    for pos, rid, ref, alt, mate in (
                        (left, f"{event}-a", a, f"{a}[chrBench:{right}[", f"{event}-b"),
                        (right, f"{event}-b", b, f"]chrBench:{left}]{b}", f"{event}-a"),
                    ):
                        info = (f"SVTYPE=BND;MATEID={mate};BP_NOTATION=+-;TUMOUR_READ_SUPPORT=7;"
                                "NORMAL_READ_SUPPORT=0;TUMOUR_AF=0.4,0.5;NORMAL_AF=0,0;CLASS=PREDICTED_SOMATIC")
                        f.write(f"chrBench\t{pos}\t{rid}\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t0/1\n")
        columns = next(line for line in target.read_text().splitlines() if line.startswith("#CHROM")).split("\t")
        sample = columns[-1]
        inputs.append(declaration(target, caller, "somatic_sv_vcf", version, sample))

    archive = root / "synthetic-netmhcpan.zip"
    mock_archive(archive, "netMHCpan", "4.2f", False)
    predictors = {"netmhcpan": {"archive": str(archive)}}
    hla = ["HLA-A*02:01"]
    if args.class_ii:
        archive_ii = root / "synthetic-netmhciipan.tar.gz"
        mock_archive(archive_ii, "netMHCIIpan", "4.3k", True)
        predictors["netmhciipan"] = {"archive": str(archive_ii)}
        hla.extend(("HLA-B*07:02", "HLA-DRA*01:01~HLA-DRB1*01:01",
                    "HLA-DQA1*05:01~HLA-DQB1*02:01"))
    for name in ("baseline", "candidate"):
        config = synthetic_config(repo, root / name, inputs, predictors, hla)
        for resource in config["core"]["resources"].values():
            resource["path"] = str(reference / Path(resource["path"]).name)
        config["core"]["peptides"]["class_i_lengths"] = list(range(8, 13))
        if args.class_i_only:
            config["core"]["peptides"]["classes"] = ["I"]
        config["core"]["somatic_vcf_filter"] = {"mode": "pass_only"}
        config["report"] = {"format": "tsv-gzip"}
        (root / f"{name}.json").write_text(json.dumps(config, indent=2) + "\n")


if __name__ == "__main__":
    main()
