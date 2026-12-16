#!/usr/bin/env python3
"""Generate fixed, distributed artificial SNVs on an indexed GRCh38 FASTA."""

import argparse
import hashlib
import json
import mmap
from pathlib import Path
import shutil
import subprocess


BASES = b"ACGT"
ALT = dict(zip(BASES, "CGTA"))


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def quotas(contigs, count):
    """Apportion records by chromosome length with an exact grand total."""
    total = sum(length for _, length, *_ in contigs)
    cumulative = result = 0
    for contig in contigs:
        cumulative += contig[1]
        next_result = count * cumulative // total
        yield contig, next_result - result
        result = next_result


def make_vcf(fasta, contigs, path, count, numerator, denominator, sample, normal):
    distribution = {}
    selected = record = 0
    with path.open("xb") as output, subprocess.Popen(
        ["bgzip", "-c"], stdin=subprocess.PIPE, stdout=output
    ) as compressor:
        stream = compressor.stdin
        stream.write(b"##fileformat=VCFv4.2\n##reference=GRCh38.p14\n")
        stream.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        stream.write(b'##FILTER=<ID=LowQual,Description="Synthetic failed filter">\n')
        for name, length, *_ in contigs:
            stream.write(f"##contig=<ID={name},length={length}>\n".encode())
        stream.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n".encode())
        for (name, length, offset, line_bases, line_width), target in quotas(contigs, count):
            prior = -1
            chunk = []
            skipped = 0
            for i in range(target):
                # Offset normal and tumor grids. Search rightward through an
                # assembly gap, leaving it unchanged when fetching REF.
                position = max(prior + 1, length * (4 * i + (1 if normal else 3)) // (4 * target))
                while position < length:
                    base = fasta[offset + (position // line_bases) * line_width + position % line_bases]
                    if base in BASES:
                        break
                    position += 1
                if position >= length:
                    skipped = target - i
                    break
                prior = position
                active = record * numerator % denominator < numerator
                selected += int(active)
                record += 1
                gt = ("0|1" if active else "0/0") if normal else "0/1"
                filt = "PASS" if normal or active else "LowQual"
                chunk.append(f"{name}\t{position + 1}\t.\t{chr(base)}\t{ALT[base]}\t.\t{filt}\t.\tGT\t{gt}\n")
                if len(chunk) == 8192:
                    stream.write("".join(chunk).encode())
                    chunk.clear()
            stream.write("".join(chunk).encode())
            distribution[name] = {"records": target - skipped, "requested": target}
        stream.close()
        if compressor.wait():
            raise RuntimeError(f"bgzip failed for {path}")
    return {"records": record, "selected_or_called": selected, "distribution": distribution,
            "compressed_bytes": path.stat().st_size, "sha256": checksum(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--tumor-records", type=int, default=1_071_551)
    parser.add_argument("--normal-records", type=int, default=16_263_924)
    args = parser.parse_args()
    if min(args.tumor_records, args.normal_records) < 1:
        parser.error("both record counts must be positive")
    if not shutil.which("bgzip") or not shutil.which("tabix"):
        parser.error("bgzip and tabix must be on PATH")
    indexes = Path(str(args.fasta) + ".fai")
    allowed = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    contigs = []
    for line in indexes.read_text().splitlines():
        name, *geometry = line.split("\t")[:5]
        if name in allowed:
            contigs.append((name, *map(int, geometry)))
    if {row[0] for row in contigs} != allowed:
        parser.error("expected an indexed GRCh38 FASTA with 24 UCSC-named chromosomes")
    args.out.mkdir()
    variants = {}
    with args.fasta.open("rb") as reference, mmap.mmap(
        reference.fileno(), 0, access=mmap.ACCESS_READ
    ) as fasta:
        for name, count, num, den in [
            ("tumor", args.tumor_records, 82_560, 1_000_001),
            ("normal", args.normal_records, 302_070, 1_000_001),
        ]:
            path = args.out / (name + ".vcf.gz")
            variants[name] = make_vcf(fasta, contigs, path, count, num, den, name, name == "normal")
            print(name, variants[name]["records"], variants[name]["selected_or_called"], flush=True)
    normal = args.out / "normal.vcf.gz"
    subprocess.run(["tabix", "-C", "-p", "vcf", str(normal)], check=True)
    index = Path(str(normal) + ".csi")
    receipt = {"schema": 1, "scope": "artificial SNVs on 24 chromosomes",
               "fasta_sha256": checksum(args.fasta), "fai_sha256": checksum(indexes),
               "normal_csi_sha256": checksum(index), "inputs": variants}
    (args.out / "fixture.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
