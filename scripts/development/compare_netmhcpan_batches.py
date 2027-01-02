#!/usr/bin/env python3
"""Compare native NetMHCpan 4.2f binding/presentation values at printed precision."""
import argparse
import csv
from itertools import chain, zip_longest
from pathlib import Path

COLUMNS = ("Aff(nM)", "%Rank_BA", "Score_EL", "%Rank_EL")


def predictions(path):
    header = None
    with path.open() as stream:
        for line in stream:
            words = line.split()
            if len(words) >= 3 and words[0] == "Pos" and words[1] in ("HLA", "MHC"):
                header = words
                if words[2] != "Peptide" or not all(c in header for c in COLUMNS):
                    raise ValueError(f"Missing required NetMHCpan columns in {path}")
            elif words and words[0].isdigit():
                if header is None or len(words) <= max(header.index(c) for c in COLUMNS):
                    raise ValueError(f"Malformed prediction in {path}")
                yield (words[1], words[2], *(words[header.index(c)] for c in COLUMNS))
    if header is None:
        raise ValueError(f"No prediction header in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("whole", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("parts", type=Path, nargs="+")
    parser.add_argument("--expected", type=int, required=True)
    parser.add_argument("--pair", action="append", nargs=2, default=[], metavar=("MUTANT", "WT"))
    args = parser.parse_args()
    count = 0
    seen = set()
    for left, right in zip_longest(predictions(args.whole), chain.from_iterable(map(predictions, args.parts))):
        if left is None or left != right or left[:2] in seen:
            raise SystemExit(f"Different, missing or duplicate prediction at row {count + 1}")
        seen.add(left[:2])
        count += 1
    if count != args.expected:
        raise SystemExit(f"Expected {args.expected} predictions, found {count}")
    seen_peptides = {peptide for _, peptide in seen}
    if any(set(pair) - seen_peptides for pair in args.pair):
        raise SystemExit("A requested pair member is missing")
    rows = [(column, count, "MATCH") for column in COLUMNS]
    rows.extend((("allele_and_peptide_order", count, "MATCH"),
                 ("provided_pair_members", 2 * len(args.pair), "MATCH")))
    with args.report.open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("comparison", "records", "status"))
        writer.writerows(rows)


if __name__ == "__main__":
    main()
