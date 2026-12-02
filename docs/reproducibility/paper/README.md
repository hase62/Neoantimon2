# Reproduce the Neoantimon2 paper evidence

The molecular and phase controls use Core 0.3.1.9000 with 22 exports.
The verified scientific implementation is commit
[`2e2016a7d60d504200a50598e012b091ee4c4821`](https://github.com/hase62/Neoantimon2/tree/2e2016a7d60d504200a50598e012b091ee4c4821).
The current documentation and replay drivers use the same implementation from
this checkout. Record the exact Git revision in a new run.

| Evidence | Inputs and procedure | Observed outputs |
| --- | --- | --- |
| Phase-aware candidate selection | [Synthetic replay](../../../scripts/development/phase-aware-selection/README.md) | [Case summaries, candidate and Origin rows](observations/phase/) |
| Eleven reconstruction controls | [Inputs and independent expectations](payload/mr11/) | [Case outcomes and independent comparisons](observations/molecular/) |
| HCC1395 | [Saved normalized tables](observations/hcc1395/), [pilot](observations/pilot/), [raw and standardized prediction values](observations/authentic/) | Reaggregate and check archived values with the command below |
| Supplied FASTA and offline review | [Fixed-model guide](https://github.com/hase62/Neoantimon2/blob/e88934784ae8247a3ac3be2ca3e43f9ad9d4a969/docs/user/candidate-review-and-reference-percentiles.md#reproduce-from-a-fixed-checkout) | Two peptide–HLA candidates, three Origins, a 256-peptide reference and evidence-linked review checks |

## Reaggregate the manuscript numbers

```sh
python3 -I docs/reproducibility/paper/check_numbers.py
```

This reads the observed phase and reconstruction rows, and checks the HCC1395
candidate and Origin links, raw-to-imported prediction values, 290-peptide
parent pool, membership of the 15 archived peptides, and the BA/EL/IM top-N
overlaps. That membership matches the first three peptides in lexicographic
order at each length from 8 to 12 residues. Each of the 75 peptide–HLA candidates has four recorded prediction
values. HCC1395 reaggregation uses saved data. The synthetic replays execute
the code and use fixed inputs and independently specified controls.

## Run the eleven reconstruction controls

Install R with the package dependencies and Python 3. Use a fresh output path
outside the checkout.

```sh
paper="$PWD/docs/reproducibility/paper"
runs="$(mktemp -d "${TMPDIR:-/tmp}/neo-reconstruction.XXXXXX")"
python3 -I "$paper/payload/mr11/run_replay.py" --out "$runs/molecular"
```

The run records nine sequence agreements, one unresolved extension and one
rejected annotation. The four basic fixtures are reopened in a separate R
process. The checker writes per-case results and the independent comparisons.
The published Table S3 records the evaluated Core commit, per-case check totals
and the four separate-process reopening outcomes.
External predictors and models are obtained from their providers as needed.
See the [license scope](LICENSE-SCOPE.md).
