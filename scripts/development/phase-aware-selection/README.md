# Phase-aware selection replay

Run from a fixed checkout of development Core 0.3.1.9000 with the 22 exports.
The driver uses the committed synthetic VCFs, reference and DNA-count
definitions under the paper guide. Both target HLA alleles use the same mock
BA rank 0.5 and affinity 120 nM through the regular native adapter.
The external control uses the separate stated score 0.6.

```sh
checkout="$PWD"
replay="$checkout/scripts/development/phase-aware-selection"
runs="$(mktemp -d "${TMPDIR:-/tmp}/neo-phase-replay.XXXXXX")"
Rscript --vanilla "$replay/replay.R" "$checkout" run "$runs/phase" "$replay/expected.json"
Rscript --vanilla "$replay/replay.R" "$checkout" reopen "$runs/reopened.json" "$runs/phase/saved-views.rds"
```

Use a writable temporary directory outside the checkout. Install the Core
dependencies and pkgload. The first command writes case summaries, result rows
and explanations, including the five paper cases. See the [observed
records](../../../docs/reproducibility/paper/observations/phase). Run
`python "$replay/browser.py" "$runs/phase" "$runs/browser" "$CHROME_EXECUTABLE"`
in a Python environment with Playwright for the separate browser checks.
