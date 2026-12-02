# Phase-aware selection replay

Use a fixed candidate checkout and a new absolute output directory outside all
checkouts. This is a controlled software comparison with R dependencies and
`pkgload`. The fixture inputs are the committed study6 VCFs, synthetic reference
and synthetic DNA count definitions also present at
`4234f653e9572ffbe5db6237f30fd5a89fc03e4f`. Keep the original tests and historical
20-API outputs unchanged. The pre-change comparison here uses the starting
22-API development Core. Both scored runs use the included shell mock through
the normal Native adapter and the same BA primary policy. It supplies BA rank
0.5 and affinity 120 nM. It performs no predictor inference. The external
import uses a separate controlled raw score of 0.6.

```sh
checkout="$PWD"
replay="$checkout/scripts/development/phase-aware-selection"
runs="$(mktemp -d "${TMPDIR:-/tmp}/neo-phase-replay.XXXXXX")"
mkdir "$runs/base"
git archive c9a639a73bd388d0e9a8507e4a86dc7309d13d07 | tar -x -C "$runs/base"
Rscript --vanilla "$replay/replay.R" "$runs/base" old "$runs/old" "$replay/expected.json"
Rscript --vanilla "$replay/replay.R" "$checkout" new "$runs/new" "$replay/expected.json" "$runs/old/saved-views.rds"
Rscript --vanilla "$replay/replay.R" "$checkout" reopen "$runs/old-reopen.json" "$runs/old/saved-views.rds"
Rscript --vanilla "$replay/replay.R" "$checkout" reopen "$runs/new-reopen.json" "$runs/new/saved-views.rds"
python "$replay/browser.py" "$runs/new" "$runs/browser" "$CHROME_EXECUTABLE"
Rscript --vanilla -e 'testthat::test_local(filter="phase-window|peptide-phase|bounded-repair|somatic-evidence|peptide-fasta", reporter="summary")'
(cd "$runs" && R CMD build --no-build-vignettes --no-manual "$checkout" &&
  R CMD check --no-manual --no-build-vignettes Neoantimon2_0.3.1.9000.tar.gz)
```

Set `TMPDIR` to a writable location outside the checkout, and use a Python with
Playwright and an existing Chrome or Chromium executable for the browser step.
The extra VCFs are generated from the fixed study6 VCFs by explicit changes
in `replay.R`. These check no-PS calls, reversed record order, independent
Origins, hard DNA failure, no DNA policy, and uncertain start/frameshift
alternatives. Expectations are in `expected.json` and
`additional-expected.json`. Use the separate saved-view reopen command in an
independent R process. The accepted review in the browser is a human
decision fixture and is separate from the automatic selection count.
