# SHIROKANE acceptance for a 32 GiB synthetic WGS run

Run the 31,200-locus synthetic workload in an AGE batch job on SHIROKANE.
The inputs, references and deterministic mock predictors are generated from
a clean GitHub checkout at the reviewed full SHA. Licensed NetMHCpan
equivalence has its own evidence. This job uses no patient inputs, requires
no administrator access, and runs the Linux CLI directly.

## Choose the acceptance mode

SHIROKANE documents `s_vmem` as a per-slot memory request with scheduler
enforcement. A requested `s_vmem=32G`, one slot, process address-space
limits, and AGE accounting are distinct from an effective job-wide
physical memory cap. The runner records the observed process limits and
the cgroup separately. Availability of job-specific cgroup controllers
depends on the allocated node and queue.
[SHIROKANE AGE resources](https://gc.hgc.jp/uge/uge-resource/) ·
[AGE slot allocation](https://gc.hgc.jp/uge/uge-def-slot/)

- **`full`** requires a dedicated cgroup v2 leaf containing the runner
  and its descendants, a visible ancestor hierarchy with no tighter
  memory or CPU restriction, `memory.max=34359738368`,
  `memory.swap.max=0`, zero observed swap and one enforced CPU equivalent
  through CPU quota or a one-CPU cpuset. It requires readable kernel memory
  peak, swap peak, OOM, CPU and I/O counters. The runner checks membership and
  leaf policy during workflow samples, and checks ancestor policy at the
  start, end and each disk sample. The root-level sample peak is a sampled process-tree RSS
  total. The kernel cgroup peak includes file cache.
- **`site-limit`** uses the AGE allocation and records its process limits,
  CPU affinity, observed cgroup counters and scheduler accounting. Readable
  cgroup v1 memory and memory-plus-swap counters are kept as raw site
  diagnostics. This mode
  runs the same full workload. Unavailable kernel evidence remains unknown.
  Its successful completion file is `site-limit.json`. It cannot be used
  as the strict 32 GiB receipt.

The runner requires affirmative cgroup v2 evidence in strict mode. Missing,
unreadable and shared job controllers cause refusal before bootstrapping
or generating inputs. A refused `full` attempt leaves diagnostics. If the
allocation exposes a virtual-memory limit, a cgroup v1 hierarchy, or
unreadable or shared cgroup counters, the operator can start a separate
`site-limit` job. Ask HGC support which approved allocation provides the
required dedicated cgroup if strict acceptance cannot be established.
The runner inspects controls and leaves site policies in place.
[Linux cgroup v2](https://docs.kernel.org/admin-guide/cgroup-v2.html) ·
[HGC support](https://gc.hgc.jp/contact-us/)

## Checkout and dependencies

Use an approved Linux environment with R 4.1 or later and a working R
package compiler, the R packages in `DESCRIPTION` including DBI and RSQLite,
Python 3.9 or later,
Git, tcsh, GNU time at `/usr/bin/time`, and GNU coreutils. Use the same R
environment for the candidate and comparison baseline. For real-data
reacceptance, the wrapper pins R 4.5.3 and the installed Core SHA.
Provision a fresh output parent on the site's persistent work filesystem.
Allow several hundred GiB for the full trial, plus separate room for a
comparison project and SQLite scratch. This is a planning allowance while
full-scale peak disk use remains unmeasured. Check the site's space and
file-count quota.
[SHIROKANE usage rules](https://gc.hgc.jp/lead/rules/)

```sh
export NEO_FIXED_HEAD='<reviewed full SHA>'
export NEO_CORE="$HOME/neo-wgs-fixed"
export NEO_SYNTHETIC_OUT='<absolute new directory under your persistent work area>'
git clone https://github.com/hase62/Neoantimon2.git "$NEO_CORE"
git -C "$NEO_CORE" checkout --detach "$NEO_FIXED_HEAD"
git -C "$NEO_CORE" status --short
```

Activate the approved R/Python environment before submission, or activate
it explicitly in a batch script on the compute node. The example passes
the selected `PATH` and SHA to AGE. A locally managed R library can be
exposed through `R_LIBS_USER` if needed. Use a revised wall-time request
if the approved queue requires one. Submit only from the owner's
authenticated session.

```sh
qsub -terse -cwd -pe def_slot 1 -l s_vmem=32G,ljob \
  -v NEO_FIXED_HEAD,PATH -b y /bin/sh \
  "$NEO_CORE/scripts/development/run_shirokane_wgs_acceptance.sh" run full "$NEO_SYNTHETIC_OUT"
```

Inside an existing AGE batch allocation, the read-only command `probe full`
prints the applicable scope and any refusal. Substitute `run site-limit`
for a separate site-mode job, with its own new output. Run the workflow
on a compute node. The script does not submit another job.
[AGE job operation](https://gc.hgc.jp/uge/uge-essential/)

## Compare Peptide class scopes

The default `NEO_WGS_FIXTURE=legacy-both` keeps the historical Class I 8–12
and Class II 15-mer generation scope. Class II Origins can therefore be
generated without a Class II predictor. Explicitly setting
`NEO_WGS_FIXTURE=class-i` selects a separate Class I 8–12 control. This
scope also applies to peptides from Source extensions. Use a fresh output
directory and add `NEO_WGS_FIXTURE` to the variables passed via `qsub -v`.
The finalizer checks the saved scope. This control writes
`class-i-acceptance.json` or `class-i-site-limit.json`. The legacy-scope
fixture is required for the patient-run gate.

For a separate experimental trial of the indexed Source-to-Prediction path,
set `NEO_PEPTIDE_STORAGE=sqlite-v3` (or the experimental `sqlite-v4`) and `NEO_SOURCE_STORAGE=sqlite-v1` inside
the allocated job before invoking the runner, and record both values in the
trial evidence. Use a fresh output directory. This path still materializes
Source data in reporting and export; a small synthetic pass or a site-limit
run is not the strict full-scale receipt required for the patient-run gate.
The runner records the storage and worker settings, and the finalizer checks
the registered Source and Peptide checkpoint files and checksums. A later
real-data gate requires the same storage and worker settings as the verified
synthetic receipt. The recorded settings also include
`NEO_PHASE_ASSERTION_STORAGE` and `NEO_WGS_MEMORY_MIB`; the latter is a
planning budget, not an enforced limit. Set the same values for synthetic and
later real-data acceptance. Receipts lacking these settings cannot establish
that equivalence and must be regenerated. Unsupported experimental prerequisites fail rather than
silently switching back to the default Source path.

## Verify the finished synthetic job

After AGE reports the job finished, finalize in an approved session with
access to the original evidence path and `qacct`. This reads the complete
report and export inventories to verify checksums, so use a compute
allocation or another site-approved environment for the I/O. If accounting
has not appeared yet, repeat finalization after it becomes available.

```sh
sh "$NEO_CORE/scripts/development/run_shirokane_wgs_acceptance.sh" \
  finalize full "$NEO_SYNTHETIC_OUT"
```

The finalizer retrieves `qacct -j JOB_ID` for the recorded job and saves the
raw output in `age-accounting.txt`. It verifies job number, host, owner, one
slot and terminal scheduler/process success. Ambiguous records and missing
evidence prevent acceptance. It verifies all four CLI exits, independent
reopen, Result and Report validation, fixture/report/export checksums,
and measurements from the separate science, export and report workers.
The worker IDs must match their progress records. The finalizer also checks
710,000 materialized Events, 110,000 unique logical
Class I queries and 17,750,000 metric rows as minimums. It then publishes
`acceptance.json` atomically. For a job run in site mode use
`finalize site-limit`; the recorded mode is fixed at launch. Keep the raw
accounting, `limits.json`, `memory/`, `steps/`, fixture hash inventory and
the original output together. A nonzero exit, OOM counter increase, or
absent receipt leaves the strict trial unaccepted.

## Compare scientific results independently

Keep the candidate evidence intact. Run the fixed baseline
`c3d9a8b05b9da459cca41a5539a03c8b7261b104` in a separate AGE allocation
with one slot and enough approved memory. Use the **same** generated inputs
and baseline config from the synthetic fixture directory. If the baseline
cannot finish, retain its diagnostics and distinguish a comparison of
completed checkpoints from a complete comparison. Obtain a fresh baseline
checkout before starting the comparison job.

```sh
BASE_SHA=c3d9a8b05b9da459cca41a5539a03c8b7261b104
BASE_CORE="$HOME/neo-wgs-baseline"
git clone https://github.com/hase62/Neoantimon2.git "$BASE_CORE"
git -C "$BASE_CORE" checkout --detach "$BASE_SHA"
```

Inside the baseline allocation, use that checkout and a separate library
and log directory. The compute run uses the staged sources and fixture.

```sh
test "$(git -C "$BASE_CORE" rev-parse HEAD)" = "$BASE_SHA"
sha256sum -c "$NEO_SYNTHETIC_OUT/fixture.sha256"
export NEO_WORKFLOW_R_LIB="$NEO_SYNTHETIC_OUT/baseline-library-$BASE_SHA"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NEO_WGS_MEMORY_MIB=24576
unset NEO_PREDICTION_BATCH_QUERIES
"$BASE_CORE/scripts/neoantimon2" bootstrap
sh "$BASE_CORE/scripts/development/run_wgs_acceptance.sh" \
  "$NEO_SYNTHETIC_OUT/fixture/baseline.json" "$NEO_SYNTHETIC_OUT/baseline-steps"
```

Run the comparisons outside the measured candidate job. Set `COMPARE`
to a new absolute path on the work filesystem.

```sh
fixture="$NEO_SYNTHETIC_OUT/fixture"
mkdir "$COMPARE"
export TMPDIR="$COMPARE"
export NEO_WORKFLOW_R_LIB="$NEO_SYNTHETIC_OUT/library-$NEO_FIXED_HEAD"
Rscript "$NEO_CORE/scripts/development/compare_wgs_checkpoints.R" \
  "$fixture/baseline/project" "$fixture/candidate/project" > "$COMPARE/checkpoints.json"
python3 "$NEO_CORE/scripts/development/compare_wgs_report_records.py" \
  "$fixture/baseline/report" "$fixture/baseline/project" \
  "$fixture/candidate/report" "$fixture/candidate/project" --scratch "$COMPARE" \
  > "$COMPARE/report-records.json"
```

The typed comparison covers canonical Events, the ordered Phase snapshot,
Reconstruction, Translation, Peptide, Source and the saved input Evidence.
If both projects lack a required checkpoint, the comparator writes
`science: INCOMPLETE` with `missing_required` and exits 2; it does not call
that subset a scientific match. Source checkpoints are required when the
corresponding source input is declared. Preserve the partial comparison and
record the missing stages if the baseline cannot complete them.
For a staged Source checkpoint, the comparator writes ordered typed records
and Candidate–Origin links to scratch streams and compares their SHA-256
digests. It reads legacy Source RDS objects one side at a time; allow memory
for an older monolithic checkpoint and disk space for the comparison streams.
Its `MATCH` covers these checkpoints and input Evidence only; it does not
establish equivalence of Prediction, reports or interoperability export.
The report comparator verifies inventory and compares all records using
SQLite. For a storage-only comparison of prediction outputs with the same
provider configuration, physical batch layout and run identities, run
`measure_prediction_storage.R compare BASE_PREDICTION_RUNS NEW_PREDICTION_RUNS`
with the tested Core library. It checks typed measurements, statuses, core
mappings, WT pairs, commands and raw artifact checksums. If the physical prediction layout changes, review raw artifact
names and row references separately from biological values. For a strict
format comparison with an older unpartitioned baseline, use a separate
candidate project with `NEO_PREDICTION_BATCH_QUERIES=0`. Keep that project
outside the measured acceptance.

## JFGY0003 after strict synthetic acceptance

Preserve original inputs, references, predictor/model files, and both
old runs and accounting. The old stopped Prediction run is ineligible
for report-only recovery. Use the existing case configuration and complete
input checksum ledger. In the approved R 4.5.3 environment prepare a new
checkout-matching installed Core library, an install receipt and a
separate, empty patient-run parent. Use `s_vmem=32G` and one slot. The
wrapper applies the 24,576 MiB planning budget and retains the site's
PASS-only, Class I, caller, HLA, predictor and compressed report settings
through the original case configuration and the existing site runner.

```sh
export NEO_SYNTHETIC_32_EVIDENCE="$NEO_SYNTHETIC_OUT"
export NEO_WORKFLOW_R_LIB="<new absolute library path ending in $NEO_FIXED_HEAD>"
export NEO_RECEIPT='<new absolute install receipt path>'
export NEO_R="$(command -v R)" NEO_RSCRIPT="$(command -v Rscript)"
"$NEO_CORE/scripts/neoantimon2" bootstrap
sh "$NEO_CORE/scripts/development/reaccept_shirokane_global_memory.sh" receipt
sh "$NEO_CORE/scripts/development/reaccept_shirokane_global_memory.sh" verify-synthetic
# Inside the authorized patient-run allocation, with these paths set:
sh "$NEO_CORE/scripts/development/reaccept_shirokane_global_memory.sh" \
  run "$ORIGINAL_CONFIG" "$NEW_CASE_PARENT" "$ORIGINAL_INPUT_LIST"
```

The wrapper re-verifies the synthetic receipt at the same fixed SHA before
reading patient-run arguments. For a scheduler-only patient allocation,
use `site-run` and retain its separate accounting classification. Do
not relabel either site-mode test as strict 32 GiB.
