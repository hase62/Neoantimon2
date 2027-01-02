# Standard small-variant and paired breakend workflow

Use a fixed development checkout on Linux or macOS. Record its commit, OS,
CPU, R version, each provider's build, and its model identity. Run the CLI from
the repository root. Verify the checkout with `git rev-parse HEAD` and confirm
the CLI with `scripts/neoantimon2 --help`. This guide requires a revision that
contains the CLI. The commands call the Core APIs. The setup guide documents
the R-only APIs and optional dependencies. [Setup](setup.md) · [Input contracts](inputs.md)

## Verification scope

The original 68-item matrix has its own verification scope. In a later
synthetic acceptance, the standard CLI ran licensed NetMHCpan 4.2f on
macOS arm64 and Colima Linux x86-64, and NetMHCIIpan 4.3k on Colima Linux
x86-64. Each run matched reported scores and same-Origin mutant/WT pairs to
raw predictor rows. A separate-process `reopen` reproduced the saved results
at the fixed Core revision used for acceptance. [Acceptance evidence](https://github.com/hase62/Neoantimon2/pull/24) · [Fixed Core revision](https://github.com/hase62/Neoantimon2/commit/18c5bfd165869ba46672ef7cf2a06558a40c7bc6)

Single-VM NFS tests exercised writer exclusion and safe refusal to take over
an unverified writer's lock. Recovery across independent physical nodes,
representative-data acceptance, and an HPC run by a first-time AI operator
using the public GitHub instructions are separate checks.

## Start with an offline example

R 4.1 or later is required. Keep the R already used on your machine or HPC;
load your site's R module if needed. `bootstrap` builds Core into
`NEO_WORKFLOW_R_LIB` (defaults to `~/.local/share/Neoantimon2/R`). The exact
self matcher is compiled with Core. A source build needs the C compiler
reported by `R CMD config CC` and `make`. If an import
is missing, rerun with `bootstrap --install-deps` on a node with access to the
R repository. This installs into your user library. A compiled dependency
may need your site's compiler and system libraries. Select a local
`NEO_WORKFLOW_R_LIB` when you need separate revisions.

```sh
demo_root="$(mktemp -d "${TMPDIR:-/tmp}/neo-demo.XXXXXX")"
export NEO_WORKFLOW_R_LIB="$demo_root/R"
scripts/neoantimon2 bootstrap
demo="$demo_root/standard.yaml"
scripts/neoantimon2 demo-config "$demo"
scripts/neoantimon2 prepare "$demo"
scripts/neoantimon2 preflight "$demo"
scripts/neoantimon2 run "$demo"
scripts/neoantimon2 reopen "$demo"
```

The small synthetic reference and VCF travel with the installed package. This
example makes 65 candidates and 65 Origins with predictions `NOT_REQUESTED`.
Its fixture does not represent real patients, a full genome or predictor accuracy.

## Check a licensed Class I archive with synthetic inputs

Obtain NetMHCpan **4.2f** directly from DTU. Use `uname -s`, `uname -m`, and
`Rscript --vanilla -e 'cat(R.version$platform, "\n")'` to confirm your platform.
For native R and shell on Apple Silicon, select `Darwin_arm64` from DTU's
Downloads section. Use the distribution for your running OS/CPU on other
systems. Keep the archive intact in a local directory of your choice. Record
its SHA-256 and keep licensed files out of Git. [DTU NetMHCpan downloads](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)

From the repository root, set `archive` to the actual local file. The verifier
writes a standard YAML outside the checkout and invokes the same four CLI
commands as a user run. It uses the committed synthetic reference, a synthetic
SNV, and the [synthetic SAVANA paired BND](../../tests/fixtures/source/savana-bnd.vcf).
Its HLA-A, -B and -C assignments and VCF bindings apply to this fixture only.

```sh
archive="/absolute/path/to/the/licensed-NetMHCpan-archive.tar.gz"
fixture_root="$(mktemp -d "${TMPDIR:-/tmp}/neo-dtu-check.XXXXXX")"
export NEO_WORKFLOW_R_LIB="$fixture_root/R"
scripts/neoantimon2 bootstrap
python3 -B scripts/development/test_standard_workflow.py "$PWD" "$fixture_root/check" \
  --real-i-archive "$archive"
```

Open `check/matrix.json` and `check/real-i-mixed/standard.yaml` under
`fixture_root`. The four CLI logs are beside the YAML and the saved project
and report are under its `work_dir`. The verifier checks that every reported
candidate joins to its sequence, HLA and Origins, has all four finite DTU
measures, and retains the saved prediction artifacts on `reopen`. It writes
no archive, executable or model into the checkout.

## Prepare a real run

1. Copy the [standard workflow YAML](../../config/standard-workflow.example.yaml)
   to a private location outside the checkout. The CLI reads this file directly
   and resolves its relative paths from the YAML's directory. Providers are
   a named map under `predictors`. The separate R API uses
   [its own array of requests and path roots](inputs.md#optional-predictor-and-quantitative-evidence-configuration). Set `work_dir`, VCF paths, the
   tumor-to-patient relationship, and confirmed HLA for each requested class.
   For Class II, supply explicit alpha~beta pairs. For a VCF column label that differs from the
   project sample ID, declare both `vcf_sample_id` and `binding_reason`.
   Multi-sample VCFs require those explicit fields. Inspect the `#CHROM`
   header in the original file to find its columns, then confirm the mapping
   against the site manifest. For an 8-column SV VCF,
   assign the file to the sample using the callset provenance and omit
   `vcf_sample_id`. A matched normal or germline VCF is an additional input, with
   its own VCF column binding and the logical sample used for reconstruction.
   A numeric PS is local to its source. Shared molecular evidence is required
   to relate phase across callsets.
   See [Germline no-calls and normal-comparison coverage](#germline-no-calls-and-normal-comparison-coverage).
2. Obtain the appropriate OS/CPU distribution directly from DTU under its
   licensing terms. Standard builds are **NetMHCpan 4.2f** for Class I and
   **NetMHCIIpan 4.3k** for Class II. Set only the providers required for the
   run. Prepare for archive installation with Python 3.9+ and tcsh, and use
   a site-provided `samtools` if the existing genome has no FAI. On a cluster
   these can come from environment modules or a user-managed Conda environment;
   a user-built tool on PATH also works. macOS includes tcsh; install missing
   tools in a user-writable tool prefix or use a site-managed environment.
   Proprietary software and models are local. [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/) · [NetMHCIIpan](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/)
3. Point to an archive or to an already configured executable and its model
   directory. A separate archive requires `models_archive` and
   `models_sha256` from the verified compatible distribution. `prepare`
   validates the build and runs a synthetic BA/EL smoke for each selected DTU
   class. The archive installer uses work-local private staging, a content-keyed
   installation and per-invocation scratch. It probes the vendor launcher on
   the actual OS and CPU. An incompatible build or missing model fails setup.
4. Point `reference.genome_fasta` and optionally `genome_fai` at the existing
   GRCh38 reference. If no FAI is present, `prepare` generates one in the cache.
   Run `prepare CONFIG --download` on a permitted network node to acquire
   missing catalog selections. The pinned default profile is GRCh38.p14,
   GENCODE 50 and MANE 1.5. A supplied FASTA avoids downloading the catalog
   genome. Local resources declared in `core.resources` and valid cached
   files are reused. Retain valid source files and their provenance. Canonical
   names and lengths and FASTA/FAI structure are checked, as are catalog
   relationships and VCF REF. For a verified no-alt FASTA,
   `allow_missing_aux_contigs: true` puts a scoped GTF and a receipt of excluded
   contigs in the work directory. Catalogs remain available for self-comparison.
   No contig aliases, assembly lift-over or replacement REF alleles are inferred.
5. Bootstrap the R package, then run the four workflow steps below. Use `prepare --download` only when download is
   intended. Inputs, models, installed R library and work directory must be
   visible at the same paths on an offline compute node. Submit these ordinary
   shell commands with the site's scheduler and keep job stdout/stderr with the
   private run. Confirm the scheduler, queue, modules, mount visibility,
   read/write permissions, callset paths, sample bindings, exact HLA and
   reference with the site operator before submission.

```sh
config="/path/to/private/standard.yaml"
scripts/neoantimon2 bootstrap
scripts/neoantimon2 prepare "$config"
scripts/neoantimon2 preflight "$config"
scripts/neoantimon2 run "$config"
scripts/neoantimon2 reopen "$config"
```

For a cache already acquired from the pinned public sources, set
`reference.cache` to the existing directory. To check the GENCODE and MANE
files without attempting another download, use:

```sh
python3 scripts/data/download_public_data.py --dest "$cache" \
  --resource gencode,mane --check-only
scripts/neoantimon2 prepare "$config"
```

Check-only validates existing files without making a network request or writing
an acquisition receipt. Run standalone acquisition on a site-approved network
path when the compute node cannot connect. HTTP acquisition with Python 3.9+
on macOS and Linux keeps partial files in `.neo-download-state` under the
cache or acquisition directory. Rerun the same command with the same cache.
The downloader can resume with a verified byte range and a matching strong
ETag. A changed validator or a server that returns a full response triggers a
fresh transfer. Files enter the cache after format and configured checksum
checks. Existing validated reference files are reused.

When HLA is unknown, explicitly set `mode: sequence_only`, omit predictors and
leave HLA empty. This retains reconstructed Origins without inventing HLA or
a patient-matched normal. With known HLA in that mode, peptide–HLA candidates are
calculated without scores. In predict mode each requested class must have
resolved HLA for every patient. A Class II pair must be explicitly supplied;
provider support for individual HLA and lengths is checked during prediction.

### Choose the peptide classes

For Class I WGS with Class I predictors, declare the required lengths explicitly.

```yaml
core:
  peptides:
    classes: [I]
    class_i_lengths: [8, 9, 10, 11, 12]
```

Use `[II]` for Class II or `[I, II]` for both. Omitting `classes` keeps
legacy two-class window generation, including in HLA-free sequence-only
projects. An explicit scope applies before molecular window and Origin
construction across variant, fusion, splicing and supplied sequence paths.
Shared lengths are enumerated once. Direct peptide FASTA occurrences are
retained with their provenance; an out-of-scope length produces no candidate
or exact self query. Configure predictor tasks within the selected classes.
The workflow status and report manifest record the effective scope and
lengths. Use a fresh work directory when changing the declaration.

Exact self compares the complete peptide with all isoforms in the bound
reference proteome and retains overlapping hits and original source headers.
It is distinct from opt-in patient SNP self search and the normal wild-type
peptide mapped to the same Origin.
Small-variant, source and long-read stages can share previously evaluated
queries in the same run when the reference hash, reference identity and
selenocysteine encoding agree.

The CLI can reuse a full reference validation receipt from the same work
directory in `prepare` and `preflight` when the clean bootstrap revision,
reference declarations and observed SHA-256 values agree. The receipt
binds the cached reference-only bundle checksum. The pipeline also rechecks
bound identities when sharing a validated bundle between stages in one
process. Reconstruction and translation can share a selected transcript
feature set when it covers the later query and the original GTF checksum
still agrees. Both stages stream the FASTA catalogs in batches and log
protein and transcript selection separately.

A work directory belongs to one declaration. The first successful `preflight`
creates its Core project and stores the checked somatic plan, scoped germline
events and audit where applicable. `run` with identical inputs reuses these
checkpoints. Use the same checkout and R library for all stages. Bootstrap again
after changing the checkout's Git revision or switching the selected library.
For long stages, set `NEO_WORKFLOW_PROGRESS=1` to record private
`project/intermediate/progress-<PID>.jsonl` stage timing, sampled resident memory
and periodic VCF record and allele counts. Linux also records cumulative process
I/O counters and the process peak resident set. `REUSED` marks verified checkpoint
reads. `NEO_WORKFLOW_PROFILE=1` adds per-operation VCF timing. Profiled runs have
extra timing overhead. Those files can contain input IDs. A changed declaration
needs a fresh work directory.
Keep interrupted runs for diagnosis. For an incomplete prediction on a
completed biological run, retry with the same provider, executable, model,
options and inputs. Use a fresh attempt identifier for each retry.

```sh
scripts/neoantimon2 retry-predictions "$config" attempt-1
scripts/neoantimon2 retry-predictions "$config" attempt-2 attempt-1
```

Each attempt copies verified raw bytes from previously successful allele
batches. It runs incomplete batches again, including any peptide in the batch
with missing required metrics. The status JSON lists reused batches and the
location of the separate attempt artifacts. The original run and its report
retain their evidence and status. Read the retry status and its result files
under `project/intermediate/prediction-retries/`. A repeated attempt with the
same identifier and source reads its saved artifacts. A changed model requires
a separate analysis. Retry checks the declared references, provider, model and
input bindings against the saved project. A changed identity fails before an
attempt is opened. Use `reopen` to inspect the saved analysis. A peptide-level
retry would be needed if a batch repeatedly returns partial output, or if
repeating its successful peptides is impractical due to provider limits or
cost. Such a retry needs independent subset-score validation and separate raw
row provenance for each invocation. Inspect the status JSON to distinguish a failed provider,
partial scores and candidates outside the predictor's supported scope, which
all return exit code 4. An unsupported candidate requires a compatible
configuration and analysis. Standard preflight and run use an advisory project lock.
On shared storage, the writer uses both a kernel lock and a guard directory
created atomically in the shared filesystem. The
[shared run-lock probe](../../scripts/development/check_shared_run_lock.R)
tests this on a disposable directory. On host A, run
`Rscript --vanilla scripts/development/check_shared_run_lock.R hold /shared/new-probe`.
After `LOCK_HELD`, invoke the script with `contend` from host B and verify
`CONTENDER_REJECTED`. Request a normal `release` from host B. After host A
reports `LOCK_RELEASED`, verify `LOCK_REACQUIRED` with `recover` on host B.
Use identical Core revisions and preserve the probe receipts.

An abandoned guard is recovered automatically only when the current process
can verify that it is running in the same host, boot session, and PID
namespace as the former owner, and that the owner's PID is gone. A competing
host cannot clear an unverified guard. For recovery after a host or node
failure, establish that the former writer is fenced and follow the site's
shared-storage recovery procedure before clearing its guard. Use a separate
disposable probe for a forced interruption and verify this refusal from the
other host. The private writer receipt records the host, process and
scheduler job ID. A new writer can restart an interrupted stage and reuse
verified completed stages after acquiring the lock. If a previous release
left a run without a matching writer receipt or a legacy metadata lock is
present, establish the old writer's state before any manual recovery. Keep the completed project, original inputs and references
together so that the saved hashes can be checked on reopen.

On GNU/Linux, the [staged acceptance runner](../../scripts/development/run_wgs_acceptance.sh)
executes `prepare`, `preflight`, `run`, and `reopen` using a new log directory.
It saves each stage's output, timing and exit code. The runner checks
`reopen` after a `run` exit of 4 and returns 4 when the saved result can be
read. A failed integrity check returns its own exit code.

## Somatic FILTER and audit

For WGS with assessed small variants, make literal PASS selection explicit.

```yaml
core:
  somatic_vcf_filter:
    mode: pass_only
```

Use this declaration to reproduce the legacy asserted-ALT behavior.

```yaml
core:
  somatic_vcf_filter: {mode: all}
```

Omission has the same behavior and identity as explicit `all`. When callers
require other FILTERs, `mode: allowlist` and `allow: [PASS, q10, panel]` admit a row when
every semicolon-delimited token is listed. Literal `.` is unevaluated under
`pass_only` and `allowlist`. A row combining `PASS` with failure tokens
is excluded in either restrictive mode.

The policy applies to the `somatic_vcf` role. The run validates the whole
file, including excluded rows. An excluded or unevaluated row supplies no
seed, Origin, phase marker, sequence edit or germline search anchor.
Declared germline and paired SV sources use their own contracts. For an
SV-only project, omit the FILTER block.

The private `somatic_vcf_import` status reports record and allele counts,
FILTER and GT counts, selection outcomes and the location of its compressed
source ledger. Use the ledger's physical line and ALT count to locate original
ALT indexes in the unchanged, bound VCF. The event rows retain selected ALT
indexes and the original fields. The run manifest binds the source and policy.

## Indexed germline and normal comparison

Declare the original matched-normal VCF with its own column binding.
For normal VCFs bound to a somatic sample, the pipeline scopes
germline events to somatic transcript and retained BND dependencies,
matching variant anchors, and records that bridge supported phase encodings.
An adjacent TBI or CSI on a BGZF VCF enables the overlap query when
`tabix` is on PATH. A cold audit streams the original data once to count
records and genotypes, preserve original line numbers and find alleles that
shift when normalized. The plan merges overlapping and adjacent intervals
before invoking Tabix. The audit distinguishes the query result row count,
distinct raw content, and physical source observations. Identical source
lines remain individually traceable. Tabix checks the positional subset.
The whole-file audit validates REF, GT and original rows, and checks
normalized alleles that enter a search window from outside it. Plain VCF and
ordinary gzip use that stream without
an index. Supply one matching index per input. For BCF, supply the original
VCF with its provenance. For multiple normal VCFs on one sample, a separate
stream pass discovers shared markers and phase block connections. The
materialization pass keeps required regions and connected evidence, including
markers outside affected transcript windows. Source-local PS labels remain
independent until linked by evidence. A legacy germline SNP table in a mixed
VCF/table run is scoped after allele normalization. Table observations retain
their genotype-unknown provenance and cannot supply a phase block. Other
non-VCF normal inputs use their format-specific readers. A germline-only project keeps its existing
standalone event inventory. The audit reports which mode it used.
Use `neo_events()` for retained materialized events and the germline audit
for the total input record and asserted allele counts.

The preflight and run stages reuse verified somatic and germline input
checkpoints and the dependency plan. After an interruption, rerun the same
command with the same checkout, inputs, indexes and work directory. A
completed input checkpoint has a receipt with hashes. An unfinished write
is recomputed. A modified committed file fails the integrity check. The
pipeline writer lock applies to recovery. The previous paragraph on shared
storage describes when a site can release an unverified writer guard.

The [WGS fixture generator](../../scripts/development/generate_wgs_import_fixture.py)
creates artificial inputs distributed across 24 chromosomes of a supplied
public GRCh38 reference. The [preflight benchmark](../../scripts/development/benchmark_wgs_preflight.py)
records elapsed time, CPU, peak RSS and the timeout exit separately from the
CLI stage records. Use the [audit benchmark](../../scripts/development/benchmark_wgs_audit.R)
for a component comparison on the same VCF and query intervals.

For a synthetic downstream trial, the [scope generator](../../scripts/development/scope_synthetic_wgs_fixture.py)
can redistribute artificial PASS calls outside coding features while
preserving the VCF row count and per-contig PASS counts. It reuses the
original normal input and index, and records the number of coding
transcripts and the input checksums. It reads only the checksummed fixture
produced by the WGS generator.
`benchmark_wgs_preflight.py --run --class-scope I` can continue from
preflight through reporting and a separate reopen. To exercise licensed
Class I inference, also supply a local `--netmhcpan-archive` and explicit
`--hla` values. Set a per-command `--timeout` that covers the complete
reporting stage. The trial below can be replayed with `--timeout 25200`
on comparable local hardware. The [result verifier](../../scripts/development/check_wgs_prediction.R)
checks the saved synthetic run, predictor values, SNV wild-type pairs and
report artifacts with the same Core library. The
[site acceptance shell](../../scripts/development/run_wgs_acceptance.sh) runs
the four CLI phases with separate GNU `time` records and exit codes. When
`run` returns partial success (4), the shell attempts `reopen` and returns
4 after a successful reopen.

#### Variant phase and structural-source scale

Neoantimon2 indexes retained-fragment germline edits by sample and contig.
The query uses the exact retained exonic coordinates, including split and
reverse-strand fragments. Hypothesis evaluation uses the original variant
order and the same callability, edit boundary and unresolved-haplotype rules.
Transcript eligibility and source provenance retain their original order.
A source junction can still generate many compatible transcript hypotheses.

Phase groups assertions by exact marker and input, then enumerates only
eligible cross-input and same-record, cross-mechanism pairs. Every eligible
anchor record is retained, so the number of anchors can grow quadratically
when the inputs actually support that many pairs. Orientation conflicts
continue to disable cross-input reconciliation in the affected components.

With `NEO_WORKFLOW_PROGRESS=1`, the existing `phase` and `source_extension`
stages have additional records for assertion generation, marker and edge
grouping, conflict resolution, edge ownership, validation and checkpoint I/O.
Source records also count the transcript index, junctions, hypotheses, query
intervals, fragment hits and unique edit hits, along with elapsed time for
background edits, ORFs, peptide windows and Origin assembly. A progress
sample is emitted during long R loops at roughly 45-second intervals when
the loop reaches its next sampling point. Single native calls and checkpoint
writes report their start and finish. Substage intervals are included in the
parent stage. Compare time from the same level of the stage tree.

Use the [source and phase benchmark](../../scripts/development/benchmark_source_phase.R)
and the [prediction and export benchmark](../../scripts/development/benchmark_prediction_export.R)
with independent libraries for the two revisions. The
[peptide normalization benchmark](../../scripts/development/benchmark_export_peptides.R)
compares typed annotations on a bounded slice of a saved synthetic run.
Interoperability export keeps the previous normalized JSON shape and TSV
values. For ordinary peptide annotation types it builds those same values
directly and uses the JSON round trip for records containing other types.
The [synthetic workflow generator](../../scripts/development/generate_source_phase_workflow.py)
builds a phased CLI replay with SAVANA and Severus and a mock predictor;
it requires no patient data or licensed executable. Compare independent
projects with the [typed checkpoint comparison](../../scripts/development/compare_wgs_checkpoints.R)
and the [saved report comparator](../../scripts/development/compare_wgs_reports.py).
Missing required checkpoints produce `INCOMPLETE` and exit 2 rather than a
scientific match; the checkpoint comparison does not cover Prediction or reports.
The latter verifies the report manifest and predictor identity before
comparing scientific records. Time the comparison separately from analysis.

For a fixed revision on a Linux cluster, use
[the performance reacceptance script](../../scripts/development/reaccept_wgs_performance.sh).
Its header documents the install receipt, required configuration, new output
directory and post-run comparison. It runs prepare, preflight, run and an
independent reopen with one CPU slot, records GNU time and end states,
and preserves exit 4 for a partial prediction run. Use one specimen at a
time and leave running baseline jobs and outputs in place. Pass the original
input checksum ledger with the old completed project to verify provenance.
Synthetic results and timings establish regression and scaling only within
the measured fixtures. Site timings and scientific acceptance require a
fixed-input comparison on that filesystem with the licensed predictor.

#### Measure interoperability export from a saved run

The large `annotations.json` writer keeps the existing pretty-printed layout and
field and array order. It encodes bounded plain-list chunks directly and uses
jsonlite's numeric rendering for double-precision values. Chunks with other
types or encodings use the general jsonlite writer. Each chunk is validated
before writing, and the full file hashes are checked again in staging before
the 11-file export can be published. An interrupted export without a published
manifest has no complete bundle. Start another export at a new destination.

Use the [saved-project export benchmark](../../scripts/development/benchmark_prediction_export.R)
with one installed Core revision per R library. Supply new output paths outside
the saved project. Keep the same input project, host and thread settings for
each measurement, and run one measurement at a time.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R_LIBS="$CORE_R_LIB" Rscript scripts/development/benchmark_prediction_export.R \
  --saved-project "$SAVED_PROJECT" "$NEW_EXPORT"
```

The progress ledger alongside the export separates the verified snapshot read
from export. Compare `benchmark_export`, `export_annotations_json`,
`export_file_hashes` and `export_staging_verify` at the same level. The first
includes the other three. Compare all 11 files with the saved-project baseline
to check that peptide, Origin, predictor and caller provenance remain intact.
Times from a local synthetic project describe that fixture and host. Record
cluster timings separately with the performance reacceptance script.

#### WGS memory and storage

For large runs the peptide checkpoint stores each field in separately
checksummed typed RDS parts. The index and every part belong to the same
checkpoint. The interoperability writer verifies, normalizes and writes large
peptide annotation parts in order. It preserves the JSON chunk boundaries even
when an RDS part ends partway through a JSON batch. For that export path,
candidate display evidence is projected in bounded batches for TSV and JSON.
The standard report sorts
Origins by projected keys and constructs the wide Origin rows as it writes them.
Report recovery
reads the Origin and candidate fields and loads verified predictions only
when the report needs them. Existing monolithic checkpoints are read in
place. For a new layout with an existing configuration, use a fresh
output directory. Move a split checkpoint only as part of its complete
saved project, including the index, parts and manifest.

Standard CLI reopen of a completed somatic project checks the saved
snapshot, registered checkpoints, predictions and report. It retains
the candidate IDs and HLA classes needed by status, plus Origin counts.
The full-object public API and configurations for priority, HLA loss,
vaccine selection, recognition, presentation, allo and longitudinal
analysis still materialize results. Report and export keep candidate, Origin,
Event, and linkage indexes for joins. The report reads one verified predictor
RDS at a time and retains the fields needed for reporting and explanation.
Large runtime snapshots use the same bounded JSON serializer as the
interoperability export. A legacy compressed RDS, a single large predictor
result, or one large record can have a substantial transient peak.

The CLI reads the enforced Linux cgroup memory limit when present and
accepts an optional planning cap `NEO_WGS_MEMORY_MIB`. The smaller value
controls record batches in large peptide checkpoints and standard report
writing. Peptide generation uses an indexed SQLite checkpoint when the input has at
least 1,024 translation contexts or one translated protein exceeds 4,096
residues. Smaller new runs keep the existing output format. Set
`NEO_PEPTIDE_STORAGE=sqlite` to exercise the indexed format on smaller
inputs or `NEO_PEPTIDE_STORAGE=legacy` for an independent comparison in a
new output directory. Both settings reuse a scientifically matching,
validated Peptide checkpoint if one is already present.

The indexed format saves ordered batches of Origins, all provenance
occurrences, statuses, distinct exact-self results and Candidate requests.
DBI and RSQLite are installed by the workflow bootstrap. The reader
continues to support monolithic and version 1 partitioned Peptide RDS.
Source exact-self lookup, WT planning and input Evidence look up linked
Origins or sequences by ID, and the export writer can visit annotation
pages. Input Evidence builds and validates Candidate links in Candidate
order from the verified checkpoint. In the split scientific worker,
validation visits both indexed tables, checks Candidate membership against
the indexed peptide group, and verifies the serialized inventory before
handing the run to export. The snapshot writer emits Candidate and Origin
pages in the existing JSON schema. Report recovery uses these pages to
construct a missing snapshot from verified checkpoints.
Large CLI reports project candidate, peptide and link rows in batches.
They retain column kinds and sort keys, then project the requested rows
from resident input in report order. The long prediction table and the
per-Event representatives spool rows to the report staging directory.
The Event summaries reuse the representative counts and scope IDs from
this pass.

For standard somatic CLI runs with an indexed Peptide checkpoint, the
export worker checks the Origin and Candidate JSON against the typed
checkpoint page by page. It indexes Events from that same verified snapshot
in a private SQLite file, merges Source and long-read Candidates with Core
pages in Candidate ID order, and writes Candidate–Origin links after
checking the linked Origin IDs. The peptide and peptide/HLA query
inventories use a staging SQLite file. These indexes are temporary and do
not change the format or identity of the published files. Allow scratch
space for the serialized Events and the query inventory in addition to
space for the export. The worker removes both indexes when done.
Report keeps an Origin projection for the joins and reads the complete
Origin records in batches when writing its table.
For Source metadata, report can also reuse a temporary in-memory positional
index over Source observations and canonical events across output pages.
It retains original record order and duplicates. The index uses an estimated
budget capped at 16 MiB and available cgroup resident headroom; when the
estimate exceeds that allowance or records cannot be indexed safely, report
uses the original scan. The allowance is not a hard process memory limit.

Reconstruction and translation publish small Context arrays as ordinary RDS.
Larger outputs spill as they are generated to a versioned SQLite checkpoint
with compressed typed records. Translation reads reconstructed Contexts in
bounded pages. Peptide generation reads translated Contexts in
reconstruction-ID order, with stable ordering of repeated IDs. Both
checkpoints bind the index, data file and SHA-256. Legacy Context RDS is
still readable. For an independent storage comparison in a new project,
use `NEO_CONTEXT_STORAGE=legacy` or `NEO_CONTEXT_STORAGE=sqlite`. Existing
checkpoint reuse still requires matching fingerprints and verified files.

Indexed Peptide generation first appends a small typed grouping projection to
a temporary SQLite table, selecting only the first Origin record accepted by
the main store. After ingestion it orders those records by sample-peptide and
Origin ID in transactions
bounded by estimated individual record and sequence sizes; one oversized
record remains indivisible. This avoids repeatedly rewriting randomly positioned projection
pages while large Origin records are being saved. SQLite builds the temporary
ordering and ID-uniqueness indexes as separate operations; progress may not
update until each finishes, and they can need additional temporary disk space.
Candidate assembly reads each
group's representative complete Origin and scans the
remaining projections in order. Link writes are bounded and batched. Before
publication, the writer validates every complete Origin in physical table
order against its projection and checks each Candidate link and phase flag.
The published Origin and Peptide records, ordering and legacy readers are
unchanged. Result validation also builds a temporary relation projection
after validating complete Origins, avoiding repeated complete-Origin reads for
multiple HLA Candidates. These scratch indexes need additional temporary disk
space; a single very large record or Candidate can still require substantial
memory. `NEO_WGS_MEMORY_MIB` is a planning budget, not an enforced limit.
The experimental `NEO_PEPTIDE_STORAGE=sqlite-v4` mode replaces v3's
`(group, Origin)` index over the large Origin table with a versioned lookup
table built from ordered compact keys. Before publication it validates the
unique binary key schemas, equal record counts and complete key-set equality;
these conditions allow one ordered difference scan to prove equality. It
retains all Origin and Peptide records and binds the database to
the checkpoint checksum. v4 has a distinct checkpoint fingerprint; v2 and v3
checkpoints remain readable and `sqlite-v3` retains its prior format. Earlier
v3-aware readers can still read the v4 records, but group-filtered access in
those readers may be slower because the v3-specific index is absent. Select
the mode in a fresh output directory and do not treat component tests as a
full-WGS performance guarantee.
The Peptide writer divides a conservative cache allowance between its main
and temporary SQLite databases based on that budget and observed headroom.
When workflow progress is enabled, grouping records started and completed
groups, Origin/Candidate/link counts, bounded write transactions, SELECT
counts, rates and an estimated remaining time. On Linux it also reports
process I/O counter differences: `rchar`/`wchar` are logical transfer counts,
whereas `read_bytes`/`write_bytes` are kernel-attributed counters and may not
describe host storage behind a shared filesystem. SQLite temporary page size
is a logical size; filesystem allocation and cache charges can differ.

Large Native prediction runs write typed measurements, provider statuses,
core mappings and mutant/WT comparisons to a checksum-bound SQLite
checkpoint. Report and independent `reopen` read those records in pages. The
Prediction link validator aggregates the ordered link table once when checking
counts, ordinal bounds, invalid values and missing relations; the stored
link records and their integrity checks are unchanged. The grouped check can
use temporary SQLite space for the per-Candidate summaries.
Raw predictor files, query ordering and logical prediction identity stay the
same. Existing prediction RDS files are readable. For a storage comparison
in a fresh project, set `NEO_PREDICTION_STORAGE=legacy` or `sqlite`.
With indexed Origins, the CLI and prediction retry write the mutant/WT
comparison plan to a temporary SQLite file as they generate its rows. Run
identity, checkpoint fingerprinting and pair-result assembly read the plan in
the original Candidate/Origin order. The complete Origin association is
saved with each pair; repeating a WT query across Origins requires only one
query template. The temporary plan uses the R session's scratch space
(`TMPDIR`) and is regenerated when required. Completed raw predictor batches
retain their existing reuse checks. Use `NEO_PREDICTION_PLAN_STORAGE=legacy`
or `sqlite` to compare the two plan paths in independent projects.

With indexed Peptide checkpoints, the standard CLI and prediction retry
read Candidate records in pages for provider planning. Temporary SQLite
indexes bind each distinct allele/peptide query to all its Candidates and
keep run identity, input order, unsupported statuses and normalized output
order the same. Predictor input reads only its query range. Output mapping
reads ahead in small groups bounded by the serialized Candidate sizes and
uses smaller pages for heavily shared queries. Provider-specific physical
batch sizes and verified native
outputs follow the existing retry rules. The provider index includes WT
query templates without retaining every template in memory. Set
`NEO_PREDICTION_QUERY_STORAGE=legacy` or `sqlite` in independent projects
for a comparison. Its SQLite file and the WT plan use `TMPDIR`.

With indexed Peptide checkpoints and no configured somatic-evidence sources,
the standard CLI reads the verified Phase Event checkpoint into a temporary
disk index after prediction. Evidence generation and snapshot serialization
visit Events in checkpoint order. The checkpoint checksum, Event schema,
identity and the Candidate–Origin–Event links are validated. The scratch
index uses TMPDIR and is removed after the worker completes. Runs with
configured somatic-evidence sources retain the existing Event read path.

For large Event imports, Phase computes assertions and orientation edges
before writing resolved Events in their original order. When the Event input
exceeds a budget-dependent planning threshold, Phase stores assertions in a
temporary SQLite file and reads them in size-limited pages. Individual large
assertions still need to be read in full. The Event collection and orientation
graph remain in memory, so this does not bound the complete Phase stage. The
temporary file requires writable `TMPDIR` space and is discarded on completion
or failure; it is not a reusable checkpoint. For controlled comparisons in
separate workspaces, `NEO_PHASE_ASSERTION_STORAGE=sqlite` or `memory` forces
the respective layout; the default `auto` uses the planning threshold. This
does not change which assertions or Events are analysed. The writer validates
the global primary key and each emitted record. The Phase stage applies the
verified projection to the typed Event collection it owns and hands that
collection to Reconstruction. The relative
phase graph used by Reconstruction and Translation indexes block endpoints
and orientation separately from the recorded anchor proofs. The Phase
checkpoint retains all assertions, links and supporting records.

The Source extension processes compatible transcript pairs one at a time,
in the same transcript order as the in-memory reconstruction. It saves
typed transcript and ORF hypotheses in a checksum-bound SQLite sidecar
beside the Source checkpoint. The standard CLI validates and reads that
inventory in bounded pages. Reports and interoperability JSON consume
the hypotheses from the sidecar. Candidate metadata, Origins and provider
observations continue to use the Source checkpoint. Earlier Source RDS
checkpoints can still be opened. The checkpoint comparison tool compares
hypothesis IDs, types, values and ordering across the two representations.

Candidate assembly records Phase membership compactly over the ordered
Origin index. The final Candidate still contains its complete Origin IDs,
supporting and conditional subsets, and distinct phase conditions. An
individual Candidate with many Origins therefore needs room for that
record when it is returned or written.

An indexed streamed report keeps Source and long-read peptide-to-Origin
mappings in a temporary disk index instead of building an additional complete
in-memory mapping. Event references for one Origin are shared while links are
assembled and written in size-aware pages. A report row still contains its
complete source set. For indexed streamed reports, verified staged Source
Origins and peptide metadata are read in pages, rather than materializing the
complete Source Origin and self-match collections a second time. Source
Candidate records, Origin IDs, some report indexes, and individual large
records can still require substantial memory. Full-object APIs and older
checkpoint readers retain their existing behavior. Allow space in the report's
temporary directory for the index.

The public R API can materialize all prediction records on request. Large
indexed somatic CLI reports assemble Native Candidate views and VAF
provenance in pages. Core and merged Candidate views share a page read and
reuse identical evidence paths; structural additions still retain their
own paths. The report looks up projected Origin–Event fields in a temporary
SQLite database under the report staging directory. Budget scratch space
for the index, sorted output and report together. The private index is
discarded before the completed report is published.

The split CLI report worker pages through verified Core Events in an index.
It reads compact Event fields for joins, summaries and representative
selection, and reads full Event records for the Event table. A recovery that
performs its own full snapshot validation still reads the Event table.
The report worker holds compact Candidate and Origin projections and the
structural Event catalog. It writes Candidate–Origin relations as integer
pairs to a scratch index, reads them by Origin, and writes their table in
the public order directly from that index. Somatic priority, long-read
extensions and other optional overlays can also need full Native result
tables. Source extension outputs, CLI coverage and a single very large
record can require additional memory. Patient-specific SNP self-search
still uses the complete Candidate input. The MHCflurry adapter reads the
complete output CSV for each logical batch.

The standard CLI runs scientific analysis, interoperability export and
reporting in three consecutive R processes. Each worker releases its heap
before the next starts. Export and report bind to the validated snapshot and
recheck the committed artifact hashes. The CLI reports the three process IDs
in `status-run.json` and keeps the existing exit codes. Rerun `run` after an
interruption to reopen the scientific checkpoint and finish any pending
outputs. Use `NEO_WGS_RUN_PROCESSES=single` for a same-build memory comparison
in a separate output directory. The in-process R API remains available.

Phase Events, transcript and reference indexes, Candidates, prediction plans,
report joins and structural-extension outputs can still require substantial
memory. Older Peptide formats and workflows
with optional full-result consumers continue to use the full snapshot. The
public R API can still return all records in memory.

With neither detected nor specified memory, the planning default is
8192 MiB. Set memory limits in the scheduler or container runtime.
The planning budget controls batches and is independent of Candidate and
Origin selection.
Use enough local or shared scratch for the complete original project, a
fresh output directory, and atomic report/export staging. A scientific
checkpoint comparison of different RDS layouts uses temporary typed
slices outside the two projects. Keep the filesystem quota under review
as cohort size and annotation depth grow. Use the memory benchmark and
site-specific limits before selecting a budget for an unfamiliar cohort.

On Linux with cgroup v2, use the [memory measurement wrapper](../../scripts/development/measure_wgs_memory.py)
inside a fresh container per CLI phase with `--cpus 1 --memory 12g --memory-swap 12g`
for a 12 GiB example. Supply `--expect-limit-mib 12288` and separate
work, temporary and evidence directories. Set `RUN_OUTPUT` to the
project's output directory and use fresh measurement directories per step.

```sh
python3 scripts/development/measure_wgs_memory.py --expect-limit-mib 12288 \
  --work "$RUN_OUTPUT" --temp "$MEASUREMENT_ROOT/run-tmp" \
  "$MEASUREMENT_ROOT/run" -- scripts/neoantimon2 run "$CONFIG"
```

The wrapper records GNU time, sampled per-process and descendant RSS,
and cgroup memory counters including anonymous memory and charged file cache.
On Linux it also samples unlinked temporary files still open by the process
tree under the specified temporary directory. These sampled peaks can miss
short-lived files; an incomplete descriptor inspection is reported explicitly
and must not be interpreted as zero usage.
Share the same input and installation conditions for
each revision, keep sufficient host reserve, and use fresh output paths.
Linux arm64 synthetic controls completed `prepare`, `preflight`, `run`
and `reopen` at 8, 12 and 16 GiB, with one CPU and cgroup swap disabled.
The initial 16 GiB run on PR #32 produced 32,578 candidates and 124,885 Origins. Its
maximum RSS was 11.52 GiB, compared with 12.43 GiB for the baseline.
The cgroup peak, which includes file cache, was 15.29 GiB, compared
with 14.94 GiB for the baseline. In a fresh cgroup, `reopen` peaked
at 0.83 GiB RSS and 0.86 GiB of cgroup memory. The 16 GiB project used
4.46 GiB of allocated output space after `run`, including the report.
The follow-up reused this saved project at a 12 GiB cgroup limit.
The initial implementation was killed during JSON serialization. The
streamed export completed with 3.34 GiB peak process RSS and 7.41 GiB
peak cgroup memory, and preserved all eleven files byte for byte.
A fresh run from the same 650 synthetic loci then completed all four CLI
phases at 12 GiB, with a `run` peak RSS of 6.10 GiB, cgroup peak of 9.23 GiB,
zero OOM kills and swap, and 4.51 GiB of allocated output space. In a new
process `reopen` verified 32,578 candidates, 124,885 Origins and the report.
The [report record comparator](../../scripts/development/compare_wgs_report_records.py)
compares standard report fields across independently identified runs, including
mixed Class I/II projects.
Independent 32 and 64 GiB constraints and high-load real cases still
need site acceptance before setting production memory requirements.
Use the [site memory acceptance wrapper](../../scripts/development/reaccept_wgs_memory.sh)
to select a 16, 32 or 64 GiB request with an independent output directory,
SHA-specific installation receipt and the fixed PR #31 comparison.
Set `NEO_JOB_MEMORY_CGROUP` to the scheduler's absolute job cgroup path
when it is visible, and record the enforced limit and swap policy with the
job accounting. The acceptance wrapper records peak and event counters
from that path when they are readable. It also captures stage-boundary
memory statistics so the charged file cache and anonymous memory can be
reviewed separately.

#### WGS prediction memory

Prediction identity and checkpoint fingerprints use the same canonical byte
format and SHA-256 as earlier runs. Long containers are staged on disk so the
encoder can write the exact payload-length prefix and hash the byte stream.
Keep writable local temporary space for the current serialization and its
nested containers. The biological IDs and scientific scope are independent
of physical prediction batch size.

For a large phase result, the standard run retains the somatic SNV IDs used
by WT planning and releases the phase records and reference bundle before
invoking predictors. After Prediction it verifies and rereads the phase
checkpoint for Evidence and result generation. This trades an additional
sequential read and validation for lower live memory across Prediction.
Source ORF windows are passed to Origin construction one at a time; supplied
sequence windows are generated in bounded batches. In the default path,
Source Origins and Candidates still accumulate in memory. The
[standalone Source window stress test](../../scripts/development/stress_source_windows.R)
compares ordered typed output against a fixed baseline; it is not a full WGS
or Source-stage acceptance. Phase and Source construction still require substantial memory.
Large Prediction checkpoints use a versioned SQLite store for measurements,
statuses and WT results. Repeated large Origin-link lists can be stored once
with the Candidate and read by score-only consumers without reconstructing
those lists. Older prediction checkpoints remain readable. Evidence lookup
uses a temporary disk index when an indexed checkpoint has more than 100,000
keys; allow scratch space for it. Candidate records with many Origins, Source
results, report and export joins, and the full-object R API can still require
memory proportional to the data they materialize. An experimental standard
CLI path is selected explicitly with `NEO_PEPTIDE_STORAGE=sqlite-v3` and
`NEO_SOURCE_STORAGE=sqlite-v1`. When indexed prediction is available, patient
SNP self-search is off and no long-read input is present, it writes Source
Origins, self matches, Candidates and their links to checked indexed
checkpoints and combines Core and Source links on disk for prediction. The
standard snapshot validation and reopen validate those Source records and
links in bounded pages without materializing the complete Source object; an
individual unusually large record must still be read in full. The Source
checkpoint can be explicitly materialized by the R API, and current reporting
and export still materialize Source records. Other configurations
retain the existing compatibility path. These options are experimental and
do not establish a bound for a complete WGS run or demonstrate full-scale
32 GiB acceptance.

NetMHCpan 4.2f keeps one logical query inventory per allele and runs its
physical parts sequentially. The plan uses the configured memory budget,
current process RSS and visible cgroup charges to size the parts. The
model and OS need additional memory. Keep the scheduler or container
limit separate from `NEO_WGS_MEMORY_MIB`. For an exact unpartitioned
comparison, set `NEO_PREDICTION_BATCH_QUERIES=0` in a fresh workspace.
A positive integer overrides the query cap for this version. NetMHCIIpan,
MHCflurry, and other NetMHCpan versions retain their existing batch layout.

Native output and diagnostic logs are written as files. DTU text is parsed
incrementally. Each successful part retains the input and output checksums,
command, physical file reference and row index. The run compares those
records with the current plan before reusing work, including metrics and
candidate assignments. A nonzero tool exit can leave a partial artifact
for diagnosis. The interrupted standard workflow can reuse completed
verified parts with the original layout. For a completed run, the existing
`retry` command can reuse compatible successful parts. Earlier caches and
single-batch predictions remain readable. A run with partial predictions
retains the existing exit code 4 contract.

A licensed Mac arm64 NetMHCpan 4.2f control compared 110,000 synthetic
HLA-A*02:01 queries with eleven physical parts of 10,000 each.
The peptide order and all four BA/EL outputs matched at the precision
printed by the predictor. The
[native comparison utility](../../scripts/development/compare_netmhcpan_batches.py)
checks those columns, query completeness and requested paired peptides.
The report stores physical artifact details from the execution that
produced it. Raw references and row numbers can differ between layouts.

Use the [native SHIROKANE acceptance procedure](shirokane-wgs-acceptance.md)
in an allocated AGE batch job with a clean fixed checkout. The runner
bootstraps into an isolated library and saves CPU and memory settings,
fixture hashes, all four CLI exit codes, process-tree
RSS, cgroup counters and observed workload sizes. The acceptance
verifier requires at least 710,000 preflight and materialized phase Events,
110,000 unique queries in a logical Class I allele batch and
17,750,000 Evidence metric rows. The full fixture cycles synthetic coding
templates across distinct loci to exercise repeated peptides and keep the
Class I query load closer to the target. It preserves each locus and Origin.
The lower-memory fixture also runs mock Class II prediction. Both use
deterministic mock predictors in the end-to-end measurement.

Strict acceptance requires a dedicated Linux cgroup with an effective 32 GiB
hard limit, no swap and one enforced CPU. It also requires successful AGE
accounting after the job ends. Use the separate `site-limit` mode when
the scheduler allocation is available and the hard limit cannot be proved.
Its completion record carries the site scope and cannot unlock real-data
reacceptance.

The proposed full fixture is for independent 32 GiB acceptance. Completion
at that scale and patient WGS memory requirements remain open. Compare
the same fixture against the preceding fixed revision on the same host,
pin predictor assets, and account for physical output differences when
reviewing the existing strict report and checkpoint comparisons.
Use the [fixed real-data wrapper](../../scripts/development/reaccept_shirokane_global_memory.sh)
for real data once the full synthetic acceptance passes. Preserve earlier
results and choose a new output directory.

#### WGS Evidence recovery and acceptance

Post-Prediction Evidence stores typed Event, metric and Candidate-Origin
link parts under an immutable, versioned checkpoint. Event ID lookups
can read an individual record and keep a small display cache.
Metric rows are generated with their Event and written in original order.
The batch controller uses both counts and estimated object bytes from
`NEO_WGS_MEMORY_MIB`. This remains a planning value. A single indivisible
record, the Event input and compact linkage indexes can exceed the size
of a single output batch. Eligibility parts reuse the committed source
Evidence. Standard reports read Event Evidence in sample and Event ID
order and keep the same TSV/gzip columns and raw JSON. Explicit R
accessors returning every record require memory for the returned object.

Older completed monolithic Evidence checkpoints remain readable in place.
`reopen` verifies checkpoint hashes, and `resume-report` requires a
completed, matching source Evidence checkpoint. If Prediction completed
but source Evidence did not, preserve the original output and start an
independent run. The Evidence storage fingerprint changed. Editing a
checkpoint or reusing predictions by copying them into an unrelated run
would bypass the required validation.

Use the [Evidence acceptance runner](../../scripts/development/reaccept_wgs_evidence.sh)
to rerun a representative case under its actual scheduler or cgroup
limit. Keep the prior outputs and use a fresh work directory. A shell
termination status and an RSS close to the requested limit do not
identify an OOM kill. Compare job accounting, cgroup events and recorded
progress before assigning a cause. Existing report-only checks can run
through the [Class I comparator](../../scripts/development/compare_wgs_reports.py)
and [all-record comparator](../../scripts/development/compare_wgs_report_records.py)
without running Prediction again.

Use [the synthetic Evidence fixture](../../scripts/development/stress_wgs_evidence.R)
for isolated Evidence tests. It exercises 25 metric rows per Event,
additional expression rows, explicit read observations, CN intervals,
compound Origins and typed report/export projection. Run the build and
verify commands in separate R processes and use the memory wrapper above
with a fresh dedicated cgroup when comparing independent peaks. A 50,000-Event
synthetic run with one CPU, a 12 GiB cgroup and swap disabled generated
1,250,004 metrics and checked 6,250 Candidate-Origin links. Generation and
the separate verification/report/export-projection processes peaked at
0.36 and 0.41 GiB RSS, respectively. This fixture tests the Evidence stages
in isolation. Patient runs retain additional workflow objects and need
their own end-to-end measurements.

#### Downstream benchmark scope

A macOS arm64 component comparison of exact self used the entire public
GENCODE v50 protein-coding translation FASTA. The comparison with
commit `87d51bb` preserved every hit, including deterministic order, accession,
header and position.

| Query set | Unique peptides | All hits | Previous elapsed (s) | Indexed elapsed (s) |
| --- | ---: | ---: | ---: | ---: |
| Synthetic windows | 362 | 424 | 35.936 | 5.192 |
| No matches | 96 | 0 | 18.390 | 4.414 |
| Short repetitive sequences | 4 | 176,613 | 23.716 | 15.672 |

Measurements used local APFS and the shared OS file cache. The latter
two cases ran alongside a VCF audit. The dense case spent 11.373 s
ordering and materializing the complete result.

On the same synthetic WGS inputs, both versions returned identical retained
Origin, local WT, candidate, self and predictor-request records for a fixed
subset of 12 translation contexts. With both Class length sets, the
component took 609.129 s at the comparison revision and 12.429 s after
grouping and exact-self changes. Explicit Class I took 9.380 s and produced
575 of the 3,357 Origins from both-Class enumeration. The 1,425 Class I
candidates and their request records were identical. The three cases ran
in succession while other validation jobs were active.

A full synthetic run used 1,071,216 somatic VCF rows (88,440 PASS),
16,258,985 normal VCF rows, 127,979 Events, and a dependency scope of
2,300 coding transcripts. It used the same public GRCh38/GENCODE v50
reference, explicit Class I lengths 8–12, three Class I alleles, and
licensed macOS arm64 NetMHCpan 4.2f. The four standard CLI commands each
returned 0. Elapsed time was 6.48 h in total, including
32.80 min in preflight, 89.261 s in peptide generation,
295.441 s in prediction (128.847 s in DTU execution), 212.04 min
in reporting, and 8.06 min in the separate reopen.
The run returned 29,112 candidates and 79,164 Origins. All 145,560 Native
values matched the raw DTU rows. It retained 237,492 same-Origin SNV
pair records (16,530 evaluated pairs) and verified the SHA-256 of
all 16 report tables on reopen. Peak CLI RSS was 22.04 GiB
and the saved work directory occupied 10.77 GiB by apparent size.
The sequential stages shared APFS and the OS cache with other tests
during parts of the run. Site runtime and resources need separate
measurement with the site's inputs and filesystem.

#### Replay the saved synthetic report

The [saved-report benchmark](../../scripts/development/benchmark_saved_report.R)
opens the previous successful synthetic CLI work directory and writes another
standard report outside it. Use the library installed by bootstrap. The
benchmark logs data loading, table construction, sorting, TSV encoding and
writing, and SHA-256 validation. A separate process checks the regenerated
report and reads the saved candidates and Origins again. Keep the original
report as the comparison manifest and allow enough space for the new tables.

```sh
export R_LIBS="$NEO_WORKFLOW_R_LIB"
Rscript --vanilla scripts/development/benchmark_saved_report.R \
  generate "$synthetic_work" "$replay_dir/report" "$replay_dir/generate.jsonl"
Rscript --vanilla scripts/development/benchmark_saved_report.R \
  reopen "$synthetic_work" "$replay_dir/report" "$replay_dir/reopen.jsonl"
```

On the same saved full-scale synthetic project, report generation took
1899.68 s after the serialization change, compared with 12,722.668 s
in the earlier CLI run on the same Mac. Peak RSS for the separate report
process was 14.11 GiB. All 16 TSVs and the report manifest were
byte-identical. A separate reopen retained all 29,112 candidates and
79,164 Origins and verified every regenerated table hash. The earlier
timing came from the full CLI workflow. The replay measured the reporting
function in a new process and reused saved predictions.

In one synthetic component measurement on macOS arm64 with R 4.5.1 and
local APFS, both versions audited 599,821 normal records and emitted the same
26,267 event IDs and source rows. The raw and unique interval counts were
10,628 and 10,604. The merged query used 9,579 intervals with the same
86,920 source observations. Parser elapsed time was 798.90 s on the previous
revision and 580.67 s after this change. CPU time was 365.34 s and 225.86 s.
Peak process RSS was approximately 486 MiB and 463 MiB. Other validation
jobs ran concurrently and the filesystem cache was shared.

An earlier concurrent trial reached its 900 s limit during Primary GTF
validation. In subsequent isolated sequence-only trials with the same
synthetic inputs and public reference, PASS-only preflight reached READY in
3,131.39 s at the comparison revision (`04e65f3`) and in 2,210.29 s after
the GTF lookup change. Both runs audited 1,071,216 somatic rows and
16,258,985 normal rows, accepted 88,440 PASS rows, and wrote the same
243,440-event checkpoint with an identical SHA-256.

A separate profile over all 11,254,876 Primary GTF rows timed reading,
parsing and validation independently. Attribute lookup went from 570.58 s
to 99.46 s, and total GTF processing went from 653.61 s to 184.50 s.
The returned transcript metadata had an identical SHA-256. The sequential
macOS arm64 trials used R 4.5.1, local APFS and the normal OS cache.
End-to-end runtime with predictors at the target site remains a separate
measurement.

Called ambiguous sequence (`N`), spanning deletions (`*`), symbolic alleles
and single breakends are legal VCF observations. The importer records their
unresolved interpretation and the original line and ALT index. A symbolic
record uses its declared `END` when projecting the affected span. A paired
breakend can affect either anchored side. Out-of-scope records leave unrelated
origins eligible for their usual evaluation. When an unresolved normal
allele overlaps the translated transcript model, its Origins retain the
candidate and record `GERMLINE_ALLELE_UNRESOLVED`. The patient WT comparison
is held. A possibly co-occurring unresolved somatic allele has the reason
`SOMATIC_ALLELE_UNRESOLVED`. A definite GT that excludes the ALT leaves the
selected alleles evaluable. Invalid rows, incorrect allele indexes and known
REF disagreements fail small-variant VCF input validation, including records
outside the candidate search scope. [VCF 4.3 specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

For stop loss, an in-frame edit wholly projectable inside a downstream exon
can contribute when translation reaches it. A normal edit enters both
sequence layers when its genotype confirms both copies or links the selected
normal haplotype to the tumor event in cis. A cis somatic edit enters the tumor
layer. The pipeline maps each recalculated stop back to reference coordinates
before checking downstream edits. Unresolved phase, splice-crossing and
out-of-frame extension edits retain a translation reason and the related
event IDs when they affect the translated segment.

### Patient SNP self comparison

The default search reports exact matches across all sequences in the
configured reference protein FASTA. Same-Origin WT uses the normal-side
germline evidence, regardless of the setting below. To additionally compare
observed coding SNPs from one matched normal VCF across independent genes,
set `core.patient_snp_self: true` in YAML or `neo_config(patient_snp_self = TRUE)`
in R. The default is false. Read `patient_snp_self` in the candidate details
returned by `neo_explain()`. The option leaves the reference hits,
same-Origin WT and Native decisions unchanged.

The optional comparison reports matches across modeled phase states, possible
phase-dependent matches, and reference hits lost from modeled copies.
An explicit no-call, filtered or non-SNP record that overlaps a coding region
marks that isoform as unresolved for this comparison, with its source rows in
`coding_coverage_gaps`. An absent site is outside the evidence supplied by
the VCF. Isoforms and states outside CDS, genotype or phase coverage are recorded.
Unobserved sequence and non-SNP differences limit interpretation of a
negative result. Normal-germline inputs and patient comparison artifacts
belong in the private run directory.

## Recover a report from saved predictions

If prediction checkpointing finished and reporting stopped, retain the work
directory, input files, indexes, reference files, model installation and logs.
For an earlier checkout, keep the original work directory untouched and use a
private, writable copy of its `project/` in a new work directory. Use an
ordinary copy or copy-on-write filesystem clone. Use the original input and
reference paths and explicitly declare the original installed predictor and
model paths in the new YAML. Preserve the sample bindings, policy, options and
SHA-256 configuration. Wait for the original writer to exit before copying.

```sh
export NEO_WORKFLOW_PROGRESS=1
scripts/neoantimon2 resume-report "$recovery_config"
scripts/neoantimon2 reopen "$recovery_config"
```

Check the exit status of each command. Report recovery verifies the sealed
checkpoints, input/index and reference identities, and the saved predictor
request, executable and model checksums. It checks the raw prediction and
query-input files. Recovery uses the saved molecular and prediction outputs
without rerunning input audit, reconstruction, peptide generation or the
predictor. If the runtime snapshot was interrupted, the saved phase, peptide
and source-evidence checkpoints are required. A missing or incompatible stage
requires diagnosis before resuming.

Recovery publishes the standard tables atomically and verifies them against
the report manifest. An existing report is verified in place. To regenerate
a damaged report, preserve it separately and use a fresh recovery directory.
A storage or integrity failure exits 3. Saved partial prediction still exits
4 after report recovery. Check `status-resume-report.json` and an independent
`status-reopen.json` for the report ID, candidate and Origin counts, prediction
coverage and verification states.

Progress logs distinguish prediction checkpointing, stored-result decoding and
validation, report assembly, single-table TSV serialization, checksums, manifest and CLI
completion. On Linux the process peak RSS in the progress log is cumulative
for R; use GNU `time -v` around each CLI process and scheduler accounting for
job-level resource measurements. The snapshot decoder and TSV encoder batch
the serialized work. The CLI releases each table after writing it to the private
staging directory. Complete reporting and explicit R table requests still
hold decoded records and indexes in memory, so the required memory scales
with the data and annotation scope.

## Read the output

The work directory contains `project/`, the `report/` TSV tables and hash
manifest, a candidate example explanation when candidates exist, and
`status-*.json`. `reopen` reopens the saved Core project and verifies its
report table hashes. See the [offline viewer and report contract](result-reporting.md)
for sharing and private review. Raw provider records, execution logs, model
identity and query hashes are in the project's prediction artifacts. BA nM and
rank, EL score and rank, and optional MHCflurry signals remain distinct.
Start with `report/pmhc_candidates.tsv` and join `pmhc_predictions.tsv` by
`candidate_id` to inspect `BA_nM`, `BA_rank`, `EL_score` and `EL_rank`.
Follow `candidate_origin_links.tsv` to `origins.tsv`. For BNDs,
`source_observations.tsv` preserves the original records and
`source_hypotheses.tsv` links the reconstructed transcript and ORF to the
source event. Inspect `native_run_statuses.tsv` for predictor diagnostics.
The report manifest binds saved table hashes and native model metadata.

`SUCCESS` requires all four finite DTU measures for each candidate in the
requested class. `NO_CANDIDATES`, `SEQUENCE_ONLY`, `NOT_REQUESTED`,
`INPUT_INSUFFICIENT`, `EXECUTION_FAILED`, `UNSUPPORTED`, `FAILED` and
`PARTIAL_SUCCESS` have different meanings. Exit 0 means ready, no candidates,
sequence-only, or successful completion. Exit 2 indicates input/configuration
failure after a work path is established, exit 3 execution/integrity failure
and exit 4 incomplete requested prediction. Provider diagnostics are retained
locally; a zero score is a valid observation. Inspect `status-prepare.json`
for a missing or incompatible archive/model and `status-preflight.json` for
sample/HLA bindings and BND diagnostics. Use the CLI error when a configuration
fails before the work directory can be created. Unresolved BND observations
remain in the report even if they yield no peptide.

### Store the standard report as compressed TSV

The default report still uses the original `.tsv` filenames, columns and
values. To store the same tables compressed, set this in the workflow YAML
for a new report.

```yaml
report:
  format: tsv-gzip
```

Keep the same setting for `run`, `resume-report`, and `reopen`. Each table
is written directly as `.tsv.gz` in the staging directory and published
atomically with `manifest.json`. The manifest declares the
`result-report-storage-1.0.0` storage format and records each stored file's
bytes and SHA-256. The table schema, row order, Origin links and score precision
are the same after decompression. The choice only affects the standard report.
The project checkpoints and the `external-export-1.0.0` interoperability
bundle retain their original formats.

To view or move an individual uncompressed table, decompress to a separate
location with `gzip -dc -- /path/to/report/pmhc_candidates.tsv.gz`. For a
complete uncompressed bundle with a matching manifest, open the project in R
and use `neo_report_bundle(project, dir = "/new/path", format = "tsv")`.
The R API also accepts `format = "tsv-gzip"` for a new report directory.
Use a fresh location to change formats. `reopen` verifies the existing report
and rejects a storage setting that differs from its manifest.

For a single project, SAVANA and Severus 1.5/1.7 paired BNDs, alone or
together, use the same export path. The interoperability export
preserves the extension's candidates, Origins, observations and event IDs.
It reuses validated Core snapshot rows and normalizes the extension records
separately. A shared candidate retains its Core record and receives the
additional Origin links. The standard report uses the same merged graph.

Small synthetic cases with a matched germline substitution exercised
Severus 1.5 and 1.7 separately and each together with SAVANA. Sequence-only
runs verified caller observations, fusion translation, export, plain and
compressed reports and independent reopen. These tests establish the
saved-output contract on synthetic inputs. WGS throughput and site acceptance
are measured separately.

Use `python3 scripts/development/test_severus_bnd_export.py . /new/evidence`
with a bootstrapped checkout to reproduce the synthetic CLI controls. The
default exercises sequence-only execution, and `--mock` adds a test-double
prediction. Supply `--netmhcpan /path/to/authorized-4.2f-archive` for the four
licensed paired-BND controls. The licensed test retains the original score
output and verifies the BA/EL values by source row. The fixture uses artificial
HLA and includes a separate small-variant mix in the sequence-only and mock
test sets.

For a like-for-like NetMHCpan 4.2f Class I acceptance comparison, the
[saved-report comparator](../../scripts/development/compare_wgs_reports.py)
reads plain and gzip reports, verifies their saved hashes, and compares
candidate identities, Origin and Event links, per-candidate BA/EL coverage,
and mutant/WT pairs. For paired-BND-only inputs with optional germline
background, fusion reports may omit the small-variant phase projections.
Mixed small-variant runs still require those columns. Adding a caller changes
the input set. Review shared and additional junctions separately in that case.
The comparator requires the original project manifests and a separate
scratch directory for its disk index. Run and reopen status, scheduler
accounting, input-index provenance and performance measurements are evaluated
separately. Use synthetic results to verify the comparison procedure.

## Paired breakends

Use `somatic_sv_vcf` for SAVANA or Severus 1.5/1.7 somatic paired BNDs. It can be the only
genomic input or accompany a `somatic_vcf`. Keep the original file, caller
version, sample mapping, and all ALT/REF records. The parser requires
compatible reciprocal endpoints including MATEID, reference anchors, exact
coordinates and orientations. A present GT must support the ALT. Both
directions can yield transcript hypotheses. Passing exonic anchors allow an
agreed inserted sequence; both intronic anchors can use retained exon
boundaries without an inserted sequence. Mixed exonic/intronic anchors,
complex paths, unsupported SV types and unresolved pairs remain diagnostics.
A declared VCF `EVENT` with more than two records stays unresolved as one
complex event. The reader keeps its records without modeling separate
fusion candidates from the individual reciprocal pairs.
An isolated reciprocal pair with exact orientations, compatible transcript
anchors and a single agreed insertion determines a retained sequence for
each compatible transcript pair. Where normal evidence blocks a transcript
pair, the held hypothesis keeps that pair's IDs and the blocking evidence.
Multi-junction modeling requires the ordered, phased path across junctions.
SAVANA support values and classifications stay with the original observations.
[SAVANA VCF fields](https://github.com/cortes-ciriano-lab/savana#somatic-vcf) · [VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

The DNA-based result is a `STRUCTURAL_HYPOTHESIS`. Inspect the report's source
observations, transcript hypotheses, ORFs, frame and Origins. A sequence can
also have independent molecular or RNA evidence. The BND is not by itself
observed RNA, expression evidence or a small-variant Native grade. BEDPE and
insertion FASTA are not used to fill missing BND relationships. The RNA fusion
and splice adapters have their own input contracts.
[Source and evidence contracts](source-evidence-and-priorities.md)

<a id="severus-17"></a>

### SAVANA 1.3.5 classification

Use the original classified somatic VCF with `somatic_sv_vcf` and bind the
tumor VCF column explicitly. Set the input version to `"1.3.5"`. Neoantimon2
uses the exact `##source=SAVANAv1.3.5` declaration and the writer's scalar
`INFO/CLASS` definition to identify the classification path.

| CLASS definition | Eligible labels on both reciprocal records |
| --- | --- |
| SAVANA 1.3.5 model output | Both `PREDICTED_SOMATIC` or both `RESCUED_SOMATIC` |
| SAVANA 1.3.5 PacBio filters | Both `SOMATIC` |
| Earlier explicit SOMATIC-compatible SAVANA inputs | Both `SOMATIC` |
| Legacy strict/lenient, custom parameters, ambiguous or unknown method | Retained as excluded observations with a reason |

The model classifier's somatic writer permits both model labels. This
does not establish that an ordinary model run emits rescued calls. Custom
models use the same model-classification writer and its label vocabulary.
A custom parameter category can collide with a legacy label without sharing
its meaning. Version mismatches and pairs with conflicting labels are
retained with exclusion reasons. PASS and a compatible class still require
the existing mate, support, coordinate, anchor, and transcript checks.

Keep the VCF unchanged. Saved results reopened with the corrected version
preserve the original interpretation. Use a fresh work directory to assess a
run affected by the previous CLASS gate. After report generation, run:

```sh
python3 scripts/development/audit_savana_report.py /path/to/report
```

The audit reads the manifest and the declared plain or gzip tables. A
missing table is an error. Counts are distinct within each group. A junction,
Origin or candidate can contribute to multiple groups, so do not sum group
counts as global totals. Consult observation and hypothesis records even when
the CLI exits successfully and the candidate count is zero. The
[synthetic model fixture](../../tests/fixtures/source/savana135-model.vcf)
uses reciprocal synthetic anchors, writer-style IDs, GT, support and
two-endpoint AF. It omits unused depth and phasing fields.
[Fixed SAVANA classifier](https://github.com/cortes-ciriano-lab/savana/blob/83c915e9ed97d5c75f391663e2d2e314685f709b/savana/classify.py#L615-L670)

### Severus 1.5 and 1.7

Use the original `severus_somatic.vcf`. Set the input's `version` to `'1.5'`
or `'1.7'` to match its exact `##source=Severus_v1.5` or
`##source=Severus_v1.7` header. Set `vcf_sample_id` to the verified
tumor column and give its `binding_reason`, even for a single sampled column.
Use a distinct input ID for each caller. If SAVANA and Severus describe the
same tumor, bind both inputs to that one project sample using the verified
mapping. The canonical fusion uses the normalized retained anchors, sides and
inserted sequence. Equivalent junctions share hypotheses and candidates while
preserving each caller's observations. Nearby junctions retain distinct source
identities and can converge on the same peptide–HLA candidate.

Severus writes interbase alignment boundaries. For the retained lower flank
the 1-based anchor is the boundary value; for the retained upper flank it is
the boundary plus one. The pipeline checks reciprocal `MATE_ID`, ALT orientation,
`STRANDS`, precision, filter and the selected tumor's `GT:VAF:hVAF:DR:DV`.
A placeholder `N` is resolved from the bound reference FASTA. The report
preserves the original reference field, coordinates, FASTA anchors and
sample-specific support. A supplied concrete anchor is checked against FASTA.
The complete selected input and reference digests are stored in the project.
Version 1.5 has a distinct paired ALT convention for mixed directions. The
parser verifies the ordered `_1` and `_2` writer records and their shared
`STRANDS` before deriving retained directions. A missing or inconsistent mate
remains unresolved. For retained fragments, reference-checked homozygous
germline substitutions and fully internal short indels are applied in
transcript orientation. The hypothesis keeps the edit IDs and coordinates.
Indels at a retained boundary, edits that conflict, germline callability
gaps, and unresolved haplotypes leave the fusion sequence unresolved.

Severus 1.7 writes the same read-derived `INSSEQ` into both mates. The VCF alone
does not establish the read traversal relative to the ordered anchors. The
pipeline inserts a sequence once when its orientation is invariant under
reverse-complement and both `INSLEN`/`INSSEQ` declarations agree. Other cases
retain diagnostic reasons such as `INSERTION_SEQUENCE_UNAVAILABLE`,
`INCONSISTENT_INSERTION` or `SEVERUS_INSERTION_ORIENTATION_UNRESOLVED`.
BND hypotheses are DNA reconstructions. Unpaired breakends, symbolic SVs and
unsupported Severus versions remain outside the supported reconstruction path.
[Severus 1.5 writer](https://github.com/KolmogorovLab/Severus/blob/a83f7c09ce43555d0919a8e050c8638f4fd14b26/severus/vcf_output.py) · [Severus 1.7 writer](https://github.com/KolmogorovLab/Severus/blob/3dc316d6a3c1711d51782b597699979e329df523/severus/vcf_output.py)

## SNV mutant and wild-type predictions

Predict mode automatically adds eligible SNV WT queries for the configured
Class I or II provider. With each candidate–Origin link, the pipeline uses
the existing equal-length normal-side peptide correspondence and phase
information. An origin whose peptide has a single causal SNV and a resolved
or invariant peptide window can be compared when its WT sequence is distinct
and equal in length. An unresolved phase, compound somatic cause, or unavailable
WT correspondence is recorded as `NOT_EVALUABLE` with its reason. Other
variant types, including BND-only candidates, do not initiate SNV pair requests.

The same allele and native predictor run applies to both sides. The adapter
deduplicates physical peptide–HLA requests and keeps each Origin's pair
mapping. WT comparisons do not add candidate IDs to the biological candidate
table. `report/snv_prediction_pairs.tsv` records both sequences, HLA,
candidate and Origin IDs, predictor and run ID, status per side, BA nM and BA
rank, and DTU EL score and rank. Evidence columns include the native raw file
and row. The report distinguishes a reference-based normal comparator from a
patient-normal reconstruction using declared germline context. Either is
computed from the available inputs; absent germline observations do not establish
the patient's genotype.

Inspect `status-run.json` and `status-reopen.json` under `prediction.snv_pairs`.
If a requested and evaluable pair is incomplete, the available scores are saved
and the standard workflow exits 4. Sequence-only mode marks prediction as
`NOT_REQUESTED`. Set `options.snv_pairs: false` under a predictor to disable
pairs for that request. If every request disables pairing, the pair summary is
`NOT_REQUESTED`. Reopening reads saved data and verifies report integrity.
Completed runs with native predictions saved before pairing show
`NOT_RECORDED` for pairs. Use a fresh `work_dir` to request new predictions.

## Germline no-calls and normal-comparison coverage

In a germline VCF, `.`, `./.` and `.|.` are explicit no-calls. They generate
no confirmed ALT. A reference call such as `0/0` is counted separately. Partial
calls such as `0/.` and `1/.` are tracked separately and do not enter germline
reconstruction. Called ALT indices are kept for complete non-diploid GTs, with
diploid phase left unevaluated. A VCF that provides ALT but omits GT retains
the source-assertion interpretation with unknown genotype. The original file,
FILTER, and the FORMAT values for imported events remain available as provenance.

The CLI records input-level counts in `germline_import` in preflight, run and
reopen status JSON. Audit fields include FILTER and GT counts, no-event reasons,
and unevaluated partial or non-diploid calls. For small-variant transcript
origins, explicit no-calls that overlap an exon or its splice boundary in the
same logical sample mark all origins from that transcript with
`GERMLINE_CALLABILITY_GAP`. These are provisional sequences from the
available inputs. No patient-normal WT sequence or SNV WT prediction is issued
for those origins. Other transcripts retain the existing comparison behavior.
The bound reference proteome screen remains a reference-only comparison.
Positions absent from the VCF do not establish normal callability. This check
does not reconstruct unknown alleles or apply to externally supplied peptides
or separate fusion/sequence-source origins.

## Verify Severus and SNV pairs with synthetic inputs

From the repository root, the verifier generates the standard YAML and runs
`prepare`, `preflight`, `run` and `reopen`. It checks both sequences and
their four DTU measures against the raw predictor rows, and verifies the
reported Origin links, both caller observations and unchanged files on reopen.
Set `archive` to the licensed local NetMHCpan 4.2f archive for your platform.

```sh
archive="/absolute/path/to/the/licensed-NetMHCpan-archive.tar.gz"
check_root="$(mktemp -d "${TMPDIR:-/tmp}/neo-severus-check.XXXXXX")"
export NEO_WORKFLOW_R_LIB="$check_root/R"
scripts/neoantimon2 bootstrap
python3 -B scripts/development/test_severus_snv.py "$PWD" "$check_root/check" \
  --netmhcpan "$archive"
```

An already configured NetMHCIIpan 4.3k directory containing its launcher and
`data` can be included using `--netmhciipan`. Running without either license
option tests the software path with a synthetic mock, including single-caller,
joint and phase-conditional inputs. Open `check/verification.json` and
`check/mixed/standard.yaml`. The generated YAML points to the private work
directory holding the saved project, report and status files.
[Severus fixture](../../tests/fixtures/source/severus_somatic.vcf) ·
[SAVANA fixture for the same junction](../../tests/fixtures/source/savana-severus-shared.vcf)

## Supplied fragments, transcript scans and optional evidence

Add a TSV as an input record, using these exact tab-separated headers.

| Role | Columns | Interpretation |
|---|---|---|
| `nucleic_acid_fragment` | `record_id group_id sequence strand reading_frame reference_protein_id reference_start_aa` | DNA or RNA in declared orientation; frame 1–3. Protein ID includes the reference version; the 1-based start indexes the oriented translation. Use `.` for both comparison fields if unavailable. A comparable fragment contributes windows containing a difference and their reference windows. A match contributes a source observation with no altered window. An uncomparable fragment yields supplied-sequence windows; ambiguity and translation stops are traceable. |
| `transcript_scan` | `record_id group_id transcript_id region start_nt end_nt reading_frame` | Use the reference-release's versioned transcript ID. `CDS` uses the annotated protein with `.` for the last three fields. `TRANSCRIPT` reads the 1-based inclusive interval on the oriented reference transcript with frame 1–3. All surviving overlapping windows have reference-scan Origins, separate from tumor mutations. |

Declare the sample and the originating format or source version on the input,
and group on each row. Set peptide lengths for
each class in `core.peptides`. Counts in a study must preserve source labels
when the same peptide–HLA candidate has multiple Origins. A missing or
out-of-bounds comparison is not an observed sequence difference.

To verify these inputs with both licensed DTU providers, use a fresh output
directory outside the checkout. This example checks the translated fragment,
CDS and transcript windows, candidate links, raw BA/EL values and read-only
reopening. An indel is included as a separate molecular control.

```sh
check_root="$(mktemp -d "${TMPDIR:-/tmp}/neo-sequence-check.XXXXXX")"
export NEO_WORKFLOW_R_LIB="$check_root/R"
scripts/neoantimon2 bootstrap
python3 -B scripts/development/test_standard_sequence_sources.py "$PWD" "$check_root/results" \
  --netmhcpan "/path/to/licensed-4.2f-archive.tar.gz" \
  --netmhciipan "/path/to/configured-4.3k"
```

The test writes its input TSVs, VCF, standard YAML and a `verification.json`
summary in `results`.

Existing MHCflurry **2.x** is an optional Class I provider. Use its verified
environment, real model directory and full version in the YAML. Configure BA
with `mhc1_binding` and `options.affinity_only: true`; use
`mhc1_presentation` for BA and presentation. MHCflurry presentation is a
separate result from DTU EL. To add the upstream VEP table, declare
`somatic_vep` or `germline_vep` with its sample and caller version. Use VEP's
`--tab` output and the [required fields and reference bindings](inputs.md#genomic-and-hla-input).
To add measured
DNA/RNA counts, expression, FACETS segments, purity, CCF, or LOH, use
`core.somatic_evidence.sources` with each source kind, sample, path and
provenance. For optional paper-method numeric priorities with external WT
scores, standardize the scores with the external converter contract and supply
them to the scoped numeric priority API's
`wild_type_predictions` argument. Check the existing [WT join contract](source-evidence-and-priorities.md) and its
[sourceable paired BA helper](../../inst/examples/paper-binding.R)
before interpreting a pair. Missing, conflicting, and measured-zero evidence retain
their own states. [Input and evidence schemas](inputs.md) · [Results and WT comparison](results-and-explain.md)

## Compare a SAVANA reacceptance run

For the synthetic 1.3.5 model fixture, add `--savana-135` to the
[licensed Class I check](#check-a-licensed-class-i-archive-with-synthetic-inputs).

For a site acceptance rerun after the SAVANA gate change, retain the strict
baseline comparison. A change in the SAVANA path can change a fusion or add a
fusion Origin to an existing pMHC. Use
[`compare_savana_small_variants.py`](../../scripts/development/compare_savana_small_variants.py)
with the same report, project and scratch arguments as the strict comparator.
The Origin projection checks the saved small-variant Origin, WT pair and
linked prediction details without assuming the full candidate set is stable.
When strict comparison gives a valid mismatch, an operator must reconcile the
SV differences against the original observations and approve the site-local
evidence before starting case B. The
[case A gate](../../scripts/development/gate_savana_reacceptance.py) checks the
review binding. A partial execution or unverified input does not pass.
