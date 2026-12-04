# Standard small-variant and paired breakend workflow

Use a fixed development checkout on Linux or macOS. Record its commit, OS,
CPU, R version, each provider's build, and its model identity. Run the CLI from
the checkout. The commands call the normal Core APIs and use an isolated R
library and result directory. The setup guide also documents the R-only APIs
and optional dependencies. [Setup](setup.md) · [Input contracts](inputs.md)

## Start with an offline example

R 4.1 or later is required. Keep the R already used on your machine or HPC;
load your site's R module if needed. The first command builds Core into
`NEO_WORKFLOW_R_LIB` (defaults to `~/.local/share/Neoantimon2/R`). If an import
is missing, rerun with `bootstrap --install-deps` on a node with access to the
R repository. This installs into your user library. A compiled dependency
may need your site's compiler and system libraries. Select a local
`NEO_WORKFLOW_R_LIB` when you need separate revisions.

```sh
scripts/neoantimon2 bootstrap
demo="$(mktemp -d "${TMPDIR:-/tmp}/neo-demo.XXXXXX")/standard.yaml"
scripts/neoantimon2 demo-config "$demo"
scripts/neoantimon2 prepare "$demo"
scripts/neoantimon2 preflight "$demo"
scripts/neoantimon2 run "$demo"
scripts/neoantimon2 reopen "$demo"
```

The small synthetic reference and VCF travel with the installed package. This
example makes 65 candidates and 65 Origins with predictions `NOT_REQUESTED`.
Its fixture does not represent real patients, a full genome or predictor accuracy.

## Prepare a real run

1. Copy the [standard workflow YAML](../../config/standard-workflow.example.yaml)
   to a private location outside the checkout. Set `work_dir`, VCF paths, the
   tumor-to-patient relationship, and an explicit list of confirmed HLA alleles
   and Class II alpha~beta pairs. For a VCF column label that differs from the
   project sample ID, declare both `vcf_sample_id` and `binding_reason`.
   Multi-sample VCFs require those explicit fields. For an 8-column SV VCF,
   assign the file to the sample using the callset provenance and omit
   `vcf_sample_id`. A matched normal or germline VCF is an additional input, with
   its own binding. Phase sets from different callsets are not reconciled by
   this wrapper.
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
5. Run the four commands below. Use `prepare --download` only when download is
   intended. Inputs, models, installed R library and work directory must be
   visible at the same paths on an offline compute node. Submit these ordinary
   shell commands with the site's scheduler and keep job stdout/stderr with the
   private run. An HPC operator must verify callset paths, sample bindings,
   exact HLA and reference on the cluster before submitting.

```sh
scripts/neoantimon2 prepare /path/to/private/standard.yaml
scripts/neoantimon2 preflight /path/to/private/standard.yaml
scripts/neoantimon2 run /path/to/private/standard.yaml
scripts/neoantimon2 reopen /path/to/private/standard.yaml
```

When HLA is unknown, explicitly set `mode: sequence_only`, omit predictors and
leave HLA empty. This retains reconstructed Origins without inventing HLA or
a patient-matched normal. With known HLA in that mode, peptide–HLA candidates are
calculated without scores. In predict mode each requested class must have
resolved HLA for every patient. A Class II pair must be explicitly supplied;
provider support for individual HLA and lengths is checked during prediction.

A work directory belongs to one declaration. Rerunning the same inputs reuses
validated checkpoints. A changed declaration needs a fresh work directory.
For an explicitly retried predictor request use a new work directory with the
updated predictor options, such as a distinct `retry_token`. Keep interrupted
runs for diagnosis. Keep the completed project, original inputs and references
together so that the saved hashes can be checked on reopen.

## Read the output

The work directory contains `project/`, the `report/` TSV tables and hash
manifest, a candidate example explanation when candidates exist, and
`status-*.json`. `reopen` reopens the saved Core project and verifies its
report table hashes. See the [offline viewer and report contract](result-reporting.md)
for sharing and private review. Raw provider records, execution logs, model
identity and query hashes are in the project's prediction artifacts. BA nM and
rank, EL score and rank, and optional MHCflurry signals remain distinct.

`SUCCESS` requires all four finite DTU measures for each candidate in the
requested class. `NO_CANDIDATES`, `SEQUENCE_ONLY`, `NOT_REQUESTED`,
`INPUT_INSUFFICIENT`, `EXECUTION_FAILED`, `UNSUPPORTED`, `FAILED` and
`PARTIAL_SUCCESS` have different meanings. Exit 0 means ready, no candidates,
sequence-only, or successful completion. Exit 2 indicates input/configuration
failure after a work path is established, exit 3 execution/integrity failure
and exit 4 incomplete requested prediction. Provider diagnostics are retained
locally; a zero score is a valid observation.

## Paired breakends

Use `somatic_sv_vcf` for SAVANA somatic paired BNDs. It can be the only
genomic input or accompany a `somatic_vcf`. Keep the original file, caller
version, sample mapping, and all ALT/REF records. The parser requires
compatible reciprocal endpoints including MATEID, reference anchors, exact
coordinates and orientations. A present GT must support the ALT. Both
directions can yield transcript hypotheses. Passing exonic anchors allow an
agreed inserted sequence; both intronic anchors can use retained exon
boundaries without an inserted sequence. Mixed exonic/intronic anchors,
complex paths, unsupported SV types and unresolved pairs remain diagnostics.
SAVANA support values and classifications stay with the original observations.
[SAVANA VCF fields](https://github.com/cortes-ciriano-lab/savana#somatic-vcf) · [VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

The DNA-based result is a `STRUCTURAL_HYPOTHESIS`. Inspect the report's source
observations, transcript hypotheses, ORFs, frame and Origins. A sequence can
also have independent molecular or RNA evidence. The BND is not by itself
observed RNA, expression evidence or a small-variant Native grade. BEDPE and
insertion FASTA are not used to fill missing BND relationships. The RNA fusion
and splice adapters have their own input contracts.
[Source and evidence contracts](source-evidence-and-priorities.md)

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

Existing MHCflurry **2.x** is an optional Class I provider. Use its verified
environment, real model directory and full version in the YAML. Configure BA
with `mhc1_binding` and `options.affinity_only: true`; use
`mhc1_presentation` for BA and presentation. MHCflurry presentation is a
separate result from DTU EL. To add the upstream VEP table, declare
`somatic_vep` or `germline_vep` with its sample and schema. To add measured
DNA/RNA counts, expression, FACETS segments, purity, CCF, or LOH, use
`core.somatic_evidence.sources` with each source kind, sample, path and
provenance. A WT comparator peptide in an Origin can be exported for
corresponding predictor runs; standardize the WT scores with the external
converter contract and supply them to the scoped numeric priority API's
`wild_type_predictions` argument. Check the existing [WT join contract](source-evidence-and-priorities.md) and its
[sourceable paired BA helper](../../inst/examples/paper-binding.R)
before interpreting a pair. Missing, conflicting, and measured-zero evidence retain
their own states. [Input and evidence schemas](inputs.md) · [Results and WT comparison](results-and-explain.md)
