# Neoantimon2

Neoantimon2 is an R package that connects **molecular reconstruction, prediction
evidence and candidate review** in one project. Start with called variants and
reference or upstream transcript models, or with a supplied peptide FASTA. Each
peptide–HLA candidate retains its distinct molecular Origins or supplied-sequence
origins. Trace Native selection to the supporting Origin and its DNA and
peptide-window phase evidence, then save review decisions for later confirmation.

The [Converter Registry](https://github.com/hase62/Neoantimon2-Converters)
adapts output from supported external BA, EL and IM predictors. The Core imports
those scores with their task, model, units and provenance. The standard workflow
can also run configured native predictors locally. Optional workflows cover experimental planning and
PIRCHE-inspired indirect HLA class II analysis.

[Reproduce the paper results](docs/reproducibility/paper/README.md) ·
[Peptide phase and automatic selection](docs/user/phase-aware-selection.md) ·
[Try the offline example](#quick-start)

## New here? Start here

Use **main, the latest development version**, for the current tutorials and offline
viewer. [Record the exact source revision](#choose-a-version) for reproducible use.

1. Open a checkout containing `scripts/neoantimon2`. Record its commit and run the [offline example](docs/user/standard-workflow.md#start-with-an-offline-example).
2. To verify a local DTU installation, try the [licensed Class I check](docs/user/standard-workflow.md#check-a-licensed-class-i-archive-with-synthetic-inputs) or the [Severus and SNV pair check](docs/user/standard-workflow.md#verify-severus-and-snv-pairs-with-synthetic-inputs).
3. For your own data, copy the [standard YAML](config/standard-workflow.example.yaml) and follow the [configuration steps](docs/user/standard-workflow.md#prepare-a-real-run). Run `prepare`, `preflight`, `run` and `reopen` with the same YAML. Find the report and status files under `work_dir`.

## Installation

Use R ≥ 4.1.0. Install the current default-branch development package:

```r
install.packages("remotes")
remotes::install_github("hase62/Neoantimon2", ref = "main", upgrade = "never")
```

For a fixed analysis, substitute its recorded commit for `main` and
obtain the saved datasets from the [paper guide](#reproducibility-snapshot).

Restart R before replacing a loaded package. The commands use normal R package
installation; local source build, isolated installation and examples are checked
in the [integration validation recipe](docs/user/reproducibility.md). Network and
system-library/compiler requirements depend on your platform. For exact
reproduction, pin the audited commit rather than a moving branch.

Human references, predictor engines and model weights are not bundled or installed
automatically. Native predictors and BAM readers have optional dependencies;
see [setup](docs/user/setup.md) and [resource/tool contracts](docs/user/resources-and-tools.md).
Acquire licensed tools separately under their terms.

<a id="try-it-in-five-minutes"></a>
## Quick start

This is an executable **synthetic, offline** example. It downloads no references
and invokes no predictor:

```r
library(Neoantimon2)
source(system.file("examples", "quickstart.R", package = "Neoantimon2"), local = TRUE)
results[, c("sample_id", "ligand_sequence", "mhc_key", "prediction_status", "grading_status")]
neo_explain(p, candidate_id = results$candidate_id[[1L]], format = "text")
reopened <- neo_project(path = p$path)
stopifnot(identical(neo_results(reopened), results))
```

The hand-authored example produces **1 Event, 7 Origins and 4 candidates** using
tiny 3-/5-aa test windows. Prediction is `NOT_RUN`, Grade is `NOT_GRADED`; these
are not negative predictions or grade E. These windows are not human-analysis
settings. The script leaves `p`, `events`, `origins` and `results` in R.

<a id="analyze-your-own-data"></a>
## Standard-length tutorial and offline results

After the small technical check, follow the [First Real-Data Workflow](docs/user/first-real-data-workflow.md).
Its **authored synthetic input** uses the ordinary reconstruction route and explicit
Class I 8–12mers / Class II 15mers: **1 Event, 65 Origins, 65 candidates**, all
`NOT_RUN` / `NOT_GRADED`. These are generated candidates, not evaluated binders.

For a completed project `p`, make a standalone browser report:

```r
source(system.file("examples", "report-html.R", package="Neoantimon2"), local=TRUE)
view <- write_neo_report_html(p, tempfile(fileext=".html"))
view$path  # open this local HTML in a browser; no R needed for viewing
```

The [viewer guide](docs/user/result-reporting.md#offline-html-viewer) explains
search/sort, all linked Origins/Events, separate Native/External records, privacy
and output limits. Sharing mode pseudonymizes identifiers and withholds paths and
free-form metadata; the HTML still contains scientific data. Keep the returned
`private_id_map` locally to trace aliases. Full private output requires explicit
confirmation. This sourceable utility adds no exported API and changes no saved
result or TSV/JSON contract.

## Supplied peptides, external scores and candidate review

| Your starting point | What you can do |
| --- | --- |
| A peptide FASTA and known HLA | Add the `peptide_fasta` input to a project and run `neo_run()`. Each record is used at full length. Identical sequences for the same sample and presenter share a candidate, while their separate input records remain traceable. |
| A completed project and external prediction output | Import standardized predictions with `neo_analyze_external()`. To report length-specific reference percentiles for supported human Class I raw scores, supply `reference_percentiles` with a matching local manifest. The original scores, provider ranks and native decisions remain available. |
| Candidates ready for manual review | Open the private offline HTML view, record decisions and save the review JSON. Reopen it in another browser session. If displayed evidence changes, revisit the decision before exporting the confirmed shortlist. |

Use the [worked steps and input contracts](docs/user/candidate-review-and-reference-percentiles.md) for all three operations.
A FASTA-only project can be used without genomic reference files. Declared HLA
is required for peptide–HLA candidates. A supplied sequence alone provides no
somatic support. Reference conversion requires a reference distribution from the
same verified predictor and model, allele, peptide length and score channel.
Human review records and comments stay in private review files.

<a id="start-here"></a>
## Workflow navigation

| Your goal | Entry point |
| --- | --- |
| Try the package in five minutes after installation | [Quick Start: small offline synthetic example](#quick-start) |
| Analyze somatic variants | [Inputs and reconstruction](#inputs-and-reconstruction) → [First Real-Data Workflow](docs/user/first-real-data-workflow.md) |
| Use a peptide FASTA or record review decisions | [Supplied peptides, external scores and candidate review](#supplied-peptides-external-scores-and-candidate-review) |
| Import external BA / EL / IM predictions | [External predictor workflow](#external-predictor-workflow) |
| Plan experiments or export complete results | [Experimental Yield](#experimental-yield-estimation) · [Reporting](#complete-result-reporting) |
| Analyze indirect HLA / PIRCHE-inspired presentation | [Scope and one-command workflow](#indirect-hla--pirche-inspired-analysis) |
| Reproduce the current paper results | [Package and exact reproduction commands](#reproducibility-snapshot) |

[Installation](#installation) · [Documentation](docs/README.md) ·
[Citation](#citation) · [License](#license)

## Inputs and reconstruction

Declare sample/patient identity, tumor VCFs, patient HLA and verified
assembly-compatible reference resources. With the R API, configure them with
`neo_config()` and `neo_project()`, run `p <- neo_run(p)`, then read `neo_results(p)`.
Each VCF input binds one sample. Use the [standard workflow](docs/user/standard-workflow.md)
for explicit column bindings and paired somatic BNDs from SAVANA or Severus 1.5/1.7.
See [SAVANA 1.3.5 classification](docs/user/standard-workflow.md#savana-135-classification)
for model labels and the report audit.
Both callers use the [same export and reporting path](docs/user/standard-workflow.md#store-the-standard-report-as-compressed-tsv)
for single-project runs. Shared junctions retain observations from each caller.
For WGS, explicitly select the desired [somatic FILTER policy](docs/user/standard-workflow.md#somatic-filter-and-audit).
For constrained memory, see [WGS memory and storage](docs/user/standard-workflow.md#wgs-memory-and-storage)
for streamed export annotations and Origin reports, the projected CLI reopen,
the planning budget, and disk requirements. See the
[WGS prediction memory guide](docs/user/standard-workflow.md#wgs-prediction-memory)
for streamed run identity, physical NetMHCpan batches and retry. Indexed
runs read Candidate records from the Peptide checkpoint in pages and keep the
ordered provider queries and their Candidate mappings on disk. Evidence
linking and scientific snapshot validation also visit Candidate pages.
Large reports spool per-Event representatives to the staging directory. Mutant/WT
plans are generated and read in pages for identity and result assembly. Large
Native predictions save
scores, statuses and WT comparisons in a typed checkpoint that CLI reporting
and reopen read in pages. Repeated large Origin-link lists in these checkpoints
are stored separately and can be shared by measurements. The standard CLI runs analysis,
interoperability export and report in consecutive R processes so each worker
releases its heap before the next starts. For indexed somatic runs, the export
worker reads Core Candidates in order from the Peptide checkpoint and
indexes Events and the query inventory in temporary SQLite files.
Large reconstruction and translation stages write typed Contexts to indexed
checkpoints as they are generated. Peptide generation reads translated
Contexts in order and writes Origins, their occurrences and Candidate records
to an indexed checkpoint. Candidate grouping uses a temporary ordered
projection to avoid repeatedly reading complete Origin records; the complete
records and their provenance remain in the checkpoint. The pipeline validates and writes
the indexed Origins to the runtime snapshot in pages.
The experimental `NEO_PEPTIDE_STORAGE=sqlite-v4` mode builds its group lookup
from those compact keys; `sqlite-v3` remains available for compatibility.
In standard somatic CLI runs, export and report read verified Origins by ID or in pages from the
same checkpoint. Large CLI reports also write projected candidate, peptide
and link rows in batches. For large indexed somatic reports, the CLI joins
Origin and Event records through a scratch index and assembles Native
Candidate details one output page at a time. The
[WGS memory guide](docs/user/standard-workflow.md#wgs-memory-and-storage)
describes storage compatibility and the remaining whole-result operations.
Source reporting may build a budget-limited event-position index to avoid
repeatedly scanning the same Source observations for each Candidate.
An explicitly selected experimental path stores Source and Candidate links in
indexed checkpoints through prediction. Reporting and export can still
materialize Source records and large Candidate groups. A complete WGS run
under a 32 GiB limit has not yet been demonstrated.
The [SHIROKANE synthetic WGS acceptance](docs/user/shirokane-wgs-acceptance.md)
runs the fixed full-scale test in a native AGE job before real-data reacceptance.
Post-Prediction Evidence is stored and validated in parts. See
[WGS Evidence recovery and acceptance](docs/user/standard-workflow.md#wgs-evidence-recovery-and-acceptance)
for legacy results, report recovery and memory-limited acceptance.
For large runs, the [compressed TSV report](docs/user/standard-workflow.md#store-the-standard-report-as-compressed-tsv) is available through the YAML.
The original VCF stays bound to the run and the source ledger records each decision.
Set the [peptide Class scope](docs/user/standard-workflow.md#choose-the-peptide-classes)
before WGS enumeration when the analysis only uses Class I or Class II.
The [variant phase and structural-source scale guide](docs/user/standard-workflow.md#variant-phase-and-structural-source-scale)
covers retained-fragment indexing, phase evidence, the byte-compatible
[interoperability JSON writer](docs/user/standard-workflow.md#measure-interoperability-export-from-a-saved-run)
and fixed-revision cluster acceptance.

The [downstream benchmark](docs/user/standard-workflow.md#downstream-benchmark-scope)
documents exact self measurements and links to the synthetic replay and site
acceptance shell.
The standard prediction workflow evaluates eligible SNV mutant and wild-type
peptides together. Multiple samples use
separate declarations, including samples of the same patient.

For a real analysis, explicitly configure desired lengths, for example:

```r
cfg <- neo_config(peptides = list(class_i_lengths = 8:12,
                                  class_ii_lengths = 15L))
```

These are explicit example lengths, not defaults. The historical defaults remain
Class I **8:11** and Class II **13:25**. This only declares configuration; supply
actual references/inputs before executing an analysis. Reference bundles are
normally several GB; retain their full required scope and integrity. Class II candidate generation requires supported complete
presenters, not an invented alpha partner.

Current main retains the molecular conditions under which each sequence exists.
A resolved normal/germline-background label does not establish every somatic
phase relation. Conditional-only support stays unevaluated in native selection;
see [molecular conditions and alternate-Origin decisions](docs/user/results-and-explain.md#molecular-conditions-and-native-support),
including the bounded explicit-cis stop-loss and Sec annotation limits.

The standard exact normal-self search covers all proteins in the configured reference
proteome. To model observed normal SNPs in other genes, enable
[patient SNP self comparison](docs/user/standard-workflow.md#patient-snp-self-comparison).
Normal comparison for the same Origin uses the matched germline independently.

Supported tumor VCF FORMAT evidence can supply DNA VAF without BAM or a manual
Event-ID table. DNA BAM is optional fallback/verification; RNA BAM can supply
variant-specific allele support. Expression is imported from external estimates;
Neoantimon2 does not quantify expression from BAM. ASCAT is executed externally;
supported outputs are imported with explicit identity/build/coordinate checks.
Missing observations remain unavailable, and reported fractions do not become
invented read counts. See the [continuous user guide](docs/user/getting-started.md)
and [source evidence and numerical priorities](docs/user/source-evidence-and-priorities.md).

### Before the first real-data run

Follow the [First Real-Data Workflow](docs/user/first-real-data-workflow.md) for
one continuous preparation → diagnosis → execution → interpretation → reopening
recipe, plus an authored synthetic standard-length example. Before `neo_run()`:

```r
source(system.file("examples", "first-real-run.R", package="Neoantimon2"), local=TRUE)
# Use your reviewed cfg/samples/hla/inputs; this creates no project or output:
check <- first_real_run_check(cfg, samples, hla, inputs, output_dir=cfg$paths$run_root)
check$software
check$effective
check$checks
stopifnot(check$ok)
```

The helper is a sourceable example, not a new exported API. It reuses resource,
length and HLA validators, checks VCF header bindings and output permissions,
and keeps paths/identifiers out of default output. No predictor process or
download starts. Configured tools are reported **not probed**; an explicit
`neo_check_predictors(..., smoke_test=FALSE)` can still execute help/version
commands. The guide explains that separate opt-in and how to read `NOT_RUN`,
Origin links and the existing `neo_report_bundle()` tables.

<a id="add-external-predictions-if-needed"></a>
## External predictor workflow

1. Read a completed project and export queries with `neo_export_bundle(p)`.
2. Execute a legitimately obtained predictor separately on supported queries.
3. Convert its unmodified output using a reviewed [Converter Registry adapter](https://github.com/hase62/Neoantimon2-Converters).
4. Import with `neo_analyze_external()` and an explicit policy; inspect
   `neo_external_results()` and `neo_external_explain()`.

| Channel | Modeled quantity | Interpretation |
| --- | --- | --- |
| BA | Peptide–MHC binding | Affinity or provider-defined rank; retain original unit/direction |
| EL | Eluted ligand/presentation | Provider-specific presentation score or rank |
| IM | Immunogenicity | Model-specific output, not experimental demonstration of a T-cell response |

Provider, predictor/model versions, run identity, task, metric, unit, direction,
status and all matched Origins are retained. External evidence does not overwrite
Native results. Raw BigMHC-IM scores are not calibrated experimental positive
probabilities. BA, EL and IM scales are not interchangeable and are not combined
into a universal score. The Registry supplies converters, not predictor engines.
See the [external contract and offline example](docs/user/external-predictions.md). Optional [reference percentiles for matched external scores](docs/user/candidate-review-and-reference-percentiles.md#optional-local-reference-percentile) remain a separate measurement.

For existing NetMHCpan 4.1b or NetMHCIIpan 3.2 output, use a reviewed converter
that supports the exact source format and preserves the original score, unit,
version and query identity. Those two legacy formats require a custom adapter
under the external contract at the
[verified Registry revision](https://github.com/hase62/Neoantimon2-Converters/tree/8523eb4525f94f2f3f40a42dcbed575cd74b4d62).
The legacy indirect-HLA route also requires the
[strict versioned BA binding contract](docs/user/workflows.md#allo-contexts-and-strict-indirect-hla)
for candidate and self-scope matching.
The current Core verification scope excludes both legacy standalone engines
and new comparisons against archived NetMHCIIpan 3.2 BA output. The 4.3k
workflow has separate verification evidence.

For [NetTCR 2.0 recognition output](docs/user/workflows.md#presentation-and-recognition-evidence),
the authors' paired-chain CLI ran locally on macOS with synthetic inputs.
Two of its five unmodified prediction rows matched Core candidates, and the
imported results matched on reload in a separate R process.

## HLA loss of heterozygosity

Use the [LOHHLA workflow](docs/user/inputs.md#lohhla-standalone-and-import) to
import computed allele-level results. Verification covered importing these
results, linking them to candidates and reopening the saved project. The
upstream coverage calculation was exercised with synthetic GRCh38 reads
already aligned to allele coordinates. The standard run from BAMs using
Novoalign and `novoindex` was outside this verification scope.

## Experimental Yield Estimation

`neo_yield_evidence()` describes experimental-reference evidence for each exact
peptide–HLA pair, separately from Native A–E Grades:

- **A:** exact peptide and exact HLA tested; retain positive/negative/conflicting records.
- **B1:** exact peptide, different HLA. **B2:** exact HLA, equal-length peptide
  differing at one residue. Both subtypes may apply; neither proves equivalent TCR recognition.
- **C:** sufficient exact-HLA reference records under configurable provisional thresholds.
- **D:** limited reference evidence, not low immunogenicity. An unavailable database
  gives an explicit unavailable status rather than an invented category.

`neo_experimental_yield()` independently assigns four score bins and profile
rates. Evidence A–D/B1/B2 **never modifies the probabilities**. Frozen,
predictor/endpoint-specific empirical profiles and explicitly assumed exploratory
scenarios are distinct modes. The bundled IMPROVE-derived scenario is **not** a
validated BigMHC-IM/BA/EL calibration or patient-specific probability.

Default planning counts each unique peptide sequence once per sample. Its
best-scoring HLA is a labeled primary proxy; all alternative HLA/candidate/Origin
associations remain available. Expected positive count `sum(p_i)` differs from
probability of at least one positive `1 - prod(1 - p_i)`, which assumes independent
outcomes. Targets 50/80/90/95% return unavailable plus a reason when unreachable;
no artificial candidates are added.

Run the explicitly synthetic numerical illustration:

```r
source(system.file("examples", "experimental-yield.R", package = "Neoantimon2"), local = TRUE)
plan <- experimental_yield_example()
plan$summary
plan$targets
plot(plan)
```

This standalone numerical example is not evidence for the genomic demo above.
For saved Native or imported External results, use the
[Experimental Yield guide](docs/user/experimental-yield.md) and an explicit reference/profile.

<a id="understand-your-results"></a>
## Complete result reporting

`neo_report_bundle()` is a read-only export, separate from the existing
`neo_export_bundle()` interoperability/hash contract. For the completed Quick Start:

```r
report <- neo_report_bundle(p, dir = tempfile("neo-report-"))
report$tables$event_summary
report$tables$event_best_by_channel
report$tables$pmhc_candidates
```

Its Event representatives are unavailable in this unpredicted demo, truthfully.
For a completed research project, optionally supply explicit existing external
analyses and a yield plan **derived from that same project's candidates**:

```r
# These variables refer to your existing completed project/analysis/plan:
research_report <- neo_report_bundle(p_saved, dir = "new-research-report",
  analyses = list(existing_external_analysis_id), yield_plan = plan_for_this_project)
```

| View | Meaning |
| --- | --- |
| Event | Original mutation, associations and separately selected Native/exact external channel representatives |
| Peptide | Unique sequence per sample; optional synthesized-peptide planning and primary-HLA proxy |
| pMHC | Every candidate and every matched selected-analysis prediction, including alternative HLAs |
| Origin | Every molecular path, transcript, gene, source Event and available evidence association |

A best candidate never replaces alternatives. Native selection uses existing
rank semantics; external selection stays within a compatible model/run/task/metric,
unit, sample and MHC class. Complete candidate–Origin, Origin–Event and
candidate–peptide linkage tables retain joint multi-Event source sets and separate
germline context; compound peptides are not claimed to arise independently from
each member Event. List fields use JSON rather than being discarded from TSV.

```text
new-research-report/
  manifest.json
  events.tsv, event_summary.tsv, event_best_by_channel.tsv
  peptide_summary.tsv, pmhc_candidates.tsv, pmhc_predictions.tsv
  origins.tsv, candidate_origin_links.tsv, origin_event_links.tsv
  candidate_peptide_links.tsv, molecular_event_evidence.tsv, ...
  experimental_yield_*.tsv    # only when a plan is supplied
```

See [complete reporting](docs/user/result-reporting.md) for selection policies,
full table schemas, precision boundaries, bounded output and current limitations.
Longitudinal aggregate handles require reporting individual underlying projects.

## Indirect HLA / PIRCHE-inspired analysis

Available in **main**, `neo_indirect_class2()` automates a research workflow:
explicit donor/recipient typing → pinned official IPD reference → full-precursor
15mers → local NetMHCIIpan 4.3k BA → oriented 9mer self comparison → linked results.
No manual predictor TSV conversion is required. Genuine **NetMHCIIpan 4.3k
Darwin_arm64 technical E2E** has been verified for selected exact DRB1/3/4/5,
DQ and DP presenters, using official IPD proteins and fictional typing. This is
not patient-expression or clinical validation; see [scoped evidence](docs/development/indirect-class2-validation.md).

```r
run <- neo_indirect_class2(donor=donor_typing, recipient=recipient_typing,
  profile="dr-expanded-v1",
  installation=list(path=netmhciipan_root,
    authorization=list(status="authorized_local_installation",
                       terms=accepted_local_license_description)),
  reference=list(release="3.66.0",cache="ipd-cache"),
  output_dir="indirect-expanded-run")
run$result$group_summary
```

[Typing examples, setup, results and complete instructions](docs/user/indirect-class2.md)
define these setup values. Sources are configurable A/B/C, DRB1/3/4/5,
DQA1/DQB1, DPA1/DPB1 and MICA/MICB. Missing, absent and partial loci remain distinct;
DRB1 never implies an additional DR gene or its copy count. DRA–DRB1/3/4/5 is
separate from the exploratory `dqdp-exploratory-v1` profile, which requires
explicit typed DQA1–DQB1 / DPA1–DPB1 pairs with user-declared expression.
No Cartesian pairing or fuzzy allele substitution is performed.
Automatic DR pairing assumes expression from explicitly typed chains; it does
not establish experimental expression. Presenter metadata distinguishes
`expression_basis="typing_based_assumption"` from `"user_declaration"` and records
`experimental_expression_status="not_verified_by_workflow"` in both cases.
The retained `expression_confirmed` flag is an analysis-admission declaration,
not proof of measured expression; eligibility and counting are unchanged.

The reference is retrieved or hash-verified from a versioned cache; processed
IPD data remain local under [upstream terms](https://github.com/ANHIG/IMGTHLA/blob/3660/LICENCE.md).
Install the [licensed predictor](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/)
separately; code/weights are never downloaded or redistributed by Neoantimon2.
BA is explicitly requested and EL remains separate. The isotype-specific
1000 nM cutoffs are declared assumptions, not calibrated clinical probabilities.
Counts retain exact core/orientation/presenter and every source Origin/link.
Incomplete results expose NULL counts and reasons; DQ/DP are never a pooled risk.

This is not official PIRCHE v4/Frost, PIRCHE-I or B-cell matching, and no clinical
or official numerical equivalence is established. For a saved NetMHCIIpan 3.2
result, use the [legacy DRB1 BA contract](docs/user/workflows.md#allo-contexts-and-strict-indirect-hla).
The installed
`examples/indirect-class2.R` provides a clearly labeled synthetic mock workflow.

<a id="reproducibility-snapshot"></a>
## Paper reproducibility

The [paper reproduction guide](docs/reproducibility/paper/README.md) links
the current phase and molecular replays, the observed synthetic outputs and
the saved HCC1395 tables. The guide identifies the fixed scientific revision
and provides the commands for each scope.

<a id="scientific-limitations"></a>
<a id="choose-a-version"></a>
## Current source

Use the 0.3.1.9000 development package for the documented workflows. The
[API reference](docs/user/api-reference.md) describes its 22 exported functions.
Record the exact Git commit as well as the package version.

## Key capabilities

| Capability | Implemented scope |
| --- | --- |
| Reconstruction | Somatic SNVs/indels; supported normalized compound/phased contexts, transcript-aware CDS/protein reconstruction and explicit unsupported states |
| Peptides and HLA | Configurable Class I lengths, including 8–12mers; supported Class II workflows with explicit alpha~beta presenters; every eligible window under the documented reconstruction policy |
| Provenance | Event → Origin → peptide–HLA links; sequence/query deduplication preserves all biological Origins |
| Native assessment | DNA criteria for each required Event within an Origin; any independently eligible Origin can support a candidate. [Peptide-window phase assessment](docs/user/phase-aware-selection.md), A–E grades and ranking |
| Biological evidence | VCF-first DNA VAF, optional DNA/RNA BAM allele evidence, externally quantified expression, generic CN/purity and supported native ASCAT imports |
| External evidence | Separately identified BA/EL/IM observations, exact peptide/HLA matching and model/run/metric provenance |
| Numerical priorities | `neo_priorities()` keeps prediction-only, exploratory adjusted ordering and original-paper PI/PR methods separate |
| Experiment planning | Optional evidence A–D/B1/B2, independent score-bin rates, yield curves and target candidate counts |
| Reporting | Complete Event, unique-peptide, pMHC and Origin views, independent channel representatives and explicit linkage tables |
| Indirect HLA | One-command local 4.3k BA; DRB1/3/4/5, separately scoped exploratory DQ/DP and 13 configurable precursor loci |

Specialized structural/source, long-read, longitudinal and indirect-HLA workflows
have explicit prerequisites and limited contracts. This is not arbitrary SV,
splice-event or complex-mutation support. See [advanced workflows](docs/user/workflows.md)
and [scientific limitations](docs/user/methods-and-limitations.md).

![Inputs, reconstruction, peptide–HLA candidates, independent prediction channels and traceable results.](docs/assets/neoantimon2-overview.svg)

## Validation and scientific boundaries

The 68-item development verification recorded 62 passes and six items outside
its scope. A separate post-merge replay on WSL2 Ubuntu x86_64 used NetMHCpan
`4.2fstatic` and NetMHCIIpan `4.3kstatic`. Across the synthetic Class I and II
cases, 627 values matched the raw DTU output and the saved results matched on
reload. Broader Linux and cross-platform coverage remains outside the original
matrix. [WSL2 changes and pre-merge validation](https://github.com/hase62/Neoantimon2/pull/20)

The standard workflow's later synthetic acceptance checked NetMHCpan 4.2f on
macOS arm64 and Colima Linux x86-64, and NetMHCIIpan 4.3k on Colima Linux x86-64.
It matched reported scores and same-Origin mutant/WT pairs to raw predictor
rows and verified the saved results in a separate process. Site acceptance
with representative data and physical multi-node shared-filesystem recovery
remain separate. [Standard workflow acceptance](docs/user/standard-workflow.md#verification-scope)

The [paper reproduction guide](docs/reproducibility/paper/README.md) provides
synthetic reconstruction and selection controls, archived HCC1395 prediction
values for reaggregation, and a supplied-peptide review example. The
[validation index](docs/development/validation-evidence.md) also links to
package regression commands.

Software correctness, genuine model execution and interoperability are different
from **experimental immunogenicity validation**. None establishes clinical utility.
Modern adjusted BA/EL/IM priorities remain exploratory and candidate-set-dependent.
Published PI/PR mathematical reproduction has its documented missing-input and CCF
limitations. Human reference, annotation, HLA and predictor support must match the
actual analysis. Preserve inputs, versions, hashes and all completed outputs.

<a id="major-capabilities"></a>
## Documentation and references

- [Documentation index](docs/README.md), [practical guide](docs/user/getting-started.md),
  [Public API reference](docs/user/api-reference.md).
- [Inputs](docs/user/inputs.md), [VCF limits](docs/user/vcf-compatibility.md),
  [setup](docs/user/setup.md), [cohort examples](docs/user/multi-sample-examples.md).
- [Grades/explanations](docs/user/results-and-explain.md),
  [source evidence/priorities](docs/user/source-evidence-and-priorities.md),
  [external import](docs/user/external-predictions.md), [advanced workflows](docs/user/workflows.md).
- [Experimental Yield](docs/user/experimental-yield.md), [result reporting](docs/user/result-reporting.md),
  [reproducibility/source layout](docs/user/reproducibility.md), [scope limitations](docs/user/methods-and-limitations.md).
- [AI-assisted analysis playbook](docs/ai/ANALYSIS_PLAYBOOK.md),
  [software citation](CITATION.cff), [Converter Registry](https://github.com/hase62/Neoantimon2-Converters).

## Citation

Use [CITATION.cff](CITATION.cff) and record the exact tag/commit used. The current
main is unreleased development software; the Neoantimon2 manuscript is not a
published validation paper and no manuscript DOI is assigned here.

Neoantimon2 succeeds the original [Neoantimon](https://github.com/hase62/Neoantimon),
described by Hasegawa et al., *Bioinformatics* (2020),
[doi:10.1093/bioinformatics/btaa616](https://doi.org/10.1093/bioinformatics/btaa616).
That publication describes the predecessor, not every Neoantimon2 extension.

## License

[PolyForm Noncommercial 1.0.0](LICENSE); retain [NOTICE](NOTICE). Commercial use
requires separate permission/licensing from Takanori Hasegawa
(<hasegawa.t.d968@m.isct.ac.jp>); an inquiry does not grant permission.
Third-party tools, resources and converters retain their own terms.
