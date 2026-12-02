# Peptide phase and automatic selection

For variant-derived peptides, Neoantimon2 keeps observed transcript/background
phase separate from whether the peptide at its mapped position depends on that
phase. The Origin fields `phase_status`, `phase_context` and `PHASE_UNCERTAIN`
still describe the molecular context. Use `peptide_phase_status` and
`peptide_phase_reason` for the window.

| Window status | Meaning |
|---|---|
| `resolved` | There is no unresolved placement needed by the window in the adopted model. A lone heterozygous 0/1 call does not require a partner. |
| `phase_invariant` | The mapped mutant sequence, normal correspondence and causal ALT survive the supported alternate placements. |
| `phase_dependent` | This sequence occurs under the listed cis or trans condition. The condition is a hypothesis. |
| `undetermined` | Available data or the bounded procedure do not establish the peptide's phase dependence. Inspect the reason and associated Events. |
| `not_applicable` | The input is a supplied peptide without molecular phase evidence. |

The first bounded enumeration covers two distinct biallelic heterozygous
somatic SNVs in one internal codon, with no additional relevant edits or
unresolved splice boundary in that transcript. The procedure uses the
same reference projection, translation and window construction as the ordinary
run. The cis hypothesis includes both ALTs. Each trans hypothesis has one
applied ALT. The observed phase field remains unknown. The candidate key still
uses the existing sample/context, sequence and HLA identity, so multiple Origins
can support one pMHC candidate. DNA support is evaluated for each required
somatic Event of each Origin.

One proof of invariance covers a single window-altering SNV and up to 16
unresolved, non-stop somatic SNVs in disjoint codons downstream of the same
mapped peptide window. It requires a complete reference match for standard
nuclear translation, stable start/frame/stop, and a direct normal counterpart.
The two-SNV procedure also recognizes when one ALT is neutral in both
placements and the other produces the same altered codon. These checks do
not establish flanking sequence, antigen processing, expression or personalized
self evidence. Indels and frameshifts, start/termination effects, splice
boundaries, translation exceptions (including Sec), unresolved patient-normal
phase, conflicting assertions and bounds are assessed conservatively when the
window cannot be proved. The procedure uses the supplied transcript model
and does not infer novel splicing.

`neo_results()` shows the best available sequence support and the fields
`phase_supporting_origin_ids`, `phase_conditional_origin_ids` and
`phase_conditions`. This summary does not imply DNA eligibility for every
listed Origin. Use `neo_origins()` and `neo_explain()` to distinguish
`phase_causal_event_ids` from `phase_unresolved_event_ids` and see the
actual Native supporting Origin. The standard TSV/JSON export and report
contain the same information. The offline viewer shows dedicated phase and
cis/trans columns. Shared views pseudonymize typed IDs including those inside
conditions. Private human decisions remain separate from automatic selection.

Resolved and invariant Origins are evaluated under the existing DNA and
ranking rules. An Origin with a hard technical DNA failure remains ineligible.
An eligible independent Origin can support a candidate with conditional
alternatives. Hypotheses remain in prediction queries and results. Native
eligibility and default vaccine selection require confirmation or an independent
eligible Origin when all genomic support is conditional.

New Core snapshots use candidate/Origin contract **1.2.0** and technical
policy `somatic-technical-v2` with phase rule
`peptide-window-phase-1.0.0`. Reconstruction, peptide and downstream
checkpoints bind this implementation through their configuration or input
artifact checksums. Completed **1.0.0/1.1.0** runs retain stored results and
their original rules on reopen. Use a new output root to apply the new rule.
The new fields and version do not enter biological ID hashes.

## Fixed software controls

Use the commands in
[the phase-aware replay folder](../../scripts/development/phase-aware-selection/README.md).
The study6 public archive is the fixed input source. These runs use the
22-export development Core with controlled scores. The historical restored
20-export executions remain separate.
