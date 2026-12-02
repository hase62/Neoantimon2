# Bounded molecular-condition and annotation repair

[User interpretation](../user/results-and-explain.md#molecular-conditions-and-native-support) ·
[Reproduction scope](../user/reproducibility.md#current-main-and-additional-replay-materials)

## Phase conditions and native decisions

`Origin.phase_status` describes the germline background. Somatic phase
relations and peptide-window certainty have separate fields. For window
conditions, required DNA support and selection see the
[phase-aware selection guide](../user/phase-aware-selection.md).

## Bounded extension and Sec provenance

Stop-loss extension admits only reached, explicitly cis somatic, length-preserving
substitutions under a complete standard nuclear extension. It does not enumerate
unknown combinations or add trans peers. General UTR/indel and complex/germline
extension cases remain guarded. Empty Sec positions yield no annotation IDs;
annotated exceptions and actually used exceptions remain separate.

## Source and regression references

- [Phase provenance](../../R/peptide_contract.R) and [Origin warnings](../../R/peptide_records.R).
- [Per-Origin eligibility](../../R/somatic_eligibility.R), [evidence linkage](../../R/somatic_evidence.R) and [vaccine admission](../../R/vaccine_contract.R).
- [Reached cis peers](../../R/reconstruction_core.R) and [Sec IDs](../../R/translation_spec.R).
- [Bounded regression controls](../../tests/testthat/test-bounded-repair.R) and [translation regression](../../tests/testthat/test-translation-t009.R).

See the [paper reproduction guide](../reproducibility/paper/README.md)
for the fixed reconstruction inputs, independent expectations and observed
results.
