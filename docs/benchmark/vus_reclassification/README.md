# Retrospective VUS reclassification benchmark

Historical ClinVar snapshots were screened for alleles previously labeled VUS and classified as B/LB/LP/P in the 2026-11-29 snapshot. The frozen FSM and CSM were evaluated without retraining or threshold adjustment. This is retrospective, not prospective validation.

The full cohort contains 15,509 alleles; 7,441 are disjoint from B development connected groups. Universal predictor-training independence is not established. The stricter exposure-screened (9 alleles) and high-confidence (1 allele) subsets are too small for meaningful performance conclusions. Their metrics are retained for transparency, not highlighted in figures. Overlap with previous evaluation cohorts has not been excluded. Numerical parity against the released inference implementation remains to be verified.

| Cohort | Model | Scored | AUROC | AUPRC | Accuracy | Coverage |
|---|---|---:|---:|---:|---:|---:|
| Full | FSM | 15280 | 0.9335 | 0.8730 | 0.8709 | 98.52% |
| Full | CSM | 7687 | 0.9318 | 0.9008 | 0.8613 | 49.56% |
| B-group-disjoint | FSM | 7212 | 0.9382 | 0.9048 | 0.8699 | 96.92% |
| B-group-disjoint | CSM | 3224 | 0.9355 | 0.9282 | 0.8548 | 43.33% |

## Matched comparison

Both models score the same 3,224 B-group-disjoint alleles in the matched analysis.

![Matched ROC](figures/B_GROUP_DISJOINT_MATCHED_ROC.svg)

![Matched precision-recall](figures/B_GROUP_DISJOINT_MATCHED_PR.svg)

## Files

- `metrics.tsv` and `metrics.json`: all cohort results, including matched comparisons.
- `result.json`: source hashes and cohort counts.
- `benchmark_script.py`: original TRUBA analysis script (requires original project inputs and modules).
- `figures/`: full and B-group-disjoint ROC and PR curves.

Variant-level tables are not included in this GitHub package.
