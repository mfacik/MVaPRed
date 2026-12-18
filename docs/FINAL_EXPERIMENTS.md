# Final balanced bootstrap and Bayesian evidence experiments

FINAL_EXPERIMENTS_COMPLETE_REVIEW_REQUIRED

The four-class model was selected on B only. Previously inspected A/C and unrestricted results are secondary, not independent certification.
A B-gate failure is not a passing clinical model. Evidence categories are not ACMG/AMP classifications. Fixed-bin LR estimates and confidence bounds are a research adaptation of Pejaver et al., not their sliding density estimator. No model promotion.

## Four-class balanced forest

| Mode | Evaluation | Gate model | Policy | B selection gate | Macro F1 | B recall | LB recall | LP recall | P recall | Min precision | AUROC |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Flexible-Score Model | B | FOREST_GATE | MAX_F1 | False | 0.429 | 0.116 | 0.894 | 0.635 | 0.123 | 0.080 | 0.956 |
| Complete-Score Model | B | RIDGE_GATE | MAX_F1 | False | 0.442 | 0.106 | 0.886 | 0.698 | 0.128 | 0.067 | 0.960 |
| Flexible-Score Model | A_STRICT_CANDIDATE | FOREST_GATE | MAX_F1 | False | 0.452 | 0.070 | 0.949 | 0.648 | 0.113 | 0.104 | 0.971 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | FOREST_GATE | MAX_F1 | False | 0.475 | 0.113 | 0.962 | 0.652 | 0.126 | 0.114 | 0.983 |
| Flexible-Score Model | TEST_UNRESTRICTED | FOREST_GATE | MAX_F1 | False | 0.363 | 0.093 | 0.782 | 0.658 | 0.120 | 0.127 | 0.931 |
| Complete-Score Model | A_STRICT_CANDIDATE | RIDGE_GATE | MAX_F1 | False | 0.476 | 0.126 | 0.963 | 0.681 | 0.146 | 0.076 | 0.985 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | RIDGE_GATE | MAX_F1 | False | 0.494 | 0.133 | 0.975 | 0.697 | 0.113 | 0.157 | 0.986 |
| Complete-Score Model | TEST_UNRESTRICTED | RIDGE_GATE | MAX_F1 | False | 0.339 | 0.058 | 0.689 | 0.721 | 0.087 | 0.101 | 0.916 |

## Historical fixed-bin Ridge exploratory evidence map

This fixed-bin map and its coverage table describe an earlier experiment. The current CLI uses the [adaptive evidence profile](../models/clinical/adaptive_evidence_profile.json) instead; do not use these fixed intervals as current classification cutoffs.

|Mode|Score interval [lower, upper)|LR estimate|Conservative interval|Evidence|
|---|---|---:|---|---|
| Flexible-Score Model | 0.0–0.01 | 0.0169 | 0.0115–0.0231 | BENIGN_STRONG |
| Flexible-Score Model | 0.01–0.05 | 0.163 | 0.13–0.202 | BENIGN_SUPPORTING |
| Flexible-Score Model | 0.05–0.1 | 0.469 | 0.367–0.59 | NO_EVIDENCE |
| Flexible-Score Model | 0.1–0.2 | 1.01 | 0.835–1.22 | NO_EVIDENCE |
| Flexible-Score Model | 0.2–0.4 | 2.63 | 2.25–3.11 | NO_EVIDENCE |
| Flexible-Score Model | 0.4–0.6 | 6.6 | 5.45–7.77 | PATHOGENIC_SUPPORTING |
| Flexible-Score Model | 0.6–0.8 | 16.8 | 14.3–19.9 | PATHOGENIC_MODERATE |
| Flexible-Score Model | 0.8–0.9 | 35 | 27.1–46 | PATHOGENIC_MODERATE |
| Flexible-Score Model | 0.9–0.95 | 78.4 | 52.4–123 | PATHOGENIC_STRONG |
| Flexible-Score Model | 0.95–0.99 | 179 | 90.7–429 | PATHOGENIC_STRONG |
| Flexible-Score Model | 0.99–1.0 | 6.52 | 0–unbounded | NO_EVIDENCE_LOW_SUPPORT |
| Complete-Score Model | 0.0–0.01 | 0.00865 | 0.00445–0.0144 | BENIGN_STRONG |
| Complete-Score Model | 0.01–0.05 | 0.133 | 0.0973–0.177 | BENIGN_SUPPORTING |
| Complete-Score Model | 0.05–0.1 | 0.388 | 0.279–0.525 | NO_EVIDENCE |
| Complete-Score Model | 0.1–0.2 | 0.733 | 0.556–0.952 | NO_EVIDENCE |
| Complete-Score Model | 0.2–0.4 | 1.99 | 1.63–2.42 | NO_EVIDENCE |
| Complete-Score Model | 0.4–0.6 | 4.76 | 3.9–5.81 | PATHOGENIC_SUPPORTING |
| Complete-Score Model | 0.6–0.8 | 12.4 | 10.3–15.2 | PATHOGENIC_MODERATE |
| Complete-Score Model | 0.8–0.9 | 26.3 | 19.9–35.3 | PATHOGENIC_MODERATE |
| Complete-Score Model | 0.9–0.95 | 52 | 33.7–84.9 | PATHOGENIC_STRONG |
| Complete-Score Model | 0.95–0.99 | 117 | 57.6–295 | PATHOGENIC_STRONG |
| Complete-Score Model | 0.99–1.0 | 4.79 | 0–unbounded | NO_EVIDENCE_LOW_SUPPORT |

## Held-out evidence coverage

|Mode|Cohort|Evidence|N|Coverage|Observed pathogenic fraction|
|---|---|---|---:|---:|---:|
| Flexible-Score Model | A_STRICT_CANDIDATE | BENIGN_STRONG | 12754 | 0.637 | 0.002 |
| Flexible-Score Model | A_STRICT_CANDIDATE | BENIGN_SUPPORTING | 2331 | 0.116 | 0.035 |
| Flexible-Score Model | A_STRICT_CANDIDATE | NO_EVIDENCE | 2650 | 0.132 | 0.210 |
| Flexible-Score Model | A_STRICT_CANDIDATE | NO_EVIDENCE_LOW_SUPPORT | 1 | 0.000 | 1.000 |
| Flexible-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_MODERATE | 1282 | 0.064 | 0.897 |
| Flexible-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_STRONG | 413 | 0.021 | 0.961 |
| Flexible-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_SUPPORTING | 589 | 0.029 | 0.662 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | BENIGN_STRONG | 7337 | 0.733 | 0.002 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | BENIGN_SUPPORTING | 961 | 0.096 | 0.036 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | NO_EVIDENCE | 855 | 0.085 | 0.278 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | NO_EVIDENCE_LOW_SUPPORT | 2 | 0.000 | 1.000 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_MODERATE | 498 | 0.050 | 0.928 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_STRONG | 109 | 0.011 | 0.954 |
| Flexible-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_SUPPORTING | 254 | 0.025 | 0.839 |
| Flexible-Score Model | TEST_UNRESTRICTED | BENIGN_STRONG | 324 | 0.082 | 0.077 |
| Flexible-Score Model | TEST_UNRESTRICTED | BENIGN_SUPPORTING | 282 | 0.072 | 0.195 |
| Flexible-Score Model | TEST_UNRESTRICTED | NO_EVIDENCE | 776 | 0.198 | 0.701 |
| Flexible-Score Model | TEST_UNRESTRICTED | NO_EVIDENCE_LOW_SUPPORT | 2 | 0.001 | 1.000 |
| Flexible-Score Model | TEST_UNRESTRICTED | PATHOGENIC_MODERATE | 1467 | 0.373 | 0.969 |
| Flexible-Score Model | TEST_UNRESTRICTED | PATHOGENIC_STRONG | 506 | 0.129 | 0.992 |
| Flexible-Score Model | TEST_UNRESTRICTED | PATHOGENIC_SUPPORTING | 572 | 0.146 | 0.920 |
| Complete-Score Model | A_STRICT_CANDIDATE | BENIGN_STRONG | 6946 | 0.716 | 0.001 |
| Complete-Score Model | A_STRICT_CANDIDATE | BENIGN_SUPPORTING | 716 | 0.074 | 0.041 |
| Complete-Score Model | A_STRICT_CANDIDATE | NO_EVIDENCE | 790 | 0.081 | 0.246 |
| Complete-Score Model | A_STRICT_CANDIDATE | NO_EVIDENCE_LOW_SUPPORT | 1 | 0.000 | 1.000 |
| Complete-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_MODERATE | 666 | 0.069 | 0.881 |
| Complete-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_STRONG | 301 | 0.031 | 0.967 |
| Complete-Score Model | A_STRICT_CANDIDATE | PATHOGENIC_SUPPORTING | 284 | 0.029 | 0.655 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | BENIGN_STRONG | 4219 | 0.737 | 0.001 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | BENIGN_SUPPORTING | 497 | 0.087 | 0.036 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | NO_EVIDENCE | 406 | 0.071 | 0.291 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | NO_EVIDENCE_LOW_SUPPORT | 2 | 0.000 | 1.000 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_MODERATE | 299 | 0.052 | 0.903 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_STRONG | 88 | 0.015 | 0.943 |
| Complete-Score Model | C_TEMPORAL_CANDIDATE | PATHOGENIC_SUPPORTING | 210 | 0.037 | 0.843 |
| Complete-Score Model | TEST_UNRESTRICTED | BENIGN_STRONG | 127 | 0.062 | 0.063 |
| Complete-Score Model | TEST_UNRESTRICTED | BENIGN_SUPPORTING | 120 | 0.058 | 0.167 |
| Complete-Score Model | TEST_UNRESTRICTED | NO_EVIDENCE | 343 | 0.166 | 0.554 |
| Complete-Score Model | TEST_UNRESTRICTED | PATHOGENIC_MODERATE | 940 | 0.455 | 0.957 |
| Complete-Score Model | TEST_UNRESTRICTED | PATHOGENIC_STRONG | 300 | 0.145 | 0.987 |
| Complete-Score Model | TEST_UNRESTRICTED | PATHOGENIC_SUPPORTING | 235 | 0.114 | 0.791 |
