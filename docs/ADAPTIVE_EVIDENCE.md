# Adaptive research evidence

The two frozen Ridge models and their beta calibration, binary thresholds, and
held-out predictions were exactly reconstructed (job 7235883; zero error).
The B-only adaptive likelihood-ratio analysis uses 41 supported pooled
intervals for ANY_SCORE and 28 for ALL12. A/C were already inspected during the
prior evaluation, so these are secondary results rather than newly independent
certification. See the exact comparison and observed-bin tables under
`models/clinical/adaptive_*.tsv`.

| Mode | Highest strong-pathogenic pooled interval | Development LR | Conservative interval |
|---|---|---:|---|
| ANY_SCORE | [0.921833, 1] | 111.91 | 73.38–181.38 |
| ALL12 | [0.941130, 1] | 124.76 | 64.67–288.42 |

These are the highest individual pooled bins, not the lower boundary of the entire strong-pathogenic evidence band. The full bands begin at 0.853228 (ANY_SCORE) and 0.941130 (ALL12).

The highest pooled intervals extend beyond the observed B maximum
(0.989798 for ANY_SCORE; 0.989496 for ALL12). Scores beyond the observed B
range are flagged; pooled evidence is not direct validation at the extreme.
ANY_SCORE no longer has a strong benign interval under the conservative
adaptive confidence envelope. This tradeoff is not a universal improvement.

Binary predictions are independent of evidence strength. B/LB and LP/P
are research prediction groups, not individual clinical class assignments.
A score with evidence below the supporting threshold is marked unresolved.
Neither the failed four-class experiment nor a score's known clinical label
is used to assign its prediction.

Real default-client smoke test at the pinned Hugging Face commit:
GRCh38 chr11:5227002:T:A (HBB E7V) scored 0.121043 (ANY_SCORE) and 0.176385
(ALL12), both below their respective binary thresholds. This variant is P
in the source clinical panel; both binary results are false negatives, and
their adaptive evidence does not reach supporting strength. This is a
model limitation, not a transport error. Do not use MVaPRed as a stand-alone
clinical decision tool.
