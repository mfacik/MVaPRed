# MVaPRed clinical research score panel

GRCh38 human missense SNVs, validated MANE Select and MANE Plus Clinical
contexts. 175,595 recovered clinical score context rows; 178,201 clinical
alleles in the coverage inventory, including those without a validated MANE
context. Individual score values may be missing. This is not a complete
whole-genome MASTER score distribution.

The frozen ridge-regularized logistic regression and beta calibration use the
original B development cohort. The binary score and binary threshold are
unchanged. Retained evidence bins use the original B out-of-fold scores;
the displayed evidence level is an exploratory likelihood-ratio statistic,
not an ACMG/AMP clinical classification. The four clinical class prediction
model did not pass prespecified research gates and is not released.

Benchmark metrics are cohort-level, not individual confidence estimates.
A/C evaluation is group-disjoint from the new model's training, but universal
constituent-predictor training independence is not certified. The final
evidence analysis evaluated previously inspected cohorts for secondary results.

Data source credits and each source's redistribution terms must be checked
before uploading any clinical score shards (including to a private repository).
No redistribution license is granted by this data card; do not infer that
third-party score datasets may be redistributed solely because access is private.
No patient query data, token, HF credentials, or raw third-party archives are
part of this staged package.
