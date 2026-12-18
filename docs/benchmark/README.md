# MVaPRed regional benchmark

All scores use the frozen B-trained ridge models and original binary thresholds. FSM (partial scores) denotes the incomplete-score subset evaluated with the Flexible-Score Model. Figures use FSM for Flexible-Score Model and CSM for Complete-Score Model. A/C were inspected previously; expanded pools exclude every original B connected group. No universal predictor independence is certified.

Region groups overlap. A site is counted once per group; low support (fewer than 20 benign or 20 pathogenic alleles) is not reported as stable performance. Empty groups mean no verified overlapping variants in this dataset, not biological absence.

## Global performance

| Model / cohort | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| Flexible-Score Model / A_STRICT_CANDIDATE | 20,020 | 0.7903 | 0.9721 | 0.7700 | 0.9740 | 0.8662 | REPORTABLE |
| Flexible-Score Model / C_TEMPORAL_CANDIDATE | 10,016 | 0.7886 | 0.9850 | 0.8051 | 0.9830 | 0.8847 | REPORTABLE |
| Flexible-Score Model / A_EXPANDED_B_GROUP_DISJOINT | 22,362 | 0.7846 | 0.9720 | 0.7688 | 0.9724 | 0.8669 | REPORTABLE |
| Flexible-Score Model / C_EXPANDED_B_GROUP_DISJOINT | 17,819 | 0.7906 | 0.9852 | 0.8066 | 0.9837 | 0.8916 | REPORTABLE |
| Complete-Score Model / A_STRICT_CANDIDATE | 9,704 | 0.8131 | 0.9791 | 0.8100 | 0.9845 | 0.9006 | REPORTABLE |
| Complete-Score Model / C_TEMPORAL_CANDIDATE | 5,721 | 0.7738 | 0.9873 | 0.8094 | 0.9857 | 0.8898 | REPORTABLE |
| Complete-Score Model / A_EXPANDED_B_GROUP_DISJOINT | 10,830 | 0.8083 | 0.9779 | 0.8078 | 0.9830 | 0.9019 | REPORTABLE |
| Complete-Score Model / C_EXPANDED_B_GROUP_DISJOINT | 9,679 | 0.7998 | 0.9898 | 0.8337 | 0.9897 | 0.9148 | REPORTABLE |
| Flexible-Score Model (partial scores) / A_STRICT_CANDIDATE | 10,316 | 0.7280 | 0.9718 | 0.7247 | 0.9606 | 0.8314 | REPORTABLE |
| Flexible-Score Model (partial scores) / C_TEMPORAL_CANDIDATE | 4,295 | 0.6927 | 0.9882 | 0.7499 | 0.9768 | 0.8701 | REPORTABLE |
| Flexible-Score Model (partial scores) / A_EXPANDED_B_GROUP_DISJOINT | 11,532 | 0.7140 | 0.9728 | 0.7178 | 0.9582 | 0.8253 | REPORTABLE |
| Flexible-Score Model (partial scores) / C_EXPANDED_B_GROUP_DISJOINT | 8,140 | 0.7111 | 0.9844 | 0.7496 | 0.9736 | 0.8568 | REPORTABLE |

## Flexible-Score Model — A_STRICT_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 11 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 781 | 0.8808 | 0.9228 | 0.8031 | 0.9667 | 0.9297 | REPORTABLE |
| BINDING_SITE | 103 | 0.9565 | 0.9118 | 0.8683 | 0.9723 | 0.9823 | REPORTABLE |
| CHAIN | 16,663 | 0.8147 | 0.9708 | 0.7721 | 0.9769 | 0.8649 | REPORTABLE |
| COILED_COIL | 370 | 0.8000 | 0.9971 | 0.8668 | 0.9690 | 0.8778 | REPORTABLE |
| COMPOSITION_BIAS | 1,192 | 0.6333 | 0.9914 | 0.6351 | 0.9587 | 0.7145 | REPORTABLE |
| CONSERVED_SITE | 198 | 0.8621 | 0.8659 | 0.7224 | 0.9472 | 0.9608 | REPORTABLE |
| CROSS_LINK | 7 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 3,294 | 0.6304 | 0.9922 | 0.6546 | 0.9552 | 0.7150 | REPORTABLE |
| DISULFIDE | 25 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 80 | 0.9333 | 0.6857 | 0.6494 | 0.9124 | 0.9238 | REPORTABLE |
| DOMAIN | 6,987 | 0.8538 | 0.9494 | 0.7813 | 0.9731 | 0.8913 | REPORTABLE |
| FAMILY | 11,255 | 0.8217 | 0.9672 | 0.7808 | 0.9762 | 0.8750 | REPORTABLE |
| FUNCTIONAL_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 16 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 1,429 | 0.8277 | 0.9401 | 0.7803 | 0.9640 | 0.9191 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 6,023 | 0.8477 | 0.9431 | 0.7778 | 0.9708 | 0.8917 | REPORTABLE |
| INTRAMEMBRANE | 14 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 16,350 | 0.8147 | 0.9702 | 0.7724 | 0.9761 | 0.8658 | REPORTABLE |
| MODIFIED_RESIDUE | 64 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 43 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 3,601 | 0.8031 | 0.9799 | 0.7808 | 0.9818 | 0.8692 | REPORTABLE |
| PEPTIDE | 29 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 7 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 94 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 2,482 | 0.8284 | 0.9583 | 0.7669 | 0.9690 | 0.8777 | REPORTABLE |
| REPEAT | 858 | 0.8704 | 0.9454 | 0.7857 | 0.9652 | 0.9060 | REPORTABLE |
| SIGNAL_PEPTIDE | 172 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 2,563 | 0.8137 | 0.9772 | 0.8006 | 0.9803 | 0.8878 | REPORTABLE |
| TRANSIT_PEPTIDE | 51 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 670 | 0.8356 | 0.9790 | 0.8431 | 0.9874 | 0.9397 | REPORTABLE |
| TURN | 141 | 0.7292 | 0.9462 | 0.7100 | 0.9516 | 0.9117 | REPORTABLE |
| ZINC_FINGER | 288 | 0.9811 | 0.9615 | 0.9341 | 0.9863 | 0.9635 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_A_STRICT_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 3,294 | 0.6304 | 0.9922 | 0.6546 | 0.9552 | 0.7150 | REPORTABLE |
| DOMAINS | 7,587 | 0.8564 | 0.9501 | 0.7861 | 0.9731 | 0.8962 | REPORTABLE |
| FUNCTIONAL | 339 | 0.8808 | 0.8973 | 0.7738 | 0.9621 | 0.9678 | REPORTABLE |
| MEMBRANE | 3,245 | 0.8228 | 0.9769 | 0.8142 | 0.9828 | 0.9054 | REPORTABLE |
| MODIFICATIONS | 119 | 0.9286 | 0.9481 | 0.8721 | 0.9790 | 0.9591 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 450 | 0.9598 | 0.9163 | 0.8717 | 0.9745 | 0.9560 | REPORTABLE |
| PROTEIN_FAMILIES | 12,860 | 0.8252 | 0.9660 | 0.7807 | 0.9761 | 0.8764 | REPORTABLE |
| STRUCTURAL | 2,692 | 0.8396 | 0.9459 | 0.7966 | 0.9678 | 0.9209 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_A_STRICT_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 43 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 25 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 15 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 108 | 0.9464 | 0.7885 | 0.7473 | 0.9409 | 0.9385 | REPORTABLE |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 8 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 6 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 565 | 0.8596 | 0.9606 | 0.7545 | 0.9846 | 0.8748 | REPORTABLE |
| LIPID_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 5 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 31 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 52 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 10 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 22 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 41 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 40 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 133 | 0.9362 | 0.9419 | 0.8701 | 0.9896 | 0.9814 | REPORTABLE |
| ZINC_BINDING_REGION | 8 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 288 | 0.9811 | 0.9615 | 0.9341 | 0.9863 | 0.9635 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_A_STRICT_CANDIDATE.svg)

## Flexible-Score Model — C_TEMPORAL_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 16 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 440 | 0.8218 | 0.9587 | 0.7918 | 0.9579 | 0.9041 | REPORTABLE |
| BINDING_SITE | 42 | 0.9048 | 0.8571 | 0.7628 | 0.9569 | 0.9618 | REPORTABLE |
| CHAIN | 8,680 | 0.8204 | 0.9856 | 0.8295 | 0.9860 | 0.8995 | REPORTABLE |
| COILED_COIL | 203 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 708 | 0.9153 | 0.9969 | 0.9341 | 0.9956 | 0.9656 | REPORTABLE |
| CONSERVED_SITE | 68 | 0.8214 | 0.9250 | 0.7559 | 0.9688 | 0.9463 | REPORTABLE |
| CROSS_LINK | 9 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,831 | 0.9407 | 0.9950 | 0.9460 | 0.9971 | 0.9820 | REPORTABLE |
| DISULFIDE | 22 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 30 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 3,249 | 0.8032 | 0.9738 | 0.7948 | 0.9780 | 0.8973 | REPORTABLE |
| FAMILY | 5,994 | 0.7997 | 0.9836 | 0.8040 | 0.9835 | 0.8811 | REPORTABLE |
| FUNCTIONAL_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 12 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 777 | 0.7566 | 0.9568 | 0.7322 | 0.9721 | 0.8866 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 2,926 | 0.8103 | 0.9748 | 0.8079 | 0.9810 | 0.9181 | REPORTABLE |
| INTRAMEMBRANE | 2 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 8,604 | 0.8182 | 0.9857 | 0.8292 | 0.9857 | 0.8992 | REPORTABLE |
| MODIFIED_RESIDUE | 41 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 32 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 1,994 | 0.7228 | 0.9912 | 0.7859 | 0.9805 | 0.8835 | REPORTABLE |
| PEPTIDE | 10 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 2 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 65 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 1,020 | 0.9074 | 0.9885 | 0.9136 | 0.9926 | 0.9729 | REPORTABLE |
| REPEAT | 487 | 0.9215 | 0.9865 | 0.9184 | 0.9940 | 0.9904 | REPORTABLE |
| SIGNAL_PEPTIDE | 110 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 1,419 | 0.7333 | 0.9846 | 0.7533 | 0.9809 | 0.8451 | REPORTABLE |
| TRANSIT_PEPTIDE | 47 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 382 | 0.8889 | 0.9763 | 0.8414 | 0.9920 | 0.8795 | REPORTABLE |
| TURN | 67 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 133 | 0.9091 | 1.0000 | 0.9450 | 0.9988 | 0.9940 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_C_TEMPORAL_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,831 | 0.9407 | 0.9950 | 0.9460 | 0.9971 | 0.9820 | REPORTABLE |
| DOMAINS | 3,669 | 0.8382 | 0.9745 | 0.8294 | 0.9810 | 0.9184 | REPORTABLE |
| FUNCTIONAL | 154 | 0.8429 | 0.9167 | 0.7642 | 0.9704 | 0.9629 | REPORTABLE |
| MEMBRANE | 1,803 | 0.7784 | 0.9829 | 0.7806 | 0.9844 | 0.8547 | REPORTABLE |
| MODIFICATIONS | 84 | 1.0000 | 0.9825 | 0.9733 | 0.9974 | 0.9943 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 201 | 0.9219 | 0.9781 | 0.9078 | 0.9945 | 0.9889 | REPORTABLE |
| PROTEIN_FAMILIES | 6,758 | 0.8025 | 0.9833 | 0.8065 | 0.9838 | 0.8874 | REPORTABLE |
| STRUCTURAL | 1,472 | 0.7782 | 0.9643 | 0.7609 | 0.9695 | 0.8878 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_C_TEMPORAL_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 19 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 11 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 5 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 33 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 10 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 411 | 0.7679 | 0.9803 | 0.7851 | 0.9727 | 0.8557 | REPORTABLE |
| LIPID_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 24 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 37 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 12 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 12 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 30 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 72 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 133 | 0.9091 | 1.0000 | 0.9450 | 0.9988 | 0.9940 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_C_TEMPORAL_CANDIDATE.svg)

## Flexible-Score Model — A_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 13 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 857 | 0.8661 | 0.9155 | 0.7820 | 0.9625 | 0.9260 | REPORTABLE |
| BINDING_SITE | 115 | 0.9487 | 0.9189 | 0.8617 | 0.9730 | 0.9838 | REPORTABLE |
| CHAIN | 18,688 | 0.8097 | 0.9712 | 0.7766 | 0.9756 | 0.8700 | REPORTABLE |
| COILED_COIL | 431 | 0.8205 | 0.9923 | 0.8537 | 0.9727 | 0.8880 | REPORTABLE |
| COMPOSITION_BIAS | 1,376 | 0.7273 | 0.9917 | 0.7455 | 0.9586 | 0.7720 | REPORTABLE |
| CONSERVED_SITE | 211 | 0.8790 | 0.8621 | 0.7376 | 0.9499 | 0.9633 | REPORTABLE |
| CROSS_LINK | 9 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 3,796 | 0.7568 | 0.9922 | 0.7841 | 0.9645 | 0.8264 | REPORTABLE |
| DISULFIDE | 32 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 107 | 0.9577 | 0.6944 | 0.7011 | 0.9292 | 0.9588 | REPORTABLE |
| DOMAIN | 7,724 | 0.8465 | 0.9503 | 0.7828 | 0.9729 | 0.8979 | REPORTABLE |
| FAMILY | 12,571 | 0.8179 | 0.9672 | 0.7810 | 0.9751 | 0.8765 | REPORTABLE |
| FUNCTIONAL_SITE | 6 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 17 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 1,620 | 0.8246 | 0.9376 | 0.7746 | 0.9626 | 0.9214 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 6,669 | 0.8443 | 0.9433 | 0.7786 | 0.9700 | 0.8961 | REPORTABLE |
| INTRAMEMBRANE | 17 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 1 | — | — | — | — | — | LOW_SUPPORT |
| MEMBER_SIGNATURE | 18,350 | 0.8112 | 0.9707 | 0.7778 | 0.9751 | 0.8712 | REPORTABLE |
| MODIFIED_RESIDUE | 74 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 49 | 0.8000 | 0.9310 | 0.7453 | 0.9724 | 0.9616 | REPORTABLE |
| OTHER_NATIVE_FEATURE | 4,133 | 0.7748 | 0.9817 | 0.7779 | 0.9775 | 0.8720 | REPORTABLE |
| PEPTIDE | 29 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 7 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 110 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 2,825 | 0.8442 | 0.9603 | 0.7966 | 0.9720 | 0.8975 | REPORTABLE |
| REPEAT | 1,014 | 0.8874 | 0.9470 | 0.8129 | 0.9676 | 0.9107 | REPORTABLE |
| SIGNAL_PEPTIDE | 186 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 2,849 | 0.8032 | 0.9786 | 0.8006 | 0.9805 | 0.8933 | REPORTABLE |
| TRANSIT_PEPTIDE | 60 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 732 | 0.8428 | 0.9773 | 0.8441 | 0.9867 | 0.9409 | REPORTABLE |
| TURN | 159 | 0.7200 | 0.9541 | 0.7155 | 0.9473 | 0.9003 | REPORTABLE |
| ZINC_FINGER | 315 | 0.9825 | 0.9552 | 0.9264 | 0.9876 | 0.9663 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 3,796 | 0.7568 | 0.9922 | 0.7841 | 0.9645 | 0.8264 | REPORTABLE |
| DOMAINS | 8,470 | 0.8522 | 0.9510 | 0.7902 | 0.9730 | 0.9024 | REPORTABLE |
| FUNCTIONAL | 373 | 0.8930 | 0.8924 | 0.7819 | 0.9629 | 0.9697 | REPORTABLE |
| MEMBRANE | 3,596 | 0.8175 | 0.9778 | 0.8145 | 0.9827 | 0.9092 | REPORTABLE |
| MODIFICATIONS | 140 | 0.9200 | 0.9556 | 0.8756 | 0.9793 | 0.9639 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 514 | 0.9625 | 0.9161 | 0.8767 | 0.9769 | 0.9642 | REPORTABLE |
| PROTEIN_FAMILIES | 14,383 | 0.8203 | 0.9663 | 0.7818 | 0.9752 | 0.8798 | REPORTABLE |
| STRUCTURAL | 3,032 | 0.8324 | 0.9428 | 0.7865 | 0.9657 | 0.9200 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 49 | 0.8929 | 0.8571 | 0.7500 | 0.9626 | 0.9714 | REPORTABLE |
| ATP_BINDING_SITE | 29 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 15 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 136 | 0.9634 | 0.7963 | 0.7857 | 0.9514 | 0.9633 | REPORTABLE |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 9 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 6 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 677 | 0.8068 | 0.9643 | 0.7568 | 0.9781 | 0.8845 | REPORTABLE |
| LIPID_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 5 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 33 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 60 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 11 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 23 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 43 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 44 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 167 | 0.9000 | 0.8879 | 0.7732 | 0.9731 | 0.9537 | REPORTABLE |
| ZINC_BINDING_REGION | 8 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 315 | 0.9825 | 0.9552 | 0.9264 | 0.9876 | 0.9663 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

## Flexible-Score Model — C_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 22 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 682 | 0.8629 | 0.9588 | 0.8307 | 0.9733 | 0.9459 | REPORTABLE |
| BINDING_SITE | 76 | 0.9535 | 0.8788 | 0.8394 | 0.9810 | 0.9865 | REPORTABLE |
| CHAIN | 15,084 | 0.8230 | 0.9864 | 0.8305 | 0.9873 | 0.9058 | REPORTABLE |
| COILED_COIL | 352 | 0.6818 | 0.9939 | 0.7630 | 0.9842 | 0.8837 | REPORTABLE |
| COMPOSITION_BIAS | 1,242 | 0.8600 | 0.9975 | 0.8925 | 0.9857 | 0.9107 | REPORTABLE |
| CONSERVED_SITE | 142 | 0.8197 | 0.9506 | 0.7855 | 0.9763 | 0.9661 | REPORTABLE |
| CROSS_LINK | 8 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 3,223 | 0.9000 | 0.9954 | 0.9096 | 0.9915 | 0.9422 | REPORTABLE |
| DISULFIDE | 35 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 60 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 5,761 | 0.8471 | 0.9752 | 0.8319 | 0.9842 | 0.9263 | REPORTABLE |
| FAMILY | 10,017 | 0.8121 | 0.9841 | 0.8197 | 0.9858 | 0.9030 | REPORTABLE |
| FUNCTIONAL_SITE | 8 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 18 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 1,207 | 0.8117 | 0.9468 | 0.7694 | 0.9718 | 0.9103 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 5,094 | 0.8495 | 0.9728 | 0.8339 | 0.9841 | 0.9317 | REPORTABLE |
| INTRAMEMBRANE | 9 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 14,790 | 0.8201 | 0.9863 | 0.8293 | 0.9868 | 0.9053 | REPORTABLE |
| MODIFIED_RESIDUE | 56 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 44 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 3,497 | 0.7473 | 0.9901 | 0.7892 | 0.9822 | 0.8740 | REPORTABLE |
| PEPTIDE | 15 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 6 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 95 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 1,717 | 0.8840 | 0.9823 | 0.8828 | 0.9878 | 0.9436 | REPORTABLE |
| REPEAT | 769 | 0.9058 | 0.9758 | 0.8878 | 0.9873 | 0.9482 | REPORTABLE |
| SIGNAL_PEPTIDE | 151 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 2,546 | 0.7464 | 0.9902 | 0.7908 | 0.9885 | 0.9024 | REPORTABLE |
| TRANSIT_PEPTIDE | 63 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 573 | 0.8556 | 0.9793 | 0.8465 | 0.9912 | 0.9170 | REPORTABLE |
| TURN | 99 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 261 | 0.9333 | 0.9950 | 0.9454 | 0.9991 | 0.9970 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 3,223 | 0.9000 | 0.9954 | 0.9096 | 0.9915 | 0.9422 | REPORTABLE |
| DOMAINS | 6,374 | 0.8590 | 0.9754 | 0.8434 | 0.9849 | 0.9303 | REPORTABLE |
| FUNCTIONAL | 277 | 0.8626 | 0.9315 | 0.7979 | 0.9743 | 0.9692 | REPORTABLE |
| MEMBRANE | 3,128 | 0.7850 | 0.9883 | 0.8138 | 0.9901 | 0.9101 | REPORTABLE |
| MODIFICATIONS | 120 | 0.9787 | 0.9863 | 0.9650 | 0.9933 | 0.9919 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 383 | 0.9437 | 0.9793 | 0.9271 | 0.9970 | 0.9950 | REPORTABLE |
| PROTEIN_FAMILIES | 11,399 | 0.8196 | 0.9835 | 0.8230 | 0.9862 | 0.9077 | REPORTABLE |
| STRUCTURAL | 2,313 | 0.8294 | 0.9608 | 0.8031 | 0.9760 | 0.9211 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 42 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 19 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 16 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 88 | 0.9474 | 1.0000 | 0.9294 | 0.9932 | 0.9969 | REPORTABLE |
| DNA_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_REGION | 15 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_SITE | 7 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 572 | 0.7887 | 0.9820 | 0.8008 | 0.9803 | 0.8940 | REPORTABLE |
| LIPID_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 37 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 50 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 9 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 14 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 22 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 50 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 116 | 0.7500 | 0.9688 | 0.7499 | 0.9828 | 0.9181 | REPORTABLE |
| ZINC_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 261 | 0.9333 | 0.9950 | 0.9454 | 0.9991 | 0.9970 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

## Complete-Score Model — A_STRICT_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 10 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 577 | 0.8525 | 0.9389 | 0.7993 | 0.9718 | 0.9346 | REPORTABLE |
| BINDING_SITE | 81 | 0.9608 | 0.9000 | 0.8670 | 0.9712 | 0.9788 | REPORTABLE |
| CHAIN | 9,603 | 0.8141 | 0.9790 | 0.8101 | 0.9845 | 0.9003 | REPORTABLE |
| COILED_COIL | 191 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 559 | — | — | — | — | — | LOW_SUPPORT |
| CONSERVED_SITE | 128 | 0.8947 | 0.9231 | 0.8097 | 0.9846 | 0.9891 | REPORTABLE |
| CROSS_LINK | 5 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,584 | 0.7000 | 1.0000 | 0.8318 | 0.9887 | 0.8670 | REPORTABLE |
| DISULFIDE | 19 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 64 | 0.9524 | 0.6818 | 0.6820 | 0.8983 | 0.9321 | REPORTABLE |
| DOMAIN | 4,234 | 0.8398 | 0.9634 | 0.8091 | 0.9797 | 0.9135 | REPORTABLE |
| FAMILY | 7,078 | 0.8172 | 0.9742 | 0.8063 | 0.9824 | 0.9012 | REPORTABLE |
| FUNCTIONAL_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 11 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 1,032 | 0.8212 | 0.9436 | 0.7793 | 0.9663 | 0.9126 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 3,961 | 0.8352 | 0.9594 | 0.8027 | 0.9778 | 0.9145 | REPORTABLE |
| INTRAMEMBRANE | 11 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 9,482 | 0.8136 | 0.9785 | 0.8096 | 0.9843 | 0.9009 | REPORTABLE |
| MODIFIED_RESIDUE | 35 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 27 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 2,091 | 0.7830 | 0.9849 | 0.8035 | 0.9871 | 0.9013 | REPORTABLE |
| PEPTIDE | 25 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 4 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 52 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 995 | 0.8111 | 0.9666 | 0.7983 | 0.9768 | 0.9087 | REPORTABLE |
| REPEAT | 473 | 0.9000 | 0.9592 | 0.8571 | 0.9806 | 0.9470 | REPORTABLE |
| SIGNAL_PEPTIDE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| TOPOLOGICAL_DOMAIN | 1,660 | 0.8082 | 0.9792 | 0.8066 | 0.9816 | 0.8982 | REPORTABLE |
| TRANSIT_PEPTIDE | 9 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 522 | 0.8214 | 0.9780 | 0.8308 | 0.9847 | 0.9265 | REPORTABLE |
| TURN | 105 | 0.6970 | 0.9861 | 0.7552 | 0.9634 | 0.9203 | REPORTABLE |
| ZINC_FINGER | 172 | 0.9206 | 0.9908 | 0.9250 | 0.9984 | 0.9972 | REPORTABLE |

![Exact region metrics](figures/regional/exact/CSM_A_STRICT_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,584 | 0.7000 | 1.0000 | 0.8318 | 0.9887 | 0.8670 | REPORTABLE |
| DOMAINS | 4,604 | 0.8504 | 0.9635 | 0.8187 | 0.9802 | 0.9203 | REPORTABLE |
| FUNCTIONAL | 240 | 0.8913 | 0.9314 | 0.8162 | 0.9778 | 0.9798 | REPORTABLE |
| MEMBRANE | 2,191 | 0.8119 | 0.9784 | 0.8140 | 0.9831 | 0.9080 | REPORTABLE |
| MODIFICATIONS | 74 | 0.8485 | 0.9512 | 0.8096 | 0.9749 | 0.9583 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 296 | 0.9333 | 0.9317 | 0.8641 | 0.9799 | 0.9695 | REPORTABLE |
| PROTEIN_FAMILIES | 7,958 | 0.8168 | 0.9745 | 0.8065 | 0.9826 | 0.9027 | REPORTABLE |
| STRUCTURAL | 1,889 | 0.8238 | 0.9522 | 0.7931 | 0.9713 | 0.9202 | REPORTABLE |

![Region category metrics](figures/regional/category/CSM_A_STRICT_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 27 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 15 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 11 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 90 | 0.9245 | 0.8108 | 0.7463 | 0.9393 | 0.9463 | REPORTABLE |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 404 | 0.7907 | 0.9695 | 0.7452 | 0.9834 | 0.8755 | REPORTABLE |
| LIPID_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 13 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 32 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 7 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 18 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 36 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 31 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 103 | 0.9333 | 0.9310 | 0.8624 | 0.9854 | 0.9822 | REPORTABLE |
| ZINC_BINDING_REGION | 8 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 172 | 0.9206 | 0.9908 | 0.9250 | 0.9984 | 0.9972 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/CSM_A_STRICT_CANDIDATE.svg)

## Complete-Score Model — C_TEMPORAL_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 12 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 370 | 0.7561 | 0.9653 | 0.7568 | 0.9509 | 0.8886 | REPORTABLE |
| BINDING_SITE | 36 | — | — | — | — | — | LOW_SUPPORT |
| CHAIN | 5,652 | 0.7743 | 0.9872 | 0.8093 | 0.9856 | 0.8897 | REPORTABLE |
| COILED_COIL | 140 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 374 | 0.8125 | 0.9969 | 0.8760 | 0.9970 | 0.9738 | REPORTABLE |
| CONSERVED_SITE | 51 | — | — | — | — | — | LOW_SUPPORT |
| CROSS_LINK | 6 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,017 | 0.8374 | 0.9951 | 0.8836 | 0.9966 | 0.9818 | REPORTABLE |
| DISULFIDE | 17 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 25 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 2,279 | 0.7736 | 0.9768 | 0.7745 | 0.9762 | 0.8773 | REPORTABLE |
| FAMILY | 4,153 | 0.7708 | 0.9858 | 0.7955 | 0.9841 | 0.8742 | REPORTABLE |
| FUNCTIONAL_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 7 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 630 | 0.7826 | 0.9728 | 0.7860 | 0.9785 | 0.8935 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 2,155 | 0.7713 | 0.9792 | 0.7889 | 0.9800 | 0.9050 | REPORTABLE |
| INTRAMEMBRANE | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 5,586 | 0.7738 | 0.9870 | 0.8089 | 0.9855 | 0.8901 | REPORTABLE |
| MODIFIED_RESIDUE | 22 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 23 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 1,210 | 0.7010 | 0.9919 | 0.7709 | 0.9803 | 0.8903 | REPORTABLE |
| PEPTIDE | 8 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROPEPTIDE | 38 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 587 | 0.8196 | 0.9849 | 0.8286 | 0.9867 | 0.9660 | REPORTABLE |
| REPEAT | 339 | 0.7770 | 0.9948 | 0.8068 | 0.9930 | 0.9904 | REPORTABLE |
| SIGNAL_PEPTIDE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| TOPOLOGICAL_DOMAIN | 971 | 0.7500 | 0.9878 | 0.7701 | 0.9844 | 0.8267 | REPORTABLE |
| TRANSIT_PEPTIDE | 6 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 284 | 0.9211 | 0.9919 | 0.9233 | 0.9927 | 0.8824 | REPORTABLE |
| TURN | 51 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 89 | — | — | — | — | — | LOW_SUPPORT |

![Exact region metrics](figures/regional/exact/CSM_C_TEMPORAL_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,017 | 0.8374 | 0.9951 | 0.8836 | 0.9966 | 0.9818 | REPORTABLE |
| DOMAINS | 2,566 | 0.7803 | 0.9779 | 0.7956 | 0.9786 | 0.8975 | REPORTABLE |
| FUNCTIONAL | 120 | 0.8163 | 0.9155 | 0.7398 | 0.9698 | 0.9558 | REPORTABLE |
| MEMBRANE | 1,256 | 0.8131 | 0.9887 | 0.8268 | 0.9878 | 0.8417 | REPORTABLE |
| MODIFICATIONS | 52 | 0.8636 | 0.9667 | 0.8432 | 0.9955 | 0.9936 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 146 | 0.8837 | 0.9709 | 0.8668 | 0.9928 | 0.9838 | REPORTABLE |
| PROTEIN_FAMILIES | 4,649 | 0.7640 | 0.9853 | 0.7906 | 0.9839 | 0.8781 | REPORTABLE |
| STRUCTURAL | 1,177 | 0.7633 | 0.9753 | 0.7777 | 0.9707 | 0.8861 | REPORTABLE |

![Region category metrics](figures/regional/category/CSM_C_TEMPORAL_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 5 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 7 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 27 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 10 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 259 | 0.9118 | 0.9733 | 0.8542 | 0.9780 | 0.8904 | REPORTABLE |
| LIPID_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 22 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 20 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 10 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 8 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 23 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 61 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 89 | — | — | — | — | — | LOW_SUPPORT |

![Named binding site or domain metrics](figures/regional/named/CSM_C_TEMPORAL_CANDIDATE.svg)

## Complete-Score Model — A_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 12 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 636 | 0.8465 | 0.9291 | 0.7816 | 0.9665 | 0.9285 | REPORTABLE |
| BINDING_SITE | 91 | 0.9310 | 0.9091 | 0.8349 | 0.9713 | 0.9798 | REPORTABLE |
| CHAIN | 10,718 | 0.8091 | 0.9778 | 0.8078 | 0.9829 | 0.9016 | REPORTABLE |
| COILED_COIL | 223 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 639 | 0.7027 | 0.9983 | 0.8139 | 0.9879 | 0.8972 | REPORTABLE |
| CONSERVED_SITE | 137 | 0.9012 | 0.9107 | 0.8061 | 0.9828 | 0.9878 | REPORTABLE |
| CROSS_LINK | 6 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,837 | 0.7746 | 0.9988 | 0.8633 | 0.9913 | 0.9384 | REPORTABLE |
| DISULFIDE | 26 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 89 | 0.9697 | 0.6957 | 0.7251 | 0.9150 | 0.9624 | REPORTABLE |
| DOMAIN | 4,682 | 0.8342 | 0.9638 | 0.8082 | 0.9792 | 0.9184 | REPORTABLE |
| FAMILY | 7,828 | 0.8159 | 0.9729 | 0.8033 | 0.9815 | 0.9010 | REPORTABLE |
| FUNCTIONAL_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 11 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 1,163 | 0.8195 | 0.9434 | 0.7781 | 0.9663 | 0.9195 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 4,395 | 0.8327 | 0.9576 | 0.7991 | 0.9761 | 0.9146 | REPORTABLE |
| INTRAMEMBRANE | 13 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 10,582 | 0.8093 | 0.9775 | 0.8080 | 0.9827 | 0.9024 | REPORTABLE |
| MODIFIED_RESIDUE | 41 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 31 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 2,315 | 0.7724 | 0.9852 | 0.8024 | 0.9852 | 0.9094 | REPORTABLE |
| PEPTIDE | 25 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 4 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 58 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 1,199 | 0.8272 | 0.9669 | 0.8168 | 0.9769 | 0.9241 | REPORTABLE |
| REPEAT | 577 | 0.9006 | 0.9571 | 0.8589 | 0.9761 | 0.9395 | REPORTABLE |
| SIGNAL_PEPTIDE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| TOPOLOGICAL_DOMAIN | 1,830 | 0.8088 | 0.9797 | 0.8108 | 0.9817 | 0.9045 | REPORTABLE |
| TRANSIT_PEPTIDE | 12 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 560 | 0.8250 | 0.9795 | 0.8367 | 0.9862 | 0.9343 | REPORTABLE |
| TURN | 118 | 0.6970 | 0.9882 | 0.7640 | 0.9626 | 0.9104 | REPORTABLE |
| ZINC_FINGER | 189 | 0.9254 | 0.9918 | 0.9307 | 0.9984 | 0.9971 | REPORTABLE |

![Exact region metrics](figures/regional/exact/CSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,837 | 0.7746 | 0.9988 | 0.8633 | 0.9913 | 0.9384 | REPORTABLE |
| DOMAINS | 5,145 | 0.8463 | 0.9634 | 0.8188 | 0.9793 | 0.9234 | REPORTABLE |
| FUNCTIONAL | 265 | 0.8903 | 0.9182 | 0.8016 | 0.9758 | 0.9793 | REPORTABLE |
| MEMBRANE | 2,401 | 0.8138 | 0.9793 | 0.8187 | 0.9835 | 0.9147 | REPORTABLE |
| MODIFICATIONS | 88 | 0.8537 | 0.9574 | 0.8197 | 0.9761 | 0.9655 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 346 | 0.9345 | 0.9382 | 0.8727 | 0.9819 | 0.9758 | REPORTABLE |
| PROTEIN_FAMILIES | 8,836 | 0.8135 | 0.9735 | 0.8037 | 0.9816 | 0.9042 | REPORTABLE |
| STRUCTURAL | 2,119 | 0.8193 | 0.9484 | 0.7843 | 0.9694 | 0.9207 | REPORTABLE |

![Region category metrics](figures/regional/category/CSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 27 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 18 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 11 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 116 | 0.9481 | 0.8205 | 0.7848 | 0.9487 | 0.9671 | REPORTABLE |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 5 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 471 | 0.8154 | 0.9704 | 0.7858 | 0.9847 | 0.9144 | REPORTABLE |
| LIPID_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 15 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 36 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 7 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 19 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 38 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 34 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 137 | 0.8966 | 0.8734 | 0.7643 | 0.9640 | 0.9540 | REPORTABLE |
| ZINC_BINDING_REGION | 8 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 189 | 0.9254 | 0.9918 | 0.9307 | 0.9984 | 0.9971 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/CSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

## Complete-Score Model — C_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 17 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 536 | 0.8169 | 0.9670 | 0.8092 | 0.9681 | 0.9318 | REPORTABLE |
| BINDING_SITE | 59 | 0.8333 | 0.8966 | 0.7307 | 0.9736 | 0.9758 | REPORTABLE |
| CHAIN | 9,570 | 0.8008 | 0.9897 | 0.8338 | 0.9897 | 0.9146 | REPORTABLE |
| COILED_COIL | 245 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 606 | 0.8718 | 0.9982 | 0.9152 | 0.9969 | 0.9621 | REPORTABLE |
| CONSERVED_SITE | 99 | 0.7949 | 0.9667 | 0.7894 | 0.9765 | 0.9589 | REPORTABLE |
| CROSS_LINK | 5 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,668 | 0.8333 | 0.9973 | 0.8902 | 0.9976 | 0.9769 | REPORTABLE |
| DISULFIDE | 23 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 51 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 4,024 | 0.8300 | 0.9822 | 0.8361 | 0.9862 | 0.9248 | REPORTABLE |
| FAMILY | 6,907 | 0.8023 | 0.9881 | 0.8293 | 0.9886 | 0.9111 | REPORTABLE |
| FUNCTIONAL_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 11 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 920 | 0.8319 | 0.9669 | 0.8178 | 0.9788 | 0.9155 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 3,696 | 0.8354 | 0.9804 | 0.8400 | 0.9860 | 0.9315 | REPORTABLE |
| INTRAMEMBRANE | 5 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 9,429 | 0.8006 | 0.9895 | 0.8337 | 0.9896 | 0.9153 | REPORTABLE |
| MODIFIED_RESIDUE | 30 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 30 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 2,123 | 0.7485 | 0.9934 | 0.8094 | 0.9870 | 0.9118 | REPORTABLE |
| PEPTIDE | 15 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 2 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 62 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 932 | 0.8235 | 0.9793 | 0.8376 | 0.9824 | 0.9304 | REPORTABLE |
| REPEAT | 475 | 0.8138 | 0.9848 | 0.8396 | 0.9862 | 0.9531 | REPORTABLE |
| SIGNAL_PEPTIDE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| TOPOLOGICAL_DOMAIN | 1,682 | 0.7481 | 0.9916 | 0.7985 | 0.9908 | 0.8998 | REPORTABLE |
| TRANSIT_PEPTIDE | 9 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 438 | 0.8714 | 0.9891 | 0.8870 | 0.9923 | 0.9134 | REPORTABLE |
| TURN | 70 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 167 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | REPORTABLE |

![Exact region metrics](figures/regional/exact/CSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,668 | 0.8333 | 0.9973 | 0.8902 | 0.9976 | 0.9769 | REPORTABLE |
| DOMAINS | 4,391 | 0.8315 | 0.9823 | 0.8413 | 0.9864 | 0.9287 | REPORTABLE |
| FUNCTIONAL | 200 | 0.8202 | 0.9459 | 0.7789 | 0.9768 | 0.9705 | REPORTABLE |
| MEMBRANE | 2,125 | 0.7951 | 0.9911 | 0.8337 | 0.9920 | 0.9051 | REPORTABLE |
| MODIFICATIONS | 70 | 0.8788 | 0.9730 | 0.8592 | 0.9926 | 0.9924 | REPORTABLE |
| MOLECULAR_INTERACTIONS | 264 | 0.9167 | 0.9821 | 0.9097 | 0.9963 | 0.9936 | REPORTABLE |
| PROTEIN_FAMILIES | 7,810 | 0.8038 | 0.9876 | 0.8286 | 0.9885 | 0.9122 | REPORTABLE |
| STRUCTURAL | 1,752 | 0.8191 | 0.9729 | 0.8183 | 0.9781 | 0.9186 | REPORTABLE |

![Region category metrics](figures/regional/category/CSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_REGION | 18 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 11 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 12 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 72 | 0.9216 | 1.0000 | 0.8798 | 0.9935 | 0.9976 | REPORTABLE |
| DNA_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_REGION | 14 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| GTP_BINDING_SITE | 7 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 389 | 0.8889 | 0.9826 | 0.8632 | 0.9833 | 0.9147 | REPORTABLE |
| LIPID_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 2 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 24 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 26 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 6 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 13 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 16 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 41 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 88 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 2 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 167 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/CSM_C_EXPANDED_B_GROUP_DISJOINT.svg)

## Flexible-Score Model (partial scores) — A_STRICT_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 204 | 0.8235 | 0.9244 | 0.7569 | 0.9532 | 0.9416 | REPORTABLE |
| BINDING_SITE | 22 | — | — | — | — | — | LOW_SUPPORT |
| CHAIN | 7,060 | 0.7339 | 0.9689 | 0.6878 | 0.9590 | 0.7861 | REPORTABLE |
| COILED_COIL | 179 | 0.8000 | 0.9937 | 0.8529 | 0.9591 | 0.8781 | REPORTABLE |
| COMPOSITION_BIAS | 633 | — | — | — | — | — | LOW_SUPPORT |
| CONSERVED_SITE | 70 | 0.7250 | 0.7667 | 0.4868 | 0.8300 | 0.8564 | REPORTABLE |
| CROSS_LINK | 2 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,710 | 0.4688 | 0.9875 | 0.4307 | 0.8823 | 0.4568 | REPORTABLE |
| DISULFIDE | 6 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 16 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 2,753 | 0.7958 | 0.9424 | 0.7077 | 0.9572 | 0.8401 | REPORTABLE |
| FAMILY | 4,177 | 0.7283 | 0.9689 | 0.7013 | 0.9576 | 0.8014 | REPORTABLE |
| FUNCTIONAL_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GLYCOSYLATION | 5 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 397 | 0.7765 | 0.9648 | 0.7676 | 0.9548 | 0.9477 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 2,062 | 0.7896 | 0.9329 | 0.7098 | 0.9519 | 0.8428 | REPORTABLE |
| INTRAMEMBRANE | 3 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 6,868 | 0.7350 | 0.9682 | 0.6888 | 0.9565 | 0.7871 | REPORTABLE |
| MODIFIED_RESIDUE | 29 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 16 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 1,510 | 0.7444 | 0.9775 | 0.6905 | 0.9677 | 0.7814 | REPORTABLE |
| PEPTIDE | 4 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 3 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 42 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 1,487 | 0.7885 | 0.9594 | 0.7077 | 0.9556 | 0.8307 | REPORTABLE |
| REPEAT | 385 | 0.6875 | 0.9377 | 0.5425 | 0.8893 | 0.6790 | REPORTABLE |
| SIGNAL_PEPTIDE | 172 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 903 | 0.7184 | 0.9875 | 0.7726 | 0.9808 | 0.8840 | REPORTABLE |
| TRANSIT_PEPTIDE | 42 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 148 | 0.7059 | 1.0000 | 0.8056 | 0.9966 | 0.9892 | REPORTABLE |
| TURN | 36 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 116 | 1.0000 | 0.9315 | 0.9135 | 0.9701 | 0.9189 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_PARTIAL_A_STRICT_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,710 | 0.4688 | 0.9875 | 0.4307 | 0.8823 | 0.4568 | REPORTABLE |
| DOMAINS | 2,983 | 0.7870 | 0.9436 | 0.7009 | 0.9544 | 0.8334 | REPORTABLE |
| FUNCTIONAL | 99 | 0.7636 | 0.8182 | 0.5782 | 0.8876 | 0.9036 | REPORTABLE |
| MEMBRANE | 1,054 | 0.7194 | 0.9880 | 0.7798 | 0.9840 | 0.9103 | REPORTABLE |
| MODIFICATIONS | 45 | — | — | — | — | — | LOW_SUPPORT |
| MOLECULAR_INTERACTIONS | 154 | 0.9531 | 0.9000 | 0.8444 | 0.9642 | 0.9213 | REPORTABLE |
| PROTEIN_FAMILIES | 4,902 | 0.7530 | 0.9649 | 0.7126 | 0.9599 | 0.8160 | REPORTABLE |
| STRUCTURAL | 803 | 0.7895 | 0.9614 | 0.7803 | 0.9567 | 0.9359 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_PARTIAL_A_STRICT_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ATP_BINDING_REGION | 16 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 10 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 18 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 161 | — | — | — | — | — | LOW_SUPPORT |
| LIPID_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 18 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 20 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 3 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 4 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 5 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 9 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 30 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 116 | 1.0000 | 0.9315 | 0.9135 | 0.9701 | 0.9189 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_PARTIAL_A_STRICT_CANDIDATE.svg)

## Flexible-Score Model (partial scores) — C_TEMPORAL_CANDIDATE

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 70 | — | — | — | — | — | LOW_SUPPORT |
| BINDING_SITE | 6 | — | — | — | — | — | LOW_SUPPORT |
| CHAIN | 3,028 | 0.7597 | 0.9916 | 0.8127 | 0.9863 | 0.9200 | REPORTABLE |
| COILED_COIL | 63 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 334 | — | — | — | — | — | LOW_SUPPORT |
| CONSERVED_SITE | 17 | — | — | — | — | — | LOW_SUPPORT |
| CROSS_LINK | 3 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 814 | 0.8788 | 0.9974 | 0.9029 | 0.9894 | 0.9473 | REPORTABLE |
| DISULFIDE | 5 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 5 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 970 | 0.7681 | 0.9856 | 0.8122 | 0.9854 | 0.9543 | REPORTABLE |
| FAMILY | 1,841 | 0.7253 | 0.9892 | 0.7795 | 0.9822 | 0.9021 | REPORTABLE |
| FUNCTIONAL_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 5 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 147 | 0.5946 | 0.9636 | 0.6349 | 0.9511 | 0.8830 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 771 | 0.7978 | 0.9848 | 0.8310 | 0.9878 | 0.9623 | REPORTABLE |
| INTRAMEMBRANE | 1 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 3,018 | 0.7544 | 0.9920 | 0.8113 | 0.9855 | 0.9173 | REPORTABLE |
| MODIFIED_RESIDUE | 19 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 9 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 784 | 0.6897 | 0.9943 | 0.7846 | 0.9818 | 0.9026 | REPORTABLE |
| PEPTIDE | 2 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 2 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 27 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 433 | 0.8261 | 1.0000 | 0.8943 | 0.9964 | 0.9846 | REPORTABLE |
| REPEAT | 148 | 0.9535 | 0.9810 | 0.9344 | 0.9969 | 0.9916 | REPORTABLE |
| SIGNAL_PEPTIDE | 110 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 448 | 0.6923 | 0.9899 | 0.7663 | 0.9797 | 0.9165 | REPORTABLE |
| TRANSIT_PEPTIDE | 41 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 98 | — | — | — | — | — | LOW_SUPPORT |
| TURN | 16 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 44 | — | — | — | — | — | LOW_SUPPORT |

![Exact region metrics](figures/regional/exact/FSM_PARTIAL_C_TEMPORAL_CANDIDATE.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 814 | 0.8788 | 0.9974 | 0.9029 | 0.9894 | 0.9473 | REPORTABLE |
| DOMAINS | 1,103 | 0.7992 | 0.9848 | 0.8318 | 0.9868 | 0.9603 | REPORTABLE |
| FUNCTIONAL | 34 | — | — | — | — | — | LOW_SUPPORT |
| MEMBRANE | 547 | 0.7000 | 0.9856 | 0.7503 | 0.9801 | 0.9072 | REPORTABLE |
| MODIFICATIONS | 32 | — | — | — | — | — | LOW_SUPPORT |
| MOLECULAR_INTERACTIONS | 55 | 0.9048 | 1.0000 | 0.9244 | 1.0000 | 1.0000 | REPORTABLE |
| PROTEIN_FAMILIES | 2,109 | 0.7580 | 0.9889 | 0.8015 | 0.9847 | 0.9185 | REPORTABLE |
| STRUCTURAL | 295 | 0.6949 | 0.9746 | 0.7317 | 0.9710 | 0.9144 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_PARTIAL_C_TEMPORAL_CANDIDATE.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ATP_BINDING_REGION | 14 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 6 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 152 | 0.5455 | 1.0000 | 0.7117 | 0.9741 | 0.8966 | REPORTABLE |
| LIPID_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 2 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 17 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 3 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 2 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 4 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 7 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 11 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 44 | — | — | — | — | — | LOW_SUPPORT |

![Named binding site or domain metrics](figures/regional/named/FSM_PARTIAL_C_TEMPORAL_CANDIDATE.svg)

## Flexible-Score Model (partial scores) — A_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 221 | 0.7895 | 0.9286 | 0.7323 | 0.9530 | 0.9423 | REPORTABLE |
| BINDING_SITE | 24 | — | — | — | — | — | LOW_SUPPORT |
| CHAIN | 7,970 | 0.7257 | 0.9714 | 0.6984 | 0.9582 | 0.7945 | REPORTABLE |
| COILED_COIL | 208 | 0.8182 | 0.9946 | 0.8677 | 0.9646 | 0.8900 | REPORTABLE |
| COMPOSITION_BIAS | 737 | — | — | — | — | — | LOW_SUPPORT |
| CONSERVED_SITE | 74 | 0.7674 | 0.7742 | 0.5362 | 0.8515 | 0.8810 | REPORTABLE |
| CROSS_LINK | 3 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,959 | 0.5116 | 0.9885 | 0.4946 | 0.8754 | 0.4850 | REPORTABLE |
| DISULFIDE | 6 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 18 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 3,042 | 0.7886 | 0.9455 | 0.7177 | 0.9582 | 0.8505 | REPORTABLE |
| FAMILY | 4,743 | 0.7283 | 0.9710 | 0.7139 | 0.9568 | 0.8110 | REPORTABLE |
| FUNCTIONAL_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 6 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 457 | 0.7619 | 0.9552 | 0.7448 | 0.9489 | 0.9357 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 2,274 | 0.7873 | 0.9373 | 0.7203 | 0.9538 | 0.8546 | REPORTABLE |
| INTRAMEMBRANE | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 1 | — | — | — | — | — | LOW_SUPPORT |
| MEMBER_SIGNATURE | 7,768 | 0.7296 | 0.9709 | 0.7009 | 0.9565 | 0.7962 | REPORTABLE |
| MODIFIED_RESIDUE | 33 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 18 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 1,818 | 0.6992 | 0.9811 | 0.6935 | 0.9587 | 0.7740 | REPORTABLE |
| PEPTIDE | 4 | — | — | — | — | — | LOW_SUPPORT |
| POST_TRANSLATIONAL_MODIFICATION | 3 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 52 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 1,626 | 0.7814 | 0.9619 | 0.7183 | 0.9578 | 0.8337 | REPORTABLE |
| REPEAT | 437 | 0.7317 | 0.9419 | 0.6017 | 0.9100 | 0.7213 | REPORTABLE |
| SIGNAL_PEPTIDE | 186 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 1,019 | 0.7000 | 0.9889 | 0.7673 | 0.9822 | 0.8905 | REPORTABLE |
| TRANSIT_PEPTIDE | 48 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 172 | 0.7436 | 0.9850 | 0.7936 | 0.9861 | 0.9573 | REPORTABLE |
| TURN | 41 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 126 | 1.0000 | 0.9241 | 0.9052 | 0.9723 | 0.9256 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_PARTIAL_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,959 | 0.5116 | 0.9885 | 0.4946 | 0.8754 | 0.4850 | REPORTABLE |
| DOMAINS | 3,325 | 0.7833 | 0.9469 | 0.7141 | 0.9563 | 0.8452 | REPORTABLE |
| FUNCTIONAL | 108 | 0.8000 | 0.8333 | 0.6298 | 0.9042 | 0.9184 | REPORTABLE |
| MEMBRANE | 1,195 | 0.7143 | 0.9874 | 0.7747 | 0.9831 | 0.9072 | REPORTABLE |
| MODIFICATIONS | 52 | — | — | — | — | — | LOW_SUPPORT |
| MOLECULAR_INTERACTIONS | 168 | 0.9583 | 0.8958 | 0.8469 | 0.9661 | 0.9290 | REPORTABLE |
| PROTEIN_FAMILIES | 5,547 | 0.7493 | 0.9675 | 0.7224 | 0.9592 | 0.8227 | REPORTABLE |
| STRUCTURAL | 913 | 0.7697 | 0.9597 | 0.7626 | 0.9537 | 0.9286 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_PARTIAL_A_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ATP_BINDING_REGION | 22 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 11 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 20 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 4 | — | — | — | — | — | LOW_SUPPORT |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 206 | 0.6087 | 0.9781 | 0.6545 | 0.9594 | 0.8107 | REPORTABLE |
| LIPID_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| NAD_BINDING_SITE | 1 | — | — | — | — | — | LOW_SUPPORT |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 18 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 24 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 4 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 5 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 10 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 30 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 126 | 1.0000 | 0.9241 | 0.9052 | 0.9723 | 0.9256 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_PARTIAL_A_EXPANDED_B_GROUP_DISJOINT.svg)

## Flexible-Score Model (partial scores) — C_EXPANDED_B_GROUP_DISJOINT

### Exact region

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ACTIVE_SITE | 5 | — | — | — | — | — | LOW_SUPPORT |
| BETA_STRAND | 146 | 0.8909 | 0.9670 | 0.8681 | 0.9922 | 0.9871 | REPORTABLE |
| BINDING_SITE | 17 | — | — | — | — | — | LOW_SUPPORT |
| CHAIN | 5,514 | 0.7520 | 0.9876 | 0.7851 | 0.9818 | 0.8812 | REPORTABLE |
| COILED_COIL | 107 | — | — | — | — | — | LOW_SUPPORT |
| COMPOSITION_BIAS | 636 | — | — | — | — | — | LOW_SUPPORT |
| CONSERVED_SITE | 43 | 0.8636 | 0.9524 | 0.8178 | 0.9805 | 0.9808 | REPORTABLE |
| CROSS_LINK | 3 | — | — | — | — | — | LOW_SUPPORT |
| DISORDER | 1,555 | 0.7222 | 0.9947 | 0.7373 | 0.9503 | 0.7454 | REPORTABLE |
| DISULFIDE | 12 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING | 9 | — | — | — | — | — | LOW_SUPPORT |
| DOMAIN | 1,737 | 0.8006 | 0.9760 | 0.8108 | 0.9802 | 0.9319 | REPORTABLE |
| FAMILY | 3,110 | 0.7288 | 0.9840 | 0.7658 | 0.9778 | 0.8790 | REPORTABLE |
| FUNCTIONAL_SITE | 3 | — | — | — | — | — | LOW_SUPPORT |
| GLYCOSYLATION | 7 | — | — | — | — | — | LOW_SUPPORT |
| HELIX | 287 | 0.6837 | 0.9471 | 0.6751 | 0.9496 | 0.9093 | REPORTABLE |
| HOMOLOGOUS_SUPERFAMILY | 1,398 | 0.7994 | 0.9754 | 0.8119 | 0.9805 | 0.9383 | REPORTABLE |
| INTRAMEMBRANE | 4 | — | — | — | — | — | LOW_SUPPORT |
| LIPIDATION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MEMBER_SIGNATURE | 5,361 | 0.7445 | 0.9874 | 0.7811 | 0.9796 | 0.8770 | REPORTABLE |
| MODIFIED_RESIDUE | 26 | — | — | — | — | — | LOW_SUPPORT |
| MOTIF | 14 | — | — | — | — | — | LOW_SUPPORT |
| OTHER_NATIVE_FEATURE | 1,374 | 0.6842 | 0.9889 | 0.7428 | 0.9729 | 0.8200 | REPORTABLE |
| PEPTIDE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POST_TRANSLATIONAL_MODIFICATION | 4 | — | — | — | — | — | LOW_SUPPORT |
| PROPEPTIDE | 33 | — | — | — | — | — | LOW_SUPPORT |
| REGION | 785 | 0.7944 | 0.9971 | 0.8650 | 0.9928 | 0.9618 | REPORTABLE |
| REPEAT | 294 | 0.8696 | 0.9798 | 0.8571 | 0.9869 | 0.9193 | REPORTABLE |
| SIGNAL_PEPTIDE | 151 | — | — | — | — | — | LOW_SUPPORT |
| TOPOLOGICAL_DOMAIN | 864 | 0.6795 | 0.9924 | 0.7633 | 0.9851 | 0.9173 | REPORTABLE |
| TRANSIT_PEPTIDE | 54 | — | — | — | — | — | LOW_SUPPORT |
| TRANSMEMBRANE | 135 | 0.7000 | 0.9652 | 0.6952 | 0.9826 | 0.8977 | REPORTABLE |
| TURN | 29 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_FINGER | 94 | 0.8571 | 1.0000 | 0.8990 | 0.9995 | 0.9987 | REPORTABLE |

![Exact region metrics](figures/regional/exact/FSM_PARTIAL_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Region category

| Region category | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| DISORDER | 1,555 | 0.7222 | 0.9947 | 0.7373 | 0.9503 | 0.7454 | REPORTABLE |
| DOMAINS | 1,983 | 0.8069 | 0.9766 | 0.8160 | 0.9811 | 0.9315 | REPORTABLE |
| FUNCTIONAL | 77 | 0.8571 | 0.9429 | 0.7968 | 0.9619 | 0.9558 | REPORTABLE |
| MEMBRANE | 1,003 | 0.6961 | 0.9889 | 0.7599 | 0.9860 | 0.9200 | REPORTABLE |
| MODIFICATIONS | 50 | — | — | — | — | — | LOW_SUPPORT |
| MOLECULAR_INTERACTIONS | 119 | 0.9130 | 1.0000 | 0.9304 | 0.9991 | 0.9987 | REPORTABLE |
| PROTEIN_FAMILIES | 3,589 | 0.7569 | 0.9838 | 0.7853 | 0.9806 | 0.8967 | REPORTABLE |
| STRUCTURAL | 561 | 0.7622 | 0.9647 | 0.7659 | 0.9725 | 0.9403 | REPORTABLE |

![Region category metrics](figures/regional/category/FSM_PARTIAL_C_EXPANDED_B_GROUP_DISJOINT.svg)

### Named binding site or domain

| Named binding site or domain | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC | Support |
|---|---:|---:|---:|---:|---:|---:|---|
| ADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ATP_BINDING_REGION | 24 | — | — | — | — | — | LOW_SUPPORT |
| ATP_BINDING_SITE | 8 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_REGION | 4 | — | — | — | — | — | LOW_SUPPORT |
| CALCIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| COPPER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| DNA_BINDING_REGION | 16 | — | — | — | — | — | LOW_SUPPORT |
| DNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| FAD_BINDING_REGION | 1 | — | — | — | — | — | LOW_SUPPORT |
| FAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GDP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| GTP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| HEME_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| IRON_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| KINASE_DOMAIN | 183 | 0.6154 | 1.0000 | 0.7606 | 0.9784 | 0.9106 | REPORTABLE |
| LIPID_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| LIPID_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MAGNESIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| MANGANESE_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NADP_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NAD_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| NUCLEOTIDE_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PDZ_DOMAIN | 13 | — | — | — | — | — | LOW_SUPPORT |
| PHOSPHORYLATION | 24 | — | — | — | — | — | LOW_SUPPORT |
| POTASSIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| POTASSIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| PROTEIN_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RNA_BINDING_REGION | 3 | — | — | — | — | — | LOW_SUPPORT |
| RNA_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| RRM_DOMAIN | 1 | — | — | — | — | — | LOW_SUPPORT |
| SH2_DOMAIN | 6 | — | — | — | — | — | LOW_SUPPORT |
| SH3_DOMAIN | 9 | — | — | — | — | — | LOW_SUPPORT |
| SODIUM_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| SODIUM_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WATER_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| WD40_DOMAIN | 28 | — | — | — | — | — | LOW_SUPPORT |
| ZINC_BINDING_REGION | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_BINDING_SITE | 0 | — | — | — | — | — | NO_ANNOTATED_VARIANTS |
| ZINC_FINGER | 94 | 0.8571 | 1.0000 | 0.8990 | 0.9995 | 0.9987 | REPORTABLE |

![Named binding site or domain metrics](figures/regional/named/FSM_PARTIAL_C_EXPANDED_B_GROUP_DISJOINT.svg)

## Model evidence bands

The evidence bands are the archived research cutoffs. Out-of-calibration scores are reported separately; agreement and likelihood ratios are descriptive, not independent clinical certification. Full counts: [evidence bands](../../models/clinical/evidence_bands.tsv).


[Coverage](../../models/clinical/cohort_coverage.tsv) · [Native domain metrics](../../models/clinical/native_domain_metrics.tsv) · [Expanded cohort deltas](../../models/clinical/expanded_deltas.tsv) · [Prediction replay](../../models/clinical/prediction_replay.json)

## Primary development comparison

The [single-feature OOF table](single_predictors.tsv) and [matched complete-case table](matched_complete_comparison.tsv) are unchanged aggregate exports from primary benchmark job 7232987. Original evidence archive SHA-256: `1d6b945df0a467164bebcba570cdf52d1897de92cabf17ee6d27ec70b9331f1a`.

[Flexible-Score Model selection](selection_ANY_SCORE.json) · [Complete-Score Model selection](selection_ALL12.json) · [Ridge pooled B OOF metrics](ridge_B_oof.tsv). All originate from the same primary benchmark archive; the Ridge table is a two-row subset of its binary metrics.
