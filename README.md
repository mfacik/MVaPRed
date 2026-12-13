# MVaPRed

### Missense Variant Pathogenicity Predictor

![Status](https://img.shields.io/badge/Status-In%20Development-orange)
![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![Genome](https://img.shields.io/badge/Genome-GRCh38-green)
![Platform](https://img.shields.io/badge/Interface-CLI-lightgrey)
![Research](https://img.shields.io/badge/Purpose-Research-purple)

MVaPRed is an integrative bioinformatics framework designed to predict the pathogenicity of human missense variants by combining protein language models, evolutionary information, structural stability predictions, amino acid substitution preferences, and genomic conservation features.

The project emphasizes biological interpretability, reference accuracy, reproducibility, and independent performance evaluation.

> **Development Status:** MVaPRed is currently under active development. Final model training, benchmarking, and software distribution are pending.

---

## Table of Contents

- [Overview](#overview)
- [Objectives](#objectives)
- [Predictive Features](#predictive-features)
- [Reference Harmonization](#reference-harmonization)
- [Dataset Development](#dataset-development)
- [Methodology](#methodology)
- [System Architecture](#system-architecture)
- [Benchmark Results](#benchmark-results)
- [Installation and Usage](#installation-and-usage)
- [Dependencies](#dependencies)
- [Data Availability](#data-availability)
- [Reproducibility](#reproducibility)
- [Development Roadmap](#development-roadmap)
- [Contributors](#contributors)
- [Acknowledgements](#acknowledgements)
- [License](#license)
- [Disclaimer](#disclaimer)

---

## Overview

Missense variants can influence protein structure, stability, molecular function, and biological activity. Their pathogenic consequences cannot always be explained through a single computational method.

MVaPRed aims to integrate complementary biological and computational information into a unified pathogenicity prediction framework.

Rather than relying on existing ensemble pathogenicity predictors as input features, MVaPRed combines individual predictive methods and biological descriptors.

The framework is designed for human missense single-nucleotide variants (SNVs) using the GRCh38 human reference genome.

---

## Objectives

- Develop an integrated missense variant pathogenicity prediction framework.
- Combine complementary sequence, evolutionary, structural, and genomic features.
- Establish reliable genomic, transcript, and protein reference mappings.
- Preserve original prediction scores and source provenance.
- Minimize training and benchmark data leakage.
- Evaluate alternative statistical and machine learning approaches.
- Perform independent and temporal external validation.
- Provide a lightweight command-line application.
- Ensure reproducibility throughout data acquisition, processing, model development, and evaluation.

---

## Predictive Features

MVaPRed currently integrates the following candidate predictive features.

| Feature | Category | Biological Information |
| --- | --- | --- |
| ESM1b | Protein language model | Protein sequence compatibility |
| GEMME | Evolutionary modeling | Evolutionary sequence constraints |
| MutationAssessor r4 | Functional prediction | Evolutionary conservation and functional specificity |
| PROVEAN | Sequence-based prediction | Homology-based effects of amino acid substitutions |
| ThermoMPNN | Structural prediction | Mutation-induced protein stability changes |
| DeMaSk AASM | Substitution matrix | Amino acid substitution preferences |
| GPN-Star V | Genomic language model | Genomic sequence-based variant effects |
| phyloP30way | Evolutionary conservation | Conservation and acceleration across species |
| phastCons30way | Evolutionary conservation | Probability of evolutionary conservation |
| phyloP447way | Evolutionary conservation | Comparative genomic conservation and acceleration |
| cactus241way | Comparative genomics | Evolutionary alignment-derived information |

Existing ensemble pathogenicity predictors are excluded from the input feature panel. Selected ensemble predictors may instead be used as external benchmark comparators.

Original feature values are preserved during data acquisition. Feature transformations, normalization, and model-specific processing will be determined during model development.

---

## Reference Harmonization

Accurate reference harmonization is a fundamental component of MVaPRed.

The framework integrates reference information from:

- GRCh38
- MANE
- Ensembl
- RefSeq
- UniProt
- AlphaFold Protein Structure Database
- Historical reference releases

MANE Select and MANE Plus Clinical transcripts are prioritized while relevant alternative transcript and protein isoform relationships are retained for reference review.

Reference validation includes:

- Genomic coordinate verification
- Reference and alternate allele validation
- Transcript version verification
- Coding sequence reconstruction
- Strand-aware codon translation
- Amino acid substitution validation
- Protein sequence identity verification
- Protein isoform identification
- Historical reference reconciliation
- Source version and score provenance tracking

Scores associated with incompatible or unresolved references are not automatically transferred between proteins or isoforms.

Missing scores are distinguished from valid numerical zero values.

---

## Dataset Development

Dataset development is designed to support reliable model training and independent performance evaluation.

### Data Sources

The principal clinical and population resources include:

- ClinVar
- gnomAD
- Predictor-specific training datasets
- Published validation datasets
- Published benchmark datasets
- Historical clinical variant records

Clinical classification and population allele frequency information will be evaluated using predefined selection criteria.

Population frequency alone will not be treated as definitive evidence of pathogenicity or benignity.

### Dataset Design

Three complementary datasets are planned.

| Dataset | Purpose |
| --- | --- |
| Strict Independent Dataset | Independent performance evaluation following documented exposure checks |
| Development Dataset | Model training, feature selection, and hyperparameter optimization |
| Temporal External Dataset | Evaluation using a later clinical evidence window |

### Data Leakage Prevention

The dataset preparation strategy includes:

- Collection of original predictor training and evaluation records.
- Standardization of genomic and protein variant identifiers.
- Removal of documented overlapping variants where required.
- Detection of duplicate and conflicting records.
- Review of gene-level and protein-level dependencies.
- Temporal separation of development and external evaluation data.
- Assessment of missing-feature selection bias.
- Documentation of unresolved exposure evidence.

Unresolved training exposure is not considered proof of independence.

---

## Methodology

The MVaPRed development workflow consists of the following stages:

1. Acquisition of original prediction scores and biological reference data.
2. Genomic, transcript, and protein reference harmonization.
3. Missense variant identification and validation.
4. Prediction score retrieval and verification.
5. Missing-score investigation and source reconciliation.
6. Feature integration and numerical preprocessing.
7. Dataset construction and exposure filtering.
8. Model training and hyperparameter optimization.
9. Independent benchmarking and external validation.
10. Software packaging and distribution.

### Model Development

Alternative statistical and machine learning approaches will be investigated during model development.

Candidate approaches include:

- Logistic regression
- Ridge regularization
- LASSO regularization
- Elastic Net regularization
- Bayesian approaches
- Other suitable statistical models

The final model will be selected according to empirical performance, generalization ability, calibration, and reproducibility.

No final model architecture has been selected at this stage.

---

## System Architecture

```text
Original Biological and Computational Resources
                       |
                       v
            Reference Harmonization
                       |
                       v
        Score Acquisition and Validation
                       |
                       v
          Versioned Numerical Indices
                       |
                       v
            Hugging Face Repository
                       |
                       v
              MVaPRed CLI Engine
                       |
                       v
             Feature Integration
                       |
                       v
           Pathogenicity Prediction
```

Large-scale data preparation and validation are performed using high-performance computing resources.

The intended distribution architecture separates source code from large prediction score resources.

GitHub will host the application source code, documentation, tests, and reproducibility scripts.

Hugging Face will host eligible versioned data resources, numerical score indices, reference information, and associated metadata.

The command-line application is intended to retrieve required data resources on demand and support local caching.

---

## Benchmark Results

> Benchmarking is currently pending. Results will be published following completion of model development and independent evaluation.

### Evaluation Metrics

The planned evaluation includes:

- Area Under the ROC Curve (ROC-AUC)
- Area Under the Precision-Recall Curve (PR-AUC)
- Matthews Correlation Coefficient (MCC)
- Accuracy
- Balanced Accuracy
- Sensitivity
- Specificity
- Precision
- F1 Score
- Brier Score
- Probability Calibration

### Independent Benchmark

*Results pending.*

### Temporal External Benchmark

*Results pending.*

### Comparison with Existing Predictors

*Results pending.*

### Feature Ablation Analysis

*Results pending.*

### Model Calibration

*Results pending.*

---

## Installation and Usage

Installation instructions will be provided with the first software release.

The planned command-line interface will support:

- Genomic coordinate input
- Reference SNP identifier (rsID) input
- Variant Call Format (VCF) input
- Batch variant annotation
- Automated data retrieval
- Local data caching
- Structured prediction outputs

### Planned Usage Examples

The following commands illustrate the intended interface and are not yet released.

#### Genomic Variant

```bash
python mvapred.py --variant "chr7:140753336:A:T"
```

#### rsID

```bash
python mvapred.py --rsid rs121913529
```

#### VCF File

```bash
python mvapred.py --vcf input.vcf --output results.tsv
```

#### Version Information

```bash
python mvapred.py --version
```

---

## Dependencies

MVaPRed is designed around Python and a lightweight scientific computing environment.

| Library | Purpose |
| --- | --- |
| Python Standard Library | Core algorithms, file processing, HTTP requests, and command-line operations |
| NumPy | Numerical operations and score matrices |
| pandas | Data processing and tabular operations |
| SciPy | Statistical analysis and optimization |
| Biopython | Biological sequence analysis and manipulation |

Final environment requirements will be published with the software release.

---

## Data Availability

The project uses publicly available biological resources and published computational prediction datasets, subject to their respective access and licensing conditions.

Processed data resources eligible for redistribution are planned to be hosted on Hugging Face.

The final data repository will include:

- Versioned reference information
- Numerical prediction score indices
- Source manifests
- Data provenance information
- Integrity checksums
- Data access documentation

Resources with redistribution restrictions will require appropriate access through their original providers.

The data repository link will be provided upon release.

---

## Reproducibility

Reproducibility is a central design principle of MVaPRed.

The project incorporates:

- Version-controlled source code
- Versioned data sources and configurations
- SHA-256 integrity verification
- Deterministic data processing
- Documented filtering and exclusion criteria
- Reproducible dataset construction
- Unit and regression testing
- Computational audit reports
- Resource-aware execution
- Documented software environments

Large-scale computational processing is performed using the TRUBA high-performance computing infrastructure and the SLURM workload manager.

---

## Development Roadmap

- [x] Biological resource identification
- [x] Candidate feature panel design
- [x] Original score acquisition for the current source set
- [x] Reference harmonization for the current target scope
- [x] Missing-score investigation for the current source set
- [ ] Numerical score index construction
- [ ] Hugging Face data integration
- [ ] Command-line interface implementation
- [ ] Final dataset construction
- [ ] Model development and optimization
- [ ] Independent benchmarking
- [ ] Temporal external validation
- [ ] Feature ablation analysis
- [ ] Software documentation
- [ ] First research release

---

## Contributors

MVaPRed is developed as a collaborative bioinformatics research and educational project.

Project contributions include:

- Biological resource investigation
- Data acquisition and processing
- Reference harmonization
- Algorithm development
- Statistical modeling
- Benchmark design and evaluation
- Software development
- Scientific documentation

Individual contributions will be documented as the project progresses.

---

## Acknowledgements

MVaPRed builds upon the research, software, and biological resources developed by the scientific bioinformatics community.

We acknowledge the developers and maintainers of ESM1b, GEMME, MutationAssessor, PROVEAN, ThermoMPNN, DeMaSk, GPN-Star, MANE, Ensembl, RefSeq, UniProt, AlphaFold DB, dbNSFP, ClinVar, gnomAD, and comparative genomic conservation resources.

Computational development and large-scale data processing utilize the TRUBA high-performance computing infrastructure.

A complete bibliography and source-specific attribution list will be provided with the final release.

---

## License

The software license will be specified upon release.

Third-party datasets, prediction scores, and biological resources remain subject to their original licensing and redistribution conditions.

---

## Disclaimer

MVaPRed is intended for educational and scientific research purposes.

It is not a clinically validated diagnostic tool and should not be used as the sole basis for clinical variant classification, diagnosis, or treatment decisions.

---

<p align="center">
  <strong>MVaPRed</strong><br>
  Missense Variant Pathogenicity Predictor<br><br>
  <em>Reference-aware. Reproducible. Biologically informed.</em>
</p>
