# MVaPRed

**Missense Variant Pathogenicity Predictor**

MVaPRed is a command-line metapredictor designed to assess the pathogenic potential of human missense single-nucleotide variants (SNVs). It combines 12 complementary scores representing protein sequence constraints, evolutionary conservation, genomic sequence context, and mutation-induced changes in protein stability.

The scoring framework combines a curated database of precomputed variant scores with transcript-specific protein mapping. The reference prediction model uses ridge-regularized logistic regression and beta calibration. Region Atlas provides an additional layer of biological annotation and enables the evaluation of predictive performance across distinct protein regions.

## Scope

- Human missense SNVs on GRCh38, chromosomes 1–22, X and Y, using 1-based genomic coordinates.
- Genomic variant, dbSNP rsID, VCF and compressed VCF input.
- Transcript-specific consequences and protein isoforms, with priority given to MANE Select and MANE Plus Clinical (MANE v1.5).
- Twelve component scores and four prediction categories: benign (B), likely benign (LB), likely pathogenic (LP), and pathogenic (P).
- Local-first score retrieval, with compatible external data sources as a fallback for missing scores.
- Protein domains, functional sites, motifs, disorder and structural annotations through Region Atlas.
- Separate results for distinct transcript and protein contexts, with source provenance and explicit missing values.

## Component scores

## Predictor and Score Data Sources

| Category | Score Source | Information Represented | Reference | Dataset |
|---|---|---|---|---|
| Protein sequence | ESM1b | Protein language model log-likelihood ratios | [Brandes et al., 2023](https://doi.org/10.1038/s41588-023-01465-0) | [Hugging Face](https://huggingface.co/spaces/ntranoslab/esm_variants/tree/main) |
| Protein sequence | GEMME | Evolutionary constraints on amino acid substitutions | [Laine et al., 2019](https://doi.org/10.1093/molbev/msz179); [Abakarova et al., 2023](https://doi.org/10.1093/gbe/evad201) | [Dryad](https://doi.org/10.5061/dryad.vdncjsz1s) |
| Protein sequence | MutationAssessor r4 | Evolutionary functional impact | [Su et al., 2025](https://doi.org/10.1101/2025.08.10.669566) | [Zenodo](https://zenodo.org/records/15305085) |
| Protein sequence | PROVEAN (dbNSFP 5.4a) | Sequence-based functional impact | [Choi et al., 2012](https://doi.org/10.1371/journal.pone.0046688) | [Original PROVEAN](https://www.jcvi.org/research/provean), [dbNSFP v5.4a](https://www.dbnsfp.org/releases/) |
| Protein sequence | DeMaSk AASM | Directional amino acid substitution effects | [Munro & Singh, 2021](https://doi.org/10.1093/bioinformatics/btaa1030) | [GitHub](https://github.com/Singh-Lab/DeMaSk) |
| Protein structure | ThermoMPNN | Mutation-induced protein stability changes | [Dieckhaus et al., 2024](https://doi.org/10.1073/pnas.2314853121) | [Zenodo](https://doi.org/10.5281/zenodo.18381534) |
| Protein structure | RaSP | Mutation-induced protein stability changes | [Blaabjerg et al., 2023](https://doi.org/10.7554/eLife.82593) | [ERDA](https://erda.ku.dk/archives/338b8e4a2a6124883ccd9f0fba9d37cc/published-archive.html) |
| Genomic sequence | GPN-Star V | Genomic language model log-likelihood ratios | [Ye et al., 2026](https://doi.org/10.1038/s41586-026-11005-5) | [Hugging Face](https://huggingface.co/datasets/songlab/gpn-star-scores) |
| Conservation | phyloP30way | Evolutionary conservation and acceleration | [Pollard et al., 2010](https://doi.org/10.1101/gr.097857.109) | [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP30way/) |
| Conservation | phastCons30way | Conserved-element probabilities | [Siepel et al., 2005](https://doi.org/10.1101/gr.3715005) | [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons30way/) |
| Conservation | phyloP447way | Evolutionary conservation and acceleration | [Pollard et al., 2010](https://doi.org/10.1101/gr.097857.109); [Kuderna et al., 2023](https://doi.org/10.1038/s41586-023-06798-8) | [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP447way/) |
| Conservation | Cactus241way | Mammalian evolutionary conservation and acceleration | [Christmas et al., 2023](https://doi.org/10.1126/science.abn3943); [Pollard et al., 2010](https://doi.org/10.1101/gr.097857.109) | [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus241way/) |

## Data collection and variant mapping

The reference collection combines clinical variants, population variants and precomputed missense SNVs from ClinVar, gnomAD Exomes and dbNSFP. Genomic alleles are normalized against GRCh38 and deduplicated while retaining their source associations. Missense consequences are verified against Ensembl coding sequences, and protein mappings are checked at the sequence, isoform, residue and substitution levels.

Different transcript consequences of the same genomic allele are retained separately. MANE transcripts are prioritized without discarding other validated isoforms. Population allele frequency is retained as supporting evidence and does not, by itself, define a benign clinical label.|

### Clinical, Population and Functional Data Sources

| **Dataset** | **Version / Release** | **Data Type and Purpose** | **Reference** | **Data Source** |
|---|---|---|---|---|
| ClinVar | December 2026 VCV XML; GRCh38 VCF | Clinical variant classifications, review status and supporting submissions | [Landrum et al., 2018](https://doi.org/10.1093/nar/gkx1153) | [NCBI ClinVar FTP](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/) |
| ClinVar historical snapshots | Multiple archived releases, including 2021-11-07 | Temporal evaluation and historical clinical classification evidence | [Landrum et al., 2018](https://doi.org/10.1093/nar/gkx1153) | [NCBI ClinVar archive](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/) |
| gnomAD Exomes | v4.1.1; GRCh38 | Population missense variants, allele frequencies and allele counts | [Karczewski et al., 2020](https://doi.org/10.1038/s41586-020-2308-7); [gnomAD v4 study](https://pubmed.ncbi.nlm.nih.gov/41929314/) | [gnomAD downloads](https://gnomad.broadinstitute.org/downloads) |
| dbSNP | Build 157; GRCh38.p14 | Genomic variant identifiers and allele mappings | [Sherry et al., 2001](https://doi.org/10.1093/nar/29.1.308) | [NCBI dbSNP FTP](https://ftp.ncbi.nlm.nih.gov/snp/) |
| dbNSFP | v5.4a; GRCh38 | Precomputed missense SNVs, functional annotations and PROVEAN scores | [Liu et al., 2020](https://doi.org/10.1186/s13073-020-00803-9) | [dbNSFP releases](https://www.dbnsfp.org/releases/) |
| ClinGen | December 2026 acquisition; release unpinned | Curated clinical interpretation evidence | [Rehm et al., 2015](https://doi.org/10.1056/NEJMsr1406261) | [ClinGen](https://clinicalgenome.org/) |
| BRCA Exchange | December 2026 acquisition; release unpinned | BRCA1 and BRCA2 variant interpretation evidence | [Cline et al., 2018](https://pubmed.ncbi.nlm.nih.gov/30586411/) | [BRCA Exchange](https://brcaexchange.org/) |
| UniProt Humsavar | December 2026 acquisition; release unpinned | Curated human protein variants and disease associations | [UniProt Consortium, 2025](https://doi.org/10.1093/nar/gkae1010) | [UniProt Humsavar](https://www.uniprot.org/docs/humsavar) |
| MaveDB | 2026-06-24 dump | Multiplexed functional variant assay scores | [MaveDB 2024 update](https://doi.org/10.1186/s13059-025-03476-y) | [Zenodo record 20840937](https://zenodo.org/records/20840937) |
| ProteinGym | v1.3 | Deep mutational scanning and clinical substitution benchmarks | [Notin et al., 2023](https://doi.org/10.52202/075280-2810) | [ProteinGym](https://proteingym.org/) |

### Genome, Transcript and Protein Reference Resources

| **Dataset** | **Version / Release** | **Data Type and Purpose** | **Reference** | **Data Source** |
|---|---|---|---|---|
| Ensembl | Release 116; GRCh38 | Reference genome, transcript annotations, coding sequences and protein translations | [Ensembl 2025](https://doi.org/10.1093/nar/gkae1071) | [Ensembl FTP](https://ftp.ensembl.org/pub/release-116/) |
| Ensembl historical reference | Release 66; GRCh37 | Historical genome, transcript and protein reference for legacy predictor mapping | [Ensembl 2025](https://doi.org/10.1093/nar/gkae1071) | [Ensembl release 66](https://ftp.ensembl.org/pub/release-66/) |
| GENCODE | Release 50; GRCh38 | Gene and transcript reference metadata | [GENCODE 2025](https://doi.org/10.1093/nar/gkae1078) | [GENCODE release 50](https://www.gencodegenes.org/human/release_50.html) |
| GENCODE historical reference | Release 32; GRCh38 | Historical protein translations for sequence verification | [GENCODE 2025](https://doi.org/10.1093/nar/gkae1078) | [GENCODE release 32](https://www.gencodegenes.org/human/release_32.html) |
| MANE | v1.5; historical v1.3 | Matched Ensembl and RefSeq transcripts, MANE Select and Plus Clinical | [Morales et al., 2022](https://doi.org/10.1038/s41586-022-04558-8) | [NCBI MANE FTP](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/) |
| UniProtKB human reference proteome | 2026_04; UP000005640 | Protein sequences, canonical proteins, isoforms, accessions and functional annotations | [UniProt Consortium, 2025](https://doi.org/10.1093/nar/gkae1010) | [UniProt reference proteome](https://www.uniprot.org/proteomes/UP000005640) |
| UniProtKB historical Swiss-Prot | 2022_02 | Historical protein sequences for predictor-specific sequence verification | [UniProt Consortium, 2025](https://doi.org/10.1093/nar/gkae1010) | [UniProt release archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/) |
| NCBI RefSeq | GRCh38.p14; GCF_000001405.40 | Reference genomic, coding and protein sequences and annotations | [O'Leary et al., 2016](https://doi.org/10.1093/nar/gkv1189) | [NCBI assembly record](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) |
| UCSC liftOver chains | hg19 to hg38 and hg38 to hg19 | Genome assembly coordinate conversion | [UCSC liftOver documentation](https://genome.ucsc.edu/cgi-bin/hgLiftOver) | [hg19 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/); [hg38 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/) |
| AlphaFold Protein Structure Database | Human proteome v4; UP000005640 | Predicted structures for structural annotation and sequence/structure mapping | [AlphaFold DB 2024](https://doi.org/10.1093/nar/gkad1011) | [AlphaFold DB downloads](https://alphafold.ebi.ac.uk/download) |

### Region Atlas Data Sources

| **Dataset** | **Version / Release** | **Information Represented** | **Reference** | **Data Source** |
|---|---|---|---|---|
| UniProtKB | 2026_04; human reference proteome | Protein features, domains, motifs, catalytic sites, binding sites and membrane topology | [UniProt Consortium, 2025](https://doi.org/10.1093/nar/gkae1010) | [UniProt](https://www.uniprot.org/) |
| InterPro | December 2026 API acquisition; release unpinned | Protein domains, families, conserved sites and signatures | [InterPro 2025](https://doi.org/10.1093/nar/gkae1082) | [InterPro](https://www.ebi.ac.uk/interpro/) |
| MobiDB | December 2026 API acquisition; release unpinned | Intrinsic disorder and disorder-related protein features | [MobiDB 2025](https://doi.org/10.1093/nar/gkae969) | [MobiDB](https://mobidb.org/) |
| DisProt | December 2026 API acquisition; release unpinned | Experimentally supported intrinsically disordered regions | [DisProt 2024](https://doi.org/10.1093/nar/gkad928) | [DisProt](https://disprot.org/) |
| AlphaFold Protein Structure Database | Human proteome v4 | Predicted structural features and residue-level confidence | [AlphaFold DB 2024](https://doi.org/10.1093/nar/gkad1011) | [AlphaFold DB](https://alphafold.ebi.ac.uk/) |
| SIFTS | December 2026 acquisition; release unpinned | Mapping between PDB structures and UniProt protein accessions | [SIFTS 2019](https://doi.org/10.1093/nar/gky1114) | [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) |


## Benchmark and Performance Evaluation

The MVaPRed benchmarking framework evaluates predictive performance, generalizability, calibration, and biological consistency across independent clinical datasets and distinct protein regions.

### Benchmark Datasets

Three complementary datasets provide separate environments for model development and performance evaluation.

| Dataset | Purpose | Variants |
|---|---|---:|
| Strict Independent | Independent evaluation with predictor training-set exposure exclusion | — |
| Development | Model training, validation, feature selection, and calibration | — |
| Temporal External | External evaluation using temporally separated clinical variants | — |

Predictor training and benchmark datasets are examined to minimize data leakage and circularity. Variant identity is evaluated at both genomic and protein levels to prevent overlapping alleles, equivalent amino acid substitutions, and alternative transcript representations from introducing dependencies between datasets.

### Model Development and Optimization

The model development framework includes:

- Predictor correlation analysis using Pearson, Spearman, and Kendall correlation coefficients.
- Feature ablation to quantify the individual contribution of each component score.
- Learning curve analysis to determine the optimal training dataset size.
- Comparative evaluation of statistical and machine learning models.
- Hyperparameter optimization and probability calibration.
- Classification threshold optimization for benign (B), likely benign (LB), likely pathogenic (LP), and pathogenic (P) predictions.
- Analysis of misclassified variants and predictor disagreement.

Model selection, parameter optimization, and classification threshold determination are restricted to the development dataset.

### Global Performance

Predictive performance is evaluated through both binary and four-class classification. Binary evaluation combines benign and likely benign variants into one group and pathogenic and likely pathogenic variants into another.

| Metric | Development | Strict Independent | Temporal External |
|---|---:|---:|---:|
| Sensitivity | — | — | — |
| Specificity | — | — | — |
| Accuracy | — | — | — |
| Balanced accuracy | — | — | — |
| Precision | — | — | — |
| Negative predictive value | — | — | — |
| F1-score | — | — | — |
| Matthews correlation coefficient (MCC) | — | — | — |
| AUROC | — | — | — |
| AUPRC | — | — | — |
| Brier score | — | — | — |
| Expected calibration error | — | — | — |

### Four-Class Classification

Class-specific performance provides a more detailed assessment of the model's ability to distinguish between clinical pathogenicity categories.

| Clinical category | Variants | Precision | Recall | F1-score |
|---|---:|---:|---:|---:|
| Benign (B) | — | — | — | — |
| Likely benign (LB) | — | — | — | — |
| Likely pathogenic (LP) | — | — | — | — |
| Pathogenic (P) | — | — | — | — |
| Macro average | — | — | — | — |
| Weighted average | — | — | — | — |

Confusion matrices and class-specific performance metrics characterize misclassification patterns, particularly between adjacent clinical categories.

### Comparative Benchmark

MVaPRed is evaluated against individual component predictors and established pathogenicity metapredictors. Comparative analyses use shared variant sets to ensure consistent evaluation conditions. Predictor coverage and classification performance are reported separately.

| Predictor | Coverage | Sensitivity | Specificity | MCC | AUROC | AUPRC |
|---|---:|---:|---:|---:|---:|---:|
| MVaPRed | — | — | — | — | — | — |
| REVEL | — | — | — | — | — | — |
| ClinPred | — | — | — | — | — | — |
| MetaRNN | — | — | — | — | — | — |
| BayesDel | — | — | — | — | — | — |
| AlphaMissense | — | — | — | — | — | — |
| CADD | — | — | — | — | — | — |
| other reference predictors | — | — | — | — | — | — |

External metapredictors serve exclusively as comparative references and are not incorporated into the MVaPRed feature panel.

### Region-Specific Performance

Region Atlas supports systematic evaluation of predictive performance across functional, evolutionary, and structural protein environments. Regional analyses use the same prediction model and classification thresholds as global evaluation.

| Biological region | Variants | Sensitivity | Specificity | MCC | AUROC |
|---|---:|---:|---:|---:|---:|
| Transmembrane region | — | — | — | — | — |
| Intrinsically disordered region | — | — | — | — | — |
| Intracellular region | — | — | — | — | — |
| Extracellular region | — | — | — | — | — |
| Catalytic site | — | — | — | — | — |
| Ligand-binding site | — | — | — | — | — |
| Protein–protein interaction site | — | — | — | — | — |
| ATP-binding region | — | — | — | — | — |
| Alpha helix | — | — | — | — | — |
| Beta sheet | — | — | — | — | — |
| Buried residue | — | — | — | — | — |
| Solvent-exposed residue | — | — | — | — | — |
| Post-translational modification site | — | — | — | — | — |
| Conserved sequence motif | — | — | — | — | — |

Individual protein domains and families, including kinase, SH2, SH3, PDZ, RRM, and WD40 domains, are evaluated separately rather than being grouped exclusively under broad functional categories.

Variants may belong to multiple biological regions. Regional membership does not alter the component scores, model parameters, or classification thresholds.

Each regional benchmark reports sample size, clinical class distribution, predictor coverage, performance metrics, and confidence intervals. Regions with insufficient sample sizes are identified to prevent unsupported statistical interpretations.

### Statistical Evaluation

Performance comparisons incorporate confidence intervals, paired evaluations, and appropriate statistical tests. Discrimination and calibration are assessed independently using ROC curves, precision–recall curves, calibration curves, and confusion matrices.

Global and regional results provide complementary perspectives on predictive reliability, identifying both the overall performance of MVaPRed and biological environments in which pathogenicity prediction is particularly effective or limited.

## Installation

Python 3.10 or 3.11 is recommended. The command-line implementation uses NumPy and SciPy as its third-party runtime dependencies.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

## Usage and Output

The MVaPRed [data repository](https://huggingface.co/datasets/mfacik/MVaPRED_datasets) is hosted on Hugging Face and requires an authorized read token. Authentication is provided through the `--prompt-token` argument or the `HF_TOKEN` environment variable.

### Variant Input

MVaPRed supports individual genomic variants, dbSNP identifiers, and batch queries through VCF files.

```bash
# Query by dbSNP identifier
python mvapred.py --assembly GRCh38 --prompt-token --rsid rs334

# Query by genomic coordinates
python mvapred.py --assembly GRCh38 --prompt-token --variant chr11:5227002:T:A

# Batch variant analysis
python mvapred.py --assembly GRCh38 --prompt-token --vcf variants.vcf

# Offline analysis using cached data
python mvapred.py --assembly GRCh38 --offline --rsid rs334
```

Genomic coordinates follow the GRCh38 assembly and use 1-based positioning. Both standard and compressed VCF files are supported.

### Output Files

Each successful analysis creates a unique directory under `results/` containing the following files:

| File | Description |
|---|---|
| `summary.txt` | Human-readable variant analysis report |
| `results.csv` | Structured, semicolon-separated results with UTF-8 BOM encoding |
| `results.jsonl` | Machine-readable results containing original numerical values, technical status information, and detailed provenance |

### Reported Information

The reporting framework organizes variant-level results across the following categories:

| Category | Reported information |
|---|---|
| Genomic identity | Genome assembly, chromosome, genomic position, reference and alternative alleles, rsID |
| Gene information | Gene symbol and gene identifiers |
| Transcript information | Transcript accession, version, MANE status, and exon number |
| Protein information | UniProt accession, entry name, protein name, and isoform identifier |
| Amino acid substitution | Protein position, reference and alternative amino acids, HGVS notation |
| Component scores | Individual scores from the 12 integrated score features |
| Pathogenicity prediction | Model score, calibrated probability, and prediction category |
| Biological annotations | Protein domains, motifs, functional sites, membrane topology, and intrinsic disorder |
| Structural annotations | Secondary structure, solvent accessibility, and structural confidence |
| Regional performance | Evaluation metrics associated with the corresponding biological region |
| Provenance | Data source, predictor version, mapping evidence, and score retrieval method |

Results are reported separately for each supported transcript and protein context, preserving isoform-specific differences. Unresolved component scores are reported as `Missing`.

### Additional Options

| Argument | Description |
|---|---|
| `--output-dir` | Specifies the output directory |
| `--format jsonl` | Returns machine-readable results through standard output |
| `--offline` | Restricts queries to locally cached data |
| `--prompt-token` | Prompts for secure authentication |

The console provides a concise analysis summary and the locations of the generated output files.

## Data availability and reproducibility
The data release specification comprises compact score tables, genomic and protein mappings, Region Atlas annotations, benchmark datasets, model parameters and source manifests. Raw source archives and duplicate intermediate files are excluded from the distributed query database. Redistribution is subject to the original data providers' terms.

Source versions, file checksums, reference identities, filtering criteria, split assignments and model parameters document the processing and evaluation workflow. Data preparation scripts support reproducibility of the distributed tables and benchmark datasets.
