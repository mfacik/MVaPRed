# MVaPRed - Missense Variant Predictor

![MVaPRed Workflow](docs/benchmark/figures/workflow/MVaPRed_Workflow.jpeg)

**Missense Variant Pathogenicity Predictor**

MVaPRed is a command-line metapredictor designed to assess the pathogenic potential of human missense single-nucleotide variants (SNVs). It combines 12 complementary scores representing protein sequence constraints, evolutionary conservation, genomic sequence context, and mutation-induced changes in protein stability.

The scoring framework combines a curated database of precomputed variant scores with transcript-specific protein mapping. The prediction models use ridge-regularized logistic regression and beta calibration. The verified clinical panel includes Region Atlas annotations and supports the evaluation of predictive performance across distinct protein regions.

## Scope

- Human missense SNVs on GRCh38, chromosomes 1–22, X and Y, using 1-based genomic coordinates.
- Genomic variant, dbSNP rsID, VCF and compressed VCF input.
- Transcript-specific consequences in validated MANE Select and MANE Plus Clinical contexts (MANE v1.5).
- Twelve component scores, binary B/LB versus LP/P research predictions, and separate likelihood-ratio evidence levels.
- The default scoring panel covers verified clinical alleles; it is not the complete genome-wide MASTER collection.
- Checksum-verified clinical score shards from a pinned Hugging Face commit, with a local cache. The Original Reference Model (broad-coverage release) is separately available through the explicit legacy option; scores from the releases are not mixed.
- Available verified Region Atlas groups, including protein domains, functional sites, motifs and disorder, in the clinical panel.
- Separate results for distinct transcript and protein contexts, with source provenance and explicit missing values.

## Installation

Python 3.10 or 3.11 is recommended. The command-line implementation uses NumPy and SciPy as its third-party runtime dependencies.

```bash
git clone https://github.com/mfacik/MVaPRed.git
cd MVaPRed
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

## Usage and Output

The MVaPRed [data repository](https://huggingface.co/datasets/mfacik/MVaPRED_datasets) is hosted on Hugging Face. The default clinical panel is publicly accessible at a checksum-pinned commit. No Hugging Face account or access token is required under normal conditions.

MVaPRed automatically downloads the data files required for the requested variants, verifies their integrity using SHA-256 checksums, and stores them in a local cache for subsequent queries.

Optional authentication is provided through `--prompt-token` or `HF_TOKEN` if access restrictions change or authentication-related errors occur.

### Optional Hugging Face Authentication

If authentication is required:

1. Create an account or sign in at [Hugging Face](https://huggingface.co/).
2. Navigate to [Access Tokens](https://huggingface.co/settings/tokens).
3. Select **Create new token**.
4. Create a token with **Read** permissions.
5. Run MVaPRed with the `--prompt-token` option and enter your token when prompted. Alternatively, set the `HF_TOKEN` environment variable before running the tool.

Write permissions are not required. Never share your personal access token or include it in source code or public repositories.

Authentication may resolve access-related errors but does not resolve network connectivity issues, missing data files, or checksum verification failures.

### Variant Input

MVaPRed supports individual genomic variants, dbSNP identifiers, and batch queries through VCF files.

```bash
# Query by dbSNP identifier
python mvapred.py --assembly GRCh38 --rsid rs63750264

# Query by genomic coordinates
python mvapred.py --assembly GRCh38 --variant chr21:25891784:C:A

# Batch variant analysis
python mvapred.py --assembly GRCh38 --vcf variants.vcf

# Offline analysis using cached data
python mvapred.py --assembly GRCh38 --offline --rsid rs63750264
```

Genomic coordinates follow the GRCh38 assembly and use 1-based positioning. Both standard and compressed VCF files are supported.

### Verified Clinical Panel

The default clinical panel (175,595 recovered clinical context rows,
178,201 clinical alleles in the coverage inventory) downloads coverage metadata and only the required chromosome shards. A separately downloaded local copy is optional:

```bash
python mvapred.py --benchmark-info
python mvapred.py --assembly GRCh38 --offline --clinical-release /path/to/mvapred_clinical_research --region-atlas /path/to/region_atlas --model-mode flexible --variant chr11:5227002:T:A
```

Use `--model-mode complete` to require all twelve native scores. An allele outside the
verified clinical panel receives an explicit HOLD. The clinical mode does not use
the original remote predictor shards or silently fall back to a different model.
The full MASTER index is not part of the clinical panel. For original broad-coverage scoring, explicitly pass `--legacy`; that model is not the model evaluated in the new benchmark.
See [clinical data scope](docs/CLINICAL_DATA.md).

### Output Files

Each successful analysis creates a unique directory under `results/` containing the following files:

| File | Description |
|---|---|
| `summary.txt` | Compact variant report with verified position-specific features and relevant regional metrics |
| `results.csv` | Compact semicolon-separated table (UTF-8 BOM); detailed provenance remains in JSONL |
| `results.jsonl` | Machine-readable results containing original numerical values, technical status information, and detailed provenance |

### Reported Information

The reporting framework organizes variant-level results across the following categories:

| Category | Reported information |
|---|---|
| Genomic identity | Genome assembly, chromosome, genomic position, reference and alternative alleles, rsID |
| Gene information | Gene symbol and gene identifiers |
| Transcript information | Transcript accession, version, MANE status, and exon number |
| Protein information | Versioned MANE protein identity; verified UniProt cross-references in the clinical panel |
| Amino acid substitution | Protein position, reference and alternative amino acids |
| Component scores | Individual scores from the 12 integrated score features |
| Pathogenicity prediction | Normalized MVaPRed score (0–100), original calibrated score, likelihood-ratio evidence and a separate binary benchmark prediction |
| Biological annotations | All overlapping verified and provisional Region Atlas annotations, source names, IDs, positions and provenance |
| Benchmark performance | Applicable regional cohort metrics in variant output; global and regional aggregates using `--benchmark-info` |
| Provenance | Data source, predictor version, mapping evidence, and score retrieval method |

Results are reported separately for each supported transcript and protein context, preserving isoform-specific differences. Unresolved component scores are reported as `Missing`.

### Additional Options

| Argument | Description |
|---|---|
| `--output-dir` | Specifies the output directory |
| `--format jsonl` | Returns machine-readable results through standard output |
| `--offline` | Restricts queries to locally cached data |
| `--prompt-token` | Prompts for optional secure authentication |
| `--clinical-release` | Reads the verified local clinical panel |
| `--region-atlas` | Reads the checksum-verified local Region Atlas |
| `--no-regions` | Skips detailed Atlas annotations without modifying scores |
| `--model-mode` | Selects `flexible` (default) or `complete` in clinical mode |
| `--legacy` | Select the Original Reference Model and its score release |
| `--benchmark-info` | Displays the clinical models' global and regional aggregate results |

The console provides a concise analysis summary and the locations of the generated output files.

### Example Output

MVaPRed supports both score-only and full queries, depending on the user's requirements.

#### 1. Score-only Query

The `--no-regions` option returns pathogenicity predictions and component predictor scores without regional annotations or region-specific benchmark performance.

```bash
python mvapred.py --assembly GRCh38 --variant chr21:25891784:C:A --no-regions
```

```text
Variant: 21:25891784:C:A | rsID: rs63750264

ENSG00000142192.24 | V717F | MANE Select
Transcript: NM_000484.4 | Protein: NP_000475.1 | Exon: 17
MVaPRed score (0–100): 54.60915 | Threshold: 45.348504
Calibrated score (0–1): 0.67690044 | Threshold: 0.32160674
Prediction: P/LP | Model: Flexible-Score Model | Scores: 12/12
Evidence: Moderate pathogenic | LR: 13.236617

Feature                             Score
ESM1b                              -13.08
GEMME                          -3.6291513
MutationAssessor_r4             3.6631952
ThermoMPNN                   -0.064613163
PROVEAN                             -4.26
DeMaSk_AASM                       -0.2987
GPN_Star                          -11.728
phyloP30way                         1.026
phastCons30way                          1
phyloP447way                    8.1090002
cactus241way                    8.8950005
RaSP                         -0.029332783
```

#### 2. Full Query (Default)

The default query provides pathogenicity predictions, native component predictor scores, regional and functional annotations, and region-specific benchmark performance.

```bash
python mvapred.py --assembly GRCh38 --variant chr21:25891784:C:A
```

```text
Variant: 21:25891784:C:A | rsID: rs63750264

ENSG00000142192.24 | V717F | MANE Select
Transcript: NM_000484.4 | Protein: NP_000475.1 | Exon: 17
MVaPRed score (0–100): 54.60915 | Threshold: 45.348504
Calibrated score (0–1): 0.67690044 | Threshold: 0.32160674
Prediction: P/LP | Model: Flexible-Score Model | Scores: 12/12
Evidence: Moderate pathogenic | LR: 13.236617

Feature                             Score
ESM1b                              -13.08
GEMME                          -3.6291513
MutationAssessor_r4             3.6631952
ThermoMPNN                   -0.064613163
PROVEAN                             -4.26
DeMaSk_AASM                       -0.2987
GPN_Star                          -11.728
phyloP30way                         1.026
phastCons30way                          1
phyloP447way                    8.1090002
cactus241way                    8.8950005
RaSP                         -0.029332783

REGIONAL AND FUNCTIONAL ANNOTATIONS
  Domain: APP_amyloid_C [IPR019543] | aa 716-766 | InterPro
  Member signature: APP_amyloid [PF10515] | aa 716-766 | InterPro
  Transmembrane: Helical | aa 702-722 | UniProt
  Region: Interaction with PSEN1 | aa 695-722 | UniProt
  Turn: TURN | aa 716-718 | UniProt
  Family: Amyloid_glyco [IPR008155] | aa 10-770, 699-724 | InterPro
Additional unverified overlaps: 255 (JSONL).

REGIONAL PERFORMANCE | Expanded temporal C cohort | Flexible-Score Model
Region                              N    Sens.    Spec.      MCC    AUROC
Domain                           5761   0.8471   0.9752   0.8319   0.9842
Family                          10017   0.8121   0.9841   0.8197   0.9858
Member signature                14790   0.8201   0.9863   0.8293   0.9868
Region                           1717   0.8840   0.9823   0.8828   0.9878
Transmembrane                     573   0.8556   0.9793   0.8465   0.9912
```

Regional performance metrics represent empirical model performance across the corresponding regional categories, rather than individual variant prediction confidence.

The complete report also includes source provenance and additional annotation details. These examples demonstrate the functionality and output structure of MVaPRed rather than establishing clinical validity.

## Data Coverage

| Collection | Size | Interpretation |
|---|---:|---|
| Clinical allele coverage inventory | 178,201 | Includes alleles without an exact MANE consequence |
| Recovered clinical context rows | 175,595 | Transcript/protein-specific rows; may contain missing scores |
| A candidate benchmark | 20,020 | Scorable original exposure-screened evaluation alleles |
| B development | 35,807 | Training, model selection and calibration alleles |
| C temporal candidate benchmark | 10,016 | Scorable original temporal evaluation alleles |
| Region Atlas | 6,645,934 | Regional annotation intervals, not variants |
| Exact-bridge protein versions | 92,993 | Protein version/sequence mappings represented in the Atlas |

Counts are not additive: an allele can have multiple transcript contexts, and
a protein position can belong to several intervals. For score availability
and expanded cohort denominators, see [cohort coverage](models/clinical/cohort_coverage.tsv).

## Model Architecture and Scoring

The frozen clinical models use ridge-regularized logistic regression ($L_2$
penalty, $\lambda=0.001$) followed by beta calibration. Both models use group B only.

| Mode | Development alleles | Connected groups | Input features | Missing scores |
|---|---:|---:|---|---|
| Flexible-Score Model (default) | 35,807 | 5,957 | 12 native scores + 12 missingness indicators | At least one score required |
| Complete-Score Model | 19,523 | 4,148 | 12 native scores | All twelve required |

The Flexible-Score Model (FSM) and Complete-Score Model (CSM) have the same
frozen parameters as the archived models. Their names are used in human-readable
reports; JSONL keeps the original model identifiers alongside `model_name` for
reproducibility. The CSV `model_mode` column uses the display name. Older CLI
options remain accepted as compatibility aliases. CSV evidence labels use the
same wording as the table below; full technical evidence codes remain in JSONL.

### Missing-score handling

The Flexible-Score Model internally replaces a genuinely missing native score with its
development-set median and adds a binary missingness indicator. The combined
vector is standardized using frozen development means and scales. The Complete-Score Model
standardizes the twelve scores without indicators. Native missing values
remain `Missing` in reports; imputation is only for inference. All-missing
contexts or incomplete Complete-Score Model contexts receive HOLD. Retrieval and integrity
failures are not treated as biological missingness.

### Prediction score

Let $\mathbf{z}$ be the standardized input, $\mathbf{w}$ the fitted coefficients,
$b_0$ the intercept and $\sigma(t)=1/(1+e^{-t})$.

$$
q=\sigma(b_0+\mathbf{w}^{\mathsf T}\mathbf{z})
$$

$$
s=\sigma(a\log q-b\log(1-q)+c)
$$

The frozen calibration parameters are $a,b,c$. Numerical clipping to
$[10^{-8},1-10^{-8}]$ prevents undefined logarithms. Higher scores indicate a
stronger pathogenic-side model tendency, not individual clinical probability
or population risk.

| Parameter | Flexible-Score Model | Complete-Score Model |
|---|---:|---:|
| Ridge penalty | 0.001 | 0.001 |
| Beta $a$ | 1.184332 | 1.201794 |
| Beta $b$ | 0.688867 | 0.693915 |
| Beta $c$ | 0.443609 | 0.480275 |
| Binary decision threshold (calibrated) | 0.321607 | 0.418098 |
| Binary decision threshold (0–100) | 45.348504 | 47.935019 |

Scores below the binary threshold are assigned to the benign/likely benign
(B/LB) benchmark group; scores at or above it are assigned to the likely
pathogenic/pathogenic (LP/P) group. These are not individual clinical classes. No training occurs at query time. Full precision:
[Flexible-Score Model](models/clinical/model_ANY_SCORE.json) and
[Complete-Score Model](models/clinical/model_ALL12.json).

### Normalized MVaPRed score

For readability, the reported MVaPRed score uses a fixed monotonic transform
of the original calibrated score $s$:

$$
S=100 \frac{s^{1/4}}{s^{1/4}+(1-s)^{1/4}}
$$

This is equivalent to scaling the log-odds by one quarter. It expands the
display scale near 0 and 1. It is **not a probability or a percentile**.
The transformation is for presentation only: no model is retrained, no LR
is recalculated, and classification, ranking and native scores are unchanged.
The CSV and JSONL retain the full-precision original scores and thresholds
alongside `normalized_score` and `normalized_threshold`. HOLD scores
remain missing. Decisions always use the original calibrated values.

### Research likelihood-ratio evidence

A separate adaptive map uses B out-of-fold scores. Adjacent score intervals
are pooled for support and ordered likelihood-ratio strength.

$$
LR(I)=\frac{P(s\in I\mid LP/P)}{P(s\in I\mid B/LB)}
$$

Evidence strength uses conservative bounds on this interval statistic. The
following ranges combine adjacent bins with the same evidence label.

| Research evidence | Flexible-Score Model (0–100) | Complete-Score Model (0–100) |
|---|---|---|
| Strong benign | < 18.000 | &lt; 18.493036 |
| Moderate benign | &lt; 23.461565 | 18.493036 ≤ S &lt; 24.150770 |
| Supporting benign | 23.461565 ≤ S &lt; 31.828605 | 24.150770 ≤ S &lt; 32.062403 |
| Insufficient evidence | 31.828605 ≤ S &lt; 44.920106 | 32.062403 ≤ S &lt; 48.642337 |
| Supporting pathogenic | 44.920106 ≤ S &lt; 49.758239 | 48.642337 ≤ S &lt; 52.654679 |
| Moderate pathogenic | 49.758239 ≤ S &lt; 60.826759 | 52.654679 ≤ S &lt; 66.661964 |
| Strong pathogenic | ≥ 60.826759 | ≥ 66.661964 |

S denotes the normalized score (0–100). These display boundaries are rounded to six decimals. Intervals
are lower-inclusive and upper-exclusive, except the final interval includes
100. Classification and evidence use the exact original 0–1 boundaries,
support and LR estimates in the [adaptive evidence profile](models/clinical/adaptive_evidence_profile.json).
The highest pooled intervals extend beyond observed B calibrated scores (approximately
0.989798 and 0.989496); such values receive an extrapolation flag. Binary
predictions and evidence strength answer different questions and may disagree.
Below-supporting evidence is unresolved, not a benign clinical interpretation.
These exploratory levels are not validated ACMG/AMP classifications or codes.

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

Different validated MANE transcript consequences of the same genomic allele are retained separately. Population allele frequency is retained for research analyses and is not an input to the frozen twelve-score models. Frequency alone does not define a benign clinical label.

### Clinical, Population and Functional Data Sources

| **Dataset** | **Version / Release** | **Data Type and Purpose** | **Reference** | **Data Source** |
|---|---|---|---|---|
| ClinVar | December 2026 VCV XML; GRCh38 VCF | Clinical variant classifications, review status and supporting submissions | [Landrum et al., 2018](https://doi.org/10.1093/nar/gkx1153) | [NCBI ClinVar FTP](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/) |
| ClinVar historical snapshots | Multiple archived releases, including 2021-11-07 | Temporal evaluation and historical clinical classification evidence | [Landrum et al., 2018](https://doi.org/10.1093/nar/gkx1153) | [NCBI ClinVar archive](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/) |
| gnomAD Exomes | v4.1.1; GRCh38 | Population missense variants, allele frequencies and allele counts | [Karczewski et al., 2020](https://doi.org/10.1038/s41586-020-2308-7); [gnomAD v4 study](https://pubmed.ncbi.nlm.nih.gov/41929314/) | [gnomAD downloads](https://gnomad.broadinstitute.org/downloads) |
| dbSNP | Build 157; GRCh38.p14 | Genomic variant identifiers and allele mappings | [Sherry et al., 2001](https://doi.org/10.1093/nar/29.1.308) | [NCBI dbSNP FTP](https://ftp.ncbi.nlm.nih.gov/snp/) |
| dbNSFP | v5.4a; GRCh38 | Precomputed missense SNVs, functional annotations and PROVEAN scores | [Liu et al., 2020](https://doi.org/10.1186/s13073-020-00803-9) | [dbNSFP releases](https://www.dbnsfp.org/releases/) |
| ClinGen | December 2026 acquisition; release unpinned | Curated clinical interpretation evidence | [Rehm et al., 2015](https://doi.org/10.1056/NEJMsr1406261) | [ClinGen](https://clinicalgenome.org/) |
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

## Region Atlas Annotations

The [Region Atlas release](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/35a9936456e2b6bb3a4cda69b4f3ffaf7f1336e2/region_atlas/20261217)
contains 6,645,934 region intervals across 92,993 exact-bridge protein versions.
Positions and reference amino acids are checked against the full protein
sequence checksum and version. Overlapping annotations include named domains,
InterPro/Pfam and member signature identifiers, motifs, functional sites,
transmembrane and structural regions, and disorder annotations where available.
Spatial containment is not a biological functional relationship. Provisional
annotations remain separate from verified native overlaps; absence of an
overlap is not proof of biological absence.

Detailed annotations are enabled by default in both clinical and legacy
modes. Only the required protein-hash shards are retrieved and cached. While reading a shard, only intervals overlapping queried residue positions are retained. The full protein sequence is used for identity verification, not to report every feature.
The previous Atlas categories and source statuses were reproduced at 161,285
clinical protein positions with zero mismatches. Regional benchmark results
attached to scored clinical contexts describe verified exact categories,
region families, explicitly named features and reportable native domain IDs.
For the Flexible-Score Model, contexts with missing scores receive the partial-score
subset metrics; complete contexts receive its aggregate metrics. These are cohort
statistics, not individual confidence. Native ligand qualifiers are included
only when the separately prepared clinical supplement is installed and an exact
native locator matches; that supplement is not bundled in this repository.
Regional benchmark statistics are not assigned to the legacy model or unscored contexts. The compact TXT/CSV views use the expanded temporal C cohort and omit unsupported strata; full matched evidence and benchmark rows remain in JSONL. Shared protein-position annotations are printed once in TXT. Region annotations do not change any model input,
parameter, score or threshold.

Use `--region-atlas` for a locally extracted Atlas, `--no-regions` to skip
detailed annotations, or `--offline` after the required score and Atlas files
are cached. Offline mode fails explicitly if a required file is unavailable;
`--no-regions` permits score-only offline use with existing score caches.

## Benchmark and Performance Evaluation

The benchmarking framework evaluates discrimination, calibration and performance across group-disjoint clinical candidate datasets and protein regions.

### Benchmark Datasets

Three complementary datasets provide separate environments for model development and performance evaluation.

| Dataset | Purpose | Variants |
|---|---|---:|
| A – Strict Candidate | Exposure-screened, group-disjoint held-out evaluation | 20,020 |
| B – Development | Grouped training, validation, feature selection, and calibration | 35,807 |
| C – Temporal Candidate | Temporally separated, group-disjoint held-out evaluation | 10,016 |

Predictor training and benchmark datasets are examined to minimize data leakage and circularity. Variant identity is evaluated at both genomic and protein levels to prevent overlapping alleles, equivalent amino acid substitutions, and alternative transcript representations from introducing dependencies between datasets. Independence from every component predictor's historical training set is not certified.

### Model Development and Optimization

The model development framework includes:

- Predictor correlation analysis using Pearson, Spearman, and Kendall correlation coefficients.
- Feature ablation to quantify the individual contribution of each component score.
- Learning curve analysis to determine the optimal training dataset size.
- Comparative evaluation of statistical and machine learning models.
- Hyperparameter optimization and probability calibration.
- Evaluation of four clinical label boundaries and separate likelihood-ratio evidence calibration.
- Analysis of misclassified variants and predictor disagreement.

Model selection, parameter optimization, and classification threshold determination are restricted to the development dataset.

### Global Performance

The original B-selected frozen Ridge models were evaluated on group-disjoint candidate
cohorts. Binary evaluation combines B/LB and LP/P. Flexible-Score Model permits missing component
scores; Complete-Score Model requires all twelve.

| Cohort | Mode | Variants | Sensitivity | Specificity | Accuracy | MCC | F1 | AUROC | AUPRC |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | Flexible-Score Model | 20,020 | 0.7903 | 0.9721 | 0.9485 | 0.7700 | 0.7995 | 0.9740 | 0.8662 |
| C | Flexible-Score Model | 10,016 | 0.7886 | 0.9850 | 0.9641 | 0.8051 | 0.8240 | 0.9830 | 0.8847 |
| A | Complete-Score Model | 9,704 | 0.8131 | 0.9791 | 0.9569 | 0.8100 | 0.8344 | 0.9845 | 0.9006 |
| C | Complete-Score Model | 5,721 | 0.7738 | 0.9873 | 0.9622 | 0.8094 | 0.8280 | 0.9857 | 0.8898 |

The expanded retrospective evaluation excludes all original B development groups, without retraining or changing the thresholds:

| Cohort | Mode | Variants | Sensitivity | Specificity | MCC | AUROC | AUPRC |
|---|---|---:|---:|---:|---:|---:|---:|
| Expanded A | Flexible-Score Model | 22,362 | 0.7846 | 0.9720 | 0.7688 | 0.9724 | 0.8669 |
| Expanded C | Flexible-Score Model | 17,819 | 0.7906 | 0.9852 | 0.8066 | 0.9837 | 0.8916 |
| Expanded A | Complete-Score Model | 10,830 | 0.8083 | 0.9779 | 0.8078 | 0.9830 | 0.9019 |
| Expanded C | Complete-Score Model | 9,679 | 0.7998 | 0.9898 | 0.8337 | 0.9897 | 0.9148 |

![Expanded temporal ROC curves](docs/benchmark/figures/roc/C_EXPANDED_B_GROUP_DISJOINT_ROC.svg)

The expanded datasets are secondary evaluations, not newly certified independent test sets.
Original aggregates are in [benchmark metrics](models/clinical/benchmark_metrics.json);
full results, including the score subset, are in the [regional benchmark report](docs/benchmark/README.md).
These are not per-variant confidence estimates. The default client uses these clinical models. The separately selectable legacy model does not inherit these benchmark results.

### Four-Class Evaluation

The B/LB/LP/P four-class experiments did not pass the predefined development
gate (macro F1: 0.429 for Flexible-Score Model and 0.442 for Complete-Score Model). The separation of
individual labels does not support four-class deployment. The final clinical
panel retains binary Ridge prediction and the separate adaptive evidence map.
See [four-class experiments](docs/FINAL_EXPERIMENTS.md) and
[adaptive evidence results](docs/ADAPTIVE_EVIDENCE.md).

### Comparative Benchmark

Primary model selection used nested grouped out-of-fold (OOF) predictions on
B only, with average precision (AP) as the selection criterion.

| Method | B Flexible-Score Model AP | B Complete-Score Model AP |
|---|---:|---:|
| Ridge logistic regression | 0.7997 | 0.8352 |
| Gaussian naive Bayes | 0.6357 | 0.7670 |
| Shrinkage LDA | 0.7710 | 0.8221 |

Ridge was selected in both modes ([Flexible-Score Model selection](docs/benchmark/selection_ANY_SCORE.json),
[Complete-Score Model selection](docs/benchmark/selection_ALL12.json)). Broader model comparisons and four-class
experiments were secondary research; A/C rankings were not used to promote a
different model.

On the same 19,523 B complete-score alleles, pooled OOF single-feature
predictions were evaluated using directions and standardization derived from
training folds.

| Score / model | AUROC | AUPRC |
|---|---:|---:|
| MVaPRed Complete-Score Model (Ridge) | 0.9604 | 0.8352 |
| ESM1b | 0.9301 | 0.7647 |
| PROVEAN | 0.9248 | 0.7019 |
| GPN_Star | 0.9243 | 0.7018 |
| GEMME | 0.9242 | 0.7146 |
| MutationAssessor_r4 | 0.9212 | 0.7008 |
| phyloP447way | 0.8396 | 0.4309 |
| cactus241way | 0.8175 | 0.3881 |
| ThermoMPNN | 0.8065 | 0.5818 |
| phyloP30way | 0.8034 | 0.3765 |
| RaSP | 0.7617 | 0.5382 |
| phastCons30way | 0.7500 | 0.3390 |
| DeMaSk_AASM | 0.6985 | 0.3665 |

These are development OOF comparisons, not independent external validation.
See [single-feature results](docs/benchmark/single_predictors.tsv),
[pooled Ridge OOF results](docs/benchmark/ridge_B_oof.tsv) and
[matched complete-case comparisons](docs/benchmark/matched_complete_comparison.tsv).
No head-to-head superiority claim is made against REVEL, ClinPred, MetaRNN,
BayesDel, AlphaMissense or CADD.

### Region-Specific Performance

Region Atlas supports systematic evaluation of predictive performance across functional, evolutionary, and structural protein environments. Regional analyses use the same prediction model and classification thresholds as global evaluation.

The following strata use the expanded A / Flexible-Score Model cohort. Strata may overlap.

| Exact region | Variants | Sensitivity | Specificity | MCC | AUROC | Support |
|---|---:|---:|---:|---:|---:|---|
| COILED_COIL | 431 | 0.8205 | 0.9923 | 0.8537 | 0.9727 | Reportable |
| DISORDER | 3,796 | 0.7568 | 0.9922 | 0.7841 | 0.9645 | Reportable |
| DOMAIN | 7,724 | 0.8465 | 0.9503 | 0.7828 | 0.9729 | Reportable |
| FAMILY | 12,571 | 0.8179 | 0.9672 | 0.7810 | 0.9751 | Reportable |
| HELIX | 1,620 | 0.8246 | 0.9376 | 0.7746 | 0.9626 | Reportable |
| TRANSMEMBRANE | 732 | 0.8428 | 0.9773 | 0.8441 | 0.9867 | Reportable |

| Named functional region | Variants | Sensitivity | Specificity | MCC | AUROC | Support |
|---|---:|---:|---:|---:|---:|---|
| DNA_BINDING_REGION | 136 | 0.9634 | 0.7963 | 0.7857 | 0.9514 | Reportable |
| RNA_BINDING_REGION | 11 | — | — | — | — | Low Support |
| ATP_BINDING_SITE | 29 | — | — | — | — | Low Support |
| ZINC_FINGER | 315 | 0.9825 | 0.9552 | 0.9264 | 0.9876 | Reportable |
| KINASE_DOMAIN | 677 | 0.8068 | 0.9643 | 0.7568 | 0.9781 | Reportable |
| PHOSPHORYLATION | 60 | — | — | — | — | Low Support |

![Named binding regions and domains](docs/benchmark/figures/regional/named/FSM_A_EXPANDED_B_GROUP_DISJOINT.svg)

Reportable strata require at least 20 variants from each binary class. Empty strata mean no verified samples in this cohort, not biological absence. The [full benchmark tables and plots](docs/benchmark/README.md) include the original and expanded A/C cohorts, all three score-availability strata, region families, exact regions and named binding sites. [Native InterPro and Pfam metrics](models/clinical/native_domain_metrics.tsv) are listed for reportable groups.

Variants may belong to multiple biological regions. Regional membership does not alter the component scores, model parameters, or classification thresholds.

Regional aggregates retain their sample and binary class counts. Sparse or unsupported strata are not interpreted as reliable performance measurements.

## Additional Findings

### Retrospective VUS Reclassification Benchmark

An additional retrospective benchmark was conducted using 67 historical ClinVar snapshots to evaluate MVaPRed on missense variants previously classified as variants of uncertain significance (VUS) and subsequently reclassified as benign, likely benign, likely pathogenic, or pathogenic.

A total of 15,509 reclassified variants were identified, of which 7,441 belonged to connected groups disjoint from the B development dataset. Both frozen models were evaluated without retraining, recalibration, or threshold optimization.

| Metric | Flexible-Score Model | Complete-Score Model |
|---|---:|---:|
| Scored variants | 7,212 | 3,224 |
| Coverage | **96.92%** | 43.33% |
| Accuracy | **86.99%** | 85.48% |
| Sensitivity | 79.28% | **80.12%** |
| Specificity | **92.23%** | 91.32% |
| AUROC | **0.9382** | 0.9355 |
| AUPRC | 0.9048 | **0.9282** |
| MCC | **0.7281** | 0.7162 |

On the matched subset of 3,224 variants scored by both models, FSM and CSM achieved AUROC values of 0.93544 and 0.93551, respectively. These findings demonstrate comparable discrimination on the same variant subset while highlighting the substantially broader coverage of FSM.

![VUS reclassification ROC curves](docs/benchmark/vus_reclassification/figures/B_GROUP_DISJOINT_MATCHED_ROC.svg)

![VUS reclassification precision-recall curves](docs/benchmark/vus_reclassification/figures/B_GROUP_DISJOINT_MATCHED_PR.svg)

This analysis provides supplementary retrospective evidence of model performance on historically uncertain variants. It does not establish prospective clinical validity or complete independence from individual component predictor training datasets.

**Resources:** [Detailed benchmark results](docs/benchmark/vus_reclassification/README.md) · [Datasets and reproducibility materials](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/main/MVaPRed%20-%20Reproducibility)

### Statistical Evaluation

Performance comparisons incorporate confidence intervals, paired evaluations, and appropriate statistical tests. Discrimination and calibration are assessed independently using ROC curves, precision–recall curves, calibration curves, and confusion matrices.

## Limitations

- The default model covers the verified clinical panel, not every possible
  human missense SNV. The separately selected legacy engine has a different
  score release and does not inherit the clinical benchmark metrics.
- Predictor training-set exposure was screened where identifiable; universal
  component-predictor independence is not certified. Expanded A/C analyses
  are retrospective and can overlap earlier evaluation cohorts.
- Clinical label imbalance and weak separation within B/LB and LP/P prevent
  reliable four-class predictions.
- Feature availability can differ by clinical class or protein. Complete-case
  performance does not represent all queries.
- Regional annotations and cohort metrics are not individual clinical
  confidence or causal functional evidence. Sparse strata and unverified
  ligand qualifiers are explicitly distinguished.

## Data Availability and Reproducibility

Pinned clinical score shards and Region Atlas annotations are hosted in the
[MVaPRed data repository](https://huggingface.co/datasets/mfacik/MVaPRED_datasets).
This repository provides the query CLI, frozen parameters, source manifests,
tests and aggregate benchmark results. The historical acquisition, preparation
and benchmarking workflow is maintained separately; this GitHub checkout
alone does not recreate the full raw-to-model experiment.

### Data collections and reproducibility

| Resource | Contents |
|---|---|
| [Benchmark datasets](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/70d1a5d23bfee4a3a55192e533ca7ef843aafcb7/benchmark_datasets/20261217) | Frozen allele identities, labels, group membership, B folds and archived predictions; no native score columns in this bundle |
| [Clinical score panel](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/c896de7a3246db53e9a520ca69a585ab0f4aadcc/clinical_research/20261217) | Compressed score and coverage tables, pinned separately from the legacy index |
| [Region Atlas](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/35a9936456e2b6bb3a4cda69b4f3ffaf7f1336e2/region_atlas/20261217) | Protein-position annotations, source provenance and original regional metrics |
| [Research workflow](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/tree/main/MVaPRed%20-%20Reproducibility) | Portable Python workflow and source manifests; original workspace inputs required |

See the [benchmark data manifest](https://huggingface.co/datasets/mfacik/MVaPRED_datasets/blob/70d1a5d23bfee4a3a55192e533ca7ef843aafcb7/benchmark_datasets/20261217/manifest.json)
for exact file identities and hashes. The root dataset manifest describes the
original index release. The clinical and regional bundles have separate manifests.
A full raw-to-release rerun has not been demonstrated.

See [models/clinical](models/clinical), [clinical data scope](docs/CLINICAL_DATA.md)
and [complete benchmark results](docs/benchmark/README.md) for model and data
fingerprints, coverage and evaluation records. Raw archives, credentials and
patient query data are not included. Upstream datasets retain their providers'
terms; public accessibility does not automatically grant redistribution rights.

## Citation

Use [CITATION.cff](CITATION.cff) to cite the software. Cite the underlying
score and annotation sources as documented in the data repository.

## Software license

Original MVaPRed source code is available under the [MIT License](LICENSE).
Third-party data, score resources, reference sequences, annotations and any
third-party code retain their own applicable terms; the software license does
not grant rights over those materials.
