# MVaPRed

**Missense Variant Pathogenicity Predictor**

MVaPRed is a research and educational command-line tool for human missense single-nucleotide variants. It integrates 12 complementary score features with a frozen Ridge logistic regression model and beta calibration. It is not a clinically validated diagnostic tool.

## Scope

- GRCh38, nuclear chromosomes 1–22, X and Y; 1-based genomic coordinates.
- Validated MANE Select and MANE Plus Clinical coding contexts (MANE v1.5).
- Genomic SNV, dbSNP rsID (all supported GRCh38 alleles), and VCF / compressed VCF input.
- Separate transcript/protein results, native component scores, HOLD/missing states, model score and provenance.
- On-demand, checksum-verified data retrieval with a local cache; no model training at query time.

## Installation

Python 3.10 or 3.11 is recommended. This compatibility update targets native Windows as well as Linux and macOS; native Windows scoring was demonstrated for rs334 and rs63750264; the latest report-format update has not yet been tested on Windows. The only third-party runtime dependencies are NumPy and SciPy. Use a virtual environment on your own computer (not a TRUBA login node):

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

For native Windows with Conda (Command Prompt / VS Code terminal):

```bat
conda create -n mvapred310 python=3.10 pip -y
conda activate mvapred310
python -m pip install --only-binary=:all: -r requirements.txt
python -m unittest discover -s tests -v
```

Do not convert pinned files to CRLF; `.gitattributes` preserves LF for hash-checked sources and configuration files.

## Quick start

The [data repository](https://huggingface.co/datasets/mfacik/MVaPRED_datasets) is private. Authorized users need an HF read token. Use `--prompt-token` to enter it securely for a run, or supply `HF_TOKEN` through your environment. Do not put tokens in Git or in command-line arguments.

```bash
python mvapred.py --assembly GRCh38 --prompt-token --rsid rs334
python mvapred.py --assembly GRCh38 --prompt-token --variant chr11:5227002:T:A
python mvapred.py --assembly GRCh38 --prompt-token --vcf variants.vcf
```

For repeated queries after the required data and rsID resolution are cached:

```bash
python mvapred.py --assembly GRCh38 --offline --rsid rs334
```

Each successful run creates a unique folder under `results/` with `summary.txt` (readable report), `results.csv` (UTF-8 BOM, semicolon-separated, one row per context or held/unsupported allele), and `results.jsonl` (full provenance and original numeric values). CSV and TXT display numeric component scores or Missing for absent missense scores; technical score status codes and full provenance remain in JSONL. The console prints a concise summary and paths. Use `--output-dir results/online` to choose the parent folder, or `--format jsonl` for the original machine-readable standard output. Download messages go to standard error. A failed run does not publish a completed report folder. The default results directory is Git-ignored; never commit private query data. `--offline` fails explicitly if a required cached file is absent. Missing biological scores are distinct from unavailable or corrupted files.

Initial queries download reference tables, protein indices and the relevant score shards; this is not a remote compute API and is not download-free. The client limits new manifest/score downloads to 1 GiB per invocation and reuses completed cache files on later invocations. Up to 1,000 supported alleles per invocation; split larger inputs. VCF input is assumed GRCh38 as explicitly declared by the command. No raw score data, token or patient VCF belongs in this source repository.

## Features

| Category | Score sources |
|---|---|
| Protein | ESM1b, GEMME, MutationAssessor r4, PROVEAN (dbNSFP 5.4a), DeMaSk AASM |
| Structure | ThermoMPNN, RaSP |
| Genomic | GPN-Star V |
| Conservation | phyloP30way, phastCons30way, phyloP447way, cactus241way |

Missing scores are handled using training medians and missingness indicators; all-missing inputs are held. The model's output is a research score, not a clinical classification or a calibrated population risk. No claim of a fully independent clinical validation is made.

## Reproducibility and data rights

The frozen model and source-version pins are included; the two dataset commits are fixed in `src/variant_scorer/client.py`. See [implementation notes](docs/IMPLEMENTATION.md). This package contains the runtime and software tests, not the full historical data-acquisition/training pipeline or raw benchmark datasets. The upstream score datasets retain their original licenses and access conditions. Access is limited to users with the appropriate permissions. Do not make the score repository public or redistribute its contents without establishing the applicable rights.

TRUBA users should keep using the existing staged prefetch/SLURM workflow. The standalone client deliberately refuses execution on recognized ARF nodes and SLURM allocations.
