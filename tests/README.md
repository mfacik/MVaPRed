# Tests

All tests use Python's built-in `unittest` module and run offline on small synthetic data, so no Hugging Face token or real score files are needed.

Run every test from the repository root:

```bash
python -m unittest discover -s tests -v
```

Run a single file:

```bash
python -m unittest tests.test_ridge_model -v
```

## What each file checks

Clinical panel (default model):

| File | Part of the tool | What it checks |
|---|---|---|
| `test_clinical_release.py` | `src/variant_scorer/clinical_model.py`, `clinical_panel.py`, `clinical_remote.py`, `evidence.py`, `model_names.py` | The frozen Flexible-Score and Complete-Score formulas, panel queries and missing scores, evidence boundaries and the model guard, the high tail of the adaptive evidence map, `--benchmark-info`, offline CLI replay against a default remote run, model-name aliases, and rejection of a corrupted data file. |
| `test_score_scale.py` | `src/variant_scorer/score_scale.py`, `adaptive_evidence.py` | The 0–1 to 0–100 transform at its endpoints, preservation of score order, agreement between the original thresholds and the evidence bands, and the missing-value case. |
| `test_region_integration.py` | `src/variant_scorer/region_integration.py`, `region_annotations.py`, `region_remote.py` | Residue-level region retrieval for the clinical CLI and offline, the legacy path and unscored alleles, annotations reported without clinical metrics, and the no-cache / `--no-regions` cases. |
| `test_regional_benchmark.py` | `src/variant_scorer/regional_benchmarks.py` | Frozen regional metrics and expanded cohort counts, verified ligand and overlapping region groups, refusal to attach benchmark rows to a provisional annotation, and empty named groups not being reported as performance. |
| `test_compact_report.py` | `src/variant_scorer/report_regions.py`, `reporting.py` | Compact report formatting when a position has many candidates or is shared, and when ligands and interval endpoints differ. |
| `test_reporting.py` | `src/variant_scorer/reporting.py` | The output files (`summary.txt`, `results.csv`, `results.jsonl`), missing scores, and that a failed run leaves no completed report. |

Original broad-coverage model (`--legacy`) and shared transport:

| File | Part of the tool | What it checks |
|---|---|---|
| `test_ridge_model.py` | `src/variant_scorer/ridge_model_v1.py` | The legacy model formulas: median imputation with missing indicators, the Ridge logistic score, beta calibration, the legacy 0.365 threshold on the calibrated score, the HOLD state when all 12 scores are missing, and rejection of invalid input. The NumPy result is compared with a step-by-step re-implementation of the formulas. The clinical models use their own thresholds (see `models/clinical/`). |
| `test_stage43c_v1.py` | `src/variant_scorer/mvapred_cli_v1.py` | Variant parsing, VCF reading, the interval search over MANE coding segments, the REF-mismatch HOLD, minus-strand handling and a full synthetic query. |
| `test_stage43d_v1.py` | `src/variant_scorer/network_v1.py` | rsID resolution (multi-allelic, merged, wrong ID, old assembly), safe paths, HTTPS redirects, download hashing and the cache. |
| `test_stage43f_v1.py` | `src/variant_scorer/rasp_portable_v1.py`, `rasp_lookup_v1.py` | RaSP lookup: exact replay of the original values, corrupted archives and bad sequences. |
| `test_client.py` | `src/variant_scorer/client.py` | The portable client: download then offline use, bad hashes, a corrupted cache, the 1 GiB download budget, Windows-safe paths and the pinned model hash. |

Supplementary script:

| File | Part of the tool | What it checks |
|---|---|---|
| `check_replay.py` | whole pipeline | Not a unit test. After a real run, compares the online and offline outputs: `python tests/check_replay.py online.jsonl offline.jsonl` |

Expected result: `Ran 71 tests ... OK`.
