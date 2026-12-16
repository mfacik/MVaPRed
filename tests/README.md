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

| File | Part of the tool | What it checks |
|---|---|---|
| `test_ridge_model.py` | `src/variant_scorer/ridge_model_v1.py` | The model formulas: median imputation with missing indicators, the Ridge logistic score, beta calibration, the 0.365 threshold, the HOLD state when all 12 scores are missing, and rejection of invalid input. The NumPy result is compared with a step-by-step re-implementation of the formulas. |
| `test_stage43c_v1.py` | `src/variant_scorer/mvapred_cli_v1.py` | Variant parsing, VCF reading, the interval search over MANE coding segments, the REF-mismatch HOLD, minus-strand handling and a full synthetic query. |
| `test_stage43d_v1.py` | `src/variant_scorer/network_v1.py` | rsID resolution (multi-allelic, merged, wrong ID, old assembly), safe paths, HTTPS redirects, download hashing and the cache. |
| `test_stage43f_v1.py` | `src/variant_scorer/rasp_portable_v1.py`, `rasp_lookup_v1.py` | RaSP lookup: exact replay of the original values, corrupted archives and bad sequences. |
| `test_client.py` | `src/variant_scorer/client.py` | The portable client: download then offline use, bad hashes, a corrupted cache, the 1 GiB download budget, Windows-safe paths and the pinned model hash. |
| `test_reporting.py` | `src/variant_scorer/reporting.py` | The output files (`summary.txt`, `results.csv`, `results.jsonl`), missing scores, and that a failed run leaves no completed report. |
| `check_replay.py` | whole pipeline | Not a unit test. After a real run, compares the online and offline outputs: `python tests/check_replay.py online.jsonl offline.jsonl` |

Expected result: `Ran 48 tests ... OK`.
