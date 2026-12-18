# Benchmark evidence

Original aggregate outputs from the TRUBA VariantScorer workflow, collected on 2026-12-18. Files are preserved byte-for-byte; SOURCE_MANIFEST.json identifies the original paths and SHA-256 digests.

- `candidate_model_comparison/`: exploratory four-class candidate comparison (run 20261217T141155186311Z), source of Figure 2. Not the final binary benchmark.
- `primary_benchmark/`: primary evaluation (run 20261217T100115407348Z). ANY_SCORE = Flexible, ALL12 = Complete. B pooled OOF is internal development evaluation; A/C are screened holdouts, not universally certified independent of component predictor training.
- `dataset_construction/`: historical data-flow and clinical panel audit. The panel is a candidate-stage audit, not a final model-ready score coverage certificate. MANE context and score availability are distinct.

These files document the reported experiments; they do not replace the deployed model or calibration assets. No variant-level predictions or raw predictor datasets are included.
