# Original broad-coverage model: implementation and provenance

This document records the original broad-coverage engine exposed through `--legacy`. Historical verification statements here do not describe the default clinical panel. See the [current README](../README.md) and [clinical data scope](CLINICAL_DATA.md).

## Frozen inputs

- Base data revision: `be1c3c8be45e92708363769fb78b046abf0dfca9`
- Base manifest SHA-256: `509dd7c1657516b8bf0d6196611884163c54e7f7d26f770bb322abfba8a92f71`
- PROVEAN/RaSP extension revision: `686adb20e29ead97a6e34167cebcff88b0d30bbd`
- Extension directory: `extensions/v0.1.2-dev/`
- Extension manifest SHA-256: `ed4c4cf932a9f0ac8114fdaa1828397e5e589c01c6d6ffa3d306772229c940e7`
- Frozen model SHA-256: `94bbac0976beabeb95adee75c8cda314ec91ba9c0a382a7a8bdd76a5d3fb979e`

The portable client retains the original numerical model, reference mapping functions and score lookup routines. The source paths inside the original stage configurations are logical keys for the verified remote files; users do not need a TRUBA scratch tree. `client.py` provides the new on-demand transport and cache; `mvapred_cli_v1.py` retains the original computation engine. Stage43F's original native decimal RaSP handling and source conflict decisions are preserved by `rasp_portable_v1.py` and `rasp_lookup_v1.py`.

## Algorithm and dependency summary

- Sorting, binary search and prefix-maximum interval endpoints: locating overlapping coding segments (`Intervals.find`).
- NumPy binary search: genome coordinate and PROVEAN protein lookups (`Engine.genomic`, `Engine.provean`).
- Dictionaries and sets: source hash mapping, protein index, native score conflict checks, RefSNP allele deduplication.
- 2D score arrays: per-residue amino-acid score lookup and DeMaSk matrix.
- Decimal arithmetic: retain original RaSP score strings for conflict detection before numeric inference.
- Matrix multiplication, missingness masks, logistic sigmoid and beta calibration: `ridge_model_v1.py`.
- Standard-library HTTPS, SHA-256, gzip/ZIP and JSON: immutable source download, parsing and integrity checks.

Runtime third-party imports: NumPy and SciPy. The previously pinned TRUBA environment was Python 3.10.17, NumPy 1.26.4, SciPy 1.13.1; those numerical package versions are specified in requirements.txt. The local package tests in this build were performed with Python 3.13.5, NumPy 2.3.5 and SciPy 1.17.0, not the pinned environment. No new external Python library is needed. Historical acquisition/benchmark code and its optional dependencies are not part of this runtime-only distribution.

## Verification status

Earlier TRUBA jobs verified the original frozen model, the local CLI, base hybrid data access and the portable extension. The recorded extension push verified remote manifest and LFS metadata, not a full binary re-download. The standalone transport is covered by synthetic network fixtures and has also been exercised against the live dataset: the pinned revisions above resolve anonymously, and the `rs334` smoke test (one online run, then the same query with `--offline`) reproduces identical component scores and model scores. This is software parity, not independent clinical validation.

Use research scores only for educational and research purposes; no diagnosis, treatment or clinical decision should rely on them. Independent evaluation remains incomplete. Upstream score derivatives are distributed through the checksum-pinned Hugging Face dataset rather than this source package, and remain subject to their original licensing conditions.

## Native Windows compatibility update

Unix-only resource/accounting imports are confined to TRUBA-only functions. Manifest keys retain POSIX separators; unsafe rooted/drive-relative/traversal paths and reparse points are rejected. Source dependency hashes were regenerated for the compatibility changes only; data revisions, model bytes and inference mathematics are unchanged. Linux fixture tests were rerun; native Windows and live authenticated access still require a smoke test.
