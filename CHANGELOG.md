# Changelog

All notable changes to `koszul4d-singleshot-escape` are documented here.

## [0.1.0] - 2026-12-21

### Added
- Exact GF(2) homological algebra for odd-length 3D, 4D, and 6D binomial Koszul codes (`koszul_escape/algebra.py`) with HiGHS MILP minimum-distance certification (`Koszul-42/90/102/138`, `OddLens3D`, `Koszul-6D [[300,20]]` & `[[460,20]]`).
- Global minimum-weight quotient MILP-Orbit Round-1 escape detector sparsifier (`koszul_escape/sparsifier.py`), guaranteeing `max_wt <= 8` across all odd-length 4D families.
- Zero-idle Depth-8 interleaved anti-hook Stim 1.16 circuits (`T8-Depth8`) and zero-extra-qubit end-to-end fault-tolerant flagged cultivation circuits (`[[15,1,3]] -> Koszul-90` and `[[17,1,5]] -> Koszul-102`) in `koszul_escape/circuits.py`.
- 100% open-source reproducible decoder wrappers (`ldpc` `BP+OSD-CS10` serial, `BP+LSD-CS7` parallel, optional Apache-2.0 `koszul4d-qec v0.3.1 Simd8`).
- Pre-generated public `.stim` / `.dem` benchmark artifacts in `circuits/`, open JSON certificates in `data/`, automated numerical auditor (`scripts/verify_paper_numbers.py`), 300 DPI figure generator (`scripts/generate_figures.py`), and REVTeX 4.2 preprint source (`paper/main.tex`, `paper/arxiv_upload.zip`).
- GitHub Actions CI matrix across Ubuntu and Windows.
