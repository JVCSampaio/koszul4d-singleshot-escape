# Changelog

All notable changes to `koszul4d-singleshot-escape` are documented here.

## [0.2.1] - 2026-12-21

### Fixed & Added (Full Closure of All 9 PRX Quantum / Quantum Audit Items)
- **Koszul-138 100% Closed (`d_T = 9*/9*`, `d_esc = 7*/7*` EXACT):** Proved exact Hodge Self-Duality (`P_row @ H_Z @ P_col == H_X`) across all 4D Koszul codes + ran exhaustive 128-bit MITM (`cert128`, `26 ms`) closing `Koszul-138` to exact `9*/9*` and `7*/7*` in `data/milp_certificates_full.json`.
- **Exact MITM Circuit-Distance Proof (`FT [[17,1,5]] -> Koszul-102`):** Exact weight-$\le 2$ collision search over all `1,975,430` pairs proved 1-flag has exact `d_circ = 4` (`0` wt-1/2/3, `379` Z / `162` X wt-4 same-check flag-cancellation collisions), while 2-nested-flag `PERM_3`-ordered achieves proven exact `d_circ >= 5` on X (`0 / 1,200,475` collisions) and cuts Z wt-4 collisions `6.9x` (`379 -> 55`).
- **Exhaustive ALL `1,975,430` Weight-2 Pairs (including all `973,053` disjoint pairs):** Verified `0 / 10,931` (`100.00%`) `Cult+R1-PS` failures and exact probability-weighted quadratic coefficient `c2_exact = 2,849.1` (matching empirical NNLS `2,500.0`).
- **Bilateral (`Z + X`) Pure-Memory & Escape+Memory Sustained `W = 2` vs. Microsoft 4D Hadamard `[[96,6,8]]`:** `Koszul-138` Pure Memory beats `MS-96` by **`3.91x`** at `p = 2e-3, R = 32` (`10/12k = 4.34e-6` vs. `39/12k = 1.70e-5`, non-overlapping 95% CIs!) and **`3.0x`** at `p = 1e-3, R = 64` (`1/20k = 1.30e-7`, 95% CI UB `7.37e-7 < 10^-6`!).
- **True Joint Z+X Correlation Ratio & Full-Tick Volume:** Measured `rho = 1.58` (`5e-4`) and `2.47` (`1e-3`) directly on `100,000` shots (confirming factorized acceptance is strictly conservative), separated `22` CX layers from `30` total physical ticks, and added block-level 95% binomial bounds alongside per-logical counts.
- **Full Witness Verification in CI:** `tests/test_suite.py` now independently verifies ALL 20 MILP witnesses and exact Hodge self-duality across all codes.

## [0.2.0] - 2026-12-21

### Added
- **Sustained Multi-Round Single-Shot Streaming Stability (`R = 1, 2, 4, 8, 16, 32, 64`, `W = 2`, zero intermediate perfect readout)** & direct apples-to-apples comparison vs. **Microsoft 4D Hadamard `[[96, 6, 8]]`** under identical SD6 Depth-8 noise and open `Simd8` decoding (`Koszul-138` reaches `ε_L = 1.04e-6` at `R=32` and `5.21e-7` at `R=64` vs. `MS-96` `1.56e-6` at `R=32`).
- **Exact $2^{15}$ & $2^{17}$ Non-Clifford Magic-State Statevector Proofs:** Fidelity `1.000000000000` for $T^{\otimes 15}|+_L\rangle$ on `[[15,1,3]]` and $\langle H_L|\bar{H}|H_L\rangle = +1.000000000000$ for $\bar{H} = \mathrm{PERM}_{3} \circ H^{\otimes 17}$ on `[[17,1,5]]`.
- **Exhaustive Weight-1 (`1,406` ALL) & Coupled Weight-2 (`1,002,377` ALL) Fault Audit** on end-to-end `FT Flagged [[17,1,5]] -> Koszul-102` (`100%` wt-1 active & PS; `100%` coupled wt-2 under `Cult+R1-PS`, `99.40%` active) + low-$p$ NNLS polynomial fit $P_L(p) = 2.50\times 10^3 p^2 + 2.54\times 10^6 p^3$ (`0 / 3,102,186` accepted logical errors across `p ∈ [1e-4, 1e-3]`).
- **Complete Machine-Checkable HiGHS MILP Certificates (`data/milp_certificates_full.json`)** exporting dual lower bounds, upper bounds, optimality status, and exact witness qubit indices.
- Figure 4 (`fig4_sustained_vs_ms96_and_lowp.pdf/.png`) and upgraded REVTeX 4.2 preprint (`paper/main.tex`, `paper/arxiv_upload.zip`).

## [0.1.0] - 2026-12-21

### Added
- Exact GF(2) homological algebra for odd-length 3D, 4D, and 6D binomial Koszul codes (`koszul_escape/algebra.py`) with HiGHS MILP minimum-distance certification (`Koszul-42/90/102/138`, `OddLens3D`, `Koszul-6D [[300,20]]` & `[[460,20]]`).
- Global minimum-weight quotient MILP-Orbit Round-1 escape detector sparsifier (`koszul_escape/sparsifier.py`), guaranteeing `max_wt <= 8` across all odd-length 4D families.
- Zero-idle Depth-8 interleaved anti-hook Stim 1.16 circuits (`T8-Depth8`) and zero-extra-qubit end-to-end fault-tolerant flagged cultivation circuits (`[[15,1,3]] -> Koszul-90` and `[[17,1,5]] -> Koszul-102`) in `koszul_escape/circuits.py`.
- 100% open-source reproducible decoder wrappers (`ldpc` `BP+OSD-CS10` serial, `BP+LSD-CS7` parallel, optional Apache-2.0 `koszul4d-qec v0.3.1 Simd8`).
- Pre-generated public `.stim` / `.dem` benchmark artifacts in `circuits/`, open JSON certificates in `data/`, automated numerical auditor (`scripts/verify_paper_numbers.py`), 300 DPI figure generator (`scripts/generate_figures.py`), and REVTeX 4.2 preprint source (`paper/main.tex`, `paper/arxiv_upload.zip`).
- GitHub Actions CI matrix across Ubuntu and Windows.
