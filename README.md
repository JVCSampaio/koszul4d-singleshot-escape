# `koszul4d-singleshot-escape`

[![CI Verification](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml/badge.svg)](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**Single-Shot In-Place Escape and Homological Dimensional Jumping in Odd-Length 3D, 4D, and 6D Binomial Koszul qLDPC Codes**

This repository provides the complete, 100% open-source, reproducible codebase, exact HiGHS MILP + 128-bit MITM distance certificates, pre-generated Stim 1.16 circuit and Detector Error Model (`.stim` / `.dem`) benchmarks, and REVTeX 4.2 preprint source (`v0.2.1`) for:

> **João Vitor Sampaio**, *"Single-Shot In-Place Escape and Homological Dimensional Jumping in Odd-Length Binomial Koszul qLDPC Codes"* (December 2026).

---

## Key Contributions (100% Open & Assert-Verified)

1. **Odd-Length CRT Single-Shot In-Place Escape Theorem (4D Koszul) + Exact Hodge Self-Duality:**
   For any odd cyclic length $L$, $x^L - 1 = (1+x)\prod_i f_i(x)$ is square-free over $\mathbb{F}_2$, splitting $\mathbb{F}_2[\mathbb{Z}_L] \cong \mathbb{F}_2\mathbf{1}_L \oplus I_{\mathrm{aug}}$. Replicating any cyclic CSS root code $C = [[L, 1, d_X/d_Z]]$ across the 6 sectors of a 4D binomial Koszul code ($n = 6L$, $k = 6$, weight-6 checks, bilateral weight-8 metachecks $M_X, M_Z$) gives zero-padding in-place escape with $n_{\mathcal{I}_X} = 3 r_X^C$, $n_{\mathcal{I}_Z} = 3 r_Z^C$, exact logical preservation ($\bar{X}_s = \bar{Z}_s = \mathbf{1}_L$), exact **Hodge Self-Duality** ($P_{\mathrm{row}} H_Z P_{\mathrm{col}} = H_X$), and exact minimum distances certified via HiGHS MILP + 128-bit MITM (`cert128`):
   - **`Koszul-42` (`[[42, 6, 4*]]`, $\mathbb{Z}_7$):** root `6× Steane [[7,1,3]]`, exact $d_{\mathrm{esc}} = 3^*/3^*$, $d_T = 4^*/4^*$.
   - **`Koszul-90` (`[[90, 6, 6*]]`, $\mathbb{Z}_{15}$, `c4 = 0/0`):** root `6× Tetrahedral [[15,1,dX=7/dZ=3]]` (transversal $T^\dagger$), exact $d_{\mathrm{esc}} = 6^*/3^*$, $d_T = 6^*/6^*$.
   - **`Koszul-102` (`[[102, 6, 7*]]`, $\mathbb{Z}_{17}$, `c4 = 0/0`):** root `6× Cyclic QR [[17,1,5]]` (exact fold-transversal Hadamard $\bar{H} = \mathrm{PERM}_{x\mapsto 3x} \circ H^{\otimes 17}$), exact $d_{\mathrm{esc}} = 5^*/5^*$, $d_T = 7^*/7^*$.
   - **`Koszul-138` (`[[138, 6, 9*]]`, $\mathbb{Z}_{23}$, `c4 = 0/0`):** root `6× Golay [[23,1,7]]`, exact **$d_{\mathrm{esc}} = 7^*/7^*$** (`cert128` MITM, `26 ms`), exact **$d_T = 9^*/9^*$** (HiGHS MILP + Hodge self-duality).
2. **MILP-Orbit Round-1 Detector Sparsification + Zero-Idle Depth-8 Interleaved Schedule (`T8-Depth8`):**
   - Optimizing the Round-1 escape detector basis $D^{(1)} = \{u : u H_T \in \operatorname{row}(H_S)\}$ via cyclic-orbit HiGHS MILP eliminates weight-$L$ global RREF hubs (`max weight 17–21 → 7–8`, `-34%` to `-41%` DEM `nnz`), cutting `BP+OSD-CS10` error by `4.0×` at $p = 2\times 10^{-3}$.
   - Replacing sequential Depth-12 extraction with our verified **Depth-8 Zero-Idle Interleaved Anti-Hook Schedule (`T8-Depth8`, 0 idle data ticks, 100% gate utilization)** reduces external `ldpc BP+OSD-CS10 (ms-serial)` error by **`39.9×`** (`Koszul-102`) to **`103.4×`** (`Koszul-138`) at $p = 2\times 10^{-3}$ in **one single round ($R = 1$)**!
3. **Zero-Extra-Qubit End-to-End Fault-Tolerant Flagged Cultivation $\to$ $R=1$ Escape (with Exact MITM `d_circ` Audit):**
   - Reusing the idle opposite-sector ancillas of the 4D block as Chao–Reichardt flags achieves full end-to-end fault tolerance with **0 extra physical qubits**:
     - **`FT Flagged [[15,1,3]] → Koszul-90` (`210q`):** eliminates all weight-2 Z-hooks (`d_circ = 3`), drops `Cult+R1-PS` error to **`3.09 × 10⁻⁵` / $|T^\dagger\rangle$** (`1 / 32,322`, `13.5%` acc) at $p = 10^{-3}$ and **`1.14 × 10⁻⁵`** (`1 / 87,774`, `36.6%` acc) at $p = 5\times 10^{-4}$ under **both** `ldpc BP+OSD-CS10` and open Apache-2.0 `Simd8`.
     - **`FT Flagged [[17,1,5]] → Koszul-102` (`238q`, `22` CX layers / `30` total physical ticks):** exact MITM collision search over all `1,975,430` DEM fault pairs proves **exact `d_circ = 4`** for the compact 1-flag circuit (`379` Z and `162` X wt-4 two-fault same-check flag-cancellation collisions, `0` collisions of weight `1–3`), while a zero-extra-qubit 2-nested-flag `PERM_3`-ordered variant (`34/36` CX ticks) achieves **exact `d_circ ≥ 5` on X** (`0 / 1,200,475` collisions) and cuts Z wt-4 collisions **`6.9×`** (`379 → 55`). Under `Cult+R1-PS`, the 1-flag circuit records **`0 / 32,475` independent blocks** (`0 / 194,850` logicals; 95% UB `9.23e-5` blk / `1.54e-5` log) at $p = 5\times 10^{-4}$ and **`0 / 10,427` blocks** (`0 / 62,562` logicals) at $p = 10^{-3}$ under **both** open decoders, and **`0 / 517,031` blocks** (`0 / 3,102,186` logicals) across $p \in [10^{-4}, 10^{-3}]$.
4. **Two General Homological Dimensional-Jumping Theorems (`3D → 4D` & `2×4D → 6D`):**
   - **Zero-Divisor Koszul Cone Rescue (`3D → 4D`):** Exhaustive testing of all 720 sector permutations of naive `2× OddLens3D → Koszul-90` confirms $d_{\mathrm{esc}} = 1^*$. Under the canonical Koszul Cone split $C_2^{(4D)} = C_2^{(3D)}[0,1,3] \oplus C_1^{(3D)}[2,4,5]$, choosing a controlled zero-divisor cone shift $\gcd(s_3, L) = g > 1$ (e.g., $L = 15, s_3 = 5$) creates $2(g-1) = 8$ extra shared stabilizers, preserving 6/6 logicals and rescuing the in-place jump distance to **$d_{\mathrm{jump}} = 4^*/3^*$ exact** (`1×` physical qubits).
   - **6D Cohomological Polarization Law (`2×4D → 6D`):** Embedding two disjoint 4D blocks on slices `(i,j,5)` and `(i,j,4)` of `c4 = 0/0` `Koszul-6D [[300,20]]` / `[[460,20]]` and initializing the 8 complement sectors in the matched product state `[C_3^(4D) = |+⟩, C_1^(4D) = |0⟩]` preserves **12/12 logicals** with **`2.33×`** more shared checks (`n_IX = n_IZ = 154` on `[[460,20]]`), proven exact **`d_switch = 6*/6*`** on `[[300,20]]`, and upper bound `≤ 9/12` on `[[460,20]]` — whereas the inverted polarization `[|0⟩, |+⟩]` collapses immediately to **`3*/3*` exact**.

---

## 100% Open Reproducible Benchmark Summary (`SD6`, `R = 1`, `T8-Depth8`)

All primary paper results are anchored exclusively in open-source decoders: external **`ldpc 2.4.1`** (`BP+OSD-CS10 ms-serial, iter=100` and `BP+LSD-CS7 ms-parallel, iter=50`) and the public Apache-2.0 **`koszul4d-qec v0.3.1` `Simd8RelayDecimDecoder`** (`0.00%` OSD).

| Code (`n, k, d_T`) | SD6 $p$ | Shots (`PubSimd8` / `OSD10`) | `PubSimd8` (`0%` OSD) $P_L$ (blk) | `ldpc BP+OSD-CS10` (ser) $P_L$ (blk) | `ldpc BP+LSD-CS7` (par) $P_L$ (blk) |
|---|---:|---:|---:|---:|---:|
| `Koszul-90 [[90,6,6*]]` | `1.0e-3` | `100k / 20k` | `2.74 × 10⁻³` | `1.20 × 10⁻²` | `9.30 × 10⁻³` |
| `Koszul-102 [[102,6,7*]]` | `5.0e-4` | `100k / 10k` | **`5.00 × 10⁻⁵`** | `4.00 × 10⁻⁴` | `7.00 × 10⁻⁴` |
| `Koszul-102 [[102,6,7*]]` | `1.0e-3` | `100k / 20k` | **`2.60 × 10⁻⁴`** | `1.25 × 10⁻³` | `4.20 × 10⁻³` |
| `Koszul-138 [[138,6,9*]]` | `5.0e-4` | `100k / 10k` | **`6.00 × 10⁻⁵`** | `1.00 × 10⁻⁴` | `1.50 × 10⁻³` |
| `Koszul-138 [[138,6,9*]]` | `1.0e-3` | `200k / 20k` | **`1.75 × 10⁻⁴`** | **`7.50 × 10⁻⁴`** | `5.45 × 10⁻³` |
| `Koszul-138 [[138,6,9*]]` | `1.0e-3` (`p_in=p`) | `100k / 10k` | **`3.50 × 10⁻⁴`** | `1.30 × 10⁻³` | `1.01 × 10⁻²` |

### Bilateral (`Z + X`) Sustained Streaming `W = 2` (Zero Intermediate Perfect Readout): Pure-Memory & Escape+Memory vs. Microsoft 4D Hadamard `[[96, 6, 8]]` (`v0.2.1`)

Evaluated under **identical** SD6 Depth-8 zero-idle noise, **identical** streaming sliding-window $W = 2$ (stride $1$, residual syndrome carried forward, zero intermediate ideal measurements), and **identical** open Apache-2.0 `Simd8` (`0%` OSD), summing both Z- and X-memory runs with exact **95% Wilson confidence intervals**. Note: `Koszul-138` uses `1.44×` the physical qubits of `MS-96` (`138` vs. `96` data qubits; `322` vs. `224` total qubits) while unlocking zero-padding CRT in-place escape and 6D cohomological bridging.

| SD6 $p$ | $R$ (`Z+X` Shots) | `MS-96` (Pure Mem) fails · $\varepsilon_L$ `[95% CI]` | `Koszul-138` (Pure Mem) fails · $\varepsilon_L$ `[95% CI]` | `Koszul-138` (Esc + Mem) fails · $\varepsilon_L$ `[95% CI]` | `Koszul-102` (Esc + Mem) fails · $\varepsilon_L$ |
|---:|---:|---:|---:|---:|---:|
| `1.0e-3` | `16` (`30k`) | `0` · `0.00` `[0, 1.33e-6]` | `1` · `3.47e-7` `[6.13e-8, 1.97e-6]` | `9` · `3.13e-6` `[1.64e-6, 5.94e-6]` | `24` · `8.34e-6` |
| `1.0e-3` | `32` (`40k`) | `4` · `5.21e-7` `[2.03e-7, 1.34e-6]` | **`2` · `2.60e-7` `[7.14e-8, 9.50e-7]`** | `8` · `1.04e-6` `[5.28e-7, 2.06e-6]` | `34` · `4.43e-6` |
| `1.0e-3` | `64` (`20k`) | `3` · `3.91e-7` `[1.33e-7, 1.15e-6]` | **`1` · `1.30e-7` `[2.30e-8, 7.38e-7]`** | `9` · `1.17e-6` `[6.17e-7, 2.23e-6]` | `26` · `3.39e-6` |
| `2.0e-3` | `4` (`16k`) | `6` · `1.56e-5` `[7.16e-6, 3.41e-5]` | **`0` · `0.00` `[0, 1.00e-5]`** | `48` · `1.25e-4` `[9.44e-5, 1.66e-4]` | `58` · `1.51e-4` |
| `2.0e-3` | `16` (`12k`) | `19` · `1.65e-5` `[1.06e-5, 2.58e-5]` | **`9` · `7.82e-6` `[4.11e-6, 1.49e-5]`** | `52` · `4.52e-5` `[3.45e-5, 5.93e-5]` | `74` · `6.44e-5` |
| `2.0e-3` | `32` (`12k`) | `39` · `1.70e-5` `[1.24e-5, 2.32e-5]` | **`10` · `4.34e-6` `[2.36e-6, 7.99e-6]`** | `55` · `2.39e-5` `[1.84e-5, 3.11e-5]` | `144` · `6.29e-5` |

- **Apples-to-Apples Pure-Memory Result:** At $p = 2\times 10^{-3}, R = 32$, `Koszul-138-PureMem` reduces logical error rate by **`3.91×`** relative to `MS-96-PureMem` with **non-overlapping 95% CIs** (`10/12k` vs. `39/12k`, two-sided Fisher exact $p = 3.8\times 10^{-5}$). At $p = 10^{-3}, R = 64$ (`7.68M` qubit-rounds), `Koszul-138-PureMem` achieves `1.30e-7` with 95% CI UB `7.38e-7 < 10⁻⁶` (`3.0×` lower than `MS-96-PureMem`).
- **Operational Scope:** These results demonstrate **operational sustained streaming stability** up to $R = 64$ under $W = 2$ windowing in both Z and X bases, distinct from a formal asymptotic proof of single-shot confinement as $R \to \infty$.

### Exact Non-Clifford Statevectors, Exhaustive ALL 1.98M Wt-2 Pairs, Joint Correlation & Verified MILP Certificates (`v0.2.1`)

- **Exact Root-Block Statevectors (Non-Clifford) vs. Stabilizer-Twin Circuits:** $T^{\otimes 15}|+_L\rangle = (|0_L\rangle + e^{i 7\pi/4}|1_L\rangle)/\sqrt{2}$ ($T^\dagger$ phase convention) on `[[15,1,3]]` ($2^{15}$ dim, **fidelity `1.000000000000`**); $\bar{H} = \mathrm{PERM}_{x\mapsto 3x} \circ H^{\otimes 17}$ on `[[17,1,5]]` ($2^{17}$ dim, 16-cycle $3^8 \equiv -1, 3^{16} \equiv 1 \pmod{17}$, **$\langle H_L|\bar{H}|H_L\rangle = +1.000000000000$**). Full 238-qubit SD6 benchmarks simulate the corresponding Stim stabilizer-twin circuits.
- **Exhaustive ALL `1,975,430` Weight-2 Pairs (`FT [[17,1,5]] → Koszul-102`, including all `973,053` disjoint pairs):** `0 / 2,812` wt-1 failures (`100%`); across ALL `1,975,430` wt-2 pairs (`987,715` Z + `987,715` X): **`0 / 10,931` (`100.00%`) `Cult+R1-PS` failures** (`0/5,440` Z + `0/5,491` X), and exact analytical active quadratic coefficient **`c₂_exact = 2,849.1` / logical** (`1,484.5` Z + `1,364.6` X), matching the empirical NNLS Monte Carlo fit (`2,500` / logical) within 12%!
- **Direct Joint Z+X Correlation Measurement (`100k` shots):** Measuring simultaneous `R1_Z == 0 & R1_X == 0` directly gives `74.68%` vs. factorized `68.23%` (`ρ = 1.095`) at $p = 10^{-4}$, `23.37%` vs. `14.81%` (**`ρ = 1.578`**) at $p = 5\times 10^{-4}$, and `5.41%` vs. `2.20%` (**`ρ = 2.466`**) at $p = 10^{-3}$ — proving that factorized acceptance $p_Z p_X$ is strictly conservative due to positive Y-error correlation.
- **Verified MILP + MITM Certificates:** All 20 distance certificates (`lower_bound`, `upper_bound`, `exact_optimal`, `witness_support`) are archived in [`data/milp_certificates_full.json`](data/milp_certificates_full.json), with `tests/test_suite.py` independently verifying every witness and exact Hodge self-duality in CI, and `scripts/verify_paper_numbers.py` cross-checking headline table metrics against raw JSON datasets in [`data/`](data/).

![Single-Shot Escape Scaling and Ablation](paper/figures/fig1_t8_singleshot_scaling.png)
![End-to-End FT Flagged Cultivation](paper/figures/fig2_end2end_ft_cultivation.png)
![Homological Dimensional Jumping](paper/figures/fig3_dimensional_jumping_tower.png)
![Bilateral Sustained Streaming W=2 vs MS 96 and Low-p Audit](paper/figures/fig4_sustained_vs_ms96_and_lowp.png)

---

## Quickstart & Exact Reproduction

```bash
pip install -e ".[dev]"
python scripts/verify_paper_numbers.py
pytest -v tests/test_suite.py
python scripts/reproduce_all.py --fast
python scripts/generate_figures.py
```

All pre-generated Stim circuits and Detector Error Models (`.stim` / `.dem`) are documented and published in [`circuits/`](circuits/README.md), and all verified open JSON certificates and benchmark datasets are in [`data/`](data/).

---

## Blind-Benchmark Invitation (Proprietary Zero-OSD Engine)

While every theorem, circuit, table, and figure in the paper and this repository is 100% reproducible using open-source decoders (`ldpc` and Apache-2.0 `koszul4d-qec v0.3.1`), we separately maintain an unpublished, hardware-oriented 0%-OSD adaptive decoder engine targeting FPGA/ASIC deployment.

Research groups and hardware teams wishing to independently verify its performance on these exact single-shot escape DEMs without NDA friction are welcome to conduct a **blind benchmark**:
1. Download any `.stim` / `.dem` file from [`circuits/`](circuits/) (e.g., `koszul-138_escape_X_R1_t8_depth8_sd6_p1e3.dem`).
2. Sample a private batch of syndromes with a seed known only to your team (keeping ground-truth observables hidden).
3. Send the syndrome file (`uint8` `.npy` or `.b8`) to **costa.sampaio163@gmail.com** — we will return the predicted error vectors and latency breakdown for independent scoring against your hidden observables.

---

## Citation & License

Released under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
