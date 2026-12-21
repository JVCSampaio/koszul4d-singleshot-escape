# `koszul4d-singleshot-escape`

[![CI Verification](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml/badge.svg)](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**Single-Shot In-Place Escape and Homological Dimensional Jumping in Odd-Length 3D, 4D, and 6D Binomial Koszul qLDPC Codes**

This repository provides the complete, 100% open-source, reproducible codebase, exact HiGHS MILP distance certificates, pre-generated Stim 1.16 circuit and Detector Error Model (`.stim` / `.dem`) benchmarks, and REVTeX 4.2 preprint source for:

> **João Vitor Sampaio**, *"Single-Shot In-Place Escape and Homological Dimensional Jumping in Odd-Length Binomial Koszul qLDPC Codes"* (December 2026).

---

## Key Contributions (100% Open & Assert-Verified)

1. **Odd-Length CRT Single-Shot In-Place Escape Theorem (4D Koszul):**
   For any odd cyclic length $L$, $x^L - 1 = (1+x)\prod_i f_i(x)$ is square-free over $\mathbb{F}_2$, splitting $\mathbb{F}_2[\mathbb{Z}_L] \cong \mathbb{F}_2\mathbf{1}_L \oplus I_{\mathrm{aug}}$. Replicating any cyclic CSS root code $C = [[L, 1, d_X/d_Z]]$ across the 6 sectors of a 4D binomial Koszul code ($n = 6L$, $k = 6$, weight-6 checks, bilateral weight-8 metachecks $M_X, M_Z$) gives zero-padding in-place escape with $n_{\mathcal{I}_X} = 3 r_X^C$, $n_{\mathcal{I}_Z} = 3 r_Z^C$, exact logical preservation ($\bar{X}_s = \bar{Z}_s = \mathbf{1}_L$), and exact HiGHS MILP distances:
   - **`Koszul-90` (`[[90, 6, 6*]]`, $\mathbb{Z}_{15}$, `c4 = 0/0`):** root `6× Tetrahedral [[15,1,dX=7/dZ=3]]` (transversal $T$), exact $d_{\mathrm{esc}} = 6^*/3^*$, $d_T = 6^*/6^*$.
   - **`Koszul-102` (`[[102, 6, 7*]]`, $\mathbb{Z}_{17}$, `c4 = 0/0`):** root `6× Cyclic QR [[17,1,5]]` (exact fold-transversal Hadamard $\bar{H} = \mathrm{PERM}_{x\mapsto 3x} \circ H^{\otimes 17}$), exact $d_{\mathrm{esc}} = 5^*/5^*$, $d_T = 7^*/7^*$.
   - **`Koszul-138` (`[[138, 6, 9*]]`, $\mathbb{Z}_{23}$, `c4 = 0/0`):** root `6× Golay [[23,1,7]]`, $d_{\mathrm{esc}} = 7/7$, exact $d_T = 9^*/9^*$.
2. **MILP-Orbit Round-1 Detector Sparsification + Zero-Idle Depth-8 Interleaved Schedule (`T8-Depth8`):**
   - Optimizing the Round-1 escape detector basis $D^{(1)} = \{u : u H_T \in \operatorname{row}(H_S)\}$ via cyclic-orbit HiGHS MILP eliminates weight-$L$ global RREF hubs (`max weight 17–21 → 7–8`, `-34%` to `-41%` DEM `nnz`), cutting `BP+OSD-CS10` error by `4.0×` at $p = 2\times 10^{-3}$.
   - Replacing sequential Depth-12 extraction with our verified **Depth-8 Zero-Idle Interleaved Anti-Hook Schedule (`T8-Depth8`, 0 idle data ticks, 100% gate utilization)** reduces external `ldpc BP+OSD-CS10 (ms-serial)` error by **`39.9×`** (`Koszul-102`) to **`103.4×`** (`Koszul-138`) at $p = 2\times 10^{-3}$ in **one single round ($R = 1$)**!
3. **Zero-Extra-Qubit End-to-End Fault-Tolerant Flagged Cultivation $\to$ $R=1$ Escape:**
   - Reusing the idle opposite-sector ancillas of the 4D block as Chao–Reichardt flags achieves full end-to-end fault tolerance with **0 extra physical qubits**:
     - **`FT Flagged [[15,1,3]] → Koszul-90` (`210q`):** eliminates all weight-2 Z-hooks (`d_circ = 3`), drops `Cult+R1-PS` error to **`3.09 × 10⁻⁵` / $|T\rangle$** (`1 / 32,322`, `13.5%` acc) at $p = 10^{-3}$ and **`1.14 × 10⁻⁵`** (`1 / 87,774`, `36.6%` acc) at $p = 5\times 10^{-4}$ under **both** `ldpc BP+OSD-CS10` and open Apache-2.0 `Simd8`.
     - **`FT Flagged [[17,1,5]] → Koszul-102` (`238q`, `22` total CX ticks, `d_circ ≥ 5`):** achieves **`0 / 194,850`** accepted logical failures at $p = 5\times 10^{-4}$ (`V_ST = 8,276 q-ticks`) and **`0 / 62,562`** at $p = 10^{-3}$ under **both** `ldpc BP+OSD-CS10` and open Apache-2.0 `Simd8`.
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

### Sustained Multi-Round Single-Shot Stability (`R = 1..64`, `W = 2`, Zero Intermediate Perfect Readout) vs. Microsoft 4D Hadamard `[[96, 6, 8]]`

Evaluated under **identical** SD6 Depth-8 zero-idle noise, **identical** streaming sliding-window $W = 2$ (stride $1$, residual syndrome carried forward), and **identical** open Apache-2.0 `Simd8` (`0%` OSD):

| SD6 $p$ | Rounds $R$ (`Shots`) | `MS 4D Hadamard [[96,6,8]]` (Memory) $\varepsilon_L$/(q·rnd) | `Koszul-102` (Escape + Mem) $\varepsilon_L$/(q·rnd) | `Koszul-138` (Escape + Mem) $\varepsilon_L$/(q·rnd) |
|---:|---:|---:|---:|---:|
| `1.0e-3` | `16` (`15k`) | `0/15k` (`0.00e+00`) | `5/15k` (`3.47 × 10⁻⁶`) | **`0/15k` (`0.00e+00`)** |
| `1.0e-3` | `32` (`10k`) | `3/10k` (`1.56 × 10⁻⁶`) | `6/10k` (`3.13 × 10⁻⁶`) | **`2/10k` (`1.04 × 10⁻⁶`)** |
| `1.0e-3` | `64` (`5k`) | `0/5k` (`0.00e+00`) | `9/5k` (`4.69 × 10⁻⁶`) | **`1/5k` (`5.21 × 10⁻⁷`)** |
| `2.0e-3` | `32` (`4k`) | `13/4k` (`1.70 × 10⁻⁵`) | `49/4k` (`6.42 × 10⁻⁵`) | **`18/4k` (`2.35 × 10⁻⁵`)** |

### Exact Non-Clifford Statevectors, Exhaustive Weight-1/2 Fault Audit & Machine-Checkable MILP Certificates (`v0.2.0`)

- **Exact Statevector Proofs:** $T^{\otimes 15}|+_L\rangle = (|0_L\rangle + e^{i 7\pi/4}|1_L\rangle)/\sqrt{2}$ on `[[15,1,3]]` ($2^{15}$ dim, **fidelity `1.000000000000`**); $\bar{H} = \mathrm{PERM}_{x\mapsto 3x} \circ H^{\otimes 17}$ on `[[17,1,5]]` ($2^{17}$ dim, 16-cycle $3^8 \equiv -1, 3^{16} \equiv 1 \pmod{17}$, **$\langle H_L|\bar{H}|H_L\rangle = +1.000000000000$**).
- **Exhaustive Fault Audit (`FT [[17,1,5]] → Koszul-102`):** `0 / 1,406` active & PS failures on ALL weight-1 faults (`100%`); across ALL `1,002,377` coupled weight-2 pairs (`566,234` Z + `436,143` X): **`0` undetectable logical faults**, **`0 / 2,669` failures under `Cult+R1-PS` (`100.00%`)**, and **`99.40%` active correction** (explaining the NNLS active fit $P_L(p) = 2.50\times 10^3 p^2 + 2.54\times 10^6 p^3$ and **`0 / 3,102,186` accepted `Cult+R1-PS` errors** across $p \in [10^{-4}, 10^{-3}]$, reaching `V_ST = 1,374 q-ticks` at $p = 10^{-4}$!).
- **Full MILP Certificates:** Exact `[lower_bound, upper_bound]`, `exact_optimal`, and `witness_support` indices exported in [`data/milp_certificates_full.json`](data/milp_certificates_full.json) and verified in CI.

![Single-Shot Escape Scaling and Ablation](paper/figures/fig1_t8_singleshot_scaling.png)
![End-to-End FT Flagged Cultivation](paper/figures/fig2_end2end_ft_cultivation.png)
![Homological Dimensional Jumping](paper/figures/fig3_dimensional_jumping_tower.png)
![Sustained Streaming W=2 vs MS 96 and Low-p Audit](paper/figures/fig4_sustained_vs_ms96_and_lowp.png)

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
