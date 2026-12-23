# Koszul4D Single-Shot Escape

[![CI Verification](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml/badge.svg)](https://github.com/JVCSampaio/koszul4d-singleshot-escape/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

What happens to error protection when a quantum state moves between codes? This project studies two ways to make that transition in 3D, 4D and 6D Koszul codes. In-place escape reuses the data qubits. Dimensional jumping connects codes of different dimensions.

Start with the [open verification suite](#verify-the-results). It includes X- and Z-sector distance certificates, Stim circuits and detector error models. The [proposed blind benchmark](#separate-proposal-for-a-blind-benchmark-of-a-proprietary-decoder) uses a separate, unpublished decoder.

> **João Vitor Sampaio**, *"Single-Shot In-Place Escape and Homological Dimensional Jumping in Odd-Length Binomial Koszul qLDPC Codes"* (December 2026).

## Verify the results

From the repository root, install the development dependencies and check the paper’s reported values.

```bash
pip install -e ".[dev]"
python scripts/verify_paper_numbers.py
pytest -v tests/test_suite.py
python scripts/reproduce_all.py --fast
python scripts/generate_figures.py
```

All pre-generated Stim circuits and Detector Error Models (`.stim` / `.dem`) are published in [`circuits/`](circuits/README.md), and all verified open JSON certificates and benchmark datasets are in [`data/`](data/).

## Results and open-source verification

1. **Odd-Length CRT In-Place Escape Theorem + Exact Hodge Self-Duality + Extended $d_T = 11^*$ Family ($w_S = 6$, $D_{\mathrm{CX}} = 8$):**
   For any odd cyclic length $L$, $x^L - 1 = (1+x)\prod_i f_i(x)$ is square-free over $\mathbb{F}_2$, splitting $\mathbb{F}_2[\mathbb{Z}_L] \cong \mathbb{F}_2\mathbf{1}_L \oplus I_{\mathrm{aug}}$. Replicating any cyclic CSS root code $C = [[L, 1, d_X/d_Z]]$ across the 6 sectors of a 4D binomial Koszul code ($n = 6L$, $k = 6$, weight-6 checks, bilateral weight-8 metachecks $M_X, M_Z$) yields zero-padding in-place escape with $n_{\mathcal{I}_X} = 3 r_X^C$, $n_{\mathcal{I}_Z} = 3 r_Z^C$, exact **Hodge Self-Duality** ($P_{\mathrm{row}} H_Z P_{\mathrm{col}} = H_X$), and growing distance $d / \sqrt{n} \in [0.617, 0.834]$ at constant check weight `6` and constant CX depth `8`:
   - **`Koszul-42` (`[[42, 6, 4*]]`, $\mathbb{Z}_7$):** root `6× Steane [[7,1,3]]`, exact $d_{\mathrm{esc}} = 3^*/3^*$, $d_T = 4^*/4^*$.
   - **`Koszul-90` (`[[90, 6, 6*]]`, $\mathbb{Z}_{15}$, `c4 = 0/0`):** root `6× Tetrahedral [[15,1,dX=7/dZ=3]]` (transversal $T^\dagger$), exact $d_{\mathrm{esc}} = 6^*/3^*$, $d_T = 6^*/6^*$.
   - **`Koszul-102` (`[[102, 6, 7*]]`, $\mathbb{Z}_{17}$, `c4 = 0/0`):** root `6× Cyclic QR [[17,1,5]]` (exact fold-transversal Hadamard $\bar{H} = \mathrm{PERM}_{x\mapsto 3x} \circ H^{\otimes 17}$), exact $d_{\mathrm{esc}} = 5^*/5^*$, $d_T = 7^*/7^*$.
   - **`Koszul-138` (`[[138, 6, 9*]]`, $\mathbb{Z}_{23}$, `c4 = 0/0`):** root `6× Golay [[23,1,7]]`, exact **$d_{\mathrm{esc}} = 7^*/7^*$** (lossless `cert128`, `26 ms`, `rank = 33 ≤ 128` bits), exact **$d_T = 9^*/9^*$** ($d/\sqrt{n} = 0.766$).
   - **`Koszul-174` (`[[174, 6, 11*]]`, $\mathbb{Z}_{29}$, `sh=(1,3,7,12)`, `c4 = 0/0`):** exact **$d_T = 11^*/11^*$** via HiGHS MILP + Hodge self-duality ($d/\sqrt{n} = \mathbf{0.834}$, $t = 5$ correctable errors at $w_S = 6, D_{\mathrm{CX}} = 8$!).
   - **`Koszul-186` (`[[186, 6, d_T ∈ [7,11]]]`, $\mathbb{Z}_{31}$, `sh=(1,3,7,13)`, `c4 = 0/0`):** root `6× Cyclic QR [[31,1,7]]` ($n_{\mathcal{I}} = 45/45$), exact **$d_{\mathrm{esc}} = 7^*/7^*$** (lossless `cert128`, `52.3 ms`, `rank = 45 ≤ 128` bits), wt-11 MILP witness (note: `sh=(1,3,7,12)` closes exact $d_T = 11^*/11^*$ with $d_{\mathrm{esc}} = 6^*/6^*$).
2. **MILP-Orbit Round-1 Detector Sparsification + Zero-Idle Depth-8 Interleaved Schedule (`T8-Depth8`):**
   - Cyclic-orbit HiGHS MILP eliminates weight-$L$ global RREF hubs (`max weight 17–21 → 7–8`, `-34%` to `-41%` DEM `nnz`), cutting `BP+OSD-CS10` error by `4.0×` at $p = 2\times 10^{-3}$.
   - Zero-idle `T8-Depth8` cuts external `ldpc BP+OSD-CS10 (ms-serial)` $R=1$ escape error by **`39.9×`** (`Koszul-102`) to **`103.4×`** (`Koszul-138`) at $p = 2\times 10^{-3}$.
3. **Zero-Extra-Qubit End-to-End FT Cultivation — Compact 1-Flag ($d_{\mathrm{circ}}=4^*$) vs. Unified 2-Nested-Flag + `DEPTH8_T8_HODGE` ($d_{\mathrm{circ}}=5^*/5^*$ in both sectors):**
   - **`FT Flagged [[15,1,3]] → Koszul-90` (`210q`):** `d_circ = 3`, `Cult+R1-PS` error **`3.09 × 10⁻⁵`** (`1 / 32,322`) at $p = 10^{-3}$ and **`1.14 × 10⁻⁵`** (`1 / 87,774`) at $p = 5\times 10^{-4}$ under **both** `BP+OSD-CS10` and `Simd8`.
   - **`FT Flagged [[17,1,5]] → Koszul-102` (`238q`, `0` extra qubits):**
     - **Compact 1-Flag (`22` CX layers / `30` total physical ticks):** exact MITM proves $d_{\mathrm{circ}} = 4^*$ (`379` Z / `162` X wt-4 same-check flag-cancellation collisions); records **`0 / 32,475` blocks** (`0 / 194,850` logicals) at $p = 5\times 10^{-4}$ and **`0 / 517,031` blocks** (`0 / 3,102,186` logicals) across $p \in [10^{-4}, 10^{-3}]$.
     - **Unified 2-Nested-Flag `(1,4)/(2,5)` + `DEPTH8_T8_HODGE` (`34` CX layers / `44` total ticks, `0` extra qubits) + Certified Exact Weight-$\le 2$ Lookup Decoder ($\mathcal{D}_2 + \mathrm{Simd8}$):** switching Stage-2 to the exact Hodge-dual Depth-8 schedule eliminates all `51` Stage-2 Z collisions, proving **certified X- and Z-sector circuit distances $d_{\mathrm{circ}} = 5^*/5^*$** (`0 / 1,200,475` wt-1..4 collisions + serialized wt-5 witnesses `[1046, 1068, 1084, 1100, 1204]` in Z and `[679, 687, 693, 703, 1449]` in X). Pairing this exact $d_{\mathrm{circ}}=5^*$ circuit with our lossless 32-byte-key lookup table **`ExactWt2LookupDecoder`** (`1,188,671` unique syndromes/sector, `37.41 MiB` raw key-value payload/sector; higher effective RAM in Python `dict`, built in `0.6 s`) reduces active weight-2 failures from **`6,231 → 0 / 2,400,950` (`100.00000%` recovery!)**, certifying $c_1 = c_2 = 0$ and $P_L(p) = \Theta(p^3)$ (since every weight-5 witness yields $\binom{5}{2}=10$ colliding weight-2/weight-3 partitions). Complementing this exact proof, finite-interval SD6 Monte Carlo shifts the empirical slope from `2.11` (quadratic 1-Flag) to **`2.63`** and exhibits an **observed crossover** below compact 1-Flag at $p = 10^{-4}$ (combined per-logical `3.00e-5` [`27/300k` blocks = `9.00e-5`/blk] vs. `3.89e-5` [`35/300k` blocks = `1.17e-4`/blk], Fisher $p = 0.374$, `3.40×` below 2-Flag `Simd8`-only [`92/300k`], `99.52%` $O(1)$ lookup hit rate) with zero high-noise degradation at $p = 10^{-3}$ (`2,722` vs. `2,792` fails).
4. **Two General Homological Dimensional-Jumping Theorems (`3D → 4D` & `2×4D → 6D`):**
   - **Zero-Divisor Koszul Cone Rescue (`3D → 4D`):** $\gcd(s_3=5, L=15) = 5$ generates $2(g-1) = 8$ extra shared stabilizers, lifting $d_{\mathrm{jump}}$ from $1^*$ to exact **$4^*/3^*$** (`1×` qubits).
   - **6D Cohomological Polarization Law (`2×4D → 6D`):** matched complement polarization `[C_3^(4D) = |+⟩, C_1^(4D) = |0⟩]` preserves **12/12 logicals**, exact **$d_{\mathrm{switch}} = 6^*/6^*$** on `[[300,20]]` and `≤ 9/12` (`154/154` shared checks) on `[[460,20]]`, vs. collapse to exact **`3*/3*`** under inverted polarization.

---

## High-Statistics Bilateral (`Z + X`) Memory Benchmark vs. Microsoft 4D Hadamard `[[96, 6, 8]]` (`v0.2.3`, `940,000` Evaluated Blocks, `203.52M` Logical-Qubit Rounds)

Evaluated in Stim 1.16 circuit-level simulations under **identical** Depth-8 zero-idle schedules, **identical** streaming sliding-window $W = 2$ (zero intermediate ideal readout), and **identical** open Apache-2.0 `Simd8` (`0%` OSD), across **both** standard `SD6` and an **`SI1000`-inspired circuit-level noise model** ($p_{\mathrm{2Q}}=p$, $p_{\mathrm{reset}}=2p$, $p_{\mathrm{meas}}=5p$, $p_{\mathrm{idle,gate}}=p/10$, $p_{\mathrm{idle,resonator}}=2p$). Across all evaluated architectures and noise regimes, this suite totals **`940,000` memory blocks (`203.52 million` logical-qubit rounds)**. Cost-error gain $C_{\mathrm{MS}}/C_K = (Q_{\mathrm{tot,MS}}\varepsilon_{\mathrm{MS}}) / (Q_{\mathrm{tot},K}\varepsilon_K)$ linearly penalizes total physical qubits ($Q_{\mathrm{tot}} = 224, 322, 406, 434$).

| Noise & Regime | `Z+X` Blocks | `MS-96 [[96,6,8]]` fails · $\varepsilon_L$ | `Koszul-138 [[138,6,9*]]` fails · $\varepsilon_L$ (`Gain`, Fisher $p$, $C$-gain) | `Koszul-174 [[174,6,11*]]` fails · $\varepsilon_L$ (`Gain`, Fisher $p$, $C$-gain) |
|---|---:|---:|---:|---:|
| **`SD6 p=1e-3, R=32`** | **`160,000`** | `18` · `5.86e-7` | **`5` · `1.63e-7`** (`3.60×`, $p=0.0106$, `2.50×`) | **`1` · `3.26e-8`** (**`18.00×`**, $p=7.63\times 10^{-5}$, **`9.93×`**) |
| **`SD6 p=1e-3, R=64`** | **`60,000`** | `9` · `3.91e-7` | **`1` · `4.34e-8`** (**`9.00×`**, $p=0.0215$, **`6.26×`**) | — |
| **`SD6 p=2e-3, R=32`** | **`40,000`** | `134` · `1.75e-5` | **`59` · `7.69e-6`** (`2.27×`, $p=6.68\times 10^{-8}$, `1.58×`) | **`59` · `7.69e-6`** (`2.27×`, $p=6.68\times 10^{-8}$, `1.25×`) · `K186`: **`50`** (`2.68×`, $p=4.52\times 10^{-10}$) |
| **`SI1000 p=2e-3, R=32`** | **`20,000`** | `200` · `5.23e-5` | **`128` · `3.34e-5`** (`1.57×`, $p=7.78\times 10^{-5}$, `1.09×`) | **`83` · `2.17e-5`** (**`2.42×`**, $p=2.21\times 10^{-12}$, **`1.33×`**) |
| **`SI1000 p=1e-3, R=32`** | **`40,000`** | `4` · `5.21e-7` | `5` · `6.51e-7` (`0.80×`, $p=1.00$, tie) | **`1` · `1.30e-7`** (`4.00×`, $p=0.375$, `2.21×`) |

- **Open-source $R=1$ Escape Summary (`SD6`, `T8-Depth8`):** At $p = 10^{-3}$, `Koszul-138` reaches `P_L(block) = 1.75e-4` (`PubSimd8`, `200k` blocks) and `7.50e-4` (`ldpc BP+OSD-CS10` serial, `20k` blocks), and `3.50e-4` / `1.30e-3` even with noisy input $p_{\mathrm{in}} = 10^{-3}$.
- **Methodological Audits (`v0.2.2`):**
  - **Lossless `cert128` Exactness:** Because escape subspaces have `rank = 33` (`Koszul-138`) and `45` (`Koszul-186`), both $\le 128$, the full syndrome fits bijectively into a single `uint128_t` with **zero hash collisions possible by construction**.
  - **Asymptotic $c_2^{\mathrm{DEM}}(p)$ Convergence & Disjoint-Pair Diagnosis:** Exhaustively re-decoding all `1,975,430` wt-2 pairs on 1-Flag shifts $c_2^{\mathrm{DEM}}$ by only **`2.5%`** across 3 orders of magnitude (`2,849.1` at $10^{-3}$ → `2,778.9` at $10^{-6}$). All `63` disjoint-pair active failures (`29` Z + `34` X) are **100% BP-converged local minima** (`62/63` have higher weight `3–8` and worse LLR than the true wt-2 error).
  - **Full Simultaneous `Cult+R1` Joint Acceptance (`100k` shots):** Measuring `Cult_flags & Cult_ver & R1_Z & R1_X == 0` simultaneously within one circuit yields **`20.68%` vs. `7.93%`** 3-way factorized (`ρ_3way = 2.61×`) at $p = 5\times 10^{-4}$ and **`4.27%` vs. `0.64%`** (`ρ_3way = 6.69×`) at $p = 10^{-3}$ (note: this 3-way single-circuit ratio is distinct from the earlier marginal $p_Z \cdot p_X$ estimator used for conservative $V_{\mathrm{ST}}$ bounds).
  - **Clean Certificate Schema:** All `26` witnesses in [`data/milp_certificates_full.json`](data/milp_certificates_full.json) cleanly separate `milp_solver_result` from complementary MITM/Hodge certificates and are independently verified in CI.

![Single-Shot Escape Scaling and Ablation](paper/figures/fig1_t8_singleshot_scaling.png)
![End-to-End FT Flagged Cultivation](paper/figures/fig2_end2end_ft_cultivation.png)
![Homological Dimensional Jumping](paper/figures/fig3_dimensional_jumping_tower.png)
![High-Stat Pure Memory vs MS 96 and 1-Flag vs 2-Flag Audit](paper/figures/fig4_sustained_vs_ms96_and_lowp.png)

---

## Separate proposal for a blind benchmark of a proprietary decoder

The reproduction instructions above use open-source decoders (`ldpc` and Apache-2.0 `koszul4d-qec v0.3.1`). The optional evaluation below concerns an unpublished adaptive Zero-OSD decoder for FPGA/ASIC deployment. Its implementation is outside the public verification suite.

Research groups and hardware teams wishing to independently verify its performance on these exact single-shot escape DEMs without NDA friction are welcome to conduct a **blind benchmark**:
1. Download any `.stim` / `.dem` file from [`circuits/`](circuits/) (e.g., `koszul-138_escape_X_R1_t8_depth8_sd6_p1e3.dem`).
2. Sample a private batch of syndromes with a seed known only to your team (keeping ground-truth observables hidden).
3. Send the syndrome file (`uint8` `.npy` or `.b8`) to **costa.sampaio163@gmail.com** — we will return the predicted error vectors and latency breakdown for independent scoring against your hidden observables.

---

## Citation & License

Released under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
