# Pre-Generated Stim Circuits & Detector Error Models (`circuits/`)

All files in this directory are deterministic Stim 1.16 circuits (`.stim`) and un-decomposed Detector Error Models (`.dem`) generated under standard six-step circuit-level depolarizing noise (**SD6**) at $p = 10^{-3}$ with `MILP-Orbit` sparse Round-1 detectors (`max_wt <= 8`).

## File Inventory

| Circuit / DEM Prefix | Physical Qubits | Schedule | Description |
|---|---:|---|---|
| `koszul-90_escape_{Z,X}_R1_t8_depth8_sd6_p1e3` | `210` | `T8-Depth8` (`R=1`) | Stage-2 escape `6x [[15,1,3]] -> Koszul-90 [[90,6,6*]]` |
| `koszul-102_escape_{Z,X}_R1_t8_depth8_sd6_p1e3` | `238` | `T8-Depth8` (`R=1`) | Stage-2 escape `6x [[17,1,5]] -> Koszul-102 [[102,6,7*]]` |
| `koszul-138_escape_{Z,X}_R1_t8_depth8_sd6_p1e3` | `322` | `T8-Depth8` (`R=1`) | Stage-2 escape `6x [[23,1,7]] -> Koszul-138 [[138,6,9*]]` |
| `ft_qr17_to_koszul102_{Z,X}_R1_t8_sd6_p1e3` | `238` | `22` CX ticks (`0` extra q) | End-to-end FT Flagged `[[17,1,5]] -> R=1 Koszul-102` |

## Independent Blind-Benchmark Protocol

To sample an independent blind test batch (keeping ground-truth observables private):

```python
import numpy as np, stim

dem = stim.DetectorErrorModel.from_file("circuits/koszul-138_escape_X_R1_t8_depth8_sd6_p1e3.dem")
dets, obs, _ = dem.compile_sampler(seed=YOUR_SECRET_SEED).sample(shots=10000, return_errors=False)
np.save("blind_syndromes_k138_X.npy", dets.astype(np.uint8))  # share only this file
np.save("private_observables_k138_X.npy", obs.astype(np.uint8))  # keep private for scoring
```
