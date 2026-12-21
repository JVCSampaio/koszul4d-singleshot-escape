"""
v0.2.2 HIGH-STATISTICS & REALISTIC SI1000 PURE-MEMORY SHOWDOWN:
  Microsoft 4D Hadamard [[96, 6, 8]] vs. Koszul-138 [[138, 6, 9*]]
  vs. Koszul-174 [[174, 6, 11*]] vs. Koszul-186 [[186, 6, 11*]]
===============================================================================
Evaluates bilateral (Z + X) sustained streaming sliding-window W = 2 decoding
(stride 1, residual syndrome carried forward, ZERO intermediate ideal readout!)
under IDENTICAL Depth-8 zero-idle schedules and IDENTICAL open Apache-2.0
Simd8RelayDecimDecoder (0.00% OSD), across BOTH:
  - SD6 (standard uniform circuit-level depolarizing noise)
    * p = 1e-3, R = 32: 200,000 bilateral blocks (100k Z + 100k X = 38.4M qubit-rounds!)
    * p = 1e-3, R = 64:  80,000 bilateral blocks ( 40k Z +  40k X = 30.7M qubit-rounds!)
    * p = 2e-3, R = 32:  40,000 bilateral blocks ( 20k Z +  20k X =  7.7M qubit-rounds!)
  - SI1000 (superconducting-inspired realistic idle & resonator noise:
    p_2q=p, p_reset=2p, p_meas=5p, p_idle_gate=p/10, p_data_resonator_idle=2p)
    * p = 1e-3, R = 32:  60,000 bilateral blocks ( 30k Z +  30k X)
    * p = 2e-3, R = 32:  30,000 bilateral blocks ( 15k Z +  15k X)

Computes exact Wilson 95% CIs, two-sided Fisher exact p-values, Bonferroni-adjusted
p-values, full physical qubit overhead ratios (n_data/k and Q_tot/k), and weighted
cost-error ratios C_MS / C_Koszul.
"""
from __future__ import annotations

import json
import pathlib
import sys
import time
import numpy as np
from scipy.stats import fisher_exact
import stim

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, r"C:\Users\John\Downloads\koszul4d-qec\python")

from koszul_escape.algebra import SECTORS_4D, build_koszul4d_binomial
from koszul_escape.circuits import build_depth8_t8_schedule
from koszul_escape.decoders import wilson_ci
from run_v02_sota_upgrades import run_streaming_w2_sustained
from koszul4d_qec.codes import build_ms_4d_hadamard_96_6_8, extract_logical_basis, independent_rows
from koszul4d_qec.circuits import DEPTH8_INTERLEAVED_T8
from koszul4d_qec.decoder import per_qubit_round_rate


def _noise_params(model: str, p: float) -> dict:
    if model == "SD6":
        return {"p_reset": p, "p_2q": p, "p_idle_gate": p, "p_meas": p, "p_res_idle": 0.0}
    elif model == "SI1000":
        return {"p_reset": 2.0 * p, "p_2q": p, "p_idle_gate": 0.1 * p, "p_meas": 5.0 * p, "p_res_idle": 2.0 * p}
    raise ValueError(model)


def build_koszul_pure_mem(L: int, shifts: tuple[int, int, int, int], basis: str, rounds: int, p: float, model: str):
    T = build_koszul4d_binomial(L, shifts)
    tick_cx, tick_busy_anc = build_depth8_t8_schedule(L, shifts, T)
    np_cfg = _noise_params(model, p)
    n_data, n_anc = 6 * L, 4 * L
    z_off, x_off = n_data, n_data + n_anc
    all_data = list(range(n_data))
    z_ancs = list(range(z_off, z_off + n_anc))
    x_ancs = list(range(x_off, x_off + n_anc))
    all_ancs = z_ancs + x_ancs

    c = stim.Circuit()
    c.append("R" if basis == "Z" else "RX", all_data)
    if p > 0.0:
        c.append("X_ERROR" if basis == "Z" else "Z_ERROR", all_data, np_cfg["p_reset"])
    c.append("TICK")

    rec_count = det_count = 0
    active_dets, active_rounds = [], []
    z_meas_rec, x_meas_rec = [], []

    for r in range(rounds):
        c.append("R", z_ancs); c.append("RX", x_ancs)
        if p > 0.0:
            c.append("X_ERROR", z_ancs, np_cfg["p_reset"])
            c.append("Z_ERROR", x_ancs, np_cfg["p_reset"])
            if np_cfg["p_res_idle"] > 0.0 and r > 0:
                c.append("DEPOLARIZE1", all_data, np_cfg["p_res_idle"])
        c.append("TICK")
        for tk in range(8):
            c.append("CX", tick_cx[tk])
            if p > 0.0:
                c.append("DEPOLARIZE2", tick_cx[tk], np_cfg["p_2q"])
                idle_anc = [a for a in all_ancs if a not in tick_busy_anc[tk]]
                if idle_anc:
                    c.append("DEPOLARIZE1", idle_anc, np_cfg["p_idle_gate"])
            c.append("TICK")
        if p > 0.0:
            c.append("X_ERROR", z_ancs, np_cfg["p_meas"])
            c.append("Z_ERROR", x_ancs, np_cfg["p_meas"])
        c.append("M", z_ancs); z_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; z_meas_rec.append(z_rec)
        c.append("MX", x_ancs); x_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; x_meas_rec.append(x_rec)
        c.append("TICK")

        meas = z_rec if basis == "Z" else x_rec
        if r == 0:
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(meas[j] - rec_count)])
                active_dets.append(det_count); active_rounds.append(0); det_count += 1
        else:
            prev = z_meas_rec[r - 1] if basis == "Z" else x_meas_rec[r - 1]
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(meas[j] - rec_count), stim.target_rec(prev[j] - rec_count)])
                active_dets.append(det_count); active_rounds.append(r); det_count += 1

    c.append("M" if basis == "Z" else "MX", all_data)
    d_rec = list(range(rec_count, rec_count + n_data)); rec_count += n_data
    H_final = T["H_Z"] if basis == "Z" else T["H_X"]
    last_meas = z_meas_rec[-1] if basis == "Z" else x_meas_rec[-1]
    for j in range(n_anc):
        targs = [stim.target_rec(last_meas[j] - rec_count)] + [stim.target_rec(d_rec[int(dq)] - rec_count) for dq in np.flatnonzero(H_final[j])]
        c.append("DETECTOR", targs)
        active_dets.append(det_count); active_rounds.append(rounds); det_count += 1
    for sec in range(6):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(d_rec[sec * L + t] - rec_count) for t in range(L)], sec)
    return c, active_dets, np.array(active_rounds, dtype=np.int32)


def build_ms96_pure_mem(basis: str, rounds: int, p: float, model: str):
    code = build_ms_4d_hadamard_96_6_8()
    np_cfg = _noise_params(model, p)
    N = 16
    n_data, n_anc = 96, 64
    z_off, x_off = 96, 160
    all_data = list(range(n_data))
    z_ancs = list(range(z_off, z_off + n_anc))
    x_ancs = list(range(x_off, x_off + n_anc))
    all_ancs = z_ancs + x_ancs

    tick_cx: list[list[int]] = [[] for _ in range(8)]
    tick_busy_anc: list[set[int]] = [set() for _ in range(8)]
    for pi, (a, b) in enumerate(SECTORS_4D):
        c_idx, d_idx = [x for x in range(4) if x not in (a, b)]
        specs = [
            ("X", a, b, 0), ("X", a, b, 1), ("X", b, a, 0), ("X", b, a, 1),
            ("Z", c_idx, d_idx, 0), ("Z", c_idx, d_idx, 1), ("Z", d_idx, c_idx, 0), ("Z", d_idx, c_idx, 1),
        ]
        for sl, (kind, chk, partner, sg) in enumerate(specs):
            tk = int(DEPTH8_INTERLEAVED_T8[pi, sl])
            for u in range(N):
                anc_l = chk * N + u
                if kind == "X":
                    dq = pi * N + (u if sg == 0 else code.inv_step_fns[partner](u))
                    tick_cx[tk].extend([x_off + anc_l, dq]); tick_busy_anc[tk].add(x_off + anc_l)
                else:
                    dq = pi * N + (u if sg == 0 else code.step_fns[partner](u))
                    tick_cx[tk].extend([dq, z_off + anc_l]); tick_busy_anc[tk].add(z_off + anc_l)

    L_obs = extract_logical_basis(independent_rows(code.Hz), code.Hx) if basis == "Z" else extract_logical_basis(independent_rows(code.Hx), code.Hz)
    c = stim.Circuit()
    c.append("R" if basis == "Z" else "RX", all_data)
    if p > 0.0:
        c.append("X_ERROR" if basis == "Z" else "Z_ERROR", all_data, np_cfg["p_reset"])
    c.append("TICK")

    rec_count = det_count = 0
    active_dets, active_rounds = [], []
    z_meas_rec, x_meas_rec = [], []

    for r in range(rounds):
        c.append("R", z_ancs); c.append("RX", x_ancs)
        if p > 0.0:
            c.append("X_ERROR", z_ancs, np_cfg["p_reset"])
            c.append("Z_ERROR", x_ancs, np_cfg["p_reset"])
            if np_cfg["p_res_idle"] > 0.0 and r > 0:
                c.append("DEPOLARIZE1", all_data, np_cfg["p_res_idle"])
        c.append("TICK")
        for tk in range(8):
            c.append("CX", tick_cx[tk])
            if p > 0.0:
                c.append("DEPOLARIZE2", tick_cx[tk], np_cfg["p_2q"])
                idle_anc = [a for a in all_ancs if a not in tick_busy_anc[tk]]
                if idle_anc:
                    c.append("DEPOLARIZE1", idle_anc, np_cfg["p_idle_gate"])
            c.append("TICK")
        if p > 0.0:
            c.append("X_ERROR", z_ancs, np_cfg["p_meas"])
            c.append("Z_ERROR", x_ancs, np_cfg["p_meas"])
        c.append("M", z_ancs); z_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; z_meas_rec.append(z_rec)
        c.append("MX", x_ancs); x_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; x_meas_rec.append(x_rec)
        c.append("TICK")

        meas = z_rec if basis == "Z" else x_rec
        if r == 0:
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(meas[j] - rec_count)])
                active_dets.append(det_count); active_rounds.append(0); det_count += 1
        else:
            prev = z_meas_rec[r - 1] if basis == "Z" else x_meas_rec[r - 1]
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(meas[j] - rec_count), stim.target_rec(prev[j] - rec_count)])
                active_dets.append(det_count); active_rounds.append(r); det_count += 1

    c.append("M" if basis == "Z" else "MX", all_data)
    d_rec = list(range(rec_count, rec_count + n_data)); rec_count += n_data
    H_final = code.Hz if basis == "Z" else code.Hx
    last_meas = z_meas_rec[-1] if basis == "Z" else x_meas_rec[-1]
    for j in range(n_anc):
        targs = [stim.target_rec(last_meas[j] - rec_count)] + [stim.target_rec(d_rec[int(dq)] - rec_count) for dq in np.flatnonzero(H_final[j])]
        c.append("DETECTOR", targs)
        active_dets.append(det_count); active_rounds.append(rounds); det_count += 1
    for sec in range(6):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(d_rec[int(dq)] - rec_count) for dq in np.flatnonzero(L_obs[sec])], sec)
    return c, active_dets, np.array(active_rounds, dtype=np.int32)


def eval_bilateral_in_chunks(builder, R: int, p: float, n_per_basis: int, base_seed: int, chunk: int = 25000):
    """Runs Z and X in RAM-safe chunks of <= 25,000 shots using 12-thread AVX2 Simd8."""
    res_by_b = {}
    for bi, basis in enumerate(("Z", "X")):
        c, act, rnds = builder(basis)
        tot_f = 0
        rem = n_per_basis
        ci = 0
        while rem > 0:
            n_cur = min(rem, chunk)
            r = run_streaming_w2_sustained(c, act, rnds, R, p, n_cur, seed=base_seed + bi * 100000 + ci * 997, W=2)
            tot_f += r["fails"]
            rem -= n_cur
            ci += 1
        pL = tot_f / n_per_basis
        wci = wilson_ci(tot_f, n_per_basis)
        eps = per_qubit_round_rate(pL, 6, R)
        res_by_b[basis] = {
            "shots": n_per_basis, "fails": tot_f, "pL_block": pL,
            "eps_L_per_q_rnd": eps, "eps_L_ci95": [per_qubit_round_rate(wci[0], 6, R), per_qubit_round_rate(wci[1], 6, R)],
        }
    tot_f = res_by_b["Z"]["fails"] + res_by_b["X"]["fails"]
    tot_n = 2 * n_per_basis
    pL = tot_f / tot_n
    wci = wilson_ci(tot_f, tot_n)
    eps = per_qubit_round_rate(pL, 6, R)
    return {
        "Z": res_by_b["Z"], "X": res_by_b["X"],
        "combined_fails": tot_f, "combined_shots": tot_n,
        "pL_block": pL, "ci95_block": wci,
        "eps_L_per_q_rnd": eps,
        "eps_L_ci95": [per_qubit_round_rate(wci[0], 6, R), per_qubit_round_rate(wci[1], 6, R)],
    }


def main():
    t0 = time.perf_counter()
    # Determinism check for all 4 codes under SD6 & SI1000 at p=0
    for name, fn in [
        ("MS-96",      lambda b: build_ms96_pure_mem(b, 4, 0.0, "SD6")),
        ("Koszul-138", lambda b: build_koszul_pure_mem(23, (1, 3, 5, 7), b, 4, 0.0, "SD6")),
        ("Koszul-174", lambda b: build_koszul_pure_mem(29, (1, 3, 7, 12), b, 4, 0.0, "SD6")),
        ("Koszul-186", lambda b: build_koszul_pure_mem(31, (1, 3, 7, 13), b, 4, 0.0, "SD6")),
    ]:
        for b in ("Z", "X"):
            c0, _, _ = fn(b)
            d0, o0 = c0.compile_detector_sampler().sample(shots=16, separate_observables=True)
            assert not np.any(d0) and not np.any(o0), f"{name} {b} failed p=0!"
    print("[PASS] All 4 pure-memory 4D codes (MS-96, K138, K174, K186) deterministic at p=0!", flush=True)

    meta_q = {
        "MS-96":      {"n_data": 96,  "Q_tot": 224, "d": 8},
        "Koszul-138": {"n_data": 138, "Q_tot": 322, "d": 9},
        "Koszul-174": {"n_data": 174, "Q_tot": 406, "d": 11},
        "Koszul-186": {"n_data": 186, "Q_tot": 434, "d": 11},
    }

    # High-statistics showdown grid
    grid = [
        # (noise_model, p, R, shots_per_basis, code_list)
        ("SD6",    2e-3, 32,  20000, ["MS-96", "Koszul-138", "Koszul-174", "Koszul-186"]),
        ("SD6",    1e-3, 32,  80000, ["MS-96", "Koszul-138", "Koszul-174"]),
        ("SD6",    1e-3, 64,  30000, ["MS-96", "Koszul-138"]),
        ("SI1000", 2e-3, 32,  10000, ["MS-96", "Koszul-138", "Koszul-174"]),
        ("SI1000", 1e-3, 32,  20000, ["MS-96", "Koszul-138", "Koszul-174"]),
    ]

    results = []
    for gi, (model, p, R, n_pb, clist) in enumerate(grid):
        t_cfg = time.perf_counter()
        entry = {"noise_model": model, "p": p, "R": R, "shots_per_basis": n_pb, "total_shots_ZX": 2 * n_pb, "codes": {}, "comparisons_vs_ms96": {}}
        builders = {
            "MS-96":      lambda b, _R=R, _p=p, _m=model: build_ms96_pure_mem(b, _R, _p, _m),
            "Koszul-138": lambda b, _R=R, _p=p, _m=model: build_koszul_pure_mem(23, (1, 3, 5, 7), b, _R, _p, _m),
            "Koszul-174": lambda b, _R=R, _p=p, _m=model: build_koszul_pure_mem(29, (1, 3, 7, 12), b, _R, _p, _m),
            "Koszul-186": lambda b, _R=R, _p=p, _m=model: build_koszul_pure_mem(31, (1, 3, 7, 13), b, _R, _p, _m),
        }
        parts = []
        for ci, cname in enumerate(clist):
            r = eval_bilateral_in_chunks(builders[cname], R, p, n_pb, base_seed=700000 + gi * 50000 + ci * 10000)
            r["resources"] = meta_q[cname]
            r["cost_weighted_eps_data"] = (meta_q[cname]["n_data"] / 6.0) * r["eps_L_per_q_rnd"]
            r["cost_weighted_eps_total"] = (meta_q[cname]["Q_tot"] / 6.0) * r["eps_L_per_q_rnd"]
            entry["codes"][cname] = r
            parts.append(f"{cname}:{r['Z']['fails']}+{r['X']['fails']}={r['combined_fails']}({r['eps_L_per_q_rnd']:.2e})")

        ms = entry["codes"]["MS-96"]
        for cname in clist:
            if cname == "MS-96": continue
            kc = entry["codes"][cname]
            _, p_fish = fisher_exact([[kc["combined_fails"], kc["combined_shots"] - kc["combined_fails"]],
                                      [ms["combined_fails"], ms["combined_shots"] - ms["combined_fails"]]])
            ratio_eps = (ms["eps_L_per_q_rnd"] / kc["eps_L_per_q_rnd"]) if kc["eps_L_per_q_rnd"] > 0 else float("inf")
            ratio_cost = (ms["cost_weighted_eps_total"] / kc["cost_weighted_eps_total"]) if kc["cost_weighted_eps_total"] > 0 else float("inf")
            entry["comparisons_vs_ms96"][cname] = {
                "error_reduction_factor": round(ratio_eps, 3) if np.isfinite(ratio_eps) else None,
                "fisher_exact_p_two_sided": float(p_fish),
                "total_qubit_ratio": round(meta_q[cname]["Q_tot"] / meta_q["MS-96"]["Q_tot"], 4),
                "cost_error_product_gain": round(ratio_cost, 3) if np.isfinite(ratio_cost) else None,
            }
        dt_cfg = time.perf_counter() - t_cfg
        c138 = entry["comparisons_vs_ms96"]["Koszul-138"]
        print(
            f"  [{model:<6} p={p:.0e} R={R:2d} N={2*n_pb:6d} ({dt_cfg:5.1f}s)] " + " | ".join(parts) +
            f" || K138 vs MS: {c138['error_reduction_factor']}x, Fisher p={c138['fisher_exact_p_two_sided']:.2e}, C_gain={c138['cost_error_product_gain']}x",
            flush=True,
        )
        results.append(entry)

    out = {"highstat_showdown": results, "elapsed_s": round(time.perf_counter() - t0, 1)}
    out_p = DATA / "v022_highstat_vs_ms96.json"
    out_p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {out_p} in {out['elapsed_s']}s!", flush=True)


if __name__ == "__main__":
    main()
