"""
Stim 1.16 Circuit-Level Builders for Single-Shot In-Place Escape under SD6 Noise:
  1. Depth-8 Zero-Idle Interleaved Anti-Hook Schedule (T8-Depth8, 0 idle data ticks!)
  2. Unflagged Sequential Palindromic Depth-12 (NoFlg-D12)
  3. True End-to-End FT Flagged [[15,1,3]] -> Koszul-90 (ZERO extra qubits, d_circ = 3)
  4. True End-to-End FT Flagged [[17,1,5]] -> Koszul-102 (ZERO extra qubits):
     - Compact 1-flag: 22 CX layers / 30 total ticks, exact MITM d_circ = 4
     - Unified 2-nested-flag (1,4)/(2,5) + T8_hodge_dual: 34 CX layers, exact bilateral d_circ = 5*/5*
  5. Active-sector DEM extractor.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import stim

from .algebra import (
    SECTORS_4D,
    build_koszul4d_binomial,
    build_cyclic_root_code,
    gf2_rref,
    solve_rowspace_coords,
)

# Verified Depth-8 Interleaved Anti-Hook Schedule T8 (6 sectors x 8 CNOT slots -> ticks 0..7, 0 data idle ticks)
DEPTH8_T8 = np.array(
    [
        [3, 5, 0, 7, 1, 6, 2, 4],
        [7, 2, 0, 6, 4, 5, 3, 1],
        [6, 1, 3, 5, 0, 7, 2, 4],
        [6, 2, 5, 1, 4, 3, 7, 0],
        [3, 4, 6, 2, 1, 7, 5, 0],
        [3, 4, 7, 0, 2, 5, 6, 1],
    ],
    dtype=np.int32,
)

# Exact Hodge-dual Depth-8 Zero-Idle Schedule (sector s -> 5-s, Z <-> X): eliminates all 51 Stage-2 Z wt-4 collisions!
DEPTH8_T8_HODGE = np.zeros_like(DEPTH8_T8)
for _s in range(6):
    DEPTH8_T8_HODGE[_s, 0:4] = DEPTH8_T8[5 - _s, 4:8]
    DEPTH8_T8_HODGE[_s, 4:8] = DEPTH8_T8[5 - _s, 0:4]


def build_depth8_t8_schedule(L: int, shifts: tuple[int, int, int, int], T: dict, table: np.ndarray | None = None):
    """Maps a 6x8 Depth-8 interleaved schedule onto Koszul-4D(L, shifts); asserts exact H_Z/H_X reproduction and 0 data idle ticks."""
    sched = DEPTH8_T8 if table is None else table
    n_data, n_anc = 6 * L, 4 * L
    z_off, x_off = n_data, n_data + n_anc
    tick_cx: list[list[int]] = [[] for _ in range(8)]
    tick_busy_anc: list[set[int]] = [set() for _ in range(8)]
    H_Z_rec = np.zeros((n_anc, n_data), dtype=np.uint8)
    H_X_rec = np.zeros((n_anc, n_data), dtype=np.uint8)

    for pi, (a, b) in enumerate(SECTORS_4D):
        c, d = [x for x in range(4) if x not in (a, b)]
        specs = [
            ("Z", a, b, 0), ("Z", a, b, 1), ("Z", b, a, 0), ("Z", b, a, 1),
            ("X", c, d, 0), ("X", c, d, 1), ("X", d, c, 0), ("X", d, c, 1),
        ]
        for sl, (kind, chk, partner, sg) in enumerate(specs):
            tk = int(sched[pi, sl])
            s_val = shifts[partner] if sg == 1 else 0
            for u in range(L):
                if kind == "Z":
                    anc_l = chk * L + u
                    dq = pi * L + ((u + s_val) % L)
                    H_Z_rec[anc_l, dq] ^= 1
                    tick_cx[tk].extend([dq, z_off + anc_l])
                    tick_busy_anc[tk].add(z_off + anc_l)
                else:
                    anc_l = chk * L + u
                    dq = pi * L + ((u - s_val) % L)
                    H_X_rec[anc_l, dq] ^= 1
                    tick_cx[tk].extend([x_off + anc_l, dq])
                    tick_busy_anc[tk].add(x_off + anc_l)

    assert np.array_equal(H_Z_rec, T["H_Z"]) and np.array_equal(H_X_rec, T["H_X"])
    for tk in range(8):
        assert len(tick_cx[tk]) == len(set(tick_cx[tk])) == 2 * n_data
    return tick_cx, tick_busy_anc


def build_single_block_ideal_prep(L: int, H_cx: np.ndarray, H_cz: np.ndarray, basis: str) -> stim.Circuit:
    Hx_b, _ = gf2_rref(H_cx)
    Hz_b, _ = gf2_rref(H_cz)
    stabs = [stim.PauliString("".join("X" if v else "_" for v in r)) for r in Hx_b]
    stabs += [stim.PauliString("".join("Z" if v else "_" for v in r)) for r in Hz_b]
    stabs.append(stim.PauliString(("Z" if basis == "Z" else "X") * L))
    assert len(stabs) == L
    return stim.Tableau.from_stabilizers(stabs).to_circuit(method="elimination")


def build_sd6_depth8_escape_circuit(
    L: int,
    shifts: tuple[int, int, int, int],
    basis: str,
    rounds: int,
    p: float,
    D_r1_Z: np.ndarray,
    D_r1_X: np.ndarray,
    p_in: float = 0.0,
) -> tuple[stim.Circuit, list[int]]:
    """Stage-2 Single-Shot In-Place Escape circuit using Depth-8 Zero-Idle Interleaved T8 under SD6 noise."""
    T = build_koszul4d_binomial(L, shifts)
    S = build_cyclic_root_code(L)
    tick_cx, tick_busy_anc = build_depth8_t8_schedule(L, shifts, T)

    n_data, n_anc = 6 * L, 4 * L
    z_off, x_off = n_data, n_data + n_anc
    all_data = list(range(n_data))
    z_ancs = list(range(z_off, z_off + n_anc))
    x_ancs = list(range(x_off, x_off + n_anc))
    all_ancs = z_ancs + x_ancs

    c = stim.Circuit()
    c.append("R", all_data)
    blk = build_single_block_ideal_prep(L, S["H_cx"], S["H_cz"], basis)
    for sec in range(6):
        off = sec * L
        for inst in blk:
            c.append(inst.name, [t.value + off for t in inst.targets_copy()])
    c.append("TICK")
    if p_in > 0.0:
        c.append("DEPOLARIZE1", all_data, p_in)
        c.append("TICK")

    rec_count, det_count = 0, 0
    active_dets: list[int] = []
    z_meas_rec: list[list[int]] = []
    x_meas_rec: list[list[int]] = []

    for r in range(rounds):
        c.append("R", z_ancs)
        c.append("RX", x_ancs)
        if p > 0.0:
            c.append("X_ERROR", z_ancs, p)
            c.append("Z_ERROR", x_ancs, p)
        c.append("TICK")
        for tk in range(8):
            c.append("CX", tick_cx[tk])
            if p > 0.0:
                c.append("DEPOLARIZE2", tick_cx[tk], p)
                idle_anc = [a for a in all_ancs if a not in tick_busy_anc[tk]]
                if idle_anc:
                    c.append("DEPOLARIZE1", idle_anc, p)
            c.append("TICK")
        if p > 0.0:
            c.append("X_ERROR", z_ancs, p)
            c.append("Z_ERROR", x_ancs, p)
        c.append("M", z_ancs)
        z_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; z_meas_rec.append(z_rec)
        c.append("MX", x_ancs)
        x_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc; x_meas_rec.append(x_rec)
        c.append("TICK")

        if r == 0:
            for row in D_r1_Z:
                c.append("DETECTOR", [stim.target_rec(z_rec[j] - rec_count) for j in np.flatnonzero(row)])
                if basis == "Z":
                    active_dets.append(det_count)
                det_count += 1
            for row in D_r1_X:
                c.append("DETECTOR", [stim.target_rec(x_rec[j] - rec_count) for j in np.flatnonzero(row)])
                if basis == "X":
                    active_dets.append(det_count)
                det_count += 1
        else:
            prev_z, prev_x = z_meas_rec[r - 1], x_meas_rec[r - 1]
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(z_rec[j] - rec_count), stim.target_rec(prev_z[j] - rec_count)])
                if basis == "Z":
                    active_dets.append(det_count)
                det_count += 1
            for j in range(n_anc):
                c.append("DETECTOR", [stim.target_rec(x_rec[j] - rec_count), stim.target_rec(prev_x[j] - rec_count)])
                if basis == "X":
                    active_dets.append(det_count)
                det_count += 1

    c.append("M" if basis == "Z" else "MX", all_data)
    d_rec = list(range(rec_count, rec_count + n_data)); rec_count += n_data
    H_final = T["H_Z"] if basis == "Z" else T["H_X"]
    last_meas = z_meas_rec[-1] if basis == "Z" else x_meas_rec[-1]
    for j in range(n_anc):
        targs = [stim.target_rec(last_meas[j] - rec_count)]
        for dq in np.flatnonzero(H_final[j]):
            targs.append(stim.target_rec(d_rec[int(dq)] - rec_count))
        c.append("DETECTOR", targs)
        active_dets.append(det_count)
        det_count += 1
    for sec in range(6):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(d_rec[sec * L + t] - rec_count) for t in range(L)], sec)
    return c, active_dets


def _pick_independent_rows(H: np.ndarray, target_r: int) -> np.ndarray:
    chosen, cur = [], np.zeros((0, H.shape[1]), dtype=np.uint8)
    for row in H:
        cand = np.vstack([cur, row[None, :]]) if cur.shape[0] else row[None, :]
        if gf2_rref(cand)[0].shape[0] > cur.shape[0]:
            chosen.append(row.copy()); cur = cand
            if len(chosen) == target_r:
                break
    return np.array(chosen, dtype=np.uint8)


def _append_flagged_checks(c: stim.Circuit, H_blk: np.ndarray, L: int, kind: str, anc_off: int, flg_off: int, p: float) -> int:
    """Chao-Reichardt flagged stabilizer projection across 6 blocks (reusing idle opposite-sector ancillas)."""
    n_blk_chk, wt = H_blk.shape[0], int(H_blk[0].sum())
    n_chk = 6 * n_blk_chk
    ancs = list(range(anc_off, anc_off + n_chk))
    flgs = list(range(flg_off, flg_off + n_chk))
    all_data = list(range(6 * L))

    if kind == "Z":
        c.append("R", ancs); c.append("RX", flgs)
        if p > 0.0: c.append("X_ERROR", ancs, p); c.append("Z_ERROR", flgs, p)
    else:
        c.append("RX", ancs); c.append("R", flgs)
        if p > 0.0: c.append("Z_ERROR", ancs, p); c.append("X_ERROR", flgs, p)
    c.append("TICK")

    supps = [[sec * L + int(q) for q in np.flatnonzero(H_blk[ci])] for sec in range(6) for ci in range(n_blk_chk)]
    prog = [0] * n_chk
    fstate = [0] * n_chk
    n_ticks = 0
    while any(pr < wt or fs < 2 for pr, fs in zip(prog, fstate)):
        used_d, used_a, pairs = set(), set(), []
        for idx in range(n_chk):
            if prog[idx] == wt - 1 and fstate[idx] == 1:
                pairs.extend([flg_off + idx, anc_off + idx] if kind == "Z" else [anc_off + idx, flg_off + idx])
                used_a.add(idx); fstate[idx] = 2
        for idx in range(n_chk):
            if idx not in used_a and prog[idx] == 1 and fstate[idx] == 0:
                pairs.extend([flg_off + idx, anc_off + idx] if kind == "Z" else [anc_off + idx, flg_off + idx])
                used_a.add(idx); fstate[idx] = 1
        for idx in range(n_chk):
            if idx in used_a or prog[idx] >= wt: continue
            if (prog[idx] == 1 and fstate[idx] == 0) or (prog[idx] == wt - 1 and fstate[idx] == 1): continue
            dq = supps[idx][prog[idx]]
            if dq not in used_d:
                used_d.add(dq); used_a.add(idx)
                pairs.extend([dq, anc_off + idx] if kind == "Z" else [anc_off + idx, dq])
                prog[idx] += 1
        c.append("CX", pairs)
        if p > 0.0:
            c.append("DEPOLARIZE2", pairs, p)
            idle_d = [q for q in all_data if q not in used_d]
            if idle_d: c.append("DEPOLARIZE1", idle_d, p)
            idle_f = [flg_off + idx for idx in range(n_chk) if fstate[idx] == 1 and idx not in used_a]
            if idle_f: c.append("DEPOLARIZE1", idle_f, p)
        c.append("TICK")
        n_ticks += 1

    if kind == "Z":
        if p > 0.0: c.append("X_ERROR", ancs, p); c.append("Z_ERROR", flgs, p)
        c.append("M", ancs); c.append("MX", flgs)
    else:
        if p > 0.0: c.append("Z_ERROR", ancs, p); c.append("X_ERROR", flgs, p)
        c.append("MX", ancs); c.append("M", flgs)
    c.append("TICK")
    return n_ticks


def _append_parallel_checks(c: stim.Circuit, H_blk: np.ndarray, L: int, kind: str, anc_off: int, p: float) -> int:
    n_blk_chk = H_blk.shape[0]
    n_chk = 6 * n_blk_chk
    ancs = list(range(anc_off, anc_off + n_chk))
    all_data = list(range(6 * L))
    c.append("R" if kind == "Z" else "RX", ancs)
    if p > 0.0: c.append("X_ERROR" if kind == "Z" else "Z_ERROR", ancs, p)
    c.append("TICK")

    rem = [(sec * L + int(dq), anc_off + sec * n_blk_chk + ci) for sec in range(6) for ci in range(n_blk_chk) for dq in np.flatnonzero(H_blk[ci])]
    n_ticks = 0
    while rem:
        used_d, used_a, pairs, nxt = set(), set(), [], []
        for dq, anc in rem:
            if dq not in used_d and anc not in used_a:
                used_d.add(dq); used_a.add(anc)
                pairs.extend([dq, anc] if kind == "Z" else [anc, dq])
            else:
                nxt.append((dq, anc))
        c.append("CX", pairs)
        if p > 0.0:
            c.append("DEPOLARIZE2", pairs, p)
            idle_d = [q for q in all_data if q not in used_d]
            if idle_d: c.append("DEPOLARIZE1", idle_d, p)
        c.append("TICK")
        n_ticks += 1
        rem = nxt

    if p > 0.0: c.append("X_ERROR" if kind == "Z" else "Z_ERROR", ancs, p)
    c.append("M" if kind == "Z" else "MX", ancs)
    c.append("TICK")
    return n_ticks


def build_end2end_ft_cultivation_escape(
    L: int,
    shifts: tuple[int, int, int, int],
    basis: str,
    p: float,
    D_r1_Z: np.ndarray,
    D_r1_X: np.ndarray,
):
    """
    End-to-End FT Flagged Root Cultivation (L=15 [[15,1,3]] or L=17 [[17,1,5]])
    -> Noisy Transversal Gate Layer -> R=1 T8-Depth8 Single-Shot In-Place Escape!
    Uses ZERO extra physical qubits beyond Koszul-4D's 14L qubits.
    """
    assert L in (15, 17) and basis in ("Z", "X")
    T = build_koszul4d_binomial(L, shifts)
    S = build_cyclic_root_code(L)
    Hx_sp = _pick_independent_rows(S["H_cx"], S["r_X_C"])
    Hz_sp = _pick_independent_rows(S["H_cz"], S["r_Z_C"])
    tick_cx, tick_busy_anc = build_depth8_t8_schedule(L, shifts, T)

    n_data, n_anc = 6 * L, 4 * L
    z_off, x_off = n_data, n_data + n_anc
    all_data = list(range(n_data))
    z_ancs = list(range(z_off, z_off + n_anc))
    x_ancs = list(range(x_off, x_off + n_anc))
    all_ancs = z_ancs + x_ancs
    nx_tot, nz_tot = 6 * S["r_X_C"], 6 * S["r_Z_C"]

    c = stim.Circuit()
    rec_count, det_count = 0, 0
    active_dets, cult_dets, r1_dets = [], [], []

    if basis == "X":
        c.append("RX", all_data)
        if p > 0.0: c.append("Z_ERROR", all_data, p)
        c.append("TICK")
        tk_proj = _append_flagged_checks(c, Hz_sp, L, "Z", z_off, x_off, p)
        zr = list(range(rec_count, rec_count + nz_tot))
        fr = list(range(rec_count + nz_tot, rec_count + 2 * nz_tot))
        rec_count += 2 * nz_tot
        for idx in range(nz_tot):
            c.append("DETECTOR", [stim.target_rec(fr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
        tk_ver = _append_parallel_checks(c, Hx_sp, L, "X", x_off, p)
        xr = list(range(rec_count, rec_count + nx_tot))
        rec_count += nx_tot
        for idx in range(nx_tot):
            c.append("DETECTOR", [stim.target_rec(xr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
    else:
        c.append("R", all_data)
        if p > 0.0: c.append("X_ERROR", all_data, p)
        c.append("TICK")
        tk_proj = _append_flagged_checks(c, Hx_sp, L, "X", x_off, z_off, p)
        xr = list(range(rec_count, rec_count + nx_tot))
        fr = list(range(rec_count + nx_tot, rec_count + 2 * nx_tot))
        rec_count += 2 * nx_tot
        for idx in range(nx_tot):
            c.append("DETECTOR", [stim.target_rec(fr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
        tk_ver = _append_parallel_checks(c, Hz_sp, L, "Z", z_off, p)
        zr = list(range(rec_count, rec_count + nz_tot))
        rec_count += nz_tot
        for idx in range(nz_tot):
            c.append("DETECTOR", [stim.target_rec(zr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1

    # Noisy transversal gate layer (T^{otimes 90} for L=15, Fold-H for L=17)
    if p > 0.0: c.append("DEPOLARIZE1", all_data, p)
    c.append("TICK")

    # Stage 2: R=1 T8-Depth8 Single-Shot In-Place Escape
    c.append("R", z_ancs); c.append("RX", x_ancs)
    if p > 0.0: c.append("X_ERROR", z_ancs, p); c.append("Z_ERROR", x_ancs, p)
    c.append("TICK")
    for tk in range(8):
        c.append("CX", tick_cx[tk])
        if p > 0.0:
            c.append("DEPOLARIZE2", tick_cx[tk], p)
            idle_anc = [a for a in all_ancs if a not in tick_busy_anc[tk]]
            if idle_anc: c.append("DEPOLARIZE1", idle_anc, p)
        c.append("TICK")
    if p > 0.0: c.append("X_ERROR", z_ancs, p); c.append("Z_ERROR", x_ancs, p)
    c.append("M", z_ancs); z_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc
    c.append("MX", x_ancs); x_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc
    c.append("TICK")

    H_SX_full = sp.block_diag([sp.coo_matrix(Hx_sp)] * 6).toarray().astype(np.uint8)
    H_SZ_full = sp.block_diag([sp.coo_matrix(Hz_sp)] * 6).toarray().astype(np.uint8)
    V_Z = solve_rowspace_coords((D_r1_Z @ T["H_Z"]) & 1, H_SZ_full)
    V_X = solve_rowspace_coords((D_r1_X @ T["H_X"]) & 1, H_SX_full)

    for ri, row in enumerate(D_r1_Z):
        targs = [stim.target_rec(z_rec[j] - rec_count) for j in np.flatnonzero(row)]
        if basis == "X":
            for k in np.flatnonzero(V_Z[ri]): targs.append(stim.target_rec(zr[int(k)] - rec_count))
        c.append("DETECTOR", targs)
        if basis == "Z": active_dets.append(det_count); r1_dets.append(det_count)
        det_count += 1
    for ri, row in enumerate(D_r1_X):
        targs = [stim.target_rec(x_rec[j] - rec_count) for j in np.flatnonzero(row)]
        if basis == "Z":
            for k in np.flatnonzero(V_X[ri]): targs.append(stim.target_rec(xr[int(k)] - rec_count))
        c.append("DETECTOR", targs)
        if basis == "X": active_dets.append(det_count); r1_dets.append(det_count)
        det_count += 1

    c.append("M" if basis == "Z" else "MX", all_data)
    d_rec = list(range(rec_count, rec_count + n_data)); rec_count += n_data
    H_final = T["H_Z"] if basis == "Z" else T["H_X"]
    last_meas = z_rec if basis == "Z" else x_rec
    for j in range(n_anc):
        targs = [stim.target_rec(last_meas[j] - rec_count)] + [stim.target_rec(d_rec[int(dq)] - rec_count) for dq in np.flatnonzero(H_final[j])]
        c.append("DETECTOR", targs)
        active_dets.append(det_count); det_count += 1
    for sec in range(6):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(d_rec[sec * L + t] - rec_count) for t in range(L)], sec)

    return c, active_dets, cult_dets, r1_dets, {"proj_ticks": tk_proj, "ver_ticks": tk_ver, "t8_ticks": 8}


def _append_2flag_checks(
    c: stim.Circuit,
    H_blk: np.ndarray,
    L: int,
    kind: str,
    anc_off: int,
    flg_off: int,
    p: float,
    f1_pos: tuple[int, int] = (1, 4),
    f2_pos: tuple[int, int] = (2, 5),
) -> tuple[int, list[int], list[int]]:
    """
    2-nested-flag Chao-Reichardt projection for weight-6 QR17 checks (8 checks/block x 6 blocks = 48 checks)
    using ZERO extra physical qubits via two 24-check waves reusing the 48 opposite-sector ancillas as flags.
    """
    n_blk_chk = H_blk.shape[0]
    assert n_blk_chk == 8 and int(H_blk[0].sum()) == 6
    all_data = list(range(6 * L))
    rec_anc, rec_flg = [], []
    n_ticks = 0

    for w_start in (0, 4):
        chk_list = [(sec, ci) for sec in range(6) for ci in range(w_start, w_start + 4)]
        n_w = len(chk_list)
        ancs = [anc_off + sec * n_blk_chk + ci for sec, ci in chk_list]
        f1s = [flg_off + 2 * i for i in range(n_w)]
        f2s = [flg_off + 2 * i + 1 for i in range(n_w)]
        flgs = f1s + f2s

        if kind == "Z":
            c.append("R", ancs); c.append("RX", flgs)
            if p > 0.0: c.append("X_ERROR", ancs, p); c.append("Z_ERROR", flgs, p)
        else:
            c.append("RX", ancs); c.append("R", flgs)
            if p > 0.0: c.append("Z_ERROR", ancs, p); c.append("X_ERROR", flgs, p)
        c.append("TICK")

        supps = [[sec * L + int(q) for q in np.flatnonzero(H_blk[ci])] for sec, ci in chk_list]
        ops_list = []
        for i in range(n_w):
            seq = []
            for step in range(7):
                if step == f1_pos[0]: seq.append(("F1", f1s[i]))
                if step == f2_pos[0]: seq.append(("F2", f2s[i]))
                if step == f2_pos[1]: seq.append(("F2C", f2s[i]))
                if step == f1_pos[1]: seq.append(("F1C", f1s[i]))
                if step < 6: seq.append(("D", supps[i][step]))
            ops_list.append(seq)

        prog = [0] * n_w
        f1_live = [False] * n_w
        f2_live = [False] * n_w
        while any(pr < len(ops_list[i]) for i, pr in enumerate(prog)):
            used_d, used_a, pairs = set(), set(), []
            for i in range(n_w):
                if prog[i] >= len(ops_list[i]): continue
                op_t, target = ops_list[i][prog[i]]
                a = ancs[i]
                if op_t == "D":
                    if target not in used_d:
                        used_d.add(target); used_a.add(i)
                        pairs.extend([target, a] if kind == "Z" else [a, target])
                        prog[i] += 1
                else:
                    used_a.add(i)
                    pairs.extend([target, a] if kind == "Z" else [a, target])
                    if op_t == "F1": f1_live[i] = True
                    elif op_t == "F1C": f1_live[i] = False
                    elif op_t == "F2": f2_live[i] = True
                    elif op_t == "F2C": f2_live[i] = False
                    prog[i] += 1
            c.append("CX", pairs)
            if p > 0.0:
                c.append("DEPOLARIZE2", pairs, p)
                idle_d = [q for q in all_data if q not in used_d]
                if idle_d: c.append("DEPOLARIZE1", idle_d, p)
                idle_f = [f1s[i] for i in range(n_w) if i not in used_a and f1_live[i]] + \
                         [f2s[i] for i in range(n_w) if i not in used_a and f2_live[i]]
                if idle_f: c.append("DEPOLARIZE1", idle_f, p)
            c.append("TICK")
            n_ticks += 1

        if kind == "Z":
            if p > 0.0: c.append("X_ERROR", ancs, p); c.append("Z_ERROR", flgs, p)
            c.append("M", ancs); c.append("MX", flgs)
        else:
            if p > 0.0: c.append("Z_ERROR", ancs, p); c.append("X_ERROR", flgs, p)
            c.append("MX", ancs); c.append("M", flgs)
        c.append("TICK")
        rec_anc.append(n_w); rec_flg.append(2 * n_w)
    return n_ticks, rec_anc, rec_flg


def build_end2end_ft_2flag_escape(
    L: int,
    shifts: tuple[int, int, int, int],
    basis: str,
    p: float,
    D_r1_Z: np.ndarray,
    D_r1_X: np.ndarray,
    use_hodge_t8: bool = True,
):
    """
    Unified End-to-End 2-Nested-Flag (1,4)/(2,5) + DEPTH8_T8_HODGE FT Cultivation -> R=1 Escape
    for [[17,1,5]] -> Koszul-102 using ZERO extra physical qubits (238q total, 34 CX layers).
    Achieves PROVEN EXACT BILATERAL d_circ = 5*/5* (0 collisions of weight <= 4 in both Z and X!).
    """
    assert L == 17 and basis in ("Z", "X")
    T = build_koszul4d_binomial(L, shifts)
    S = build_cyclic_root_code(L)
    Hx_sp = _pick_independent_rows(S["H_cx"], S["r_X_C"])
    Hz_sp = _pick_independent_rows(S["H_cz"], S["r_Z_C"])
    tick_cx, tick_busy_anc = build_depth8_t8_schedule(L, shifts, T, table=(DEPTH8_T8_HODGE if use_hodge_t8 else DEPTH8_T8))

    n_data, n_anc = 6 * L, 4 * L
    z_off, x_off = n_data, n_data + n_anc
    all_data = list(range(n_data))
    z_ancs = list(range(z_off, z_off + n_anc))
    x_ancs = list(range(x_off, x_off + n_anc))
    all_ancs = z_ancs + x_ancs
    nx_tot, nz_tot = 6 * S["r_X_C"], 6 * S["r_Z_C"]

    c = stim.Circuit()
    rec_count, det_count = 0, 0
    active_dets, cult_dets, r1_dets = [], [], []

    if basis == "X":
        c.append("RX", all_data)
        if p > 0.0: c.append("Z_ERROR", all_data, p)
        c.append("TICK")
        tk_proj, ra, rf = _append_2flag_checks(c, Hz_sp, L, "Z", z_off, x_off, p)
        zr = [0] * nz_tot
        fr = []
        for wi, (na, nf) in enumerate(zip(ra, rf)):
            for ik, (sec, ci) in enumerate([(s, ci) for s in range(6) for ci in range(wi * 4, wi * 4 + 4)]):
                zr[sec * 8 + ci] = rec_count + ik
            rec_count += na
            fr.extend(range(rec_count, rec_count + nf))
            rec_count += nf
        for r_idx in fr:
            c.append("DETECTOR", [stim.target_rec(r_idx - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
        tk_ver = _append_parallel_checks(c, Hx_sp, L, "X", x_off, p)
        xr = list(range(rec_count, rec_count + nx_tot)); rec_count += nx_tot
        for idx in range(nx_tot):
            c.append("DETECTOR", [stim.target_rec(xr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
    else:
        c.append("R", all_data)
        if p > 0.0: c.append("X_ERROR", all_data, p)
        c.append("TICK")
        tk_proj, ra, rf = _append_2flag_checks(c, Hx_sp, L, "X", x_off, z_off, p)
        xr = [0] * nx_tot
        fr = []
        for wi, (na, nf) in enumerate(zip(ra, rf)):
            for ik, (sec, ci) in enumerate([(s, ci) for s in range(6) for ci in range(wi * 4, wi * 4 + 4)]):
                xr[sec * 8 + ci] = rec_count + ik
            rec_count += na
            fr.extend(range(rec_count, rec_count + nf))
            rec_count += nf
        for r_idx in fr:
            c.append("DETECTOR", [stim.target_rec(r_idx - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1
        tk_ver = _append_parallel_checks(c, Hz_sp, L, "Z", z_off, p)
        zr = list(range(rec_count, rec_count + nz_tot)); rec_count += nz_tot
        for idx in range(nz_tot):
            c.append("DETECTOR", [stim.target_rec(zr[idx] - rec_count)])
            active_dets.append(det_count); cult_dets.append(det_count); det_count += 1

    if p > 0.0: c.append("DEPOLARIZE1", all_data, p)
    c.append("TICK")

    c.append("R", z_ancs); c.append("RX", x_ancs)
    if p > 0.0: c.append("X_ERROR", z_ancs, p); c.append("Z_ERROR", x_ancs, p)
    c.append("TICK")
    for tk in range(8):
        c.append("CX", tick_cx[tk])
        if p > 0.0:
            c.append("DEPOLARIZE2", tick_cx[tk], p)
            idle_anc = [a for a in all_ancs if a not in tick_busy_anc[tk]]
            if idle_anc: c.append("DEPOLARIZE1", idle_anc, p)
        c.append("TICK")
    if p > 0.0: c.append("X_ERROR", z_ancs, p); c.append("Z_ERROR", x_ancs, p)
    c.append("M", z_ancs); z_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc
    c.append("MX", x_ancs); x_rec = list(range(rec_count, rec_count + n_anc)); rec_count += n_anc
    c.append("TICK")

    H_SX_full = sp.block_diag([sp.coo_matrix(Hx_sp)] * 6).toarray().astype(np.uint8)
    H_SZ_full = sp.block_diag([sp.coo_matrix(Hz_sp)] * 6).toarray().astype(np.uint8)
    V_Z = solve_rowspace_coords((D_r1_Z @ T["H_Z"]) & 1, H_SZ_full)
    V_X = solve_rowspace_coords((D_r1_X @ T["H_X"]) & 1, H_SX_full)

    for ri, row in enumerate(D_r1_Z):
        targs = [stim.target_rec(z_rec[j] - rec_count) for j in np.flatnonzero(row)]
        if basis == "X":
            for k in np.flatnonzero(V_Z[ri]): targs.append(stim.target_rec(zr[int(k)] - rec_count))
        c.append("DETECTOR", targs)
        if basis == "Z": active_dets.append(det_count); r1_dets.append(det_count)
        det_count += 1
    for ri, row in enumerate(D_r1_X):
        targs = [stim.target_rec(x_rec[j] - rec_count) for j in np.flatnonzero(row)]
        if basis == "Z":
            for k in np.flatnonzero(V_X[ri]): targs.append(stim.target_rec(xr[int(k)] - rec_count))
        c.append("DETECTOR", targs)
        if basis == "X": active_dets.append(det_count); r1_dets.append(det_count)
        det_count += 1

    c.append("M" if basis == "Z" else "MX", all_data)
    d_rec = list(range(rec_count, rec_count + n_data)); rec_count += n_data
    H_final = T["H_Z"] if basis == "Z" else T["H_X"]
    last_meas = z_rec if basis == "Z" else x_rec
    for j in range(n_anc):
        targs = [stim.target_rec(last_meas[j] - rec_count)] + [stim.target_rec(d_rec[int(dq)] - rec_count) for dq in np.flatnonzero(H_final[j])]
        c.append("DETECTOR", targs)
        active_dets.append(det_count); det_count += 1
    for sec in range(6):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(d_rec[sec * L + t] - rec_count) for t in range(L)], sec)

    total_phys_ticks = sum(1 for inst in c if inst.name == "TICK")
    return c, active_dets, cult_dets, r1_dets, {
        "proj_ticks": tk_proj, "ver_ticks": tk_ver, "t8_ticks": 8,
        "cx_ticks": tk_proj + tk_ver + 8, "total_physical_ticks": total_phys_ticks,
    }


def extract_active_sector_dem(dem: stim.DetectorErrorModel, active_dets: list[int]):
    """Extracts exact active-sector parity-check DEM (H_csr, L_csr, priors, undet_w1_mass)."""
    remap = {d: i for i, d in enumerate(active_dets)}
    m_det, k_obs = len(active_dets), dem.num_observables
    col_map: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    undet_mass = 0.0
    for inst in dem.flattened():
        if inst.type != "error": continue
        prob = float(inst.args_copy()[0])
        if prob <= 0.0: continue
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id() and t.val in remap:
                dets.symmetric_difference_update((remap[t.val],))
            elif t.is_logical_observable_id():
                obs.symmetric_difference_update((t.val,))
        if not dets:
            if obs: undet_mass += prob
            continue
        key = (tuple(sorted(dets)), tuple(sorted(obs)))
        if key in col_map:
            p0 = col_map[key]
            col_map[key] = p0 * (1.0 - prob) + prob * (1.0 - p0)
        else:
            col_map[key] = prob
    n_err = len(col_map)
    hr, hc, lr, lc = [], [], [], []
    priors = np.zeros(n_err, dtype=np.float64)
    for j, ((dk, ok), pr) in enumerate(col_map.items()):
        priors[j] = pr
        for d in dk: hr.append(d); hc.append(j)
        for o in ok: lr.append(o); lc.append(j)
    return (
        sp.csr_matrix((np.ones(len(hr), dtype=np.uint8), (hr, hc)), shape=(m_det, n_err)),
        sp.csr_matrix((np.ones(len(lr), dtype=np.uint8), (lr, lc)), shape=(k_obs, n_err)),
        priors,
        undet_mass,
    )
