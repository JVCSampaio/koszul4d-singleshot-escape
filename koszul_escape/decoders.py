"""
100% Open-Source Reproducible Decoder Wrappers:
  - External `ldpc` BpOsdDecoder (ms-serial, max_iter=100, OSD_CS order 10)
  - External `ldpc` BpLsdDecoder (ms-parallel, max_iter=50, LSD_CS order 7)
  - Optional public Apache-2.0 `koszul4d-qec` v0.3.1 Simd8RelayDecimDecoder (0.00% OSD)
"""
from __future__ import annotations

import math
import time
from typing import Optional
import numpy as np
import scipy.sparse as sp
from ldpc.bposd_decoder import BpOsdDecoder
from ldpc.bplsd_decoder import BpLsdDecoder


def wilson_ci(fails: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    p = fails / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [max(0.0, center - half), min(1.0, center + half)]


def decode_bposd_cs10_serial(
    H_csr: sp.csr_matrix,
    L_csr: sp.csr_matrix,
    priors: np.ndarray,
    dets: np.ndarray,
    obs: np.ndarray,
    max_iter: int = 100,
    osd_order: int = 10,
) -> dict:
    dec = BpOsdDecoder(
        H_csr, error_channel=priors.tolist(),
        bp_method="ms", ms_scaling_factor=0.625, schedule="serial",
        max_iter=max_iter, osd_method="OSD_CS", osd_order=osd_order,
    )
    n_shots, n_err = dets.shape[0], H_csr.shape[1]
    nz = np.flatnonzero(np.any(dets, axis=1))
    e_hat = np.zeros((n_shots, n_err), dtype=np.uint8)
    lats = np.zeros(n_shots, dtype=np.float64)
    t0 = time.perf_counter()
    for sh in nz:
        ts = time.perf_counter()
        e_hat[sh] = dec.decode(dets[sh])
        lats[sh] = (time.perf_counter() - ts) * 1e6
    wall_ms = (time.perf_counter() - t0) * 1e3
    err = ((L_csr @ e_hat.T) % 2).T != obs
    bf = int(np.sum(np.any(err, axis=1)))
    lf = int(np.sum(err))
    return {
        "n_shots": n_shots, "block_fails": bf, "logical_fails": lf,
        "pL_block": bf / n_shots, "ci95_block": wilson_ci(bf, n_shots),
        "pL_per_logical": lf / (obs.shape[1] * n_shots),
        "p50_p99_us": [round(float(np.percentile(lats, 50)), 1), round(float(np.percentile(lats, 99)), 1)],
        "wall_ms": round(wall_ms, 1),
    }


def decode_bplsd_cs7_parallel(
    H_csr: sp.csr_matrix,
    L_csr: sp.csr_matrix,
    priors: np.ndarray,
    dets: np.ndarray,
    obs: np.ndarray,
    max_iter: int = 50,
    lsd_order: int = 7,
) -> dict:
    dec = BpLsdDecoder(
        H_csr, error_channel=priors.tolist(),
        bp_method="ms", ms_scaling_factor=0.625, schedule="parallel",
        max_iter=max_iter, lsd_method="LSD_CS", lsd_order=lsd_order,
    )
    n_shots, n_err = dets.shape[0], H_csr.shape[1]
    nz = np.flatnonzero(np.any(dets, axis=1))
    e_hat = np.zeros((n_shots, n_err), dtype=np.uint8)
    lats = np.zeros(n_shots, dtype=np.float64)
    t0 = time.perf_counter()
    for sh in nz:
        ts = time.perf_counter()
        e_hat[sh] = dec.decode(dets[sh])
        lats[sh] = (time.perf_counter() - ts) * 1e6
    wall_ms = (time.perf_counter() - t0) * 1e3
    err = ((L_csr @ e_hat.T) % 2).T != obs
    bf = int(np.sum(np.any(err, axis=1)))
    return {
        "n_shots": n_shots, "block_fails": bf,
        "pL_block": bf / n_shots, "ci95_block": wilson_ci(bf, n_shots),
        "p50_p99_us": [round(float(np.percentile(lats, 50)), 1), round(float(np.percentile(lats, 99)), 1)],
        "wall_ms": round(wall_ms, 1),
    }


def decode_public_simd8_0osd(
    H_csr: sp.csr_matrix,
    L_csr: sp.csr_matrix,
    priors: np.ndarray,
    dets: np.ndarray,
    obs: np.ndarray,
    num_threads: int = 4,
) -> Optional[dict]:
    """
    Optional wrapper for the public Apache-2.0 `koszul4d-qec` v0.3.1 Simd8RelayDecimDecoder
    (https://github.com/JVCSampaio/koszul4d-qec). Returns None cleanly if not installed.
    """
    try:
        from koszul4d_qec.decoder import Simd8RelayDecimDecoder
    except ImportError:
        return None
    H_dense = H_csr.toarray().astype(np.uint8)
    p_clip = np.clip(priors, 1e-12, 1.0 - 1e-12)
    llr = np.log((1.0 - p_clip) / p_clip).astype(np.float32)
    dec = Simd8RelayDecimDecoder(H_dense, wave1_iter=18, wave2_iter=18, decim1_iter=14, decim2_iter=14)
    n_shots = dets.shape[0]
    nz = np.flatnonzero(np.any(dets, axis=1))
    e_hat = np.zeros((n_shots, H_dense.shape[1]), dtype=np.uint8)
    t0 = time.perf_counter()
    if len(nz) > 0:
        res = dec.decode_batch(dets[nz], llr_vec=llr, num_threads=num_threads, measure_latencies=True)
        e_hat[nz] = res["e_hat"]
        p50, p99 = res.get("lat_p50_us", 0.0), res.get("lat_p99_us", 0.0)
    else:
        p50, p99 = 0.0, 0.0
    wall_ms = (time.perf_counter() - t0) * 1e3
    err = ((L_csr @ e_hat.T) % 2).T != obs
    bf = int(np.sum(np.any(err, axis=1)))
    lf = int(np.sum(err))
    return {
        "n_shots": n_shots, "block_fails": bf, "logical_fails": lf,
        "pL_block": bf / n_shots, "ci95_block": wilson_ci(bf, n_shots),
        "pL_per_logical": lf / (obs.shape[1] * n_shots),
        "p50_p99_us": [round(float(p50), 1), round(float(p99), 1)],
        "wall_ms": round(wall_ms, 1),
    }


class ExactWt2LookupDecoder:
    """
    Certified Exact Weight-<=2 Syndrome Lookup Decoder D_2(H e) = L e for circuits
    with proven exact d_circ >= 5 (zero logical collisions across all patterns |e| <= 2).
    Keys are full lossless bit-packed syndromes (ceil(m/8) bytes -> ZERO hash collisions).
    Unmatched syndromes (|e| >= 3) fall back cleanly to any downstream decoder (e.g. Simd8).
    """

    def __init__(self, H_dense: np.ndarray, L_dense: np.ndarray):
        t0 = time.perf_counter()
        self.m, self.n = H_dense.shape
        self.k = L_dense.shape[0]
        self.n_bytes = (self.m + 7) // 8
        H_pack = np.packbits(H_dense.T, axis=1)
        L_int = (L_dense.T @ (1 << np.arange(self.k, dtype=np.uint8))).astype(np.uint8)

        table: dict[bytes, int] = {bytes(self.n_bytes): 0}
        # Weight 1
        for i in range(self.n):
            key = H_pack[i].tobytes()
            li = int(L_int[i])
            prev = table.get(key)
            if prev is not None:
                assert prev == li, f"Logical collision at weight <= 2 (col {i}): circuit has d_circ < 5!"
            else:
                table[key] = li
        # Weight 2
        for i in range(self.n - 1):
            xh = np.bitwise_xor(H_pack[i + 1 :], H_pack[i]).tobytes()
            xl = np.bitwise_xor(L_int[i + 1 :], L_int[i])
            nb = self.n_bytes
            for off in range(self.n - 1 - i):
                key = xh[off * nb : (off + 1) * nb]
                li = int(xl[off])
                prev = table.get(key)
                if prev is not None:
                    assert prev == li, f"Logical collision at weight <= 4 (pair {i},{i+1+off}): circuit has d_circ < 5!"
                else:
                    table[key] = li

        self.table = table
        self.build_time_s = round(time.perf_counter() - t0, 3)
        self.n_unique_syndromes = len(table)

    def lookup_batch(self, dets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Returns (hit_mask [N bool], logical_pred [N x k uint8]) for packed lossless syndrome lookup."""
        n_shots = dets.shape[0]
        packed = np.packbits(dets, axis=1).tobytes()
        nb = self.n_bytes
        tab = self.table
        hit = np.zeros(n_shots, dtype=bool)
        pred_int = np.zeros(n_shots, dtype=np.uint8)
        for s in range(n_shots):
            val = tab.get(packed[s * nb : (s + 1) * nb])
            if val is not None:
                hit[s] = True
                pred_int[s] = val
        pred_bits = ((pred_int[:, None] >> np.arange(self.k, dtype=np.uint8)) & 1).astype(np.uint8)
        return hit, pred_bits
