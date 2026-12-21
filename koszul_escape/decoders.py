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
