"""
Exact GF(2) Homological Algebra for Odd-Length 3D, 4D, and 6D Binomial Koszul Codes,
CRT In-Place Escape, Zero-Divisor Koszul Cone (3D -> 4D), Cohomological Polarization (2x4D -> 6D),
and Exact HiGHS MILP Minimum-Distance Certification.
"""
from __future__ import annotations

import itertools
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

SECTORS_4D = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
SEC_IDX_4D = {p: idx for idx, p in enumerate(SECTORS_4D)}


def circulant_matrix(L: int, shifts: list[int]) -> np.ndarray:
    """Returns L x L binary circulant sum_{s in shifts} x^s over F_2[Z_L]."""
    M = np.zeros((L, L), dtype=np.uint8)
    idx = np.arange(L)
    for s in shifts:
        M[idx, (idx + (s % L)) % L] ^= 1
    return M


def gf2_rref(A: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Exact row-reduced echelon form over GF(2). Returns (nonzero_basis_rows, pivot_cols)."""
    M = (np.asarray(A, dtype=np.uint8) & 1).copy()
    rows, cols = M.shape
    pivots: list[int] = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        p = r + int(nz[0])
        if p != r:
            M[[r, p]] = M[[p, r]]
        mask = M[:, c].astype(bool)
        mask[r] = False
        if np.any(mask):
            M[mask] ^= M[r]
        pivots.append(c)
        r += 1
    return M[:r].copy(), pivots


def gf2_rank(A: np.ndarray) -> int:
    if A.size == 0:
        return 0
    return gf2_rref(A)[0].shape[0]


def gf2_nullspace(A: np.ndarray) -> np.ndarray:
    """Exact right nullspace basis ker(A) over GF(2) (rows are basis vectors)."""
    R, pivs = gf2_rref(A)
    cols = A.shape[1]
    pset = set(pivs)
    free = [c for c in range(cols) if c not in pset]
    K = np.zeros((len(free), cols), dtype=np.uint8)
    for i, fc in enumerate(free):
        K[i, fc] = 1
        for pi, pc in enumerate(pivs):
            if R[pi, fc]:
                K[i, pc] = 1
    return K


def gf2_rowspace_intersection(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Exact basis of row(A) intersect row(B) over GF(2)."""
    Ab, _ = gf2_rref(A)
    Bb, _ = gf2_rref(B)
    if Ab.shape[0] == 0 or Bb.shape[0] == 0:
        return np.zeros((0, A.shape[1]), dtype=np.uint8)
    stacked_T = np.vstack([Ab, Bb]).T
    ker = gf2_nullspace(stacked_T)
    if ker.shape[0] == 0:
        return np.zeros((0, A.shape[1]), dtype=np.uint8)
    U = ker[:, : Ab.shape[0]]
    inter = (U @ Ab) & 1
    return gf2_rref(inter)[0]


def solve_rowspace_coords(targets: np.ndarray, basis_rows: np.ndarray) -> np.ndarray:
    """Given targets in row(basis_rows) (independent rows), returns V with V @ basis_rows == targets (mod 2)."""
    R, _ = basis_rows.shape
    A = np.hstack([basis_rows.T, targets.T]).astype(np.uint8) & 1
    r = 0
    for c in range(R):
        nz = np.flatnonzero(A[r:, c])
        assert nz.size > 0, "basis_rows not full row rank!"
        p = r + int(nz[0])
        if p != r:
            A[[r, p]] = A[[p, r]]
        mask = A[:, c].astype(bool)
        mask[r] = False
        if np.any(mask):
            A[mask] ^= A[r]
        r += 1
    assert not np.any(A[R:, R:]), "target row not in row(basis_rows)!"
    V = A[:R, R:].T.copy()
    assert np.array_equal((V @ basis_rows) & 1, targets & 1)
    return V


def count_tanner_c4(H: np.ndarray) -> int:
    G = H.astype(np.int32) @ H.T.astype(np.int32)
    np.fill_diagonal(G, 0)
    upper = np.triu(G, 1)
    return int(np.sum(upper * (upper - 1) // 2))


def poly_mul_mod(a: list[int], b: list[int], L: int) -> list[int]:
    out = [0] * L
    for i, va in enumerate(a):
        if va:
            for j, vb in enumerate(b):
                if vb:
                    out[(i + j) % L] ^= 1
    return out


def build_koszul4d_binomial(L: int, shifts: tuple[int, int, int, int]) -> dict:
    """
    4D Binomial Koszul Complex K(1+x^{s_0}, 1+x^{s_1}, 1+x^{s_2}, 1+x^{s_3}) over F_2[Z_L] (L odd).
    Qubits in C_2 (n = 6L), H_Z = d_2 (4L x 6L, wt 6), H_X = d_3^T (4L x 6L, wt 6),
    bilateral metachecks M_Z = d_1 (L x 4L, wt 8), M_X = d_4^T (L x 4L, wt 8), k = 6.
    """
    assert L % 2 == 1 and len(shifts) == 4
    A = [circulant_matrix(L, [0, s]) for s in shifts]
    AT = [a.T.copy() for a in A]

    H_Z = np.zeros((4 * L, 6 * L), dtype=np.uint8)
    for sec_id, (i, j) in enumerate(SECTORS_4D):
        H_Z[i * L : (i + 1) * L, sec_id * L : (sec_id + 1) * L] ^= A[j]
        H_Z[j * L : (j + 1) * L, sec_id * L : (sec_id + 1) * L] ^= A[i]

    d3 = np.zeros((6 * L, 4 * L), dtype=np.uint8)
    for m in range(4):
        triple = [x for x in range(4) if x != m]
        for idx_drop in range(3):
            drop = triple[idx_drop]
            pair = tuple(x for x in triple if x != drop)
            sec_id = SEC_IDX_4D[pair]
            d3[sec_id * L : (sec_id + 1) * L, m * L : (m + 1) * L] ^= A[drop]
    H_X = d3.T.copy()
    M_Z = np.hstack(A)
    M_X = np.hstack(AT)

    assert np.all(((H_X @ H_Z.T) & 1) == 0), "4D CSS commutation failed!"
    assert np.all(((M_Z @ H_Z) & 1) == 0), "4D M_Z H_Z != 0!"
    assert np.all(((M_X @ H_X) & 1) == 0), "4D M_X H_X != 0!"

    L_ops = np.zeros((6, 6 * L), dtype=np.uint8)
    for s in range(6):
        L_ops[s, s * L : (s + 1) * L] = 1
    assert np.all(((H_X @ L_ops.T) & 1) == 0) and np.all(((H_Z @ L_ops.T) & 1) == 0)
    rx, rz = gf2_rank(H_X), gf2_rank(H_Z)
    k = 6 * L - rx - rz
    assert k == 6, f"Expected k=6, got k={k}"

    return {
        "L": L, "n": 6 * L, "k": k, "shifts": shifts,
        "H_X": H_X, "H_Z": H_Z, "M_X": M_X, "M_Z": M_Z,
        "L_X": L_ops.copy(), "L_Z": L_ops.copy(),
        "rank_X": rx, "rank_Z": rz,
        "c4_X": count_tanner_c4(H_X), "c4_Z": count_tanner_c4(H_Z),
    }


def build_odd_lens_3d(L: int, shifts: tuple[int, int, int]) -> dict:
    """3D Binomial Koszul Complex K(A_0, A_1, A_2) over F_2[Z_L] (L odd), qubits in C_2 (n = 3L, k = 3)."""
    assert L % 2 == 1 and len(shifts) == 3
    A = [circulant_matrix(L, [0, s]) for s in shifts]
    AT = [a.T.copy() for a in A]

    H_Z = np.zeros((3 * L, 3 * L), dtype=np.uint8)
    for sid, (i, j) in enumerate([(0, 1), (0, 2), (1, 2)]):
        H_Z[i * L : (i + 1) * L, sid * L : (sid + 1) * L] ^= A[j]
        H_Z[j * L : (j + 1) * L, sid * L : (sid + 1) * L] ^= A[i]
    H_X = np.hstack([AT[2], AT[1], AT[0]])
    M_Z = np.hstack([A[0], A[1], A[2]])

    assert np.all(((H_X @ H_Z.T) & 1) == 0)
    assert np.all(((M_Z @ H_Z) & 1) == 0)

    L_ops = np.zeros((3, 3 * L), dtype=np.uint8)
    for s in range(3):
        L_ops[s, s * L : (s + 1) * L] = 1
    rx, rz = gf2_rank(H_X), gf2_rank(H_Z)
    assert 3 * L - rx - rz == 3

    return {
        "L": L, "n": 3 * L, "k": 3, "shifts": shifts,
        "H_X": H_X, "H_Z": H_Z, "M_Z": M_Z,
        "L_X": L_ops.copy(), "L_Z": L_ops.copy(),
        "c4_X": count_tanner_c4(H_X), "c4_Z": count_tanner_c4(H_Z),
    }


def build_koszul6d_binomial(L: int, shifts: tuple[int, int, int, int, int, int]) -> dict:
    """
    6D Binomial Koszul Complex K(A_0..A_5) over F_2[Z_L] (L odd), qubits in C_3 (n = 20L, k = 20),
    weight-8 checks, 2-level bilateral metacheck tower (M1 weight 10, M2 weight 12).
    """
    assert L % 2 == 1 and len(shifts) == 6
    A = [circulant_matrix(L, [0, s]) for s in shifts]

    c1 = [(i,) for i in range(6)]
    c2 = list(itertools.combinations(range(6), 2))
    c3 = list(itertools.combinations(range(6), 3))
    c4 = list(itertools.combinations(range(6), 4))
    c5 = list(itertools.combinations(range(6), 5))
    idx1 = {t: i for i, t in enumerate(c1)}
    idx2 = {t: i for i, t in enumerate(c2)}
    idx3 = {t: i for i, t in enumerate(c3)}
    idx4 = {t: i for i, t in enumerate(c4)}
    idx5 = {t: i for i, t in enumerate(c5)}

    def bmat(dom, cod_idx):
        M = np.zeros((len(cod_idx) * L, len(dom) * L), dtype=np.uint8)
        for j, tup in enumerate(dom):
            for k_drop in tup:
                sub = tuple(x for x in tup if x != k_drop)
                i = cod_idx[sub]
                M[i * L : (i + 1) * L, j * L : (j + 1) * L] ^= A[k_drop]
        return M

    d1 = np.hstack(A)
    d2 = bmat(c2, idx1)
    d3 = bmat(c3, idx2)
    d4 = bmat(c4, idx3)
    d5 = bmat(c5, idx4)
    d6 = bmat([(0, 1, 2, 3, 4, 5)], idx5)

    H_Z, H_X = d3, d4.T.copy()
    M_Z1, M_Z2 = d2, d1
    M_X1, M_X2 = d5.T.copy(), d6.T.copy()

    assert np.all(((H_X @ H_Z.T) & 1) == 0)
    assert np.all(((M_Z1 @ H_Z) & 1) == 0) and np.all(((M_X1 @ H_X) & 1) == 0)
    assert np.all(((M_Z2 @ M_Z1) & 1) == 0) and np.all(((M_X2 @ M_X1) & 1) == 0)

    L_ops = np.zeros((20, 20 * L), dtype=np.uint8)
    for s in range(20):
        L_ops[s, s * L : (s + 1) * L] = 1
    rx, rz = gf2_rank(H_X), gf2_rank(H_Z)
    k = 20 * L - rx - rz
    assert k == 20

    return {
        "L": L, "n": 20 * L, "k": k, "shifts": shifts,
        "c3": c3, "idx3": idx3,
        "H_X": H_X, "H_Z": H_Z, "M_X1": M_X1, "M_X2": M_X2, "M_Z1": M_Z1, "M_Z2": M_Z2,
        "L_X": L_ops.copy(), "L_Z": L_ops.copy(),
        "c4_X": count_tanner_c4(H_X), "c4_Z": count_tanner_c4(H_Z),
    }


def build_cyclic_root_code(L: int) -> dict:
    """Exact odd-length cyclic CSS root code C = [[L, 1, d_X/d_Z]] with logicals X_bar = Z_bar = 1_L."""
    if L == 7:
        H_cx = circulant_matrix(7, [0, 2, 3, 4])
        H_cz = circulant_matrix(7, [0, 2, 3, 4])
        name = "Steane [[7,1,3]]"
    elif L == 15:
        rem = [1] + [0] * 14 + [1]
        div = [1, 1, 0, 0, 1]
        quot = [0] * 12
        for deg in range(15, 3, -1):
            if rem[deg]:
                quot[deg - 4] = 1
                for k, c in enumerate(div):
                    rem[deg - 4 + k] ^= c
        assert all(v == 0 for v in rem)
        H_cx = circulant_matrix(15, [i for i, v in enumerate(quot) if v])
        H_cz = circulant_matrix(15, [0, 1, 3, 5])
        name = "Tetrahedral [[15,1,dX=7/dZ=3]]"
    elif L == 17:
        g1 = [1, 0, 0, 1, 1, 1, 0, 0, 1]  # 1 + x^3 + x^4 + x^5 + x^8
        rem16 = [1] * 17
        q2 = [0] * 9
        for deg in range(16, 7, -1):
            if rem16[deg]:
                q2[deg - 8] = 1
                for k, c in enumerate(g1):
                    rem16[deg - 8 + k] ^= c
        assert all(v == 0 for v in rem16)
        p1x = [1, 1] + [0] * 15
        exps_x = [i for i, v in enumerate(poly_mul_mod(p1x, g1 + [0] * 8, 17)) if v]
        exps_z = [i for i, v in enumerate(poly_mul_mod(p1x, q2 + [0] * 8, 17)) if v]
        H_cx = circulant_matrix(17, exps_x)
        H_cz = circulant_matrix(17, exps_z)
        name = "Cyclic QR [[17,1,5]]"
    elif L == 23:
        g = [1, 1, 0, 0, 0, 1, 1, 1, 0, 1, 0, 1]  # Golay g(x) = 1+x+x^5+x^6+x^7+x^9+x^11
        p1x = [1, 1] + [0] * 21
        exps = [i for i, v in enumerate(poly_mul_mod(p1x, g + [0] * 11, 23)) if v]
        H_cx = circulant_matrix(23, exps)
        H_cz = circulant_matrix(23, exps)
        name = "Golay [[23,1,7]]"
    elif L == 31:
        # Cyclic Quadratic-Residue self-dual CSS code [[31, 1, 7]] (check weight 8, rank 15)
        def _gf32_mul(a: int, b: int) -> int:
            res = 0
            for _ in range(5):
                if b & 1:
                    res ^= a
                hi = a & 16
                a = (a << 1) & 31
                if hi:
                    a ^= 0b00101
                b >>= 1
            return res

        def _gf32_pow(a: int, e: int) -> int:
            r = 1
            for _ in range(e):
                r = _gf32_mul(r, a)
            return r

        def _min_poly_32(coset: list[int]) -> list[int]:
            poly = [1]
            for c_exp in coset:
                rt = _gf32_pow(2, c_exp)
                nxt = [0] * (len(poly) + 1)
                for idx_p, v in enumerate(poly):
                    nxt[idx_p] ^= _gf32_mul(v, rt)
                    nxt[idx_p + 1] ^= v
                poly = nxt
            return poly

        m1 = _min_poly_32([1, 2, 4, 8, 16])
        m5 = _min_poly_32([5, 10, 20, 9, 18])
        m7 = _min_poly_32([7, 14, 28, 25, 19])
        g31 = poly_mul_mod(poly_mul_mod(m1 + [0] * 25, m5 + [0] * 25, 31), m7 + [0] * 25, 31)
        p1x = [1, 1] + [0] * 29
        exps = [i for i, v in enumerate(poly_mul_mod(p1x, g31, 31)) if v]
        H_cx = circulant_matrix(31, exps)
        H_cz = circulant_matrix(31, exps)
        name = "Cyclic QR [[31,1,7]]"
    else:
        raise ValueError(f"Unsupported odd root length L={L}")

    assert np.all(((H_cx @ H_cz.T) & 1) == 0)
    rx, rz = gf2_rank(H_cx), gf2_rank(H_cz)
    assert L - rx - rz == 1
    H_SX = gf2_rref(sp.block_diag([sp.coo_matrix(H_cx)] * 6).toarray().astype(np.uint8))[0]
    H_SZ = gf2_rref(sp.block_diag([sp.coo_matrix(H_cz)] * 6).toarray().astype(np.uint8))[0]
    return {"name": name, "L": L, "H_cx": H_cx, "H_cz": H_cz, "r_X_C": rx, "r_Z_C": rz, "H_SX": H_SX, "H_SZ": H_SZ}


def certify_exact_distance_milp(H_det: np.ndarray, L_ops: np.ndarray, time_limit: float = 30.0) -> tuple[int, bool]:
    """Certifies exact minimum weight of v s.t. H_det v = 0 (mod 2) and L_ops v != 0 (mod 2) via HiGHS MILP."""
    H_b, _ = gf2_rref(H_det)
    return certify_sparse_dem_distance_milp(sp.csr_matrix(H_b), sp.csr_matrix(L_ops), time_limit=time_limit)


def certify_sparse_dem_distance_milp(H_csr: sp.csr_matrix, L_csr: sp.csr_matrix, time_limit: float = 15.0) -> tuple[int, bool]:
    """Sparse-CSR HiGHS MILP minimum-weight logical fault certifier (no dense RREF)."""
    H = H_csr.tocsr()
    L = L_csr.tocsr()
    m, n = H.shape
    k = L.shape[0]
    n_vars = n + m + k + k
    c = np.zeros(n_vars, dtype=np.float64)
    c[:n] = 1.0
    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    rdeg_h = np.asarray(H.sum(axis=1)).ravel()
    rdeg_l = np.asarray(L.sum(axis=1)).ravel()
    for i in range(m):
        ub[n + i] = float(int(rdeg_h[i]) // 2)
    for l in range(k):
        ub[n + m + k + l] = float(int(rdeg_l[l]) // 2)

    rows, cols, vals, bl, bu = [], [], [], [], []
    rid = 0
    for i in range(m):
        s, e_p = H.indptr[i], H.indptr[i + 1]
        for j in H.indices[s:e_p]:
            rows.append(rid); cols.append(int(j)); vals.append(1.0)
        rows.append(rid); cols.append(n + i); vals.append(-2.0)
        bl.append(0.0); bu.append(0.0); rid += 1
    for l in range(k):
        s, e_p = L.indptr[l], L.indptr[l + 1]
        for j in L.indices[s:e_p]:
            rows.append(rid); cols.append(int(j)); vals.append(1.0)
        rows.append(rid); cols.append(n + m + l); vals.append(-1.0)
        rows.append(rid); cols.append(n + m + k + l); vals.append(-2.0)
        bl.append(0.0); bu.append(0.0); rid += 1
    for l in range(k):
        rows.append(rid); cols.append(n + m + l); vals.append(1.0)
    bl.append(1.0); bu.append(float(k)); rid += 1

    A = sp.csc_matrix((vals, (rows, cols)), shape=(rid, n_vars))
    res = milp(
        c=c, integrality=np.ones(n_vars, dtype=np.int32),
        bounds=Bounds(lb, ub), constraints=LinearConstraint(A, bl, bu),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        return (-1, False)
    ev = np.round(res.x[:n]).astype(np.uint8)
    assert np.all(((H @ ev) & 1) == 0) and np.any(((L @ ev) & 1) == 1)
    return int(ev.sum()), (res.status == 0)
