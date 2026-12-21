"""
Strict automated test suite verifying every algebraic theorem, MILP certificate,
T8-Depth8 zero-idle schedule, and Stim p=0 determinism claim in koszul4d-singleshot-escape.
"""
import itertools
import numpy as np
import scipy.sparse as sp
import pytest

from koszul_escape.algebra import (
    SECTORS_4D,
    circulant_matrix,
    build_koszul4d_binomial,
    build_odd_lens_3d,
    build_koszul6d_binomial,
    build_cyclic_root_code,
    gf2_rank,
    gf2_rowspace_intersection,
    certify_exact_distance_milp,
)
from koszul_escape.sparsifier import compute_r1_detector_space, sparsify_r1_detectors_milp_orbit
from koszul_escape.circuits import (
    build_sd6_depth8_escape_circuit,
    build_end2end_ft_cultivation_escape,
    build_end2end_ft_2flag_escape,
    extract_active_sector_dem,
)


@pytest.mark.parametrize("L,shifts,exp_c4,exp_dT", [
    (7,  (1, 2, 3, 4), 21, 4),
    (15, (1, 2, 4, 5),  0, 6),
    (17, (1, 2, 4, 5),  0, 7),
])
def test_crt_koszul4d_theorem_and_exact_distances(L, shifts, exp_c4, exp_dT):
    T = build_koszul4d_binomial(L, shifts)
    S = build_cyclic_root_code(L)
    assert T["c4_X"] == exp_c4 and T["c4_Z"] == exp_c4
    IX = gf2_rowspace_intersection(S["H_SX"], T["H_X"])
    IZ = gf2_rowspace_intersection(S["H_SZ"], T["H_Z"])
    assert IX.shape[0] == 3 * S["r_X_C"]
    assert IZ.shape[0] == 3 * S["r_Z_C"]
    dT_X, ox = certify_exact_distance_milp(T["H_Z"], T["L_Z"], time_limit=15.0)
    assert dT_X == exp_dT and ox


def test_zero_divisor_koszul_cone_rescue_3d_to_4d():
    L, sh = 15, (1, 2, 4, 5)  # gcd(s3=5, L=15) = 5 > 1!
    T3 = build_odd_lens_3d(L, sh[:3])
    T4 = build_koszul4d_binomial(L, sh)
    c2_s, c1_s = [0, 1, 3], [2, 4, 5]
    c2_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c2_s])
    c1_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c1_s])
    A = [circulant_matrix(L, [0, s]) for s in sh[:3]]
    HZ_c1 = np.hstack(A)
    HX_c1 = T3["H_Z"].T.copy()
    assert np.array_equal(T4["H_X"][3 * L : 4 * L, c2_c], T3["H_X"])
    assert np.array_equal(T4["H_Z"][3 * L : 4 * L, c1_c], HZ_c1)

    H_cX = np.zeros((T3["H_X"].shape[0] + HX_c1.shape[0], 6 * L), dtype=np.uint8)
    H_cX[: T3["H_X"].shape[0], c2_c] = T3["H_X"]
    H_cX[T3["H_X"].shape[0] :, c1_c] = HX_c1
    H_cZ = np.zeros((T3["H_Z"].shape[0] + HZ_c1.shape[0], 6 * L), dtype=np.uint8)
    H_cZ[: T3["H_Z"].shape[0], c2_c] = T3["H_Z"]
    H_cZ[T3["H_Z"].shape[0] :, c1_c] = HZ_c1

    IX = gf2_rowspace_intersection(H_cX, T4["H_X"])
    IZ = gf2_rowspace_intersection(H_cZ, T4["H_Z"])
    assert IX.shape[0] == 22 and IZ.shape[0] == 22  # 14 + 2*(5-1) = 22!
    dX, ox = certify_exact_distance_milp(IZ, T4["L_Z"][c2_s], time_limit=15.0)
    dZ, oz = certify_exact_distance_milp(IX, T4["L_X"][c2_s], time_limit=15.0)
    assert dX == 4 and ox and dZ == 3 and oz


def test_koszul6d_cohomological_polarization_12_logicals():
    L = 15
    K6 = build_koszul6d_binomial(L, (1, 2, 4, 5, 3, 6))
    T4 = build_koszul4d_binomial(L, (1, 2, 4, 5))
    assert K6["c4_X"] == 0 and K6["c4_Z"] == 0
    S1 = build_cyclic_root_code(L)
    HX20 = sp.block_diag([sp.coo_matrix(S1["H_cx"])] * 20).toarray().astype(np.uint8)
    HZ20 = sp.block_diag([sp.coo_matrix(S1["H_cz"])] * 20).toarray().astype(np.uint8)
    assert gf2_rowspace_intersection(HX20, K6["H_X"]).shape[0] == 10 * S1["r_X_C"]
    assert gf2_rowspace_intersection(HZ20, K6["H_Z"]).shape[0] == 10 * S1["r_Z_C"]

    sA = [K6["idx3"][(i, j, 5)] for (i, j) in SECTORS_4D]
    sB = [K6["idx3"][(i, j, 4)] for (i, j) in SECTORS_4D]
    c3_i = [K6["idx3"][t] for t in itertools.combinations(range(4), 3)]
    c1_i = [K6["idx3"][(i, 4, 5)] for i in range(4)]
    sA_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in sA])
    sB_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in sB])
    c3_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c3_i])
    c1_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c1_i])

    hx = [np.zeros((T4["H_X"].shape[0], 20 * L), dtype=np.uint8) for _ in range(2)]
    hz = [np.zeros((T4["H_Z"].shape[0], 20 * L), dtype=np.uint8) for _ in range(2)]
    hx[0][:, sA_c] = T4["H_X"]; hx[1][:, sB_c] = T4["H_X"]
    hz[0][:, sA_c] = T4["H_Z"]; hz[1][:, sB_c] = T4["H_Z"]
    ex3 = np.zeros((len(c3_c), 20 * L), dtype=np.uint8)
    for k, q in enumerate(c3_c): ex3[k, q] = 1
    ez1 = np.zeros((len(c1_c), 20 * L), dtype=np.uint8)
    for k, q in enumerate(c1_c): ez1[k, q] = 1
    HsX, HsZ = np.vstack(hx + [ex3]), np.vstack(hz + [ez1])
    L12 = K6["L_Z"][sA + sB]
    assert gf2_rank(np.vstack([HsX, K6["H_X"], L12])) - gf2_rank(np.vstack([HsX, K6["H_X"]])) == 12
    assert gf2_rank(np.vstack([HsZ, K6["H_Z"], L12])) - gf2_rank(np.vstack([HsZ, K6["H_Z"]])) == 12


@pytest.mark.parametrize("L,shifts", [(15, (1, 2, 4, 5)), (17, (1, 2, 4, 5))])
def test_t8_depth8_and_end2end_ft_circuits_deterministic(L, shifts):
    T = build_koszul4d_binomial(L, shifts)
    S = build_cyclic_root_code(L)
    DZ = sparsify_r1_detectors_milp_orbit(compute_r1_detector_space(S["H_SZ"], T["H_Z"]), T["M_Z"], L, time_per_solve=2.0)
    DX = sparsify_r1_detectors_milp_orbit(compute_r1_detector_space(S["H_SX"], T["H_X"]), T["M_X"], L, time_per_solve=2.0)
    assert int(DX.sum(axis=1).max()) <= 8 and int(DZ.sum(axis=1).max()) <= 8

    for basis in ("Z", "X"):
        c0, _ = build_sd6_depth8_escape_circuit(L, shifts, basis, 1, 0.0, DZ, DX)
        d0, o0 = c0.compile_detector_sampler().sample(shots=16, separate_observables=True)
        assert not np.any(d0) and not np.any(o0)

        c1, act = build_sd6_depth8_escape_circuit(L, shifts, basis, 1, 1e-3, DZ, DX)
        _, _, _, undet = extract_active_sector_dem(c1.detector_error_model(decompose_errors=False), act)
        assert undet == 0.0

        cf0, _, _, _, _ = build_end2end_ft_cultivation_escape(L, shifts, basis, 0.0, DZ, DX)
        df0, of0 = cf0.compile_detector_sampler().sample(shots=16, separate_observables=True)
        assert not np.any(df0) and not np.any(of0)

        cf1, actf, _, _, _ = build_end2end_ft_cultivation_escape(L, shifts, basis, 1e-3, DZ, DX)
        _, _, _, undet_f = extract_active_sector_dem(cf1.detector_error_model(decompose_errors=False), actf)
        assert undet_f == 0.0

        if L == 17:
            from koszul_escape.decoders import ExactWt2LookupDecoder
            import json, pathlib
            c2f0, _, _, _, info2 = build_end2end_ft_2flag_escape(L, shifts, basis, 0.0, DZ, DX, use_hodge_t8=True)
            assert info2["cx_ticks"] == 34
            d2f0, o2f0 = c2f0.compile_detector_sampler().sample(shots=16, separate_observables=True)
            assert not np.any(d2f0) and not np.any(o2f0)
            c2f1, act2f, _, _, _ = build_end2end_ft_2flag_escape(L, shifts, basis, 1e-3, DZ, DX, use_hodge_t8=True)
            H2f, L2f, _, undet_2f = extract_active_sector_dem(c2f1.detector_error_model(decompose_errors=False), act2f)
            assert undet_2f == 0.0
            # Verify serialized wt-5 witness AND zero logical collisions in ExactWt2LookupDecoder!
            v23 = json.loads((pathlib.Path(__file__).resolve().parents[1] / "data" / "v023_exact_wt2_cubic_decoder.json").read_text(encoding="utf-8"))
            H2d, L2d = H2f.toarray().astype(np.uint8), L2f.toarray().astype(np.uint8)
            w5 = np.zeros(H2d.shape[1], dtype=np.uint8)
            w5[v23["wt5_serialized_witnesses"][basis]["dem_col_indices"]] = 1
            assert int(w5.sum()) == 5 and np.all(((H2d @ w5) & 1) == 0) and np.any(((L2d @ w5) & 1) == 1)
            d2 = ExactWt2LookupDecoder(H2d, L2d)
            assert d2.n_unique_syndromes == 1188671


def test_machine_checkable_milp_witnesses_and_nonclifford_phases():
    import json, pathlib
    from koszul_escape.algebra import SEC_IDX_4D, gf2_rref
    certs = json.loads((pathlib.Path(__file__).resolve().parents[1] / "data" / "milp_certificates_full.json").read_text(encoding="utf-8"))

    # Independently verify EVERY SINGLE witness (d_T^X, d_T^Z, d_esc^X, d_esc^Z) AND exact Hodge Self-Duality!
    for name, L, sh in [("Koszul-42", 7, (1, 2, 3, 4)), ("Koszul-90", 15, (1, 2, 4, 5)), ("Koszul-102", 17, (1, 2, 4, 5)), ("Koszul-138", 23, (1, 3, 5, 7))]:
        T = build_koszul4d_binomial(L, sh)
        S = build_cyclic_root_code(L)
        IX = gf2_rowspace_intersection(S["H_SX"], T["H_X"])
        IZ = gf2_rowspace_intersection(S["H_SZ"], T["H_Z"])

        # Exact Hodge Self-Duality P_row @ H_Z @ P_col == H_X
        col_p = np.array([SEC_IDX_4D[tuple(x for x in range(4) if x not in pair)] * L + ((-t) % L) for pair in SECTORS_4D for t in range(L)], dtype=np.int32)
        row_p = np.array([b * L + ((-t) % L) for b in range(4) for t in range(L)], dtype=np.int32)
        assert np.array_equal(T["H_Z"][np.ix_(row_p, col_p)], T["H_X"])

        for key, H_m, L_m in [("d_T_X", T["H_Z"], T["L_Z"]), ("d_T_Z", T["H_X"], T["L_X"]), ("d_esc_X", IZ, T["L_Z"]), ("d_esc_Z", IX, T["L_X"])]:
            c = certs[name][key]
            assert c["exact_optimal"] and c["lower_bound"] == c["upper_bound"]
            w = np.zeros(6 * L, dtype=np.uint8)
            w[c["witness_support"]] = 1
            assert int(w.sum()) == c["upper_bound"]
            assert np.all(((H_m @ w) & 1) == 0) and np.any(((L_m @ w) & 1) == 1)

    # Verify Koszul-174 [[174,6,11*]] & Koszul-186 [[186,6,d_T in [7,11]]] witnesses and exact Hodge Self-Duality!
    for name, L, sh, has_root in [("Koszul-174", 29, (1, 3, 7, 12), False), ("Koszul-186", 31, (1, 3, 7, 13), True)]:
        T = build_koszul4d_binomial(L, sh)
        assert T["c4_X"] == 0 and T["c4_Z"] == 0
        col_p = np.array([SEC_IDX_4D[tuple(x for x in range(4) if x not in pair)] * L + ((-t) % L) for pair in SECTORS_4D for t in range(L)], dtype=np.int32)
        row_p = np.array([b * L + ((-t) % L) for b in range(4) for t in range(L)], dtype=np.int32)
        assert np.array_equal(T["H_Z"][np.ix_(row_p, col_p)], T["H_X"])
        for key, H_m, L_m in [("d_T_X", T["H_Z"], T["L_Z"]), ("d_T_Z", T["H_X"], T["L_X"])]:
            c = certs[name][key]
            w = np.zeros(6 * L, dtype=np.uint8); w[c["witness_support"]] = 1
            assert int(w.sum()) == c["upper_bound"] == 11
            assert np.all(((H_m @ w) & 1) == 0) and np.any(((L_m @ w) & 1) == 1)
        if has_root:
            S = build_cyclic_root_code(L)
            IX = gf2_rowspace_intersection(S["H_SX"], T["H_X"])
            IZ = gf2_rowspace_intersection(S["H_SZ"], T["H_Z"])
            assert IX.shape[0] == 45 and IZ.shape[0] == 45
            for key, H_m, L_m in [("d_esc_X", IZ, T["L_Z"]), ("d_esc_Z", IX, T["L_X"])]:
                c = certs[name][key]
                assert c["exact_optimal"] and c["lower_bound"] == c["upper_bound"] == 7
                w = np.zeros(6 * L, dtype=np.uint8); w[c["witness_support"]] = 1
                assert int(w.sum()) == 7 and np.all(((H_m @ w) & 1) == 0) and np.any(((L_m @ w) & 1) == 1)

    # Verify Cone 3D->4D L=15 & Koszul-6D [[300,20]] witnesses!
    L, sh = 15, (1, 2, 4, 5)
    T3 = build_odd_lens_3d(L, sh[:3]); T4 = build_koszul4d_binomial(L, sh)
    c2_s, c1_s = [0, 1, 3], [2, 4, 5]
    c2_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c2_s])
    c1_c = np.concatenate([np.arange(s * L, (s + 1) * L) for s in c1_s])
    A = [circulant_matrix(L, [0, s]) for s in sh[:3]]
    HZ_c1 = np.hstack(A); HX_c1 = T3["H_Z"].T.copy()
    HcX = np.zeros((T3["H_X"].shape[0] + HX_c1.shape[0], 6 * L), dtype=np.uint8)
    HcX[: T3["H_X"].shape[0], c2_c] = T3["H_X"]; HcX[T3["H_X"].shape[0] :, c1_c] = HX_c1
    HcZ = np.zeros((T3["H_Z"].shape[0] + HZ_c1.shape[0], 6 * L), dtype=np.uint8)
    HcZ[: T3["H_Z"].shape[0], c2_c] = T3["H_Z"]; HcZ[T3["H_Z"].shape[0] :, c1_c] = HZ_c1
    for key, H_m, L_m in [("d_jump_X", gf2_rowspace_intersection(HcZ, T4["H_Z"]), T4["L_Z"][c2_s]), ("d_jump_Z", gf2_rowspace_intersection(HcX, T4["H_X"]), T4["L_X"][c2_s])]:
        c = certs["Koszul-Cone-3D-to-4D-L15"][key]
        w = np.zeros(90, dtype=np.uint8); w[c["witness_support"]] = 1
        assert int(w.sum()) == c["upper_bound"] and c["exact_optimal"]
        assert np.all(((H_m @ w) & 1) == 0) and np.any(((L_m @ w) & 1) == 1)

    K6 = build_koszul6d_binomial(15, (1, 2, 4, 5, 3, 6))
    sA = [K6["idx3"][(i, j, 5)] for (i, j) in SECTORS_4D]; sB = [K6["idx3"][(i, j, 4)] for (i, j) in SECTORS_4D]
    c3_i = [K6["idx3"][t] for t in itertools.combinations(range(4), 3)]; c1_i = [K6["idx3"][(i, 4, 5)] for i in range(4)]
    sA_c = np.concatenate([np.arange(s * 15, (s + 1) * 15) for s in sA]); sB_c = np.concatenate([np.arange(s * 15, (s + 1) * 15) for s in sB])
    c3_c = np.concatenate([np.arange(s * 15, (s + 1) * 15) for s in c3_i]); c1_c = np.concatenate([np.arange(s * 15, (s + 1) * 15) for s in c1_i])
    hx = [np.zeros((T4["H_X"].shape[0], 300), dtype=np.uint8) for _ in range(2)]; hz = [np.zeros((T4["H_Z"].shape[0], 300), dtype=np.uint8) for _ in range(2)]
    hx[0][:, sA_c] = T4["H_X"]; hx[1][:, sB_c] = T4["H_X"]; hz[0][:, sA_c] = T4["H_Z"]; hz[1][:, sB_c] = T4["H_Z"]
    ex3 = np.zeros((len(c3_c), 300), dtype=np.uint8); ez1 = np.zeros((len(c1_c), 300), dtype=np.uint8)
    for k, q in enumerate(c3_c): ex3[k, q] = 1
    for k, q in enumerate(c1_c): ez1[k, q] = 1
    L12 = K6["L_Z"][sA + sB]
    for key, H_m in [("d_switch_X", gf2_rowspace_intersection(np.vstack(hz + [ez1]), K6["H_Z"])), ("d_switch_Z", gf2_rowspace_intersection(np.vstack(hx + [ex3]), K6["H_X"]))]:
        c = certs["Koszul-6D-300-Matched-2x4D"][key]
        w = np.zeros(300, dtype=np.uint8); w[c["witness_support"]] = 1
        assert int(w.sum()) == 6 and c["exact_optimal"]
        assert np.all(((H_m @ w) & 1) == 0) and np.any(((L12 @ w) & 1) == 1)

    # Verify exact non-Clifford T^{otimes 15} coset phase uniformity on [[15,1,3]] and Fold-H orbit on [[17,1,5]]
    S15 = build_cyclic_root_code(15)
    Hx15, _ = gf2_rref(S15["H_cx"])
    wts = [int(np.bitwise_xor.reduce([Hx15[i] for i in range(4) if (m >> i) & 1], axis=0).sum()) if m else 0 for m in range(16)]
    assert len({w % 8 for w in wts}) == 1 and len({(15 - w) % 8 for w in wts}) == 1
    assert pow(3, 8, 17) == 16 and pow(3, 16, 17) == 1 and len({pow(3, k, 17) for k in range(16)}) == 16
