"""
Automated Numerical Integrity Auditor: cross-checks EVERY headline table value
reported in README.md and paper/main.tex directly against the raw open JSON datasets in `data/`.
"""
from __future__ import annotations

import json
import pathlib
import math

DATA = pathlib.Path(__file__).resolve().parents[1] / "data"


def main():
    m1 = json.loads((DATA / "module1_crt_algebra_cert.json").read_text(encoding="utf-8"))
    m2 = json.loads((DATA / "module2_r1_sparsifier.json").read_text(encoding="utf-8"))
    qr17 = json.loads((DATA / "module4c_ft_qr17_to_koszul102_open.json").read_text(encoding="utf-8"))
    op = json.loads((DATA / "open_paper_benchmarks.json").read_text(encoding="utf-8"))
    s2a = json.loads((DATA / "sprint2a_odd_lens_3d_audit.json").read_text(encoding="utf-8"))
    s2b = json.loads((DATA / "sprint2b_koszul6d_bridge_audit.json").read_text(encoding="utf-8"))

    # 1. Table I (Algebraic CRT & exact MILP distances)
    by_L = {r["L"]: r for r in m1}
    assert by_L[7]["c4_X"] == 21 and by_L[7]["d_T_X"] == 4 and by_L[7]["d_T_X_exact"]
    assert by_L[15]["c4_X"] == 0 and by_L[15]["d_escape_X"] == 6 and by_L[15]["d_escape_Z"] == 3 and by_L[15]["d_T_X"] == 6
    assert by_L[17]["c4_X"] == 0 and by_L[17]["d_escape_X"] == 5 and by_L[17]["d_T_X"] == 7 and by_L[17]["d_T_X_exact"]
    assert by_L[23]["c4_X"] == 0 and by_L[23]["d_T_X"] == 9 and by_L[23]["d_T_X_exact"]

    # 2. MILP-Orbit Round-1 Sparsifier max weights <= 8
    for row in m2:
        for sec in ("X", "Z"):
            assert row["sectors"][sec]["stats_indep"]["max_wt"] <= 8

    # 3. Table II (Ablation at p = 2e-3)
    abl = {(r["family"], r["p"], r["config"]): r for r in op["part_c_open_ablation"]}
    assert math.isclose(abl[("Koszul-102", 2e-3, "NoFlg-D12 [RREF]")]["ldpc_bposd_cs10_ms_ser"]["pL_block"], 0.2273, abs_tol=1e-4)
    assert math.isclose(abl[("Koszul-102", 2e-3, "T8-Depth8 [MILP-Sparse]")]["ldpc_bposd_cs10_ms_ser"]["pL_block"], 0.0057, abs_tol=1e-4)
    assert math.isclose(abl[("Koszul-138", 2e-3, "NoFlg-D12 [RREF]")]["ldpc_bposd_cs10_ms_ser"]["pL_block"], 0.2793, abs_tol=1e-4)
    assert math.isclose(abl[("Koszul-138", 2e-3, "T8-Depth8 [MILP-Sparse]")]["ldpc_bposd_cs10_ms_ser"]["pL_block"], 0.0027, abs_tol=1e-4)

    # 4. Table III (Open R=1 T8-Depth8 curves at p = 1e-3)
    pts = {(r["family"], r["p"], r["p_in"]): r for r in op["part_a_open_t8_curves"]}
    k138_1e3 = pts[("Koszul-138", 1e-3, 0.0)]
    pub138 = 0.5 * (k138_1e3["sectors"]["Z"]["pub_simd8_0osd"]["pL_block"] + k138_1e3["sectors"]["X"]["pub_simd8_0osd"]["pL_block"])
    osd138 = 0.5 * (k138_1e3["sectors"]["Z"]["ldpc_bposd_cs10_ms_ser"]["pL_block"] + k138_1e3["sectors"]["X"]["ldpc_bposd_cs10_ms_ser"]["pL_block"])
    assert math.isclose(pub138, 1.75e-4, abs_tol=1e-6)
    assert math.isclose(osd138, 7.50e-4, abs_tol=1e-6)

    # 5. End-to-End FT Flagged [[15,1,3]] -> Koszul-90 & [[17,1,5]] -> Koszul-102
    k90_ft = {r["p"]: r for r in op["part_b_open_ft_k90"]}
    assert k90_ft[5e-4]["X_pub_both_ps_fails"] == 1 and k90_ft[5e-4]["X_n_ps_T"] == 87774
    assert k90_ft[1e-3]["X_pub_both_ps_fails"] == 1 and k90_ft[1e-3]["X_n_ps_T"] == 32322
    assert qr17["structural"]["Z"]["total_cx_ticks"] == 22 and qr17["structural"]["X"]["total_cx_ticks"] == 22
    b5 = qr17["benchmarks"][0]
    b1 = qr17["benchmarks"][1]
    assert b5["sectors"]["Z"]["n_ps_both_logicals"] + b5["sectors"]["X"]["n_ps_both_logicals"] == 194850
    assert b5["combined"]["ps_both_osd10"] == 0.0 and b5["combined"]["ps_both_pub_relay"] == 0.0
    assert b1["sectors"]["Z"]["n_ps_both_logicals"] + b1["sectors"]["X"]["n_ps_both_logicals"] == 62562
    assert b1["combined"]["ps_both_osd10"] == 0.0 and b1["combined"]["ps_both_pub_relay"] == 0.0

    # 6. Theorem 2 (Zero-Divisor Cone Rescue) & Table IV (6D Polarization Law)
    cone = s2a["koszul_cone_jump"]
    assert cone["n_IX"] == 22 and cone["n_IZ"] == 22 and cone["d_jump_X_ccz"] == 4 and cone["d_jump_Z_ccz"] == 3
    t6 = {d["n"]: d for d in op["part_d_6d_milp_tight"]}
    assert t6[300]["d_X"] == 6 and t6[300]["d_X_exact"] and t6[300]["d_Z"] == 6 and t6[300]["d_Z_exact"]
    assert t6[460]["n_IX"] == 154 and t6[460]["n_IZ"] == 154
    inv460 = s2b[1]["slice_4d_to_6d_bridges"]["c3=|0>, c1=|+>"]
    assert inv460["d_switch_X"] == 3 and inv460["d_switch_X_exact"] and inv460["d_switch_Z"] == 3 and inv460["d_switch_Z_exact"]

    # 7. v0.2.0 Sustained Streaming W=2 (R=1..64) vs MS [[96,6,8]], Exact Statevectors, Wt-1/2, Full MILP Certs
    v02 = json.loads((DATA / "v02_sota_4d_upgrades.json").read_text(encoding="utf-8"))
    certs = json.loads((DATA / "milp_certificates_full.json").read_text(encoding="utf-8"))
    s_map = {(r["p"], r["R"]): r["codes"] for r in v02["part1_sustained_w2_vs_ms96"]}
    assert s_map[(1e-3, 32)]["Koszul-138-Escape"]["fails"] == 2
    assert s_map[(1e-3, 32)]["MS-Hadamard-96"]["fails"] == 3
    assert s_map[(1e-3, 64)]["Koszul-138-Escape"]["fails"] == 1
    assert abs(v02["part2_exact_nonclifford_statevector"]["tetra15_T_statevector"]["fidelity"] - 1.0) < 1e-12
    assert abs(v02["part2_exact_nonclifford_statevector"]["qr17_foldH_statevector"]["magic_H_expectation"] - 1.0) < 1e-12
    for b in ("Z", "X"):
        w = v02["part3_qr17_wt1_wt2_audit"][b]
        assert w["wt1_active_fails"] == 0 and w["wt1_ps_fails"] == 0
        assert w["wt2_undetectable_logical"] == 0 and w["wt2_coupled_ps_fails"] == 0
    tot_ps_log = sum(r["combined_both_ps_n_log"] for r in v02["part4_qr17_low_p_poly_fit"]["points"])
    tot_ps_f = sum(r["combined_both_ps_fails"] for r in v02["part4_qr17_low_p_poly_fit"]["points"])
    assert tot_ps_f == 0 and tot_ps_log == 3102186
    assert certs["Koszul-138"]["d_T_X"]["exact_optimal"] and certs["Koszul-138"]["d_T_X"]["upper_bound"] == 9
    assert certs["Koszul-138"]["d_T_Z"]["exact_optimal"] and certs["Koszul-138"]["d_T_Z"]["upper_bound"] == 9
    assert certs["Koszul-138"]["d_esc_X"]["exact_optimal"] and certs["Koszul-138"]["d_esc_X"]["lower_bound"] == 7
    assert certs["Koszul-138"]["d_esc_Z"]["exact_optimal"] and certs["Koszul-138"]["d_esc_Z"]["lower_bound"] == 7
    assert certs["Koszul-6D-300-Matched-2x4D"]["d_switch_X"]["exact_optimal"] and certs["Koszul-6D-300-Matched-2x4D"]["d_switch_Z"]["exact_optimal"]

    # 8. v0.2.1 Exact MITM d_circ, All 1.98M Wt-2 Pairs, Bilateral Z+X Pure-Memory vs MS-96 & Joint Correlation
    ex = json.loads((DATA / "v021_exact_certificates.json").read_text(encoding="utf-8"))
    bi = json.loads((DATA / "v021_bilateral_sustained_and_puremem.json").read_text(encoding="utf-8"))
    assert ex["qr17_to_k102_exact_audit"]["Z"]["mitm_d_circ"]["exact_d_circ_if_le_4"] == 4
    assert ex["qr17_to_k102_exact_audit"]["X"]["mitm_d_circ"]["exact_d_circ_if_le_4"] == 4
    assert ex["qr17_to_k102_exact_audit"]["Z"]["all_wt2_pairs"]["cult_r1_ps_fails"] == 0
    assert ex["qr17_to_k102_exact_audit"]["X"]["all_wt2_pairs"]["cult_r1_ps_fails"] == 0
    assert ex["qr17_to_k102_2flag_perm3_mitm_d5"]["X"]["proven_d_circ_ge_5"] is True
    assert bi["joint_correlation_and_ticks"]["cx_ticks"] == 22 and bi["joint_correlation_and_ticks"]["total_physical_ticks"] == 30
    b_map = {(r["p"], r["R"]): r["codes"] for r in bi["bilateral_sustained_w2"]}
    assert b_map[(1e-3, 64)]["Koszul-138-PureMem"]["combined_fails"] == 1
    assert b_map[(1e-3, 64)]["MS-96-PureMem"]["combined_fails"] == 3
    assert b_map[(2e-3, 32)]["Koszul-138-PureMem"]["combined_fails"] == 10
    assert b_map[(2e-3, 32)]["MS-96-PureMem"]["combined_fails"] == 39

    # 9. v0.2.2 Exact Bilateral d_circ=5* (2-Flag + DEPTH8_T8_HODGE), c2 Convergence, Full Cult+R1, d_T=11* Family & High-Stat Showdown
    v22e = json.loads((DATA / "v022_exact_2flag_and_family.json").read_text(encoding="utf-8"))
    v22h = json.loads((DATA / "v022_highstat_vs_ms96.json").read_text(encoding="utf-8"))
    for b in ("Z", "X"):
        u2 = v22e["unified_2flag_hodge_d5_exact"][b]
        assert u2["ticks"]["cx_ticks"] == 34 and u2["mitm_d_circ"]["proven_d_circ_ge_5"] is True
        assert u2["exact_d_circ"] == 5 and u2["exact_wt5_witness_len"] == 5
        assert u2["all_wt2_pairs"]["cult_r1_ps_fails"] == 0
    assert v22e["extended_d11_family"]["Koszul-174"]["d_T_X"]["exact_optimal"] is True
    assert v22e["extended_d11_family"]["Koszul-174"]["d_T_X"]["upper_bound"] == 11
    assert v22e["extended_d11_family"]["Koszul-186"]["d_esc_X"]["exact_optimal"] is True
    assert v22e["extended_d11_family"]["Koszul-186"]["d_esc_X"]["lower_bound"] == 7
    assert "milp_solver_result" in certs["Koszul-138"]["d_esc_X"] and "highs_status" not in certs["Koszul-138"]["d_esc_X"]

    h_map = {(r["noise_model"], r["p"], r["R"]): r for r in v22h["highstat_showdown"]}
    assert h_map[("SD6", 1e-3, 32)]["codes"]["MS-96"]["combined_fails"] == 18
    assert h_map[("SD6", 1e-3, 32)]["codes"]["Koszul-138"]["combined_fails"] == 5
    assert h_map[("SD6", 1e-3, 32)]["codes"]["Koszul-174"]["combined_fails"] == 1
    assert h_map[("SD6", 1e-3, 64)]["codes"]["MS-96"]["combined_fails"] == 9
    assert h_map[("SD6", 1e-3, 64)]["codes"]["Koszul-138"]["combined_fails"] == 1
    assert h_map[("SD6", 2e-3, 32)]["codes"]["MS-96"]["combined_fails"] == 134
    assert h_map[("SD6", 2e-3, 32)]["codes"]["Koszul-138"]["combined_fails"] == 59
    assert h_map[("SD6", 2e-3, 32)]["codes"]["Koszul-186"]["combined_fails"] == 50
    assert h_map[("SI1000", 2e-3, 32)]["codes"]["MS-96"]["combined_fails"] == 200
    assert h_map[("SI1000", 2e-3, 32)]["codes"]["Koszul-174"]["combined_fails"] == 83
    # Verify exact aggregate block & logical-qubit-round counts (940,000 blocks, 203.52M logical-qubit rounds!)
    tot_blks = sum(r["total_shots_ZX"] * len(r["codes"]) for r in v22h["highstat_showdown"])
    tot_q_rnds = sum(r["total_shots_ZX"] * len(r["codes"]) * 6 * r["R"] for r in v22h["highstat_showdown"])
    assert tot_blks == 940000 and tot_q_rnds == 203520000

    # 10. v0.2.3 Certified ExactWt2LookupDecoder (D_2 + Simd8) -> 0/2.40M wt-2 fails, cubic O(p^3) crossover & wt-5 serialized witnesses
    v23 = json.loads((DATA / "v023_exact_wt2_cubic_decoder.json").read_text(encoding="utf-8"))
    for b in ("Z", "X"):
        assert v23["exact_wt2_lookup_tables"][b]["all_wt2_active_fails"] == 0
        assert v23["exact_wt2_lookup_tables"][b]["all_wt2_pairs_verified"] == 1200475
        assert v23["wt5_serialized_witnesses"][b]["weight"] == 5 and len(v23["wt5_serialized_witnesses"][b]["dem_col_indices"]) == 5
    p1e4 = v23["mc_cubic_scaling_showdown"][0]
    assert p1e4["p"] == 1e-4 and p1e4["2flag_D2_plus_Simd8_blk_fails"] == 27 and p1e4["1flag_22cx_Simd8_blk_fails"] == 35
    assert v23["slopes"]["2flag_D2_plus_Simd8_log_slope"] > 2.6

    print("[PASS] ALL v0.2.3 HEADLINE NUMBERS VERIFIED AGAINST RAW OPEN JSON DATASETS!")


if __name__ == "__main__":
    main()
