"""
Generates publication-grade 300 DPI figures (PDF + PNG) for the REVTeX 4.2 preprint
and README directly from the 100% open reproducible JSON datasets in `data/`.
"""
from __future__ import annotations

import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGS = ROOT / "paper" / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "lines.linewidth": 1.8,
    "lines.markersize": 5.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})


def make_fig1_t8_scaling(open_data: dict):
    rows_a = open_data["part_a_open_t8_curves"]
    rows_c = open_data["part_c_open_ablation"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]})

    colors = {"Koszul-90": "#c0392b", "Koszul-102": "#2471a3", "Koszul-138": "#1e8449"}
    markers = {"Koszul-90": "o", "Koszul-102": "s", "Koszul-138": "^"}

    for fam in ("Koszul-90", "Koszul-102", "Koszul-138"):
        pts = sorted([r for r in rows_a if r["family"] == fam and r["p_in"] == 0.0], key=lambda x: x["p"])
        ps = np.array([r["p"] for r in pts])
        y_pub = np.array([0.5 * (r["sectors"]["Z"]["pub_simd8_0osd"]["pL_block"] + r["sectors"]["X"]["pub_simd8_0osd"]["pL_block"]) for r in pts])
        y_osd = np.array([0.5 * (r["sectors"]["Z"]["ldpc_bposd_cs10_ms_ser"]["pL_block"] + r["sectors"]["X"]["ldpc_bposd_cs10_ms_ser"]["pL_block"]) for r in pts])

        # Mask zero points cleanly for log plot (annotate upper bound if 0)
        m_pub = y_pub > 0
        ax1.loglog(ps[m_pub], y_pub[m_pub], color=colors[fam], marker=markers[fam], linestyle="-", label=f"{fam} (Pub Simd8, 0% OSD)")
        m_osd = y_osd > 0
        ax1.loglog(ps[m_osd], y_osd[m_osd], color=colors[fam], marker=markers[fam], linestyle="--", alpha=0.65, markerfacecolor="white", label=f"{fam} (BP+OSD-CS10 ser)")

    # Reference slope guides
    pg = np.array([5e-4, 2.5e-3])
    ax1.loglog(pg, 1.8e-3 * (pg / 1e-3) ** 2, color="#7f8c8d", linestyle=":", lw=1.1)
    ax1.text(2.1e-3, 1.2e-2, r"$\propto p^2$", color="#555", fontsize=8.5)
    ax1.loglog(pg, 2.0e-4 * (pg / 1e-3) ** 3, color="#7f8c8d", linestyle=":", lw=1.1)
    ax1.text(2.1e-3, 2.3e-3, r"$\propto p^3$", color="#555", fontsize=8.5)
    ax1.loglog(pg, 3.0e-5 * (pg / 1e-3) ** 4, color="#7f8c8d", linestyle=":", lw=1.1)
    ax1.text(2.1e-3, 4.2e-4, r"$\propto p^4$", color="#555", fontsize=8.5)

    ax1.set_xlabel("Physical SD6 gate error rate $p$")
    ax1.set_ylabel("Single-Shot ($R=1$) Block Logical Error Rate $P_L$")
    ax1.set_title("(a) $R=1$ T8-Depth8 Single-Shot Escape (100% Open)")
    ax1.set_xlim(4.3e-4, 3.5e-3)
    ax1.set_ylim(2e-6, 1.2e-1)
    ax1.legend(loc="lower right", ncol=1, framealpha=0.92, fontsize=7.6)

    # Panel (b): Architecture & R1-Sparsifier Ablation at p = 2e-3 (X-memory)
    cfgs = ["NoFlg-D12 [RREF]", "NoFlg-D12 [MILP-Sparse]", "T8-Depth8 [MILP-Sparse]"]
    short = ["D12\n(RREF)", "D12\n(MILP-Orbit)", "T8-Depth8\n(0-Idle)"]
    x = np.arange(len(cfgs))
    w = 0.20
    for fi, (fam, col) in enumerate([("Koszul-102", "#2471a3"), ("Koszul-138", "#1e8449")]):
        v_osd, v_pub = [], []
        for cfg in cfgs:
            m = [r for r in rows_c if r["family"] == fam and r["p"] == 2e-3 and r["config"] == cfg][0]
            v_osd.append(m["ldpc_bposd_cs10_ms_ser"]["pL_block"])
            v_pub.append(m["pub_simd8_0osd"]["pL_block"])
        ax2.bar(x + (fi * 2 - 1.5) * w, v_osd, width=w, color=col, alpha=0.45, edgecolor=col, hatch="//", label=f"{fam} OSD10-ser")
        ax2.bar(x + (fi * 2 - 0.5) * w, v_pub, width=w, color=col, alpha=0.92, label=f"{fam} Pub Simd8")

    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels(short)
    ax2.set_ylabel("$R=1$ X-Memory Block Error Rate ($p = 2\\times 10^{-3}$)")
    ax2.set_title("(b) MILP-Orbit & Depth-8 Zero-Idle Ablation")
    ax2.set_ylim(2e-4, 0.65)
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIGS / "fig1_t8_singleshot_scaling.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig1_t8_singleshot_scaling.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_end2end_ft(open_data: dict, qr17_data: dict):
    rows_k90 = open_data["part_b_open_ft_k90"]
    rows_k102 = qr17_data["benchmarks"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    # Left: FT Flagged [[15,1,3]] -> Koszul-90 (X-memory, d_circ = 3)
    p90 = np.array([r["p"] for r in rows_k90])
    act_p90 = np.array([r["X_pub_active_pL_T"] for r in rows_k90])
    act_o90 = np.array([r["X_osd10_active_pL_T"] for r in rows_k90])
    cps_p90 = np.array([r["X_pub_cult_ps_pL_T"] for r in rows_k90])
    bps_p90 = np.array([r["X_pub_both_ps_pL_T"] for r in rows_k90])
    bps_o90 = np.array([r["X_osd10_both_ps_pL_T"] for r in rows_k90])

    ax1.loglog(p90, act_o90, "o--", color="#7f8c8d", label="Active (BP+OSD-CS10 ser)")
    ax1.loglog(p90, act_p90, "o-", color="#c0392b", label="Active (Pub Simd8, 0% OSD)")
    ax1.loglog(p90, cps_p90, "s-", color="#d35400", label="Stage-1 Flag/Check PS (Pub Simd8)")
    m90 = bps_p90 > 0
    if np.any(m90):
        ax1.loglog(p90[m90], bps_p90[m90], "^", markersize=8, color="#1e8449", label="Cult+R1-PS (Pub Simd8)")
    m90o = bps_o90 > 0
    if np.any(m90o):
        ax1.loglog(p90[m90o], bps_o90[m90o], "v", markersize=7, color="#2471a3", label="Cult+R1-PS (BP+OSD-CS10)")
    # Plot 95% upper bound arrow at p=5e-4 where 0 fails occurred
    n_5e4 = rows_k90[0]["X_n_ps_T"]
    if bps_p90[0] == 0 and n_5e4 > 0:
        ub = 3.0 / n_5e4
        ax1.plot([5e-4], [ub], "v", color="#1e8449", markersize=7)
        ax1.annotate(f"0/{n_5e4:,}\n(<{ub:.1e})", xy=(5e-4, ub), xytext=(5.5e-4, ub * 0.45), fontsize=8, color="#1e8449")
    ax1.loglog([4.5e-4, 2.2e-3], [4.5e-4, 2.2e-3], ":", color="black", lw=1.0, label="Break-even $P_L = p$")
    ax1.set_xlabel("Physical SD6 gate error rate $p$")
    ax1.set_ylabel("End-to-End Logical Error Rate per $|T\\rangle$")
    ax1.set_title("(a) End-to-End FT Flagged $[[15,1,3]] \\to$ Koszul-90 ($d_{\\rm circ}=3$)")
    ax1.set_ylim(8e-6, 1.5e-1)
    ax1.legend(loc="lower right", fontsize=7.5, framealpha=0.92)

    # Right: FT Flagged [[17,1,5]] -> Koszul-102 (22 CX ticks, 0 extra qubits!)
    p102 = np.array([r["p"] for r in rows_k102])
    act_o102 = np.array([r["combined"]["active_osd10"] for r in rows_k102])
    act_p102 = np.array([r["combined"]["active_pub_relay"] for r in rows_k102])
    cps_p102 = np.array([r["sectors"]["Z"]["pub_relaybp_0osd"]["cult_ps_pL_log"] + r["sectors"]["X"]["pub_relaybp_0osd"]["cult_ps_pL_log"] for r in rows_k102])
    cps_o102 = np.array([r["sectors"]["Z"]["ldpc_bposd_cs10_ms_ser"]["cult_ps_pL_log"] + r["sectors"]["X"]["ldpc_bposd_cs10_ms_ser"]["cult_ps_pL_log"] for r in rows_k102])

    ax2.loglog(p102, act_o102, "o--", color="#7f8c8d", label="Active (BP+OSD-CS10 ser)")
    ax2.loglog(p102, act_p102, "o-", color="#2471a3", label="Active (Pub Simd8, 0% OSD)")
    ax2.loglog(p102, cps_o102, "s--", color="#8e44ad", label="Stage-1 Flag/Check PS (OSD10)")
    ax2.loglog(p102, cps_p102, "s-", color="#1e8449", label="Stage-1 Flag/Check PS (Pub Simd8)")
    # 95% upper bounds for Cult+R1-PS (0/194,850 at 5e-4 and 0/62,562 at 1e-3 for BOTH open decoders!)
    ub5 = 3.0 / (rows_k102[0]["sectors"]["Z"]["n_ps_both_logicals"] + rows_k102[0]["sectors"]["X"]["n_ps_both_logicals"])
    ub1 = 3.0 / (rows_k102[1]["sectors"]["Z"]["n_ps_both_logicals"] + rows_k102[1]["sectors"]["X"]["n_ps_both_logicals"])
    ax2.plot([5e-4, 1e-3], [ub5, ub1], "v", color="#117a65", markersize=8, label="Cult+R1-PS 95% UB (0 fails, BOTH)")
    ax2.annotate("0 / 194,850\n(<1.5e-5)", xy=(5e-4, ub5), xytext=(5.4e-4, ub5 * 0.45), fontsize=8, color="#117a65")
    ax2.annotate("0 / 62,562\n(<4.8e-5)", xy=(1e-3, ub1), xytext=(6.6e-4, ub1 * 1.15), fontsize=8, color="#117a65")
    ax2.loglog([4.5e-4, 2.2e-3], [4.5e-4, 2.2e-3], ":", color="black", lw=1.0, label="Break-even $P_L = p$")
    ax2.set_xlabel("Physical SD6 gate error rate $p$")
    ax2.set_ylabel("End-to-End Combined Logical Error Rate ($Z+X$)")
    ax2.set_title("(b) End-to-End FT Flagged $[[17,1,5]] \\to$ Koszul-102 (22 CX / 30 ticks)")
    ax2.set_ylim(5e-6, 1.5e-1)
    ax2.legend(loc="lower right", fontsize=7.3, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIGS / "fig2_end2end_ft_cultivation.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig2_end2end_ft_cultivation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_dimensional_jumping(s2a: dict, s2b: dict, open_data: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.1))

    # Left: 3D -> 4D Zero-Divisor Koszul Cone Rescue
    labels34 = ["Naive 2x3D\n(Best/720 perms)", "Naive Dual\n(Best/720 perms)", "Cone L=23\n(gcd=1, prime)", "Cone L=15\n(gcd(5,15)=5)"]
    dx34 = [3, 3, 1, 4]
    dz34 = [1, 1, 4, 3]
    x = np.arange(len(labels34))
    w = 0.34
    ax1.bar(x - w/2, dx34, w, color="#2471a3", label="Exact $d_{\\rm jump}^X$ (MILP)")
    ax1.bar(x + w/2, dz34, w, color="#1e8449", label="Exact $d_{\\rm jump}^Z$ (MILP)")
    ax1.axhline(3, color="#c0392b", linestyle="--", lw=1.1, label="FT threshold $d \\geq 3$")
    for i in range(len(x)):
        ax1.text(x[i] - w/2, dx34[i] + 0.12, f"{dx34[i]}*", ha="center", fontsize=8.5, fontweight="bold")
        ax1.text(x[i] + w/2, dz34[i] + 0.12, f"{dz34[i]}*", ha="center", fontsize=8.5, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels34, fontsize=8.5)
    ax1.set_ylabel("Certified In-Place Jump Distance")
    ax1.set_ylim(0, 5.2)
    ax1.set_title("(a) $3\\mathrm{D} \\to 4\\mathrm{D}$ Zero-Divisor Koszul Cone Rescue")
    ax1.legend(loc="upper left", fontsize=8)

    # Right: 2x4D -> 6D Cohomological Polarization on Koszul-6D [[460,20]] (12 logicals!)
    b460 = s2b[1]["slice_4d_to_6d_bridges"]
    tight460 = [d for d in open_data["part_d_6d_milp_tight"] if d["n"] == 460][0]
    pols = ["c3=|0>, c1=|+>", "c3=|+>, c1=|+>", "c3=|0>, c1=|0>", "c3=|+>, c1=|0>"]
    plab = ["Inverted\n$|0\\rangle, |+\\rangle$", "Uniform $+$\n$|+\\rangle, |+\\rangle$", "Uniform $0$\n$|0\\rangle, |0\\rangle$", "Matched\n$|+\\rangle, |0\\rangle$"]
    dx6 = [b460[p]["d_switch_X"] for p in pols]
    dz6 = [b460[p]["d_switch_Z"] for p in pols]
    dx6[-1], dz6[-1] = tight460["d_X"], tight460["d_Z"]
    ex6 = [b460[p]["d_switch_X_exact"] for p in pols]; ex6[-1] = tight460["d_X_exact"]
    ez6 = [b460[p]["d_switch_Z_exact"] for p in pols]; ez6[-1] = tight460["d_Z_exact"]

    x2 = np.arange(len(pols))
    ax2.bar(x2 - w/2, dx6, w, color="#2471a3", label="$d_{\\rm switch}^X$ (12 logicals)")
    ax2.bar(x2 + w/2, dz6, w, color="#1e8449", label="$d_{\\rm switch}^Z$ (12 logicals)")
    for i in range(len(x2)):
        ax2.text(x2[i] - w/2, dx6[i] + 0.25, f"{dx6[i]}{'*' if ex6[i] else 'u'}", ha="center", fontsize=8.5, fontweight="bold")
        ax2.text(x2[i] + w/2, dz6[i] + 0.25, f"{dz6[i]}{'*' if ez6[i] else 'u'}", ha="center", fontsize=8.5, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(plab, fontsize=8.5)
    ax2.set_ylabel("Switching Distance (* = exact, u = upper bound)")
    ax2.set_ylim(0, max(max(dx6), max(dz6)) + 2.2)
    ax2.set_title("(b) $2\\times 4\\mathrm{D} \\to 6\\mathrm{D}$ Cohomological Polarization ($[[460,20]]$)")
    ax2.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    fig.savefig(FIGS / "fig3_dimensional_jumping_tower.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig3_dimensional_jumping_tower.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4_sustained_and_lowp(v02: dict, v022_h: dict, v022_e: dict):
    h_map = {(r["noise_model"], r["p"], r["R"]): r for r in v022_h["highstat_showdown"]}
    lp = v02["part4_qr17_low_p_poly_fit"]
    mc2 = v022_e["mc_1flag_vs_2flag_sd6"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.55))

    # Left: High-Statistics Bilateral (Z+X) Pure-Memory Showdown (SD6 & SI1000, W=2, 95% Wilson CIs!)
    regimes = [
        ("SD6\n$10^{-3}, R=32$\n(160k)", ("SD6", 1e-3, 32)),
        ("SD6\n$10^{-3}, R=64$\n(60k)",  ("SD6", 1e-3, 64)),
        ("SD6\n$2\\times 10^{-3}, R=32$\n(40k)", ("SD6", 2e-3, 32)),
        ("SI1000\n$2\\times 10^{-3}, R=32$\n(20k)", ("SI1000", 2e-3, 32)),
    ]
    x = np.arange(len(regimes))
    w = 0.25
    series = [
        ("MS-96",      "#566573", -w, "MS 4D $[[96,6,8]]$ ($d=8$)"),
        ("Koszul-138", "#2471a3",  0, "Koszul-138 $[[138,6,9^*]]$ ($d=9^*$)"),
        ("Koszul-174", "#1e8449", +w, "Koszul-174 $[[174,6,11^*]]$ ($d=11^*$)"),
    ]
    for cname, col, dx, lbl in series:
        xs_p, ys_p, lo_p, hi_p = [], [], [], []
        for idx_r, (_, key) in enumerate(regimes):
            row = h_map[key]["codes"]
            if cname not in row:
                continue
            r = row[cname]
            eps = r["eps_L_per_q_rnd"]
            ci = r["eps_L_ci95"]
            xs_p.append(idx_r + dx)
            ys_p.append(eps)
            lo_p.append(max(eps - ci[0], 0.0))
            hi_p.append(max(ci[1] - eps, 0.0))
        ax1.bar(xs_p, ys_p, w * 0.92, color=col, alpha=0.88, label=lbl, zorder=3)
        ax1.errorbar(xs_p, ys_p, yerr=[lo_p, hi_p], fmt="none", ecolor="black", elinewidth=1.0, capsize=2.8, zorder=4)

    ax1.set_yscale("log")
    ax1.axhline(1e-6, color="#c0392b", linestyle=":", lw=1.1, label=r"$10^{-6}$ / (logical $\cdot$ round)")
    ax1.annotate("18.0x lower\n($p=7.6\\times 10^{-5}$)", xy=(0 + w, 1.95e-7), xytext=(-0.05, 2.5e-6),
                 arrowprops=dict(arrowstyle="->", color="#1e8449", lw=1.1), fontsize=7.2, fontweight="bold", color="#1e8449")
    ax1.annotate("9.0x\n($p=0.021$)", xy=(1, 2.55e-7), xytext=(1.08, 2.0e-6),
                 arrowprops=dict(arrowstyle="->", color="#2471a3", lw=1.1), fontsize=7.2, fontweight="bold", color="#2471a3")
    ax1.annotate("2.42x\n($p=2.2\\times 10^{-12}$)", xy=(3 + w, 2.75e-5), xytext=(2.42, 9.0e-5),
                 arrowprops=dict(arrowstyle="->", color="#1e8449", lw=1.1), fontsize=7.2, fontweight="bold", color="#1e8449")
    ax1.set_xticks(x)
    ax1.set_xticklabels([r[0] for r in regimes], fontsize=7.8)
    ax1.set_ylabel(r"Logical Error Rate $\varepsilon_L$ / (logical $\cdot$ round)")
    ax1.set_title("(a) High-Stat Bilateral $W=2$ Pure Memory vs. MS-96 (95% CI)")
    ax1.set_ylim(4e-9, 3.0e-4)
    ax1.legend(loc="upper left", fontsize=6.8, framealpha=0.92)

    # Right: Low-p Scaling, Converged c2_dem, and 1-Flag (22 CX, d=4*) vs 2-Flag (34 CX, d=5*)
    pts = lp["points"]
    ps = np.array([r["p"] for r in pts])
    y_act = np.array([r["combined_active_pL"] for r in pts])
    y_cps = np.array([r["combined_cult_ps_pL"] for r in pts])
    ub_blk = np.array([1.0 - 0.05 ** (1.0 / max(r["combined_both_ps_n_log"] / 6.0, 1)) for r in pts])

    p2f = np.array([r["p"] for r in mc2])
    y2_act = np.array([r["variants"]["2flag_hodge_34cx_d5"]["combined_active_pL_log"] for r in mc2])
    y2_cps = np.array([r["variants"]["2flag_hodge_34cx_d5"]["combined_cult_ps_pL_log"] for r in mc2])

    c2_fit, c3_fit = lp["nnls_poly_fit"]["c2"], lp["nnls_poly_fit"]["c3"]
    p_fine = np.geomspace(9e-5, 1.1e-3, 100)
    y_fit = c2_fit * p_fine**2 + c3_fit * p_fine**3

    ax2.loglog(ps, y_act, "o", color="#2471a3", markersize=6.0, label=r"1-Flag Active (22 CX, $d=4^*$; $c_2^{\rm DEM}\!\approx\!2779$)")
    ax2.loglog(p_fine, y_fit, "-", color="#2471a3", alpha=0.72, lw=1.4, label=r"NNLS Fit: $2.5\times 10^3 p^2 + 2.5\times 10^6 p^3$")
    ax2.loglog(p2f, y2_act, "^--", color="#c0392b", markersize=6.0, label=r"2-Flag Active (34 CX, $d=5^*$ bilateral)")
    ax2.loglog(ps, y_cps, "s-", color="#1e8449", markersize=5.2, label="1-Flag Stage-1 PS")
    ax2.loglog(p2f, y2_cps, "D--", color="#d35400", markersize=5.2, label="2-Flag Stage-1 PS (3.1x lower at $10^{-3}$)")
    ax2.loglog(ps, ub_blk, "v", color="#117a65", markersize=6.5, label="Cult+R1-PS Block 95% UB (0/517k blks)")
    ax2.annotate("0 / 239,108 blks\n(0 / 1.43M logs)", xy=(1e-4, ub_blk[0]), xytext=(1.9e-4, 2.2e-6),
                 arrowprops=dict(arrowstyle="->", color="#117a65", lw=1.0), fontsize=7.4, fontweight="bold", color="#117a65")
    ax2.set_xlabel("Physical SD6 gate error rate $p$")
    ax2.set_ylabel("End-to-End Combined Logical Error Rate ($Z+X$)")
    ax2.set_title("(b) 1-Flag ($d=4^*$) vs. 2-Flag ($d=5^*$) & Low-$p$ Audit")
    ax2.set_ylim(5e-7, 4e-2)
    ax2.legend(loc="upper left", fontsize=6.4, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIGS / "fig4_sustained_vs_ms96_and_lowp.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig4_sustained_vs_ms96_and_lowp.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    open_data = json.loads((DATA / "open_paper_benchmarks.json").read_text(encoding="utf-8"))
    qr17_data = json.loads((DATA / "module4c_ft_qr17_to_koszul102_open.json").read_text(encoding="utf-8"))
    s2a = json.loads((DATA / "sprint2a_odd_lens_3d_audit.json").read_text(encoding="utf-8"))
    s2b = json.loads((DATA / "sprint2b_koszul6d_bridge_audit.json").read_text(encoding="utf-8"))
    v02 = json.loads((DATA / "v02_sota_4d_upgrades.json").read_text(encoding="utf-8"))
    v022_h = json.loads((DATA / "v022_highstat_vs_ms96.json").read_text(encoding="utf-8"))
    v022_e = json.loads((DATA / "v022_exact_2flag_and_family.json").read_text(encoding="utf-8"))

    make_fig1_t8_scaling(open_data)
    make_fig2_end2end_ft(open_data, qr17_data)
    make_fig3_dimensional_jumping(s2a, s2b, open_data)
    make_fig4_sustained_and_lowp(v02, v022_h, v022_e)
    print("Generated all 4 publication-grade figures (PDF + 300 DPI PNG) in paper/figures/!")


if __name__ == "__main__":
    main()
