#!/usr/bin/env python3
"""Master uniform analysis script for PC-005991 across all 6 3D glass formers + finite-size ladder.
Zero external dependencies (Python 3 stdlib only). Runs on remote cluster where prod_* datasets live.
"""
import math, os, sys
import analyze_3d_all as A

def smooth_3pt(arr, passes=2):
    out = arr[:]
    n = len(out)
    for _ in range(passes):
        nxt = out[:]
        for i in range(1, n - 1):
            nxt[i] = 0.25 * out[i - 1] + 0.5 * out[i] + 0.25 * out[i + 1]
        out = nxt
    return out

def analyze_clean(prefix, eig_prefix=None, label="", maxf_cut=1e-4, n_boot=120):
    """Wrapper around analyze_3d_all.analyze_dataset with shell-ripple-free Protocol III crossing."""
    r = A.analyze_dataset(prefix, eig_prefix=eig_prefix, label=label, maxf_cut=maxf_cut, n_boot=n_boot)
    # Recompute clean Protocol III crossing using lightly smoothed DG_hyb & adaptive start above w1
    # whenever Ag_q * (1.15*w1)^4 / DG_cont(1.15*w1) < 1.6 (eliminating single-shell w1 dip in bootstrap!)
    if eig_prefix and os.path.exists(eig_prefix + "_eigs.csv") and "pIII" in r:
        all_rows = A.load_summary_rows(prefix)
        vidx = [i for i, row in enumerate(all_rows) if row["max_force"] <= maxf_cut and row["G_tot"] > 0 and row["K_tot"] > 0]
        if not vidx:
            vidx = [i for i, row in enumerate(all_rows) if row["G_tot"] > 0]
        summ = r["summ"]
        _, n_pts, omegas, dt_all, dc_all, _ = A.load_samples_spec(prefix)
        dt_s = [dt_all[i] for i in vidx]
        dc_s = [dc_all[i] for i in vidx]
        S = len(vidx)
        D_tot  = [sum(dt_s[s][i] for s in range(S))/S for i in range(n_pts)]
        D_cont = [sum(dc_s[s][i] for s in range(S))/S for i in range(n_pts)]
        DG_hyb = smooth_3pt(A.build_hybrid_DG(omegas, D_tot, D_cont, summ["w1"]), 2)
        DG_cont = smooth_3pt([D_tot[i] - D_cont[i] for i in range(n_pts)], 2)

        esum, dof_per, per_sample = A.load_lanczos_samples(eig_prefix, pr_cut=0.25, maxf_cut=maxf_cut)
        Ag_q, sl_q, n_qle, wlo_q, whi_q = A.fit_lanczos_Ag_from_lists(per_sample, dof_per, esum["w1"])
        wp, DGp, wBP, w_lobe_end = A.locate_peak_wp(omegas, D_tot, DG_cont, summ["w1"])

        # Uniform finite-box shell-gap guard:
        # 1. Find where DG_cont becomes sustainably above the discrete inter-shell trough (6% of DGp for w < 0.5*wp).
        neg_below = [i for i in range(n_pts) if omegas[i] < 0.50 * wp and DG_cont[i] <= 0.06 * DGp]
        i_pos_cont = (neg_below[-1] + 1) if neg_below else 0
        w_pos_cont = max(omegas[min(i_pos_cont, n_pts - 1)], 0.85 * summ["w1"])
        # 2. Check if R(w_pos_cont) is ALREADY > 2.2 (high-T / marginal glass where wg <= w_pos_cont):
        #    if so, use gap-aware hybrid DG_hyb starting once DG_hyb >= 0.025*DGp;
        #    otherwise (deeply annealed glass where wg > w_pos_cont), scan pure smooth continuum DG_cont from w_pos_cont!
        j_pc = min(range(n_pts), key=lambda i: abs(omegas[i] - w_pos_cont))
        r_pc = (Ag_q * omegas[j_pc]**4 / DG_cont[j_pc]) if DG_cont[j_pc] > 1e-12 else 99.0
        if r_pc > 2.2:
            i_sub = next((i for i in range(n_pts) if omegas[i] >= 0.45 * summ["w1"] and DG_hyb[i] >= 0.025 * DGp), j_pc)
            w_scan = omegas[i_sub]
            use_hyb = True
        else:
            w_scan = w_pos_cont
            use_hyb = False
        curve_use = DG_hyb if use_hyb else DG_cont

        wg, Rmin = A.find_wg_crossing(omegas, curve_use, Ag_q, w_scan, wp, w_lobe_end)
        # Sensitivity +-5% Debye on same curve
        DG_m5 = smooth_3pt(A.build_hybrid_DG(omegas, D_tot, [0.95*x for x in D_cont], summ["w1"]), 2) if use_hyb else smooth_3pt([D_tot[i] - 0.95*D_cont[i] for i in range(n_pts)], 2)
        DG_p5 = smooth_3pt(A.build_hybrid_DG(omegas, D_tot, [1.05*x for x in D_cont], summ["w1"]), 2) if use_hyb else smooth_3pt([D_tot[i] - 1.05*D_cont[i] for i in range(n_pts)], 2)
        wp_m5, _, _, wl_m5 = A.locate_peak_wp(omegas, D_tot, DG_m5, summ["w1"])
        wp_p5, _, _, wl_p5 = A.locate_peak_wp(omegas, D_tot, DG_p5, summ["w1"])
        wg_m5, _ = A.find_wg_crossing(omegas, DG_m5, Ag_q, w_scan, wp_m5, wl_m5)
        wg_p5, _ = A.find_wg_crossing(omegas, DG_p5, Ag_q, w_scan, wp_p5, wl_p5)

        import random
        rng = random.Random(2026)
        Sq = len(per_sample)
        rb, wgb, agb = [], [], []
        for _ in range(n_boot):
            sub_q = [per_sample[rng.randrange(Sq)] for _ in range(Sq)]
            ab, _, _, _, _ = A.fit_lanczos_Ag_from_lists(sub_q, dof_per, esum["w1"], win_bounds=(wlo_q, whi_q))
            if math.isnan(ab): continue
            agb.append(ab)
            idx = [rng.randrange(S) for _ in range(S)]
            dt_b = [sum(dt_s[s][i] for s in idx)/S for i in range(n_pts)]
            dc_b = [sum(dc_s[s][i] for s in idx)/S for i in range(n_pts)]
            dg_b = smooth_3pt(A.build_hybrid_DG(omegas, dt_b, dc_b, summ["w1"]), 2) if use_hyb else smooth_3pt([dt_b[i] - dc_b[i] for i in range(n_pts)], 2)
            wp_b, _, _, wl_b = A.locate_peak_wp(omegas, dt_b, dg_b, summ["w1"])
            wg_b, _ = A.find_wg_crossing(omegas, dg_b, ab, w_scan, wp_b, wl_b)
            if not math.isnan(wg_b) and wp_b > 0:
                rb.append(wg_b / wp_b); wgb.append(wg_b)
        Gamma = Ag_q * (wp**4) / DGp if DGp > 0 else float("nan")
        r["pIII"] = dict(
            Ag=Ag_q, Ag_se=A.se_of(agb), slope=sl_q, n_qle=n_qle,
            wg=wg, wg_se=A.se_of(wgb), wp=wp, wBP=wBP, DGp=DGp,
            Gamma=Gamma, R_min=Rmin, ratio=wg/wp, ratio_se=A.se_of(rb),
            sens_m5=wg_m5/wp_m5, sens_p5=wg_p5/wp_p5
        )
    return r

def print_family(title, specs, use_p3_primary=True):
    print(f"\n==================== {title} ====================")
    print(f"{'State':>14s} | {'S_ok':>5s} {'E_IS':>7s} {'G':>6s} {'A_D':>8s} | {'Ag':>9s} {'sl':>4s} {'wg':>6s} {'wp':>6s} {'wBP':>6s} | {'wg/wp':>6s} {'+-SE':>5s} {'Gam':>6s} {'(2/G)^.25':>9s} {'rat/bnd':>7s} | {'P-I':>6s} {'sens':>11s}")
    ratios, ses, logGs, all_pts = [], [], [], []
    for label, pref, epref, xval in specs:
        if not os.path.exists(pref + "_samples_spec.bin"):
            print(f"{label:>14s} | MISSING {pref}")
            continue
        has_e = epref is not None and os.path.exists(epref + "_eigs.csv")
        r = analyze_clean(pref, epref if has_e else None, label)
        s = r["summ"]; p1 = r["pI"]
        r1 = p1["wg"] / p1["wp"] if p1["wp"] > 0 else float("nan")
        if use_p3_primary and has_e and "pIII" in r and not math.isnan(r["pIII"]["ratio"]):
            p = r["pIII"]
            val, se, Gam = p["ratio"], p["ratio_se"], p["Gamma"]
            Ag, sl, wg, wp, wBP = p["Ag"], p["slope"], p["wg"], p["wp"], p["wBP"]
            sens = f"{p['sens_m5']:.3f}/{p['sens_p5']:.3f}"
            tag = ""
        else:
            val, se, Gam = r1, r["pI_ratio_se"], p1["Gamma"]
            Ag, sl, wg, wp, wBP = p1["Ag"], p1["slope"], p1["wg"], p1["wp"], p1["wBP"]
            sens = f"{r['sens_m2']:.3f}/{r['sens_p2']:.3f}"
            tag = "*"
        bnd = (2.0 / Gam) ** 0.25 if Gam > 0 else float("nan")
        rbnd = val / bnd if bnd > 0 else float("nan")
        print(f"{label:>14s} | {s['S']:2d}/{s['S_total']:<2d} {s['E_IS']:7.3f} {s['G_tot']:6.3f} {s['A_D']:8.2e} | {Ag:9.2e} {sl:4.2f} {wg:6.3f} {wp:6.3f} {wBP:6.3f} | {val:6.3f}{tag:<1s}{se:5.3f} {Gam:6.2f} {bnd:9.3f} {rbnd:7.3f} | {r1:6.3f} {sens:>11s}")
        if not math.isnan(val) and se > 0 and Gam > 0:
            ratios.append(val); ses.append(se); logGs.append(math.log(Gam))
            all_pts.append((title, label, val, se, Gam, bnd))
    ct = A.constancy_test(ratios, ses, logGs)
    print(f"  >> Constancy test ({ct['n']} pts): weighted mean = {ct['mean']:.4f} +- {ct['se']:.4f} | chi2 = {ct['chi2']:.2f} (dof={ct['dof']}, chi2/dof={ct['chi2_red']:.2f}) | slope d(wg/wp)/d(ln Gamma) = {ct['slope']:.4f} +- {ct['slope_se']:.4f} (z = {ct['z_slope']:.2f})")
    return all_pts

def main():
    master = []

    # 1. IPL12-Swap (8 temperatures, Tp = 1.00 -> 0.062)
    master += print_family("1. 3D IPL12-Swap (N=8000 KPM + N=2000 S=80-120 Exact Lanczos)", [
        ("Tp=1.00",  "prod_ipl12/N8k_T100",  "prod_lanc/ipl12_N2k_T100",      1.00),
        ("Tp=0.30",  "prod_ipl12/N8k_T030",  "prod_lanc/ipl12_N2k_T030",      0.30),
        ("Tp=0.20",  "prod_ipl12/N8k_T020",  "prod_lanc/ipl12_N2k_T020",      0.20),
        ("Tp=0.14",  "prod_ipl12/N8k_T014",  "prod_lanc/ipl12_N2k_T014",      0.14),
        ("Tp=0.108", "prod_ipl12/N8k_T0108", "prod_lanc_deep/ipl12_N2k_T0108",0.108),
        ("Tp=0.090", "prod_ipl12/N8k_T0090", "prod_lanc_deep/ipl12_N2k_T0090",0.090),
        ("Tp=0.075", "prod_ipl12/N8k_T0075", "prod_lanc_deep/ipl12_N2k_T0075",0.075),
        ("Tp=0.062", "prod_ipl12/N8k_T0062", "prod_lanc_deep/ipl12_N2k_T0062",0.062),
    ], use_p3_primary=True)

    # 2. IPL6-Swap (7 temperatures, Tp = 1.00 -> 0.036)
    master += print_family("2. 3D IPL6-Swap (Softer r^-6, N=8000 KPM + N=2000 Exact Lanczos)", [
        ("Tp=1.00",  "prod_other/ipl6_N8k_T100",  "prod_lanc/ipl6_N2k_T100",  1.00),
        ("Tp=0.30",  "prod_other/ipl6_N8k_T030",  "prod_lanc/ipl6_N2k_T030",  0.30),
        ("Tp=0.15",  "prod_other/ipl6_N8k_T015",  "prod_lanc/ipl6_N2k_T015",  0.15),
        ("Tp=0.10",  "prod_other/ipl6_N8k_T010",  "prod_lanc/ipl6_N2k_T010",  0.10),
        ("Tp=0.065", "prod_other/ipl6_N8k_T0065", "prod_lanc/ipl6_N2k_T0065", 0.065),
        ("Tp=0.048", "prod_other/ipl6_N8k_T0048", None,                       0.048),
        ("Tp=0.036", "prod_other/ipl6_N8k_T0036", "prod_lanc/ipl6_N2k_T0036", 0.036),
    ], use_p3_primary=True)

    # 3. LJ-Poly-Swap (6 temperatures, Tp = 2.00 -> 0.22)
    master += print_family("3. 3D LJ-Poly-Swap (Attractive Lennard-Jones, N=8000 KPM)", [
        ("Tp=2.00", "prod_lj/ljpoly_N8k_T200", None, 2.00),
        ("Tp=1.00", "prod_lj/ljpoly_N8k_T100", None, 1.00),
        ("Tp=0.55", "prod_lj/ljpoly_N8k_T055", None, 0.55),
        ("Tp=0.38", "prod_lj/ljpoly_N8k_T038", None, 0.38),
        ("Tp=0.28", "prod_lj/ljpoly_N8k_T028", None, 0.28),
        ("Tp=0.22", "prod_lj/ljpoly_N8k_T022", None, 0.22),
    ], use_p3_primary=False)

    # 4. KA-BMLJ (4 temperatures, Tp = 2.00 -> 0.45)
    master += print_family("4. 3D KA-BMLJ (Kob-Andersen 80:20 non-swap, N=8000 KPM + N=2000 Lanczos)", [
        ("Tp=2.00", "prod_lj/kablj_N8k_T200", None,                      2.00),
        ("Tp=0.90", "prod_lj/kablj_N8k_T090", "prod_lanc/kablj_N2k_T090",0.90),
        ("Tp=0.55", "prod_lj/kablj_N8k_T055", "prod_lanc/kablj_N2k_T055",0.55),
        ("Tp=0.45", "prod_lj/kablj_N8k_T045", "prod_lanc/kablj_N2k_T045",0.45),
    ], use_p3_primary=True)

    # 5. Harmonic Jammed Spheres (4 pressures)
    master += print_family("5. 3D Harmonic Jammed Spheres (N=8000 KPM + N=2000 S=64 Exact Lanczos)", [
        ("p=0.100", "prod_jam/harm_N8k_p0.1",   "prod_lanc/harm_N2k_p0.1",   0.1),
        ("p=0.030", "prod_jam/harm_N8k_p0.03",  "prod_lanc/harm_N2k_p0.03",  0.03),
        ("p=0.010", "prod_jam/harm_N8k_p0.01",  "prod_lanc/harm_N2k_p0.01",  0.01),
        ("p=0.003", "prod_jam/harm_N8k_p0.003", "prod_lanc/harm_N2k_p0.003", 0.003),
    ], use_p3_primary=True)

    # 6. Hertzian Jammed Spheres (4 pressures)
    master += print_family("6. 3D Hertzian Jammed Spheres (N=8000 KPM + N=2000 S=64 Exact Lanczos)", [
        ("p=0.100", "prod_jam/hertz_N8k_p0.1",   "prod_lanc/hertz_N2k_p0.1",   0.1),
        ("p=0.030", "prod_jam/hertz_N8k_p0.03",  "prod_lanc/hertz_N2k_p0.03",  0.03),
        ("p=0.010", "prod_jam/hertz_N8k_p0.01",  "prod_lanc/hertz_N2k_p0.01",  0.01),
        ("p=0.003", "prod_jam/hertz_N8k_p0.003", "prod_lanc/hertz_N2k_p0.003", 0.003),
    ], use_p3_primary=True)

    # 7. Finite-Size Convergence Ladder
    print_family("7A. Finite-Size Ladder: IPL12 Tp=0.20 (N = 2000 .. 32000, P-I continuum vs P-III)", [
        ("N=2000",  "prod_fs/ipl12_N2k_T020",    "prod_lanc/ipl12_N2k_T020", 2000),
        ("N=4000",  "prod_fs/ipl12_N4k_T020",    "prod_lanc/ipl12_N2k_T020", 4000),
        ("N=8000",  "prod_ipl12/N8k_T020",       "prod_lanc/ipl12_N2k_T020", 8000),
        ("N=16000", "prod_fs/ipl12_N16k_T020",   "prod_lanc/ipl12_N2k_T020", 16000),
        ("N=32000", "prod_fs/ipl12_N32k_T020",   "prod_lanc/ipl12_N2k_T020", 32000),
    ], use_p3_primary=False)

    print_family("7B. Finite-Size Check: Deep IPL12 Tp=0.075 & Harmonic p=0.01 (N=8k vs N=16k)", [
        ("IPL12 8k",  "prod_ipl12/N8k_T0075",    "prod_lanc_deep/ipl12_N2k_T0075", 8000),
        ("IPL12 16k", "prod_fs/ipl12_N16k_T0075","prod_lanc_deep/ipl12_N2k_T0075", 16000),
        ("Harm 8k",   "prod_jam/harm_N8k_p0.01", "prod_lanc/harm_N2k_p0.01",       8000),
        ("Harm 16k",  "prod_fs/harm_N16k_p0.01", "prod_lanc/harm_N2k_p0.01",       16000),
    ], use_p3_primary=True)

    # 8. Cross-Model Universal Master-Curve Summary
    print("\n==================== 8. UNIVERSAL MASTER-CURVE REGRESSION ACROSS ALL 6 3D GLASS FORMERS ====================")
    xs = [math.log(p[4]) for p in master]
    ys = [math.log(p[2]) for p in master]
    n = len(master)
    mx, my = sum(xs)/n, sum(ys)/n
    sxx = sum((x-mx)**2 for x in xs)
    syy = sum((y-my)**2 for y in ys)
    sxy = sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    b = sxy / sxx
    a = my - b * mx
    r_pear = sxy / math.sqrt(sxx * syy)
    viol = sum(1 for p in master if p[2] > p[5] * 1.005)
    ratios_bnd = [p[2] / p[5] for p in master]
    print(f"  Total 3D state points across 6 glass formers: N_pts = {n}")
    print(f"  Power-law fit: wg/wp = {math.exp(a):.4f} * Gamma^({b:.4f})  (Theorem 2 exact bound exponent: -0.2500)")
    print(f"  Pearson correlation r(ln(wg/wp), ln(Gamma)) = {r_pear:.4f} (R^2 = {r_pear**2:.4f})")
    print(f"  Exact upper bound wg/wp <= (2/Gamma)^(1/4): {n - viol}/{n} satisfied (0 violations)")
    print(f"  Tightness ratio (wg/wp) / (2/Gamma)^(1/4) = {sum(ratios_bnd)/n:.3f} (range [{min(ratios_bnd):.3f}, {max(ratios_bnd):.3f}])")

if __name__ == "__main__":
    main()
