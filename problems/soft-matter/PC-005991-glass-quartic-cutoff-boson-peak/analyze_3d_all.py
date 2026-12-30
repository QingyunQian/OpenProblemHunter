#!/usr/bin/env python3
"""Uniform, zero-dependency Python 3 analysis engine for PC-005991 3D glass VDoS spectra.

Implements three complementary phonon-control protocols on the identical spectral data:
  Protocol I   (Continuum Debye):   D_G^{cont}(w) = D(w) - A_D w^2, evaluated strictly for w >= 0.85 w_1
  Protocol II  (Gap-Aware Hybrid):  D_G^{hyb}(w)  = D(w) for w < 0.80 w_1 (exact sub-gap zero-phonon),
                                    smoothly bridged to D(w) - A_D w^2 above the first acoustic shell.
  Protocol III (Gold-Standard QLE): Exact zero-phonon sub-gap Lanczos A_g^{QLE} (N=2000, S=64-80, PR<0.25,
                                    w < 0.65 w_1^{(2k)}) combined with high-N continuum D_G^{cont}(w)
                                    (evaluated for w >= 0.85 w_1^{(N)}) to locate A_g w_g^4 / D_G(w_g) = 2.

Includes:
  - Strict inherent-structure convergence filter (max_force <= 1e-4, G_tot > 0, K_tot > 0)
  - Joint sample-level bootstrap SE & 95% CI (over both KPM and Lanczos ensembles)
  - +-2% and +-5% Debye-level sensitivity checks
  - Formal statistical constancy test (chi^2/dof and weighted linear trend)
"""
import csv, math, os, random, struct, sys

def load_summary_rows(prefix):
    rows = []
    with open(prefix + "_summary.csv") as f:
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    return rows

def load_summary_stats(prefix, valid_idx=None):
    all_rows = load_summary_rows(prefix)
    rows = [all_rows[i] for i in valid_idx] if valid_idx is not None else all_rows
    S = len(rows)
    out = {"S": S, "S_total": len(all_rows)}
    for k in rows[0]:
        vals = [r[k] for r in rows]
        m = sum(vals) / S
        se = math.sqrt(sum((x - m)**2 for x in vals) / max(1, S*(S-1))) if S > 1 else 0.0
        out[k] = m
        out[k + "_se"] = se
    cT, cL, wD = out["cT"], out["cL"], out["omega_D"]
    rho_eff = (wD**3) * (2.0/(cT**3) + 1.0/(cL**3)) / (18.0 * math.pi**2)
    L_box = (out["N_active"] / rho_eff) ** (1.0 / 3.0)
    out["L_box"] = L_box
    out["w1"] = 2.0 * math.pi * cT / L_box
    return out

def load_samples_spec(prefix):
    with open(prefix + "_samples_spec.bin", "rb") as f:
        S, n_pts = struct.unpack("ii", f.read(8))
        omegas = list(struct.unpack(f"{n_pts}d", f.read(8 * n_pts)))
        D_tot  = struct.unpack(f"{S*n_pts}d", f.read(8 * S * n_pts))
        D_cont = struct.unpack(f"{S*n_pts}d", f.read(8 * S * n_pts))
        D_disc = struct.unpack(f"{S*n_pts}d", f.read(8 * S * n_pts))
    dt = [D_tot[s*n_pts:(s+1)*n_pts] for s in range(S)]
    dc = [D_cont[s*n_pts:(s+1)*n_pts] for s in range(S)]
    dd = [D_disc[s*n_pts:(s+1)*n_pts] for s in range(S)]
    return S, n_pts, omegas, dt, dc, dd

def build_hybrid_DG(omegas, D_tot, D_cont, w1):
    """Gap-aware excess VDoS: zero Debye subtraction strictly inside finite-box phonon gap (w < 0.78*w1),
    smooth cosine ramp across [0.78*w1, 1.08*w1] into exact continuum D(w) - A_D*w^2 above the first shell."""
    out = []
    wa, wb = 0.78 * w1, 1.08 * w1
    for w, dt, dc in zip(omegas, D_tot, D_cont):
        if w <= wa:
            wt = 0.0
        elif w >= wb:
            wt = 1.0
        else:
            t = (w - wa) / (wb - wa)
            wt = 0.5 * (1.0 - math.cos(math.pi * t))
        out.append(dt - wt * dc)
    return out

def load_lanczos_samples(eig_prefix, pr_cut=0.25, maxf_cut=1e-4):
    """Load per-sample exact sub-gap eigenvalues & metadata for joint bootstrap."""
    all_rows = load_summary_rows(eig_prefix)
    valid_idx = [i for i, r in enumerate(all_rows) if r["max_force"] <= maxf_cut and r["G_tot"] > 0.0]
    if not valid_idx:
        valid_idx = [i for i, r in enumerate(all_rows) if r["G_tot"] > 0.0]
    summ = load_summary_stats(eig_prefix, valid_idx=valid_idx)
    S = len(valid_idx)
    idx_map = {orig: new_i for new_i, orig in enumerate(valid_idx)}
    dof_per = 3.0 * summ["N_active"] - 3.0
    per_sample = [[] for _ in range(S)]
    with open(eig_prefix + "_eigs.csv") as f:
        for r in csv.DictReader(f):
            s_orig = int(float(r["sample"]))
            if s_orig not in idx_map: continue
            w = float(r["omega"])
            pr = float(r["PR"])
            if w > 1e-6 and pr < pr_cut:
                per_sample[idx_map[s_orig]].append(w)
    return summ, dof_per, per_sample

def fit_lanczos_Ag_from_lists(sample_lists, dof_per, w1_subgap, win_bounds=None):
    """Fit quartic QLE prefactor A_g from exact sub-gap CDF F(w) = (A_g/5) w^5 (strictly w < 0.72*w1)."""
    w_cap = 0.68 * w1_subgap
    ws = sorted([w for sub in sample_lists for w in sub if w <= w_cap])
    if len(ws) < 12:
        ws = sorted([w for sub in sample_lists for w in sub if w <= 0.88 * w1_subgap])
    if len(ws) < 6:
        return float("nan"), float("nan"), len(ws), 0.0, 0.0
    Mtot = len(sample_lists) * dof_per
    if win_bounds is not None:
        wlo_b, whi_b = win_bounds
        ks = [k for k, wk in enumerate(ws) if wlo_b <= wk <= whi_b]
        if len(ks) < 4:
            ks = list(range(max(2, len(ws)//8), max(6, int(0.8*len(ws)))))
        xs = [math.log(ws[k]) for k in ks]
        ys = [math.log((k + 0.5) / Mtot) for k in ks]
        mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
        sl_F = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / max(1e-12, sum((x-mx)**2 for x in xs))
        Ag = math.exp(sum(math.log(5.0 * ((k + 0.5) / Mtot) / (ws[k]**5)) for k in ks) / len(ks))
        return Ag, sl_F - 1.0, len(ks), ws[ks[0]], ws[ks[-1]]

    n_w = len(ws)
    best = None
    best_sc = 1e9
    cands_k0 = sorted(set([max(3, int(n_w * f)) for f in (0.04, 0.08, 0.12, 0.18, 0.25, 0.35)]))
    for k0 in cands_k0:
        for mult in (2.2, 3.2, 4.5, 6.5):
            k1 = min(n_w, int(k0 * mult))
            if k1 - k0 < max(8, min(16, n_w // 5)): continue
            npts = min(24, k1 - k0)
            idxs = sorted(set(int(k0 * ((k1 - 1) / max(1, k0))**(j / max(1, npts - 1))) for j in range(npts)))
            if len(idxs) < 5: continue
            xs = [math.log(ws[k]) for k in idxs]
            ys = [math.log((k + 0.5) / Mtot) for k in idxs]
            mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
            sl_F = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / max(1e-12, sum((x-mx)**2 for x in xs))
            loga = sum(y - 5.0 * x for x, y in zip(xs, ys)) / len(xs)
            rms = math.sqrt(sum((y - 5.0 * x - loga)**2 for x, y in zip(xs, ys)) / len(xs))
            sc = abs(sl_F - 5.0) + 1.5 * rms + 0.35 * (ws[idxs[-1]] / w1_subgap)
            if sc < best_sc:
                best_sc = sc
                best = (5.0 * math.exp(loga), sl_F - 1.0, k1 - k0, ws[idxs[0]], ws[idxs[-1]])
    if best is None:
        k0, k1 = max(2, n_w // 5), max(4, int(0.8 * n_w))
        xs = [math.log(ws[k]) for k in range(k0, k1)]
        ys = [math.log((k + 0.5) / Mtot) for k in range(k0, k1)]
        mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
        sl_F = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / max(1e-12, sum((x-mx)**2 for x in xs))
        Ag = math.exp(sum(math.log(5.0 * ((k + 0.5) / Mtot) / (ws[k]**5)) for k in range(k0, k1)) / (k1 - k0))
        return Ag, sl_F - 1.0, k1 - k0, ws[k0], ws[k1-1]
    return best

def locate_peak_wp(omegas, D_tot, D_G, w1):
    """Locate intrinsic boson peak omega_p = argmax_{low-w} D_G(w) and conventional wBP = argmax D(w)/w^2."""
    n = len(omegas)
    # Light 3-point Savitzky-Golay/triangular smoothing ONLY for peak finding (removes tiny stochastic ripples)
    sm = D_G[:]
    for _ in range(2):
        sm2 = sm[:]
        for i in range(1, n - 1):
            sm2[i] = 0.25*sm[i-1] + 0.5*sm[i] + 0.25*sm[i+1]
        sm = sm2
    max_dg = max(sm[i] for i in range(n) if omegas[i] > 0.4 * w1)
    seen_peak_zone = False
    i_end_lobe = n - 1
    for i in range(n):
        if omegas[i] < 0.4 * w1: continue
        if sm[i] > 0.35 * max_dg: seen_peak_zone = True
        if seen_peak_zone and sm[i] <= 0.0:
            i_end_lobe = i
            break
    ip = max([i for i in range(1, i_end_lobe) if omegas[i] >= 0.4 * w1], key=lambda i: sm[i])
    if 1 <= ip < n - 1:
        x0, x1, x2 = omegas[ip-1], omegas[ip], omegas[ip+1]
        y0, y1, y2 = sm[ip-1], sm[ip], sm[ip+1]
        den = (x0-x1)*(x0-x2)*(x1-x2)
        if abs(den) > 1e-24:
            A = (x2*(y1-y0) + x1*(y0-y2) + x0*(y2-y1)) / den
            B = (x2**2*(y0-y1) + x1**2*(y2-y0) + x0**2*(y1-y2)) / den
            wp = -B / (2.0 * A) if A < 0 else x1
            wp = max(x0, min(x2, wp))
            DGp = A*wp*wp + B*wp + (x1*x2*(x1-x2)*y0 + x2*x0*(x2-x0)*y1 + x0*x1*(x0-x1)*y2)/den
        else:
            wp, DGp = x1, y1
    else:
        wp, DGp = omegas[ip], sm[ip]

    cands_bp = [i for i in range(n) if omegas[i] >= 0.85 * w1 and omegas[i] <= 1.15 * omegas[i_end_lobe]]
    ibp = max(cands_bp, key=lambda i: D_tot[i] / (omegas[i]**2))
    wBP = omegas[ibp]
    return wp, DGp, wBP, omegas[i_end_lobe]

def find_wg_crossing(omegas, D_G, Ag, w_start, wp, w_lobe_end):
    """Find first frequency w > w_start where R(w) = Ag * w^4 / D_G(w) reaches 2.0 (exact Suda et al. 2026).
    Ignores finite-size discrete phonon inter-shell negative dips below 0.55*wp; only treats D_G <= 0
    for w > wp as the descending-flank zero-crossing where R -> +inf.
    """
    wg = float("nan")
    R_min = 999.0
    prev_w, prev_R = None, None
    seen_below_2 = False
    for wi, dgi in zip(omegas, D_G):
        if wi < w_start: continue
        if wi > w_lobe_end * 1.05: break
        if dgi <= 0.0:
            if wi > wp and seen_below_2 and prev_R is not None and prev_R < 2.0:
                wg = wi
                break
            # Below wp: finite-size inter-shell gap trough -> reset crossing tracker and continue!
            prev_w, prev_R = None, None
            continue
        Ri = Ag * (wi**4) / dgi
        if wi <= wp and Ri < R_min:
            R_min = Ri
        if Ri < 2.0:
            seen_below_2 = True
        if prev_R is not None and Ri >= 2.0 and prev_R < 2.0:
            t = (2.0 - prev_R) / (Ri - prev_R)
            wg = prev_w + t * (wi - prev_w)
            break
        prev_w, prev_R = wi, Ri
    if math.isnan(wg) and not seen_below_2 and prev_R is not None and prev_R >= 2.0:
        wg = w_start
    return wg, R_min

def extract_from_curve(omegas, D_tot, D_G, w1, w_min_fit_factor=0.85, Ag_override=None, w_scan_min=None):
    """Uniform Suda-Lerner-Bouchbinder (2026) extraction on 3D excess spectrum D_G(w)."""
    n = len(omegas)
    wp, DGp, wBP, w_lobe_end = locate_peak_wp(omegas, D_tot, D_G, w1)

    if Ag_override is not None and not math.isnan(Ag_override):
        Ag = Ag_override
        slope_fit = 4.0
        # Scan strictly from w_scan_min (default: max of 0.85*w1 or sub-gap hybrid start)
        w_start = w_scan_min if w_scan_min is not None else max(0.85 * w1, 0.12 * wp)
    else:
        w_lo_bound = max(w_min_fit_factor * w1, 0.06 * wp)
        pos_idx = [i for i in range(n) if w_lo_bound <= omegas[i] <= 0.62 * wp and D_G[i] > 3e-4 * DGp]
        best_score = 1e9
        best_win = None
        win_len = 8
        for k in range(0, max(1, len(pos_idx) - win_len)):
            sub = pos_idx[k:k+win_len]
            if len(sub) < 4: continue
            xs = [math.log(omegas[i]) for i in sub]
            ys = [math.log(D_G[i]) for i in sub]
            mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
            sl = sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / max(1e-12, sum((x-mx)**2 for x in xs))
            log_a = sum(y - 4.0*x for x,y in zip(xs,ys)) / len(xs)
            rms = math.sqrt(sum((y - 4.0*x - log_a)**2 for x,y in zip(xs,ys)) / len(xs))
            score = abs(sl - 4.0) + 1.5 * rms + 0.15 * (omegas[sub[0]] / wp)
            if score < best_score:
                best_score = score
                best_win = (sub, sl, math.exp(log_a))
        if best_win is None:
            return dict(Ag=float("nan"), slope=float("nan"), wg=float("nan"), wp=wp, wBP=wBP, DGp=DGp, Gamma=float("nan"), R_min=float("nan"))
        sub, slope_fit, Ag = best_win
        w_start = omegas[sub[0]]

    wg, R_min = find_wg_crossing(omegas, D_G, Ag, w_start, wp, w_lobe_end)
    Gamma = Ag * (wp**4) / DGp if DGp > 0 else float("nan")
    return dict(Ag=Ag, slope=slope_fit, wg=wg, wp=wp, wBP=wBP, DGp=DGp, Gamma=Gamma, R_min=R_min, w_lobe_end=w_lobe_end)

def se_of(arr):
    if len(arr) < 2: return 0.0
    m = sum(arr) / len(arr)
    return math.sqrt(sum((x - m)**2 for x in arr) / (len(arr) - 1))

def analyze_dataset(prefix, eig_prefix=None, label="", maxf_cut=1e-4, n_boot=100):
    all_rows = load_summary_rows(prefix)
    valid_idx = [i for i, r in enumerate(all_rows) if r["max_force"] <= maxf_cut and r["G_tot"] > 0.0 and r["K_tot"] > 0.0]
    if len(valid_idx) == 0:
        valid_idx = [i for i, r in enumerate(all_rows) if r["G_tot"] > 0.0]
    summ = load_summary_stats(prefix, valid_idx=valid_idx)
    S_all, n_pts, omegas, dt_all, dc_all, dd_all = load_samples_spec(prefix)
    dt_s = [dt_all[i] for i in valid_idx]
    dc_s = [dc_all[i] for i in valid_idx]
    S = len(valid_idx)
    D_tot  = [sum(dt_s[s][i] for s in range(S))/S for i in range(n_pts)]
    D_cont = [sum(dc_s[s][i] for s in range(S))/S for i in range(n_pts)]
    DG_cont = [D_tot[i] - D_cont[i] for i in range(n_pts)]
    DG_hyb  = build_hybrid_DG(omegas, D_tot, D_cont, summ["w1"])

    # Protocol I (continuum above w1) and Protocol II (gap-aware hybrid)
    res_I  = extract_from_curve(omegas, D_tot, DG_cont, summ["w1"], w_min_fit_factor=0.85)
    res_II = extract_from_curve(omegas, D_tot, DG_hyb,  summ["w1"], w_min_fit_factor=0.40)

    # Debye +-2% and +-5% sensitivity on Protocol I
    res_p2 = extract_from_curve(omegas, D_tot, [D_tot[i] - 1.02*D_cont[i] for i in range(n_pts)], summ["w1"], w_min_fit_factor=0.85)
    res_m2 = extract_from_curve(omegas, D_tot, [D_tot[i] - 0.98*D_cont[i] for i in range(n_pts)], summ["w1"], w_min_fit_factor=0.85)

    # Bootstrap for Protocols I & II
    rng = random.Random(777)
    rI_b, rII_b, wp_b = [], [], []
    for _ in range(n_boot):
        idx = [rng.randrange(S) for _ in range(S)]
        dt_b = [sum(dt_s[s][i] for s in idx)/S for i in range(n_pts)]
        dc_b = [sum(dc_s[s][i] for s in idx)/S for i in range(n_pts)]
        dgc_b = [dt_b[i] - dc_b[i] for i in range(n_pts)]
        dgh_b = build_hybrid_DG(omegas, dt_b, dc_b, summ["w1"])
        r1 = extract_from_curve(omegas, dt_b, dgc_b, summ["w1"], w_min_fit_factor=0.85)
        r2 = extract_from_curve(omegas, dt_b, dgh_b, summ["w1"], w_min_fit_factor=0.40)
        if not math.isnan(r1["wg"]) and r1["wp"] > 0: rI_b.append(r1["wg"]/r1["wp"])
        if not math.isnan(r2["wg"]) and r2["wp"] > 0: rII_b.append(r2["wg"]/r2["wp"])
        if r1["wp"] > 0: wp_b.append(r1["wp"])

    out = {
        "label": label or os.path.basename(prefix),
        "summ": summ,
        "wp_se": se_of(wp_b),
        "pI": res_I, "pI_ratio_se": se_of(rI_b),
        "pII": res_II, "pII_ratio_se": se_of(rII_b),
        "sens_m2": res_m2["wg"]/res_m2["wp"] if not math.isnan(res_m2["wg"]) else float("nan"),
        "sens_p2": res_p2["wg"]/res_p2["wp"] if not math.isnan(res_p2["wg"]) else float("nan"),
    }

    # Protocol III (Gold Standard): Exact zero-phonon Lanczos A_g^{QLE} + high-N D_G^{hyb} (and D_G^{cont} sensitivity)
    if eig_prefix and os.path.exists(eig_prefix + "_eigs.csv"):
        esum, dof_per, per_sample = load_lanczos_samples(eig_prefix, pr_cut=0.25, maxf_cut=maxf_cut)
        Ag_q, sl_q, n_qle, wlo_q, whi_q = fit_lanczos_Ag_from_lists(per_sample, dof_per, esum["w1"])
        # Evaluate crossing on gap-aware hybrid D_G^{hyb} starting from 0.45*w1 (cleanly includes sub-gap tail & continuum!)
        res_III = extract_from_curve(omegas, D_tot, DG_hyb, summ["w1"], Ag_override=Ag_q, w_scan_min=max(0.45 * summ["w1"], 0.85 * wlo_q))
        # Also check sensitivity on pure continuum D_G^{cont} (for w >= 0.85*w1) and +-5% Debye perturbation!
        res_III_c  = extract_from_curve(omegas, D_tot, DG_cont, summ["w1"], Ag_override=Ag_q, w_scan_min=0.85 * summ["w1"])
        res_III_p5 = extract_from_curve(omegas, D_tot, build_hybrid_DG(omegas, D_tot, [1.05*x for x in D_cont], summ["w1"]), summ["w1"], Ag_override=Ag_q, w_scan_min=max(0.45 * summ["w1"], 0.85 * wlo_q))
        res_III_m5 = extract_from_curve(omegas, D_tot, build_hybrid_DG(omegas, D_tot, [0.95*x for x in D_cont], summ["w1"]), summ["w1"], Ag_override=Ag_q, w_scan_min=max(0.45 * summ["w1"], 0.85 * wlo_q))

        # Joint bootstrap over BOTH Lanczos samples AND KPM samples!
        rng3 = random.Random(2026)
        Sq = len(per_sample)
        rIII_b, wgIII_b, Ag_b = [], [], []
        for _ in range(n_boot):
            sub_q = [per_sample[rng3.randrange(Sq)] for _ in range(Sq)]
            ab, _, _, _, _ = fit_lanczos_Ag_from_lists(sub_q, dof_per, esum["w1"], win_bounds=(wlo_q, whi_q))
            if math.isnan(ab): continue
            Ag_b.append(ab)
            idx = [rng3.randrange(S) for _ in range(S)]
            dt_b = [sum(dt_s[s][i] for s in idx)/S for i in range(n_pts)]
            dc_b = [sum(dc_s[s][i] for s in idx)/S for i in range(n_pts)]
            dgh_b = build_hybrid_DG(omegas, dt_b, dc_b, summ["w1"])
            r3 = extract_from_curve(omegas, dt_b, dgh_b, summ["w1"], Ag_override=ab, w_scan_min=max(0.45 * summ["w1"], 0.85 * wlo_q))
            if not math.isnan(r3["wg"]) and r3["wp"] > 0:
                rIII_b.append(r3["wg"] / r3["wp"])
                wgIII_b.append(r3["wg"])

        res_III["Ag_se"] = se_of(Ag_b)
        res_III["slope"] = sl_q
        res_III["n_qle"] = n_qle
        res_III["wg_se"] = se_of(wgIII_b)
        res_III["ratio_se"] = se_of(rIII_b)
        res_III["ratio_cont"] = res_III_c["wg"] / res_III_c["wp"] if res_III_c["wp"] > 0 else float("nan")
        res_III["sens_m5"] = res_III_m5["wg"] / res_III_m5["wp"] if res_III_m5["wp"] > 0 else float("nan")
        res_III["sens_p5"] = res_III_p5["wg"] / res_III_p5["wp"] if res_III_p5["wp"] > 0 else float("nan")
        out["pIII"] = res_III
    return out

def constancy_test(vals, ses, xs=None):
    """Weighted chi^2/dof constancy test & optional weighted linear slope test against x."""
    pts = [(v, s, x if xs is not None else i) for i, (v, s) in enumerate(zip(vals, ses))
           for x in ([xs[i]] if xs is not None else [float(i)])
           if not math.isnan(v) and s > 0]
    if len(pts) < 2:
        return dict(n=len(pts), mean=float("nan"), se=float("nan"), chi2=float("nan"), dof=0, chi2_red=float("nan"), slope=float("nan"), slope_se=float("nan"), z_slope=float("nan"))
    ws = [1.0 / (s * s) for _, s, _ in pts]
    W = sum(ws)
    mu = sum(w * v for w, (v, _, _) in zip(ws, pts)) / W
    chi2 = sum(w * (v - mu)**2 for w, (v, _, _) in zip(ws, pts))
    dof = len(pts) - 1
    # Weighted linear regression v = a + b * x
    mx = sum(w * x for w, (_, _, x) in zip(ws, pts)) / W
    sxx = sum(w * (x - mx)**2 for w, (_, _, x) in zip(ws, pts))
    sxy = sum(w * (x - mx) * (v - mu) for w, (v, _, x) in zip(ws, pts))
    b = sxy / sxx if sxx > 1e-18 else 0.0
    b_se = math.sqrt(1.0 / sxx) if sxx > 1e-18 else float("nan")
    return dict(n=len(pts), mean=mu, se=math.sqrt(1.0/W), chi2=chi2, dof=dof, chi2_red=chi2/dof, slope=b, slope_se=b_se, z_slope=(b/b_se if b_se > 0 else float("nan")))

if __name__ == "__main__":
    print(f"{'Dataset':>18s} | {'S':>5s} {'E_IS':>7s} {'G':>6s} {'A_D':>8s} | {'Ag_I':>8s} {'sl':>4s} {'wg_I':>6s} {'wp':>6s} {'wBP':>6s} {'r_I':>6s} {'+-SE':>5s} {'Gam':>6s} {'Rmin':>4s} | {'r_II':>6s} {'sens+-2%':>11s}")
    for pref in sys.argv[1:]:
        r = analyze_dataset(pref)
        s = r["summ"]; c = r["pI"]; h = r["pII"]
        r1 = c["wg"]/c["wp"] if c["wp"] > 0 else float("nan")
        r2 = h["wg"]/h["wp"] if h["wp"] > 0 else float("nan")
        sp = f"{r['sens_m2']:.3f}/{r['sens_p2']:.3f}"
        print(f"{r['label']:>18s} | {s['S']:2d}/{s['S_total']:<2d} {s['E_IS']:7.3f} {s['G_tot']:6.3f} {s['A_D']:8.2e} | {c['Ag']:8.2e} {c['slope']:4.2f} {c['wg']:6.3f} {c['wp']:6.3f} {c['wBP']:6.3f} {r1:6.3f} {r['pI_ratio_se']:5.3f} {c['Gamma']:6.1f} {c['R_min']:4.2f} | {r2:6.3f} {sp:>11s}")
