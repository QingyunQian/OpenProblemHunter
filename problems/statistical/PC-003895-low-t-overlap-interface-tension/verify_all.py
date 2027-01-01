"""Audit coverage and dependence on run length. No equilibrium certification."""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq, curve_fit, minimize_scalar
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

BASE = Path(__file__).resolve().parent
DATA_CLEAN = BASE / "data" / "clean_runs"
DATA_VAL = BASE / "data" / "validation"


def load_tsv(path: Path):
    meta = {}
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                for tok in line[1:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
                continue
            if line.startswith("sample\t"):
                continue
            rows.append([float(x) for x in line.strip().split("\t")])
    return meta, np.asarray(rows, dtype=np.float64)


def analyze_dataset(path: Path):
    meta, arr = load_tsv(path)
    N = int(meta["N"])
    T = float(meta["T"])
    Lx, Ly, Lz = float(meta["Lx"]), float(meta["Ly"]), float(meta["Lz"])
    area2 = 2.0 * Lx * Ly
    samples = sorted(set(arr[:, 0].astype(int)))
    M = len(samples)
    beta = 1.0 / T
    qhi_cut = 0.50 if T >= 0.14 else 0.58
    qlo_cut = 0.30 if T >= 0.14 else 0.25

    q0_common = max(arr[arr[:, 0] == s, 7].min() for s in samples)
    q1_common = min(arr[arr[:, 0] == s, 7].max() for s in samples)
    Qref_grid = np.linspace(q0_common, q1_common, 1500)

    eps_m, dFs, dFs_cubic, Qlos, Qhis, V_all = [], [], [], [], [], []
    for s in samples:
        sub = arr[arr[:, 0] == s]
        idx = np.argsort(sub[:, 7])
        Q, Vp = sub[idx, 7], sub[idx, 8]
        mask = np.concatenate(([True], np.diff(Q) > 1e-6))
        Q, Vp = Q[mask], Vp[mask]
        spl = PchipInterpolator(Q, Vp)
        spl_c = CubicSpline(Q, Vp)
        Qg = np.linspace(Q[0], Q[-1], 2000)
        Vg = np.array([spl.integrate(Q[0], q) for q in Qg])
        Vg -= Vg.min()
        Vgc = np.array([spl_c.integrate(Q[0], q) for q in Qg])
        Vgc -= Vgc.min()
        vg_c = np.array([spl.integrate(q0_common, q) for q in Qref_grid])
        vg_c -= vg_c.min()
        V_all.append(vg_c)

        def stats_at(eps):
            lw = -N * beta * (Vg - eps * Qg)
            lw -= lw.max()
            w = np.exp(lw)
            P = w / np.trapezoid(w, Qg)
            m1 = np.trapezoid(P * Qg, Qg)
            m2 = np.trapezoid(P * Qg**2, Qg)
            return m1, max(0.0, m2 - m1 * m1)

        es = np.linspace(0.0, 0.32, 321)
        ib = int(np.argmax([stats_at(e)[1] for e in es]))
        elo, ehi = es[max(0, ib - 4)], es[min(len(es) - 1, ib + 4)]
        res = minimize_scalar(lambda e: -stats_at(e)[1], bounds=(elo, ehi), method="bounded")
        eps_star = float(res.x)

        def bar(V_arr, eps):
            Fe = V_arr - eps * Qg
            ilo = np.where(Qg <= qlo_cut)[0][np.argmin(Fe[Qg <= qlo_cut])]
            ihi = np.where(Qg >= qhi_cut)[0][np.argmin(Fe[Qg >= qhi_cut])]
            imid = ilo + int(np.argmax(Fe[ilo : ihi + 1]))
            return Qg[ilo], Qg[ihi], N * (Fe[imid] - 0.5 * (Fe[ilo] + Fe[ihi])), Fe[ihi] - Fe[ilo]

        eps_mx = eps_star
        e1, e2 = max(0.0, eps_star - 0.06), eps_star + 0.06
        if bar(Vg, e1)[3] * bar(Vg, e2)[3] < 0:
            eps_mx = brentq(lambda e: bar(Vg, e)[3], e1, e2)
        qlo, qhi, dF, _ = bar(Vg, eps_mx)

        eps_mxc = eps_mx
        if bar(Vgc, e1)[3] * bar(Vgc, e2)[3] < 0:
            eps_mxc = brentq(lambda e: bar(Vgc, e)[3], e1, e2)
        _, _, dFc, _ = bar(Vgc, eps_mxc)

        eps_m.append(eps_mx)
        dFs.append(dF)
        dFs_cubic.append(dFc)
        Qlos.append(qlo)
        Qhis.append(qhi)

    eps_m = np.asarray(eps_m)
    dFs = np.asarray(dFs)
    dFs_cubic = np.asarray(dFs_cubic)
    Qlos = np.asarray(Qlos)
    Qhis = np.asarray(Qhis)
    V_all_arr = np.asarray(V_all)

    def vbar_barrier(Vsub):
        Vb = np.mean(Vsub, axis=0)
        def bfn(eps):
            Fe = Vb - eps * Qref_grid
            ilo = np.where(Qref_grid <= qlo_cut)[0][np.argmin(Fe[Qref_grid <= qlo_cut])]
            ihi = np.where(Qref_grid >= qhi_cut)[0][np.argmin(Fe[Qref_grid >= qhi_cut])]
            imid = ilo + int(np.argmax(Fe[ilo : ihi + 1]))
            return N * (Fe[imid] - 0.5 * (Fe[ilo] + Fe[ihi])), Fe[ihi] - Fe[ilo]
        em = brentq(lambda e: bfn(e)[1], 0.005, 0.30)
        return bfn(em)[0] / area2

    g_vbar = float(vbar_barrier(V_all_arr))
    jk_vb = np.array([vbar_barrier(np.delete(V_all_arr, i, axis=0)) for i in range(M)])
    g_vbar_se = float(math.sqrt((M - 1) / M * np.sum((jk_vb - jk_vb.mean()) ** 2))) if M > 1 else 0.0

    # GBT Eq. (11) global Pbar barrier
    def global_P(eps):
        Ps, m1s, vars_ = [], [], []
        for Vi in V_all_arr:
            lw = -N * beta * (Vi - eps * Qref_grid)
            lw -= lw.max()
            w = np.exp(lw)
            P = w / np.trapezoid(w, Qref_grid)
            m1 = np.trapezoid(P * Qref_grid, Qref_grid)
            m2 = np.trapezoid(P * Qref_grid**2, Qref_grid)
            Ps.append(P)
            m1s.append(m1)
            vars_.append(max(0.0, m2 - m1 * m1))
        Pbar = np.mean(Ps, axis=0)
        return Pbar, N * beta * np.mean(vars_) + N * beta * (np.var(m1s, ddof=1) if M > 1 else 0.0)

    es = np.linspace(eps_m.mean() - 0.03, eps_m.mean() + 0.03, 121)
    eps_glob = es[int(np.argmax([global_P(e)[1] for e in es]))]
    Pbar, _ = global_P(eps_glob)
    ilo = np.where(Qref_grid <= qlo_cut)[0][np.argmax(Pbar[Qref_grid <= qlo_cut])]
    ihi = np.where(Qref_grid >= qhi_cut)[0][np.argmax(Pbar[Qref_grid >= qhi_cut])]
    imid = ilo + int(np.argmin(Pbar[ilo : ihi + 1]))
    dF_gbt = T * math.log(math.sqrt(Pbar[ilo] * Pbar[ihi]) / max(1e-300, Pbar[imid]))

    mid_mask = (arr[:, 3] >= 0.35) & (arr[:, 3] <= 0.55)
    Sp_mid = float(arr[mid_mask, 14].mean()) if np.any(mid_mask) else 0.0
    Sd_mid = float(arr[mid_mask, 15].mean()) if np.any(mid_mask) else 0.0

    w_tanh = float("nan")
    prof_path = Path(str(path) + ".prof")
    if prof_path.exists():
        prof = np.loadtxt(prof_path)
        sub_p = prof[(prof[:, 1] == 8) | (prof[:, 1] == 9)]
        if len(sub_p) > 0:
            qprof = sub_p[:, 4:].mean(axis=0)
            nb = len(qprof)
            Ldom = max(Lx, Lz)
            z = (np.arange(nb) + 0.5) / nb * Ldom
            def model(z_, qlo_, qhi_, W_, w_, z0_):
                dz = np.abs(((z_ - z0_ + 0.5 * Ldom) % Ldom) - 0.5 * Ldom)
                return qlo_ + 0.5 * (qhi_ - qlo_) * (1.0 - np.tanh((dz - 0.5 * W_) / w_))
            popt, _ = curve_fit(
                model, z, qprof,
                p0=[0.1, 0.75, 0.5 * Ldom, 1.0, 0.5 * Ldom],
                bounds=([0, 0.4, 1.0, 0.1, 0.25 * Ldom], [0.35, 1.0, 0.9 * Ldom, 5.0, 0.75 * Ldom]),
                maxfev=5000,
            )
            w_tanh = float(popt[3])

    return dict(
        name=path.name, N=N, Lx=Lx, Lz=Lz, T=T, M=M,
        area2=area2, lnL_L2=math.log(Lx) / (Lx**2), invL2=1.0 / (Lx**2),
        eps_mx=float(eps_m.mean()),
        eps_mx_se=float(eps_m.std(ddof=1) / math.sqrt(M)) if M > 1 else 0.0,
        sqrt_Nvar=float(math.sqrt(N * eps_m.var(ddof=1))) if M > 1 else 0.0,
        Qlo=float(Qlos.mean()), Qhi=float(Qhis.mean()), dQ=float((Qhis - Qlos).mean()),
        gamma_q=float(dFs.mean() / area2),
        gamma_q_se=float(dFs.std(ddof=1) / math.sqrt(M) / area2) if M > 1 else 0.0,
        gamma_cubic=float(dFs_cubic.mean() / area2),
        gamma_vbar=g_vbar, gamma_vbar_se=g_vbar_se,
        gamma_gbt=float(dF_gbt / area2),
        Sp=Sp_mid, Sd=Sd_mid, w_tanh=w_tanh,
        Tkin=float(arr[:, 16].mean()),
        max_skew=float(np.max(np.abs(arr[:, 5]))),
        dF_samples=(dFs / area2).tolist(),
        eps_samples=eps_m.tolist(),
    )



def main():
    import csv
    print("file, production MSD over Qref<=0.4, largest window mean, low-Q energy (Qref<=0.1)")
    total=hits=0
    for path in sorted(DATA_CLEAN.glob("*.tsv")):
        with open(path) as f:
            next(f)
            rows=list(csv.DictReader(f,delimiter="\t"))
        w=np.array([float(r['Qref']) for r in rows])
        m=np.array([float(r['msd_prod']) for r in rows])
        E=np.array([float(r['E_per_N']) for r in rows])
        maxima=max(m[w==a].mean() for a in set(w))
        print(path.name,"%.6f %.6f %.7f"%(m[w<=.4].mean(),maxima,E[w<=.1].mean()))
        total+=1
        hits+=int(maxima>10)
        if path.name.startswith("cs_N343_T006"):
            res=analyze_dataset(path)
            print("   first 2 samples, low E, barrier/2A",E[(w<=.1)&(np.array([int(r["sample"]) for r in rows])<2)].mean(), np.mean(res["dF_samples"][:2]))
    print(total,"files,",hits,"with even one window mean above 10")
    print("Mapping diagnostic only")
    for R in [.1,1.,8.,100.,1000.]:
        x=brentq(lambda z:z-R*(1-(z/2.27205)**3.514)**1.242,0,2.27205)
        print("R, x",R,x)
    print("illustration only: 6-neighbour uniqueness lower scale for J",.17*math.atanh(1/6))
    for ell in [1,2.12,2.5]:
        print("ell, h, critical h for exclusion at 2.3",ell,.5*ell**1.5*.715*.1322,2.3*.17*math.atanh(1/6))
if __name__=="__main__":main()
