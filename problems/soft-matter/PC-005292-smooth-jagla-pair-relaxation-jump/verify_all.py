"""Independent first-shell tests and archived summary sensitivity."""
from __future__ import annotations

import math
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SRC = ROOT / "src" / "sj_kablj_md.cpp"
INV_E = math.exp(-1.0)


def wls_fit(X: np.ndarray, y: np.ndarray, s: np.ndarray) -> Tuple[np.ndarray, float, float, float]:
    w = 1.0 / (s ** 2)
    XtW = X.T * w
    beta = np.linalg.lstsq(XtW @ X, XtW @ y, rcond=None)[0]
    resid = y - X @ beta
    chi2 = float(np.sum(w * resid ** 2))
    n, k = len(y), X.shape[1]
    return beta, chi2, chi2 + 2 * k, chi2 + k * math.log(n)


def fit_models(Ts: List[float], ys: List[float], ss: List[float]) -> Dict[str, float]:
    T = np.asarray(Ts, dtype=float)
    y = np.asarray(ys, dtype=float)
    s = np.asarray(ss, dtype=float)
    n = len(T)
    x = T - np.mean(T)

    _, c0, a0, b0 = wls_fit(np.ones((n, 1)), y, s)
    _, c1, a1, b1 = wls_fit(np.column_stack([np.ones(n), x]), y, s)
    beta2, c2, a2, b2 = wls_fit(np.column_stack([np.ones(n), x, x ** 2]), y, s)
    _, c3, a3, b3 = wls_fit(np.column_stack([np.ones(n), x, x ** 2, x ** 3]), y, s)

    best_step = (1e18, 0.0, np.zeros(3))
    for tc in np.linspace(T.min() + 0.003, T.max() - 0.003, 400):
        ind = (T < tc).astype(float)
        if ind.sum() < 2 or (1.0 - ind).sum() < 2:
            continue
        X = np.column_stack([np.ones(n), T - tc, ind])
        beta, chi2, _, _ = wls_fit(X, y, s)
        if chi2 < best_step[0]:
            best_step = (chi2, float(tc), beta)
    c_st, tc_st, beta_st = best_step
    k_st = 4  # intercept, slope, step height, threshold location
    aic_st = c_st + 2 * k_st
    bic_st = c_st + k_st * math.log(n)

    def tanh_fn(t_arr, a0_, a1_, dj_, tc_, lw_):
        w = math.exp(lw_)
        return a0_ + a1_ * (t_arr - tc_) + 0.5 * dj_ * (1.0 - np.tanh((t_arr - tc_) / w))

    popt, _ = optimize.curve_fit(
        tanh_fn, T, y, sigma=s, absolute_sigma=True,
        p0=[beta_st[0], beta_st[1], beta_st[2], tc_st, math.log(0.004)],
        bounds=([-2.0, -20.0, -1.0, T.min(), math.log(0.0005)],
                [2.0, 20.0, 1.0, T.max(), math.log(0.05)]),
        maxfev=15000,
    )
    c_th = float(np.sum(((y - tanh_fn(T, *popt)) / s) ** 2))
    bic_th = c_th + 5 * math.log(n)

    return {
        "n": n, "chi2_const": c0, "bic_const": b0,
        "chi2_lin": c1, "bic_lin": b1,
        "chi2_quad": c2, "aic_quad": a2, "bic_quad": b2, "c2_curv": float(beta2[2]),
        "chi2_cub": c3, "aic_cub": a3, "bic_cub": b3,
        "chi2_step": c_st, "aic_step": aic_st, "bic_step": bic_st,
        "tc_step": tc_st, "jump_step": float(beta_st[2]),
        "dBIC_quad_step": b2 - bic_st, "dBIC_cub_step": b3 - bic_st,
        "chi2_tanh": c_th, "bic_tanh": bic_th,
        "tc_tanh": float(popt[3]), "jump_tanh": float(popt[2]), "w_tanh": math.exp(float(popt[4])),
        "dBIC_quad_tanh": b2 - bic_th, "dBIC_cub_tanh": b3 - bic_th,
    }


def load_sj_merged() -> Dict[Tuple[str, float], List[List[float]]]:
    d: Dict[Tuple[str, float], List[List[float]]] = defaultdict(list)
    for ln in (DATA / "sj_main_n1000.dat").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        pr, T = p[0], float(p[2])
        if pr == "SJ_LLPT" and T < 0.231:
            continue
        d[(pr, T)].append([float(x) for x in p[1:]])
    for ln in (DATA / "sj_llpt_low_n1000.dat").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        pr, T = p[0], float(p[2])
        if T < 0.225:
            continue
        d[(pr, T)].append([float(x) for x in p[1:]])
    for ln in (DATA / "sj_llpt_heat_n1000.dat").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        d[(p[0], float(p[2]))].append([float(x) for x in p[1:]])
    return d


def load_kablj() -> Dict[float, List[List[float]]]:
    d: Dict[float, List[List[float]]] = defaultdict(list)
    for ln in (DATA / "kablj_npt_n1000.dat").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        d[float(p[1])].append([float(x) for x in p])
    return d


def find_crossing_py(t: np.ndarray, f: np.ndarray, th: float = INV_E) -> float:
    for k in range(1, len(f)):
        if f[k] <= th < f[k - 1]:
            w = (math.log(max(f[k - 1], 1e-12)) - math.log(th)) / max(
                1e-12, math.log(max(f[k - 1], 1e-12)) - math.log(max(f[k], 1e-12))
            )
            if t[k - 1] > 0:
                return math.exp(math.log(t[k - 1]) + w * (math.log(t[k]) - math.log(t[k - 1])))
            return float(t[k - 1] + w * (t[k] - t[k - 1]))
    return -1.0



def main():
    print("Historical summary controls only. The old gam_auto uses a varying shell.")
    sj=load_sj_merged()
    for pr in ["SJ_SUP", "SJ_LDL"]:
        Ts_c = sorted({T for (a, T) in sj if a == pr})
        for col, nm in [(14, "gam_auto"), (15, "gam_out")]:
            ys = [float(np.mean([r[col] for r in sj[(pr, T)]])) for T in Ts_c]
            ss = [float(np.std([r[col] for r in sj[(pr, T)]], ddof=1) / math.sqrt(len(sj[(pr, T)]))) for T in Ts_c]
            fm = fit_models(Ts_c, ys, ss)
            print(f"  {pr:6s} {nm:8s} (n={len(Ts_c)}): M1_lin BIC={fm['bic_lin']:6.2f}, M2_quad BIC={fm['bic_quad']:6.2f}, "
                  f"M_step BIC={fm['bic_step']:6.2f} (jump={fm['jump_step']:+.4f}, dBIC_q={fm['dBIC_quad_step']:+.2f}), "
                  f"M_tanh w={fm['w_tanh']:.5f}")
            print("    size flag |jump| >= 0.03:",abs(fm["jump_step"])>=.03)
    ka = load_kablj()
    Ts_k = sorted(ka.keys())
    ys_k = [float(np.mean([r[11] for r in ka[T]])) for T in Ts_k]
    ss_k = [float(np.std([r[11] for r in ka[T]], ddof=1) / math.sqrt(len(ka[T]))) for T in Ts_k]
    fm_k = fit_models(Ts_k, ys_k, ss_k)
    print(f"  KA-BLJ gam_auto (n={len(Ts_k)}): M2_quad chi2={fm_k['chi2_quad']:.2f} BIC={fm_k['bic_quad']:.2f} (c2={fm_k['c2_curv']:+.2f} > 0) vs "
          f"M_step chi2={fm_k['chi2_step']:.2f} BIC={fm_k['bic_step']:.2f} (dBIC_q={fm_k['dBIC_quad_step']:+.2f}), M_tanh BIC={fm_k['bic_tanh']:.2f}")

    print("New independent computations, fixed-density. gamma=-1 means censored.")
    lines=(ROOT/'replay_curves.txt').read_text().strip().splitlines()
    groups=defaultdict(list)
    for record in ('\n'.join(lines)).split('## ')[1:]:
        header,*points=record.strip().splitlines()
        name,seed,T,rho,temp,rmin,qmax,n,fp,fm,gam,Q6,flag=header.split()
        tab=np.array([list(map(float,s.split())) for s in points])
        assert np.allclose(tab[0],[0,1,1]) and np.all(np.diff(tab[:,0])>0)
        def solve(y):
            for k in range(1,len(y)):
                if y[k]<1/math.e:
                    return np.interp(1/math.e,y[k-1:k+1][::-1],tab[k-1:k+1,0][::-1])
            return -1
        u,v=solve(tab[:,1]),solve(tab[:,2])
        assert np.allclose([u,v],[float(fp),float(fm)],rtol=2.e-7)
        z=u/v if min(u,v)>0 else -1.
        assert abs(z-float(gam))<1.e-6
        print(header)
        if z>0 and int(flag):groups[name,float(T)].append(z)
    print("Only first-shell runs passing the inner peak and crossing filters")
    for key,a in sorted(groups.items()):print(key,len(a),round(np.mean(a),5),round(np.ptp(a),5))
    print("near-step paired contrasts, values at 0.232 minus values at 0.236")
    print(np.array(groups['SJ_LLPT',.232])-np.array(groups['SJ_LLPT',.236]))
if __name__=="__main__":main()
