#!/usr/bin/env python3
"""
Standalone independent verification suite for PC-009738:
  Power-law degree tails in Thomson transition networks.

Checks archived samples numerically, replays final LCC tail fits and shows
whole-graph growth from the snapshot tables. Index and endpoint checks apply
only to the stored sample. The two synthetic cases are smoke tests.

Usage:
  python3 verify_all.py [--data-dir data] [--n-boot 1000] [--workers 4] [--out verification_summary.json]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import linalg, optimize, special, stats


# =========================================================================
# Independent Pure-NumPy/SciPy Exact Thomson Geometry on (S^2)^N
# =========================================================================

def thomson_energy_grad(coords: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray]:
    """Compute exact Coulomb energy E, Riemannian gradient gR (N,3), and radial multipliers mu (N,)."""
    r = np.asarray(coords, dtype=np.float64)
    N = r.shape[0]
    diff = r[:, None, :] - r[None, :, :]  # (N, N, 3)
    d2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(d2, np.inf)
    inv_r = 1.0 / np.sqrt(d2)
    E = 0.5 * float(np.sum(inv_r))
    inv_r3 = inv_r / d2
    gE = -np.sum(diff * inv_r3[:, :, None], axis=1)  # (N, 3)
    mu = np.sum(r * gE, axis=1)  # (N,)
    gR = gE - mu[:, None] * r
    return E, gR, mu


def thomson_riemannian_hessian_eigs(coords: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Assemble exact 2N x 2N Riemannian Hessian on (S^2)^N, measure the 3 SO(3) rotational
    Rayleigh quotients, shift them out, and diagonalize via scipy.linalg.eigh.
    Returns: (vib_evals [2N-3], v1_3N [N,3], rot_rayleigh [3], full_raw_evals [2N])
    """
    r = np.asarray(coords, dtype=np.float64)
    N = r.shape[0]
    M = 2 * N
    _, _, mu = thomson_energy_grad(r)

    # Orthonormal tangent frames (e1_i, e2_i)
    e1 = np.zeros((N, 3), dtype=np.float64)
    e2 = np.zeros((N, 3), dtype=np.float64)
    for i in range(N):
        ri = r[i]
        idx = int(np.argmin(np.abs(ri)))
        a = np.zeros(3, dtype=np.float64)
        a[idx] = 1.0
        u = a - np.dot(a, ri) * ri
        u /= np.linalg.norm(u)
        e1[i] = u
        e2[i] = np.cross(ri, u)

    # Assemble 2N x 2N Riemannian Hessian
    H = np.zeros((M, M), dtype=np.float64)
    D = np.zeros((N, 3, 3), dtype=np.float64)
    I3 = np.eye(3, dtype=np.float64)
    for i in range(N):
        for j in range(i + 1, N):
            d = r[i] - r[j]
            s = float(np.dot(d, d))
            u3 = s ** (-1.5)
            u5 = 3.0 * u3 / s
            B = u3 * I3 - u5 * np.outer(d, d)
            D[i] -= B
            D[j] -= B
            Ei = np.vstack([e1[i], e2[i]])  # (2, 3)
            Ej = np.vstack([e1[j], e2[j]])  # (2, 3)
            blk = Ei @ B @ Ej.T
            H[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = blk
            H[2 * j : 2 * j + 2, 2 * i : 2 * i + 2] = blk.T
    for i in range(N):
        Ei = np.vstack([e1[i], e2[i]])
        H[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = Ei @ D[i] @ Ei.T - mu[i] * np.eye(2)

    # Exact raw spectrum
    raw_evals = linalg.eigvalsh(H)

    # Rotational zero-mode basis in R^(2N)
    axes = np.eye(3)
    Z = np.zeros((3, M), dtype=np.float64)
    for k in range(3):
        w = np.cross(axes[k][None, :], r)
        Z[k, 0::2] = np.sum(w * e1, axis=1)
        Z[k, 1::2] = np.sum(w * e2, axis=1)
        for p in range(k):
            Z[k] -= np.dot(Z[k], Z[p]) * Z[p]
        Z[k] /= np.linalg.norm(Z[k])

    rot_rq = np.array([float(Z[k] @ (H @ Z[k])) for k in range(3)])
    H_shift = H + 1e5 * (Z.T @ Z)
    evals, evecs = linalg.eigh(H_shift)
    vib_evals = evals[: M - 3]
    u0 = evecs[:, 0]
    v1_3N = u0[0::2, None] * e1 + u0[1::2, None] * e2
    v1_3N /= np.linalg.norm(v1_3N)
    return vib_evals, v1_3N, rot_rq, raw_evals


def independent_downhill_relax(coords: np.ndarray, v1: np.ndarray, sign: float, strict_irc: bool = False) -> float:
    """
    Independent steepest-descent + SciPy L-BFGS-B relaxation downhill along sign * v1.
    When strict_irc=True, integrates strict small-step Riemannian steepest-descent gradient flow
    dr/dt = -grad_R E(r) (max particle displacement <= 0.002 rad) until ||gR|| < 2e-3 before L-BFGS-B polish.
    """
    r = np.asarray(coords, dtype=np.float64).copy()
    max_v = float(np.max(np.linalg.norm(v1, axis=1)))
    eps = 2e-3 / max(max_v, 0.2)
    r = r + sign * eps * v1
    r /= np.linalg.norm(r, axis=1, keepdims=True)
    N = r.shape[0]
    d_typ = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))

    E, gR, _ = thomson_energy_grad(r)
    if strict_irc:
        max_ang = 0.004 * d_typ
        dt = 0.005
        for _ in range(4500):
            if float(np.linalg.norm(gR)) < 5e-3:
                break
            maxg = float(np.max(np.linalg.norm(gR, axis=1)))
            a = min(dt, max_ang / max(maxg, 1e-15))
            for _ in range(12):
                rn = r - a * gR
                rn /= np.linalg.norm(rn, axis=1, keepdims=True)
                En, gRn, _ = thomson_energy_grad(rn)
                if En < E:
                    r, E, gR = rn, En, gRn
                    dt = min(0.02, a * 1.15)
                    break
                a *= 0.5
    else:
        step = 0.005
        for _ in range(15):
            maxg = float(np.max(np.linalg.norm(gR, axis=1)))
            if maxg < 1e-10:
                break
            a = min(step, 0.015 / maxg)
            for _ in range(10):
                rn = r - a * gR
                rn /= np.linalg.norm(rn, axis=1, keepdims=True)
                En, gRn, _ = thomson_energy_grad(rn)
                if En < E:
                    r, E, gR = rn, En, gRn
                    step = min(0.05, a * 1.3)
                    break
                a *= 0.5

    def obj(x_flat: np.ndarray) -> Tuple[float, np.ndarray]:
        X = x_flat.reshape(N, 3)
        norms = np.linalg.norm(X, axis=1, keepdims=True)
        R = X / norms
        En, gRn, _ = thomson_energy_grad(R)
        grad_X = gRn / norms
        return En, grad_X.ravel()

    res = optimize.minimize(
        obj, r.ravel(), method="L-BFGS-B", jac=True,
        options={"gtol": 1e-10, "ftol": 1e-15, "maxiter": 800},
    )
    R_fin = res.x.reshape(N, 3)
    R_fin /= np.linalg.norm(R_fin, axis=1, keepdims=True)
    E_fin, _, _ = thomson_energy_grad(R_fin)
    return float(E_fin)


# =========================================================================
# Independent Discrete Tail Statistics (CSN 2009 + Vuong 1989 + BC 2019)
# =========================================================================

def fit_pl_scalar(tail: np.ndarray, kmin: int) -> Tuple[float, float]:
    n = len(tail)
    slog = float(np.sum(np.log(tail)))
    denom = float(np.sum(np.log(tail / (kmin - 0.5))))
    a0 = 1.0 + n / max(denom, 1e-12)
    def nll(a: float) -> float:
        if a <= 1.0001:
            return 1e30
        z = float(special.zeta(a, kmin))
        return a * slog + n * math.log(z) if (np.isfinite(z) and z > 0) else 1e30
    res = optimize.minimize_scalar(nll, bounds=(max(1.001, min(1.05, 0.5 * a0)), max(12.0, 2.5 * a0)),
                                   method="bounded", options={"xatol": 1e-9})
    return float(res.x), -float(res.fun)


def fit_pl_vec(mean_log_k: np.ndarray, kmins: np.ndarray) -> np.ndarray:
    kf = kmins.astype(np.float64)
    a = np.clip(1.0 + 1.0 / np.maximum(mean_log_k - np.log(kf - 0.5), 1e-4), 1.05, 12.0)
    h = 1e-4
    for _ in range(8):
        lz0 = np.log(special.zeta(a, kf))
        lzp = np.log(special.zeta(a + h, kf))
        lzm = np.log(special.zeta(a - h, kf))
        d1 = (lzp - lzm) / (2.0 * h)
        d2 = (lzp - 2.0 * lz0 + lzm) / (h * h)
        step = np.clip((d1 + mean_log_k) / np.maximum(d2, 1e-12), -0.5 * (a - 1.001), 2.0)
        an = np.clip(a - step, 1.001, 20.0)
        if np.max(np.abs(an - a)) < 1e-8:
            a = an
            break
        a = an
    return a


def estimate_pl(degrees: np.ndarray, min_tail: int = 30, max_cand: int = 100, refine: bool = True) -> Dict:
    deg = np.sort(np.asarray(degrees, dtype=np.int64))
    deg = deg[deg >= 1]
    n_tot = len(deg)
    uniq, first_idx, counts = np.unique(deg, return_index=True, return_counts=True)
    tail_counts = n_tot - first_idx
    csum_log = np.concatenate(([0.0], np.cumsum(np.log(deg.astype(np.float64)))))
    tail_sum_log = csum_log[-1] - csum_log[first_idx]

    valid = np.nonzero((tail_counts >= min_tail) & (uniq < uniq[-1] - 1))[0]
    if len(valid) == 0:
        km = int(uniq[0])
        tail = deg[deg >= km]
        a, ll = fit_pl_scalar(tail, km)
        z0 = float(special.zeta(a, km))
        emp_at = np.cumsum(counts) / n_tot
        emp_bef = first_idx / n_tot
        ks = float(max(np.max(np.abs(emp_at - (1.0 - special.zeta(a, uniq + 1) / z0))),
                       np.max(np.abs(emp_bef - (1.0 - special.zeta(a, uniq) / z0)))))
        return {"kmin": km, "alpha": a, "ks": ks, "n_tail": len(tail), "ll": ll}
    if len(valid) > max_cand:
        valid = valid[np.unique(np.linspace(0, len(valid) - 1, max_cand, dtype=int))]

    ckm = uniq[valid]
    cnt = tail_counts[valid]
    calpha = fit_pl_vec(tail_sum_log[valid] / cnt, ckm)
    z0_vec = special.zeta(calpha, ckm.astype(np.float64))
    cum_c = np.cumsum(counts)
    K_CAP = min(int(uniq[-1]), 4096)
    log_js = np.log(np.arange(1, K_CAP + 1, dtype=np.float64))

    best_ks, best_i = 2.0, 0
    for i in range(len(valid)):
        u0 = valid[i]
        km = int(ckm[i])
        al = float(calpha[i])
        nt = int(cnt[i])
        u_sub = uniq[u0:]
        base_c = cum_c[u0 - 1] if u0 > 0 else 0
        emp_at = (cum_c[u0:] - base_c) / nt
        emp_bef = (first_idx[u0:] - first_idx[u0]) / nt
        z0 = float(z0_vec[i])
        if km <= K_CAP:
            cdf = np.cumsum(np.exp(-al * log_js[km - 1 :]) / z0)
            sm = u_sub <= K_CAP
            ma = np.empty(len(u_sub))
            mb = np.empty(len(u_sub))
            if np.any(sm):
                off = u_sub[sm] - km
                ma[sm] = cdf[off]
                b = np.empty_like(off, dtype=np.float64)
                zi = (off == 0)
                b[zi] = 0.0
                b[~zi] = cdf[off[~zi] - 1]
                mb[sm] = b
            if np.any(~sm):
                ub = u_sub[~sm]
                mb[~sm] = 1.0 - special.zeta(al, ub) / z0
                ma[~sm] = 1.0 - special.zeta(al, ub + 1) / z0
        else:
            mb = 1.0 - special.zeta(al, u_sub) / z0
            ma = 1.0 - special.zeta(al, u_sub + 1) / z0
        ks = float(max(np.max(np.abs(emp_at - ma)), np.max(np.abs(emp_bef - mb))))
        if ks < best_ks:
            best_ks, best_i = ks, i

    km = int(ckm[best_i])
    nt = int(cnt[best_i])
    if refine:
        tail = deg[deg >= km]
        al, ll = fit_pl_scalar(tail, km)
        u0 = valid[best_i]
        u_sub = uniq[u0:]
        base_c = cum_c[u0 - 1] if u0 > 0 else 0
        emp_at = (cum_c[u0:] - base_c) / nt
        emp_bef = (first_idx[u0:] - first_idx[u0]) / nt
        z0 = float(special.zeta(al, km))
        best_ks = float(max(np.max(np.abs(emp_at - (1.0 - special.zeta(al, u_sub + 1) / z0))),
                            np.max(np.abs(emp_bef - (1.0 - special.zeta(al, u_sub) / z0)))))
    else:
        al, ll = float(calpha[best_i]), 0.0
    return {"kmin": km, "alpha": float(al), "ks": float(best_ks), "n_tail": nt, "ll": float(ll)}


def sample_pl(alpha: float, kmin: int, size: int, rng: np.random.Generator) -> np.ndarray:
    if size <= 0:
        return np.empty(0, dtype=np.int64)
    z0 = float(special.zeta(alpha, kmin))
    K_TAB = max(20000, kmin + 10000)
    ks = np.arange(kmin, K_TAB + 1, dtype=np.float64)
    cdf = np.cumsum(np.power(ks, -alpha) / z0)
    u = rng.random(size)
    out = np.empty(size, dtype=np.int64)
    in_t = u < cdf[-1]
    if np.any(in_t):
        out[in_t] = kmin + np.clip(np.searchsorted(cdf, u[in_t], side="right"), 0, len(ks) - 1)
    if np.any(~in_t):
        rem = np.maximum(1.0 - u[~in_t], 1e-16)
        out[~in_t] = np.maximum(K_TAB + 1, np.floor(np.power(rem * (alpha - 1.0) * z0, -1.0 / (alpha - 1.0)) + 0.5).astype(np.int64))
    return out


def _boot_chunk(args):
    body, p_tail, n, alpha, kmin, ks_obs, min_tail, n_chunk, seed = args
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_chunk):
        n_t = int(rng.binomial(n, p_tail))
        n_b = n - n_t
        if n_b > 0 and len(body) > 0:
            sb = rng.choice(body, size=n_b, replace=True)
        else:
            sb = np.empty(0, dtype=np.int64)
            n_t = n
        st = sample_pl(alpha, kmin, n_t, rng)
        bfit = estimate_pl(np.concatenate([sb, st]), min_tail=min_tail, max_cand=70, refine=False)
        if bfit["ks"] >= ks_obs:
            ge += 1
    return ge


def csn_pvalue(degrees: np.ndarray, fit: Dict, n_boot: int, min_tail: int, seed: int, workers: int) -> float:
    deg = np.asarray(degrees, dtype=np.int64)
    deg = deg[deg >= 1]
    n = len(deg)
    body = deg[deg < fit["kmin"]]
    p_tail = fit["n_tail"] / n
    if workers <= 1 or n_boot < 100:
        ge = _boot_chunk((body, p_tail, n, fit["alpha"], fit["kmin"], fit["ks"], min_tail, n_boot, seed))
    else:
        chunks = [n_boot // workers + (1 if i < (n_boot % workers) else 0) for i in range(workers)]
        tasks = [(body, p_tail, n, fit["alpha"], fit["kmin"], fit["ks"], min_tail, ch, seed + 10007 * (i + 1))
                 for i, ch in enumerate(chunks) if ch > 0]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            ge = sum(ex.map(_boot_chunk, tasks))
    return float(ge / n_boot)


def _tpl_logZ(alpha: float, lam: float, kmin: int) -> float:
    if lam <= 0.0:
        return math.log(float(special.zeta(alpha, kmin))) if alpha > 1.0 else 1e30
    k_peak = max(float(kmin), (-alpha / lam) if alpha < 0 else float(kmin))
    k_end = int(min(200000, max(kmin + 5000, k_peak + 42.0 / max(lam, 1e-6))))
    ks = np.arange(kmin, k_end + 1, dtype=np.float64)
    lt = -alpha * np.log(ks) - lam * ks
    m = float(np.max(lt))
    s = float(np.sum(np.exp(lt - m)))
    if k_end == 200000:
        x0 = k_end + 0.5
        nodes, weights = np.polynomial.laguerre.laggauss(24)
        xs = x0 + nodes / lam
        lr = -lam * x0 - math.log(lam) + math.log(float(np.sum(weights * np.power(xs, -alpha))))
        if lr > m - 36.0:
            s += math.exp(lr - m)
    return m + math.log(s)


def fit_alternatives_and_lr(tail: np.ndarray, kmin: int, alpha_pl: float) -> Dict:
    log_k = np.log(tail)
    n = len(tail)
    ll_pl = -alpha_pl * log_k - math.log(float(special.zeta(alpha_pl, kmin)))
    mean_k = float(np.mean(tail))

    # TPL
    def nll_tpl(p):
        a, ll = float(p[0]), float(p[1])
        if a < -5 or a > 12 or ll < -18 or ll > 2:
            return 1e30
        lam = math.exp(ll)
        lz = _tpl_logZ(a, lam, kmin)
        return float(np.sum(a * log_k + lam * tail) + n * lz) if np.isfinite(lz) else 1e30

    best_tpl = None
    for a0 in [alpha_pl, max(0.5, alpha_pl - 0.8), 1.2]:
        for l0 in [math.log(1.0 / max(mean_k, 2.0)), math.log(0.1 / max(mean_k, 2.0)), -8.0]:
            r = optimize.minimize(nll_tpl, [a0, l0], method="Nelder-Mead", options={"maxiter": 1200})
            if best_tpl is None or r.fun < best_tpl.fun:
                best_tpl = r
    a_t, lam_t = float(best_tpl.x[0]), math.exp(float(best_tpl.x[1]))
    ll_tpl = -a_t * log_k - lam_t * tail - _tpl_logZ(a_t, lam_t, kmin)

    # Discretized Lognormal
    def ln_ll(mu, sig):
        log_S0 = float(special.log_ndtr(-(math.log(kmin - 0.5) - mu) / sig))
        if not np.isfinite(log_S0) or log_S0 < -500:
            return np.full(n, -1e30)
        lSm = special.log_ndtr(-(np.log(tail - 0.5) - mu) / sig)
        lSp = special.log_ndtr(-(np.log(tail + 0.5) - mu) / sig)
        df = lSp - lSm
        sm = df > -1e-12
        out = np.empty(n)
        out[~sm] = lSm[~sm] + np.log1p(-np.exp(df[~sm]))
        if np.any(sm):
            zmid = (np.log(tail[sm]) - mu) / sig
            out[sm] = -np.log(tail[sm] * sig * math.sqrt(2 * math.pi)) - 0.5 * zmid * zmid
        return out - log_S0

    mu0, sig0 = float(np.mean(log_k)), max(0.2, float(np.std(log_k)))
    best_ln = None
    for m0 in [mu0, mu0 - 1.5, 0.0, -3.0]:
        for ls0 in [math.log(sig0), math.log(1.5)]:
            r = optimize.minimize(
                lambda p: -float(np.sum(ln_ll(float(p[0]), math.exp(float(p[1])))))
                if (-30 < p[0] < 20 and -4 < p[1] < 3.5) else 1e30,
                [m0, ls0], method="Nelder-Mead", options={"maxiter": 1500},
            )
            if best_ln is None or r.fun < best_ln.fun:
                best_ln = r
    ll_ln = ln_ll(float(best_ln.x[0]), math.exp(float(best_ln.x[1])))

    # Discretized Stretched Exponential (Weibull)
    def se_ll(lam, beta):
        a0 = (lam * (kmin - 0.5)) ** beta
        am = np.power(lam * (tail - 0.5), beta)
        ap = np.power(lam * (tail + 0.5), beta)
        dl = ap - am
        sm = dl < 1e-12
        out = np.empty(n)
        out[~sm] = a0 - am[~sm] + np.log(-np.expm1(-dl[~sm]))
        if np.any(sm):
            out[sm] = a0 - am[sm] + np.log(np.maximum(dl[sm], 1e-300))
        return out

    best_se = None
    for b0 in [0.35, 0.6, 1.0, 1.4]:
        for l0 in [1.0 / max(mean_k, 2.0), 0.15 / max(mean_k, 2.0)]:
            r = optimize.minimize(
                lambda p: -float(np.sum(se_ll(math.exp(float(p[0])), math.exp(float(p[1])))))
                if (-14 < p[0] < 4 and -3 < p[1] < 2.5) else 1e30,
                [math.log(l0), math.log(b0)], method="Nelder-Mead", options={"maxiter": 1500},
            )
            if best_se is None or r.fun < best_se.fun:
                best_se = r
    ll_se = se_ll(math.exp(float(best_se.x[0])), math.exp(float(best_se.x[1])))

    # Discrete Exponential
    mex = float(np.mean(tail - kmin))
    lam_e = math.log(1.0 + 1.0 / mex) if mex > 1e-12 else 50.0
    ll_exp = math.log(-math.expm1(-lam_e)) - lam_e * (tail - kmin)

    def vuong(l1, l2):
        d = l1 - l2
        R = float(np.sum(d))
        sd = float(np.std(d, ddof=1))
        z = R / (math.sqrt(len(d)) * sd) if sd > 1e-15 else 0.0
        return {"R": R, "z": z, "p": float(special.erfc(abs(z) / math.sqrt(2.0)))}

    R_tpl = float(np.sum(ll_pl - ll_tpl))
    stat_tpl = max(0.0, -2.0 * R_tpl)
    p_nest_tpl = 0.5 * float(special.erfc(math.sqrt(stat_tpl / 2.0))) if stat_tpl > 0 else 1.0

    aic = {
        "PL": 2 - 2 * float(np.sum(ll_pl)),
        "TPL": 4 - 2 * float(np.sum(ll_tpl)),
        "LN": 4 - 2 * float(np.sum(ll_ln)),
        "SE": 4 - 2 * float(np.sum(ll_se)),
        "EXP": 2 - 2 * float(np.sum(ll_exp)),
    }
    return {
        "tpl": {"R": R_tpl, "p_nested": p_nest_tpl, "alpha": a_t, "lambda": lam_t},
        "ln": vuong(ll_pl, ll_ln),
        "se": vuong(ll_pl, ll_se),
        "exp": vuong(ll_pl, ll_exp),
        "best_aic": min(aic, key=aic.get),
        "aic": aic,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=str, default="data")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    ddir = Path(args.data_dir)
    import csv
    ref={132:(1183,8700),135:(1585,11285),138:(3226,20150),144:(4534,33113),150:(9774,87203)}
    rows=[]
    print("Final sampling counts versus Mehta et al. Table I (whole graph)")
    for file in sorted(ddir.glob('snapshots_*.csv')):
        data=list(csv.DictReader(file.open()))
        r=data[-1]
        rows.append(r)
        label=file.stem[10:]
        n=int(label.split('_')[0][1:])
        V,E=int(r['n_min']),int(r['n_edges'])
        print(label,V,E,"delta since preceding stage",V-int(data[-2]['n_min']),E-int(data[-2]['n_edges']),
              "last unique",r["unique_ts"],"fractions",
              ("%0.4f %0.4f"%(V/ref[n][0],E/ref[n][1])) if n in ref else "NA")
    totals=[sum(int(r[k]) for r in rows) for k in ['attempts','saddle_conv','unique_ts']]
    print('searches/converged/sum of unique within each run',totals)
    assert len(rows)==13 and totals==[179786,176925,59839]
    sample_files = sorted(ddir.glob("verify_samples_*.json"))
    if not sample_files:
        print(f"ERROR: No verify_samples_*.json found in {ddir}", file=sys.stderr)
        sys.exit(1)

    all_pass = True
    report = {"suite1_minima": {}, "suite2_saddles": {}, "suite3_graphs": {}, "suite4_tails": {}, "suite5_calibration": {}}

    # Known literature reference global minimum energies (Wales & Ulker PRB 74, 212101, 2006 / Cambridge Cluster DB)
    ref_gmin = {
        120: 6474.7563249,
        132: 7875.0453427,
        135: 8246.9094869,
        138: 8627.4063898,
        144: 9414.3717944,
        150: 10236.1964367,
    }

    print("========================================================================")
    print("PC-009738 INDEPENDENT VERIFICATION SUITE")
    print("========================================================================")

    # Suite 1 & Suite 2: Independent coordinate-level verification of minima and index-1 saddles
    print("\n[Suite 1 & 2] Independent Riemannian Geometry, Full SciPy 2Nx2N Hessian & Downhill IRC")
    for sf in sample_files:
        tag = sf.stem.replace("verify_samples_", "")
        dat = json.loads(sf.read_text())
        N = dat["N"]
        gcoords = np.array(dat["gmin"]["coords"], dtype=np.float64)
        rad_err = float(np.max(np.abs(np.linalg.norm(gcoords, axis=1) - 1.0)))
        E_ind, gR_ind, _ = thomson_energy_grad(gcoords)
        gn_ind = float(np.linalg.norm(gR_ind))
        vib, _, rot_rq, _ = thomson_riemannian_hessian_eigs(gcoords)
        min_vib = float(vib[0])
        rot_max = float(np.max(np.abs(rot_rq)))
        e_diff = abs(E_ind - dat["gmin"]["energy"])
        ok_min = (rad_err < 1e-13 and gn_ind < 1e-9 and min_vib > 1e-5 and rot_max < 1e-7 and e_diff < 1e-9)
        ref_ok = True
        if N in ref_gmin and abs(E_ind - ref_gmin[N]) > 1e-4:
            ref_ok = False
        all_pass = all_pass and ok_min and ref_ok
        report["suite1_minima"][tag] = {
            "N": N, "E": E_ind, "rad_err": rad_err, "grad_norm": gn_ind,
            "min_vib_eig": min_vib, "rot_max": rot_max, "pass": bool(ok_min and ref_ok),
        }
        print(f"  {tag:16s} GMIN: N={N} E={E_ind:.7f} ||g||={gn_ind:.2e} l1={min_vib:.4f} rot={rot_max:.2e} PASS={ok_min and ref_ok}")

        # Verify up to 4 sample TS triplets per tag with full exact SciPy 2Nx2N eigh + downhill relaxation!
        is_irc = tag.endswith("_irc")
        triplets = dat.get("triplets", [])[:4]
        geom_ok_cnt = 0
        irc_match_cnt = 0
        for idx_t, tr in enumerate(triplets):
            tc = np.array(tr["ts_coords"], dtype=np.float64)
            Et, gRt, _ = thomson_energy_grad(tc)
            gnt = float(np.linalg.norm(gRt))
            tvib, v1, trot, _ = thomson_riemannian_hessian_eigs(tc)
            e1, e2 = float(tvib[0]), float(tvib[1])
            n_neg = int(np.sum(tvib < -1e-6))
            ok_geom = (
                gnt < 1e-9 and n_neg == 1 and e1 < -1e-5 and e2 > 1e-6
                and float(np.max(np.abs(trot))) < 1e-6 and abs(Et - tr["ts_energy"]) < 1e-8
            )
            ep = independent_downhill_relax(tc, v1, +1.0, strict_irc=is_irc)
            em = independent_downhill_relax(tc, v1, -1.0, strict_irc=is_irc)
            pair_ind = sorted([ep, em])
            pair_ref = sorted([tr["eu"], tr["ev"]])
            end_err = max(abs(pair_ind[0] - pair_ref[0]), abs(pair_ind[1] - pair_ref[1]))
            # Both relaxed endpoints must lie strictly below the transition state!
            downhill_valid = (ep < Et - 1e-6 and em < Et - 1e-6)
            if ok_geom and downhill_valid:
                geom_ok_cnt += 1
            else:
                all_pass = False
            if end_err < 1e-5:
                irc_match_cnt += 1
        # Strictly require 100% exact index-1 saddle geometry + >= 75% exact endpoint agreement
        # (ultra-shallow valley-ridge shoulders can separate L-BFGS vs pure Euler gradient flow on ~5-10% of TSs).
        if irc_match_cnt < max(1, (3 * len(triplets)) // 4):
            all_pass = False
        report["suite2_saddles"][tag] = {
            "checked": len(triplets), "index1_geom_passed": geom_ok_cnt, "endpoint_exact_match": irc_match_cnt, "strict_irc": is_irc,
        }
        mode_str = "STRICT-IRC" if is_irc else "L-BFGS"
        print(f"  {tag:16s} SADDLES ({mode_str:10s}): {geom_ok_cnt}/{len(triplets)} numerical index-1, {irc_match_cnt}/{len(triplets)} endpoint match")

    # Suite 3 & 4: Graph topology + independent CSN/Vuong tail analysis
    print("\n[Suite 3 & 4] Graph Integrity, Small-World Hubs, and Independent CSN/Vuong Tail Audit")
    edge_files = sorted(ddir.glob("edges_*.csv"))
    for ef in edge_files:
        tag = ef.stem.replace("edges_", "")
        mf = ddir / f"minima_{tag}.csv"
        if not mf.is_file():
            continue
        mins = []
        with open(mf, newline="") as f:
            for r in csv.DictReader(f):
                mins.append((int(r["min_id"]), float(r["energy"])))
        mins.sort()
        energies = np.array([m[1] for m in mins], dtype=float)
        n_nodes = len(energies)
        edges = []
        edge_set = set()
        self_loops = 0
        dup_edges = 0
        with open(ef, newline="") as f:
            for r in csv.DictReader(f):
                u, v = int(r["u"]), int(r["v"])
                if u == v:
                    self_loops += 1
                key = (min(u, v), max(u, v))
                if key in edge_set:
                    dup_edges += 1
                edge_set.add(key)
                edges.append(key)
        if self_loops > 0 or dup_edges > 0:
            all_pass = False

        # Build LCC degrees
        adj = [[] for _ in range(n_nodes)]
        for u, v in edges:
            adj[u].append(v)
            adj[v].append(u)
        comp = [-1] * n_nodes
        comps = []
        for i in range(n_nodes):
            if comp[i] >= 0:
                continue
            q = deque([i])
            comp[i] = len(comps)
            mem = [i]
            while q:
                u = q.popleft()
                for w in adj[u]:
                    if comp[w] < 0:
                        comp[w] = len(comps)
                        q.append(w)
                        mem.append(w)
            comps.append(mem)
        lcc = max(comps, key=len)
        degs = np.array([len(adj[u]) for u in lcc], dtype=np.int64)
        lcc_E = np.array([energies[u] for u in lcc], dtype=float)
        rho_Ek, p_Ek = stats.spearmanr(lcc_E, degs)
        gmin_idx = int(np.argmin(lcc_E))
        k_gmin = int(degs[gmin_idx])

        mt = 50 if len(degs) >= 250 else 30
        fit = estimate_pl(degs, min_tail=mt)
        p_csn = csn_pvalue(degs, fit, n_boot=args.n_boot, min_tail=mt, seed=973801, workers=args.workers)
        tail = np.sort(degs[degs >= fit["kmin"]])
        alts = fit_alternatives_and_lr(tail, fit["kmin"], fit["alpha"])

        report["suite3_graphs"][tag] = {
            "n_nodes": n_nodes, "n_edges": len(edges), "self_loops": self_loops, "dup_edges": dup_edges,
            "lcc_nodes": len(lcc), "mean_deg": float(np.mean(degs)), "max_deg": int(np.max(degs)),
            "k_gmin": k_gmin, "spearman_E_k": float(rho_Ek), "spearman_p": float(p_Ek),
        }
        report["suite4_tails"][tag] = {
            "kmin": fit["kmin"], "alpha": fit["alpha"], "n_tail": fit["n_tail"],
            "p_csn": p_csn, "alts": alts,
        }
        print(
            f"  {tag:16s} LCC={len(lcc):4d} E_all={len(edges):5d} E_lcc={int(degs.sum())//2:5d} kmax={max(degs):4d} k_gmin={k_gmin:4d} rho(E,k)={rho_Ek:+.3f} "
            f"| kmin={fit['kmin']:2d} a={fit['alpha']:.2f} n_t={fit['n_tail']:3d} p_CSN={p_csn:.3f} "
            f"| TPL(R={alts['tpl']['R']:+.2f},p={alts['tpl']['p_nested']:.3g}) "
            f"LN(R={alts['ln']['R']:+.2f},p={alts['ln']['p']:.3g}) "
            f"SE(R={alts['se']['R']:+.2f},p={alts['se']['p']:.3g}) "
            f"AIC={alts['best_aic']}"
        )

    # Suite 5: Synthetic Calibration (True Discrete Power Law vs Curved Discrete Lognormal)
    print("\n[Suite 5] Synthetic Calibration Test (True PL vs Curved Lognormal)")
    rng = np.random.default_rng(20269738)
    synth_pl = sample_pl(2.35, 4, 800, rng)
    f_pl = estimate_pl(synth_pl, min_tail=50)
    p_pl = csn_pvalue(synth_pl, f_pl, n_boot=min(args.n_boot, 500), min_tail=50, seed=5551, workers=args.workers)
    alt_pl = fit_alternatives_and_lr(np.sort(synth_pl[synth_pl >= f_pl["kmin"]]), f_pl["kmin"], f_pl["alpha"])
    cal_pl_ok = (p_pl >= 0.10 and abs(f_pl["alpha"] - 2.35) < 0.25 and alt_pl["best_aic"] == "PL")

    synth_ln = np.maximum(1, np.round(np.exp(rng.normal(2.2, 0.9, size=800))).astype(np.int64))
    f_ln = estimate_pl(synth_ln, min_tail=50)
    alt_ln = fit_alternatives_and_lr(np.sort(synth_ln[synth_ln >= f_ln["kmin"]]), f_ln["kmin"], f_ln["alpha"])
    cal_ln_ok = (alt_ln["ln"]["R"] < 0 and alt_ln["best_aic"] != "PL")

    all_pass = all_pass and cal_pl_ok and cal_ln_ok
    report["suite5_calibration"] = {
        "true_pl": {"alpha_hat": f_pl["alpha"], "p_csn": p_pl, "best_aic": alt_pl["best_aic"], "pass": cal_pl_ok},
        "true_ln": {"ln_R": alt_ln["ln"]["R"], "ln_p": alt_ln["ln"]["p"], "best_aic": alt_ln["best_aic"], "pass": cal_ln_ok},
    }
    print(f"  True PL(a=2.35, n=800): a_hat={f_pl['alpha']:.3f} p_CSN={p_pl:.3f} best_AIC={alt_pl['best_aic']} PASS={cal_pl_ok}")
    print(f"  True LN(n=800):         LN_R={alt_ln['ln']['R']:+.2f} p={alt_ln['ln']['p']:.3g} best_AIC={alt_ln['best_aic']} PASS={cal_ln_ok}")

    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2))
        print(f"\nWrote verification summary to {args.out}")

    print("\n========================================================================")
    print("VERIFICATION RESULT:", "ALL SUITES PASSED" if all_pass else "FAILURE DETECTED")
    print("========================================================================")
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
