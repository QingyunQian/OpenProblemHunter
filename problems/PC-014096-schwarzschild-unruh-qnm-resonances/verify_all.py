from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import math
import time
from multiprocessing import Pool
import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import erfc, lqmn

BETA_H_F = 8.0 * math.pi
BC_F = 3.0 * math.sqrt(3.0)
OMEGA_PH = 1.0 / BC_F
N_WORKERS = min(32, max(1, os.cpu_count() or 1))


# =============================================================================
# PART A: Arbitrary-Precision Complex-Plane Engine (mpmath, 30 dps)
# =============================================================================

def mp_rstar(r):
    return r + 2 * mp.log(r / 2 - 1)


def leaver_cf(omega, ell, n_inv=0, N_depth=350):
    """Leaver three-term continued fraction for Schwarzschild scalar (s=0) QNMs (M=1)."""
    rho = -2j * mp.mpc(omega)
    L = ell * (ell + 1)

    def alpha(n):
        return (n + 1) * (n + 2 * rho + 1)

    def beta(n):
        return -(2 * n * n + (8 * rho + 2) * n + 8 * rho * rho + 4 * rho + L + 1)

    def gamma(n):
        return (n + 2 * rho) ** 2

    cf = mp.mpc(1) - mp.sqrt(2 * rho / N_depth)
    for k in range(N_depth, n_inv, -1):
        cf = -gamma(k) / (beta(k) + alpha(k) * cf)
    if n_inv == 0:
        return beta(0) + alpha(0) * cf
    lhs = -alpha(0) / beta(0)
    for k in range(1, n_inv):
        lhs = -alpha(k) / (beta(k) + gamma(k) * lhs)
    return beta(n_inv) + alpha(n_inv) * cf + gamma(n_inv) * lhs


def h_frobenius_mp(omega, ell, r, N_terms=150):
    """Horizon-ingoing Jost solution h_ell(omega, r) ~ exp(-i*omega*r_*) via Frobenius series."""
    w = mp.mpc(omega)
    L = mp.mpf(ell * (ell + 1))
    c = [mp.mpc(0)] * (N_terms + 1)
    c[0] = mp.mpc(1)
    for k in range(1, N_terms + 1):
        num = (4 * (k - 1) * (k - 2) + (2 - 24j * w) * (k - 1) - (2 * L + 2)) * c[k - 1]
        if k >= 2:
            num += ((k - 2) * (k - 3) - 12j * w * (k - 2) - L) * c[k - 2]
        if k >= 3:
            num += (-2j * w * (k - 3)) * c[k - 3]
        c[k] = -num / (4 * k * (k - 4j * w))
    x = mp.mpc(r) - 2
    y = mp.mpc(0)
    xp = mp.mpc(1)
    for k in range(N_terms + 1):
        y += c[k] * xp
        xp *= x
    dy_dx = mp.mpc(0)
    xp = mp.mpc(1)
    for k in range(1, N_terms + 1):
        dy_dx += k * c[k] * xp
        xp *= x
    rs = mp_rstar(mp.mpc(r))
    expf = mp.exp(-1j * w * rs)
    f = 1 - 2 / mp.mpc(r)
    return expf * y, expf * (f * dy_dx - 1j * w * y)


def g_asymptotic_mp(omega, ell, r, N_terms=65):
    """Infinity-outgoing Jost solution g_ell(omega, r) ~ exp(+i*omega*r_*) via asymptotic 1/r series."""
    w = mp.mpc(omega)
    L = mp.mpf(ell * (ell + 1))
    d = [mp.mpc(0)] * (N_terms + 1)
    d[0] = mp.mpc(1)
    for k in range(N_terms):
        rhs = (k * (k + 1) - L) * d[k] - (2 * k * k * d[k - 1] if k >= 1 else 0)
        d[k + 1] = rhs / (2j * w * (k + 1))
    r_c = mp.mpc(r)
    inv_r = 1 / r_c
    z = mp.mpc(0)
    dz_dr = mp.mpc(0)
    rp = mp.mpc(1)
    best = abs(d[0])
    for k in range(N_terms + 1):
        term = d[k] * rp
        if k > 6 and abs(term) > best:
            break
        if abs(term) < best:
            best = abs(term)
        z += term
        if k >= 1:
            dz_dr += -k * term * inv_r
        rp *= inv_r
    rs = mp_rstar(r_c)
    expf = mp.exp(1j * w * rs)
    f = 1 - 2 * inv_r
    return expf * z, expf * (f * dz_dr + 1j * w * z)


def taylor_march_mp(omega, ell, r_start, g0, dg_dr0, r_end, order=20):
    """Exact analytic local Taylor-series marching of Regge-Wheeler ODE in complex r-plane."""
    w = mp.mpc(omega)
    w2 = w * w
    L = mp.mpf(ell * (ell + 1))

    def step(r0, g, dg, dr):
        r = r0
        r2 = r * r
        r3 = r2 * r
        r4 = r2 * r2
        p = [r4 - 4 * r3 + 4 * r2, 4 * r3 - 12 * r2 + 8 * r, 6 * r2 - 12 * r + 4, 4 * r - 4, mp.mpc(1)]
        q = [2 * r2 - 4 * r, 4 * r - 4, mp.mpc(2)]
        s = [w2 * r4 - L * r2 + (2 * L - 2) * r + 4,
             4 * w2 * r3 - 2 * L * r + (2 * L - 2),
             6 * w2 * r2 - L,
             4 * w2 * r,
             w2]
        a = [mp.mpc(0)] * (order + 1)
        a[0] = g
        a[1] = dg
        for m in range(order - 1):
            acc = mp.mpc(0)
            for j in range(1, min(4, m) + 1):
                acc += p[j] * (m - j + 2) * (m - j + 1) * a[m - j + 2]
            for j in range(0, min(2, m) + 1):
                acc += q[j] * (m - j + 1) * a[m - j + 1]
            for j in range(0, min(4, m) + 1):
                acc += s[j] * a[m - j]
            a[m + 2] = -acc / (p[0] * (m + 2) * (m + 1))
        gn = mp.mpc(0)
        dxp = mp.mpc(1)
        for k in range(order + 1):
            gn += a[k] * dxp
            dxp *= dr
        dgn = mp.mpc(0)
        dxp = mp.mpc(1)
        for k in range(1, order + 1):
            dgn += k * a[k] * dxp
            dxp *= dr
        return gn, dgn

    r_cur = mp.mpc(r_start)
    g = g0
    dg = dg_dr0
    while abs(r_cur - r_end) > mp.mpf("1e-26"):
        dist = abs(r_cur - r_end)
        max_step = min(mp.mpf("0.25") * abs(r_cur - 2), mp.mpf("0.40") / max(abs(w), mp.mpf("0.1")))
        dr = (r_end - r_cur) if dist <= max_step else (r_end - r_cur) * (max_step / dist)
        g, dg = step(r_cur, g, dg, dr)
        r_cur += dr
    return g, dg


def g_complex_mp(omega, ell, r_target=mp.mpf("3.0")):
    """Analytic continuation of g_ell(omega, r) across C minus (-i*inf, 0] via Stokes-rotated ray."""
    w = mp.mpc(omega)
    theta = mp.arg(w)
    R = max(mp.mpf("48.0"), mp.mpf("65.0") / max(abs(w), mp.mpf("0.08")))
    if theta >= 0:
        phi = mp.pi / 2 - theta
        r_start = mp.mpc(r_target) + R * mp.exp(1j * phi)
        g, dg_drs = g_asymptotic_mp(w, ell, r_start)
        g, dg_dr = taylor_march_mp(w, ell, r_start, g, dg_drs / (1 - 2 / r_start), mp.mpc(r_target))
    elif theta > -mp.pi / 2:
        phi = mp.pi / 2 - theta
        r_wp = mp.mpc(r_target) + 6j
        r_start = r_wp + R * mp.exp(1j * phi)
        g, dg_drs = g_asymptotic_mp(w, ell, r_start)
        g, dg_dr = taylor_march_mp(w, ell, r_start, g, dg_drs / (1 - 2 / r_start), r_wp)
        g, dg_dr = taylor_march_mp(w, ell, r_wp, g, dg_dr, mp.mpc(r_target))
    else:
        phi = -3 * mp.pi / 2 - theta
        r_wp = mp.mpc(r_target) - 6j
        r_start = r_wp + R * mp.exp(1j * phi)
        g, dg_drs = g_asymptotic_mp(w, ell, r_start)
        g, dg_dr = taylor_march_mp(w, ell, r_start, g, dg_drs / (1 - 2 / r_start), r_wp)
        g, dg_dr = taylor_march_mp(w, ell, r_wp, g, dg_dr, mp.mpc(r_target))
    return g, (1 - 2 / mp.mpc(r_target)) * dg_dr


def eval_W_Ain_mp(omega, ell, r_m=mp.mpf("3.0")):
    h, dh = h_frobenius_mp(omega, ell, r_m)
    g, dg = g_complex_mp(omega, ell, r_m)
    W = h * dg - g * dh
    return W, W / (2j * mp.mpc(omega)), h, g, dg


def eval_kernels_mp(omega, ell, r1, r2):
    w = mp.mpc(omega)
    beta_H = 8 * mp.pi
    _, Ain_p, _, g3p, dg3p_drs = eval_W_Ain_mp(w, ell, mp.mpf("3.0"))
    _, Ain_m, _, g3m, dg3m_drs = eval_W_Ain_mp(-w, ell, mp.mpf("3.0"))
    f3 = mp.mpf("1") / 3
    gp_r1, _ = taylor_march_mp(w, ell, mp.mpf("3.0"), g3p, dg3p_drs / f3, mp.mpc(r1))
    gm_r2, _ = taylor_march_mp(-w, ell, mp.mpf("3.0"), g3m, dg3m_drs / f3, mp.mpc(r2))
    hp_r1, _ = h_frobenius_mp(w, ell, r1)
    hm_r2, _ = h_frobenius_mp(-w, ell, r2)
    Pup = (gp_r1 * gm_r2) / (Ain_p * Ain_m)
    Pin = (hp_r1 * hm_r2) / (Ain_p * Ain_m)
    Kup = Pup / (2 * w * (1 - mp.exp(-beta_H * w)) * r1 * r2)
    Kin = Pin / (2 * w * r1 * r2)
    SH = (Pup + Pin) / (2 * w * (1 - mp.exp(-beta_H * w)) * r1 * r2)
    return Pup, Pin, Kup, Kin, SH


# Workers for Stage 1-3 (mpmath parallelized)
def worker_qnm_table(args):
    ell, n, guess = args
    mp.mp.dps = 30
    N_d = 650 if n >= 1 else 260
    w = mp.findroot(lambda z: leaver_cf(z, ell, n_inv=n, N_depth=N_d), mp.mpc(guess))
    _, Ain0, h0, g0, _ = eval_W_Ain_mp(w, ell)
    rad = mp.mpf("1e-5")
    N_c = 8
    dAin = mp.mpc(0)
    for j in range(N_c):
        dw = rad * mp.exp(2j * mp.pi * j / N_c)
        _, Aj, _, _, _ = eval_W_Ain_mp(w + dw, ell)
        dAin += Aj / dw
    dAin /= N_c
    Aout = h0 / g0
    B_nl = Aout / (2 * w * dAin)
    _, Ain_neg, _, _, _ = eval_W_Ain_mp(-w, ell)
    res_Rup = 1 / (Aout * dAin)
    res_T = 1 / dAin

    beta_H = 8 * mp.pi
    r_rows = []
    ring25 = {}
    wR = w.real
    gamma = -w.imag
    # Also compute exact real-axis spectra at wR for n=0, ell<=2
    real_data = None
    if n == 0 and ell <= 2:
        _, Ain_R, _, g3R, dg3R_drs = eval_W_Ain_mp(wR, ell, mp.mpf("3.0"))
        real_data = (Ain_R, g3R, dg3R_drs)

    for rs_val in ["2.05", "2.20", "2.50", "2.80", "2.95", "3.00"]:
        rv = mp.mpf(rs_val)
        hp, _ = h_frobenius_mp(w, ell, rv)
        hm, _ = h_frobenius_mp(-w, ell, rv)
        gp = hp / Aout
        res_sum = 2 * w * B_nl * gp * gp
        res_Pin = (hp * hm) / (dAin * Ain_neg)
        res_Pup = res_sum - res_Pin
        res_Kup_q4 = res_Pup / (2 * w * (1 - mp.exp(-beta_H * w)) * rv * rv)
        res_Kup_q3 = -mp.conj(res_Pup / (2 * w * (mp.exp(beta_H * w) - 1) * rv * rv))
        res_Kin_q4 = res_Pin / (2 * w * rv * rv)
        res_SH_q4 = res_sum / (2 * w * (1 - mp.exp(-beta_H * w)) * rv * rv)
        bw_info = None
        if real_data is not None:
            Ain_R, g3R, dg3R_drs = real_data
            hR, _ = h_frobenius_mp(wR, ell, rv)
            gR, _ = taylor_march_mp(wR, ell, mp.mpf("3.0"), g3R, dg3R_drs * 3, rv)
            Pup_R = abs(gR / Ain_R) ** 2
            Pin_R = abs(hR / Ain_R) ** 2
            SU_pos = float((Pup_R / (1 - mp.exp(-beta_H * wR)) + Pin_R) / (2 * wR * rv * rv))
            SU_neg = float(Pup_R / (2 * wR * (mp.exp(beta_H * wR) - 1) * rv * rv))
            bw_pos = float(2 * (res_Kup_q4 + res_Kin_q4).imag / gamma)
            bw_neg = float(2 * res_Kup_q3.imag / gamma)
            env_neg = float(2 * abs(res_Kup_q3) / gamma)
            bw_info = (SU_pos, bw_pos, SU_neg, bw_neg, env_neg)
        if n == 0 and ell <= 2 and rs_val == "2.50":
            for tau in [15.0, 20.0, 25.0, 30.0, 40.0]:
                ring25[tau] = float((2 / (rv * rv)) * (B_nl * gp * gp * mp.exp(-1j * w * tau)).real)
        r_rows.append((
            rs_val,
            float(abs(res_Kup_q4)),
            float(abs(res_Kup_q3)),
            float(abs(res_Kin_q4)),
            float(abs(res_SH_q4)),
            float(abs(res_Pin) / abs(res_Pup)),
            bw_info,
        ))

    return (
        ell, n,
        str(w.real), str(w.imag),
        float(abs(Ain0)),
        str(dAin.real), str(dAin.imag),
        str(Aout.real), str(Aout.imag),
        str(B_nl.real), str(B_nl.imag),
        str(Ain_neg.real), str(Ain_neg.imag),
        float(abs(res_Rup)), float(abs(res_T)),
        r_rows, ring25,
    )


def worker_cauchy_pt(args):
    w_re, w_im, dw_re, dw_im, ell, r1s, r2s = args
    mp.mp.dps = 30
    w = mp.mpc(w_re, w_im)
    dw = mp.mpc(dw_re, dw_im)
    r1 = mp.mpf(r1s)
    r2 = mp.mpf(r2s)
    Pup, Pin, Kup, Kin, SH = eval_kernels_mp(w + dw, ell, r1, r2)
    return (
        str((Kup * dw).real), str((Kup * dw).imag),
        str((Kin * dw).real), str((Kin * dw).imag),
        str((SH * dw).real), str((SH * dw).imag),
    )


def worker_matsubara(args):
    ell, k, eps_s = args
    mp.mp.dps = 30
    wk = -mp.mpc(0, mp.mpf(k) / 4)
    eps = mp.mpf(eps_s)
    r1 = r2 = mp.mpf("2.5")
    Pup, Pin, Kup, Kin, SH = eval_kernels_mp(wk + eps, ell, r1, r2)
    return ell, k, eps_s, float(abs(Pup)), float(abs(Pin)), float(abs(Kup)), float(abs(eps * SH))


# =============================================================================
# PART B: Fast Vectorized Real-Frequency Regge-Wheeler Solver (NumPy/SciPy)
# =============================================================================

def np_rstar(r):
    return r + 2.0 * np.log(0.5 * r - 1.0)


def h_horizon_init_vec(w, ells, r0, N_terms=55):
    L = ells * (ells + 1.0)
    c = np.zeros((N_terms + 1, len(ells)), dtype=np.complex128)
    c[0] = 1.0
    for k in range(1, N_terms + 1):
        num = (4 * (k - 1) * (k - 2) + (2.0 - 24.0j * w) * (k - 1) - (2.0 * L + 2.0)) * c[k - 1]
        if k >= 2:
            num += ((k - 2) * (k - 3) - 12.0j * w * (k - 2) - L) * c[k - 2]
        if k >= 3:
            num += (-2.0j * w * (k - 3)) * c[k - 3]
        c[k] = -num / (4.0 * k * (k - 4.0j * w))
    x = r0 - 2.0
    xp = (x ** np.arange(N_terms + 1))[:, None]
    y = np.sum(c * xp, axis=0)
    ks = np.arange(1, N_terms + 1)[:, None]
    dy_dx = np.sum(c[1:] * ks * xp[:-1], axis=0)
    rs = np_rstar(r0)
    expf = np.exp(-1.0j * w * rs)
    return expf * y, expf * ((1.0 - 2.0 / r0) * dy_dx - 1.0j * w * y)


def g_inf_init_single(w, ell, r_inf, N_terms=50):
    L = float(ell * (ell + 1))
    d = np.zeros(N_terms + 1, dtype=np.complex128)
    d[0] = 1.0
    for k in range(N_terms):
        rhs = (k * (k + 1) - L) * d[k] - (2.0 * k * k * d[k - 1] if k >= 1 else 0.0)
        d[k + 1] = rhs / (2.0j * w * (k + 1))
    inv_r = 1.0 / r_inf
    z = 0.0j
    dz_dr = 0.0j
    rp = 1.0
    best = abs(d[0])
    for k in range(N_terms + 1):
        term = d[k] * rp
        if k > 5 and abs(term) > best:
            break
        if abs(term) < best:
            best = abs(term)
        z += term
        if k >= 1:
            dz_dr += -k * term * inv_r
        rp *= inv_r
    rs = np_rstar(r_inf)
    expf = np.exp(1.0j * w * rs)
    return expf * z, expf * ((1.0 - 2.0 * inv_r) * dz_dr + 1.0j * w * z)


def solve_omega_vec(args):
    """Vectorized overflow-free real-frequency solver for all ell = 0..lmax at frequency w."""
    w, lmax, r_eval, return_modes = args
    ells = np.arange(lmax + 1, dtype=np.float64)
    L = ells * (ells + 1.0)
    n_ell = lmax + 1
    r_m = max(3.0, float(r_eval[-1]))

    def rhs_vec(r, y):
        f = 1.0 - 2.0 / r
        inv_f = 1.0 / f
        psi = y[:n_ell]
        dpsi = y[n_ell:]
        out = np.empty_like(y)
        out[:n_ell] = inv_f * dpsi
        out[n_ell:] = (L / (r * r) + 2.0 / (r * r * r) - (w * w) * inv_f) * psi
        return out

    r_H = 2.0001
    h0, dh0 = h_horizon_init_vec(w, ells, r_H)
    pts_h = np.unique(np.concatenate(([r_H], r_eval, [r_m])))
    y_cur = np.concatenate([h0, dh0])
    lsh = np.zeros(n_ell)
    h_map = {}
    for i in range(len(pts_h) - 1):
        sol = solve_ivp(rhs_vec, (pts_h[i], pts_h[i + 1]), y_cur, method="DOP853", rtol=1e-10, atol=1e-12)
        y_cur = sol.y[:, -1]
        nrm = np.maximum(np.maximum(np.abs(y_cur[:n_ell]), np.abs(y_cur[n_ell:])), 1e-300)
        mask = (nrm > 1e5) | (nrm < 1e-5)
        if np.any(mask):
            y_cur[:n_ell][mask] /= nrm[mask]
            y_cur[n_ell:][mask] /= nrm[mask]
            lsh[mask] += np.log(nrm[mask])
        h_map[pts_h[i + 1]] = (y_cur[:n_ell].copy(), y_cur[n_ell:].copy(), lsh.copy())
    h_m, dh_m, lsh_m = h_map[r_m]

    r_inf = max(max(35.0, 3.0 * (lmax + 1)) / max(w, 5e-4), r_m + 25.0)
    g0 = np.zeros(n_ell, dtype=np.complex128)
    dg0 = np.zeros(n_ell, dtype=np.complex128)
    for ell in range(n_ell):
        g0[ell], dg0[ell] = g_inf_init_single(w, ell, r_inf)
    n_seg = max(1, int(np.ceil(np.log(r_inf / r_m) / np.log(2.5))))
    seg_outer = np.geomspace(r_inf, r_m, n_seg + 1)
    y_cur = np.concatenate([g0, dg0])
    lsg = np.zeros(n_ell)
    for i in range(len(seg_outer) - 1):
        sol = solve_ivp(rhs_vec, (seg_outer[i], seg_outer[i + 1]), y_cur, method="DOP853", rtol=1e-10, atol=1e-12)
        y_cur = sol.y[:, -1]
        nrm = np.maximum(np.maximum(np.abs(y_cur[:n_ell]), np.abs(y_cur[n_ell:])), 1e-300)
        mask = (nrm > 1e5) | (nrm < 1e-5)
        if np.any(mask):
            y_cur[:n_ell][mask] /= nrm[mask]
            y_cur[n_ell:][mask] /= nrm[mask]
            lsg[mask] += np.log(nrm[mask])
    g_m, dg_m, lsg_m = y_cur[:n_ell].copy(), y_cur[n_ell:].copy(), lsg.copy()

    pts_g = np.unique(np.concatenate(([r_m], r_eval)))[::-1]
    g_map = {r_m: (g_m, dg_m, lsg_m)}
    for i in range(len(pts_g) - 1):
        sol = solve_ivp(rhs_vec, (pts_g[i], pts_g[i + 1]), y_cur, method="DOP853", rtol=1e-10, atol=1e-12)
        y_cur = sol.y[:, -1]
        nrm = np.maximum(np.maximum(np.abs(y_cur[:n_ell]), np.abs(y_cur[n_ell:])), 1e-300)
        mask = (nrm > 1e5) | (nrm < 1e-5)
        if np.any(mask):
            y_cur[:n_ell][mask] /= nrm[mask]
            y_cur[n_ell:][mask] /= nrm[mask]
            lsg[mask] += np.log(nrm[mask])
        g_map[pts_g[i + 1]] = (y_cur[:n_ell].copy(), y_cur[n_ell:].copy(), lsg.copy())

    W_sc = h_m * dg_m - g_m * dh_m
    Ain_sc = W_sc / (2.0j * w)
    W_conj_sc = h_m * np.conj(dg_m) - np.conj(g_m) * dh_m
    Aout_sc = -W_conj_sc / (2.0j * w)
    Rup = -np.conj(Aout_sc) / Ain_sc

    uerrs = np.zeros(n_ell)
    for ell in range(n_ell):
        ls_tot = lsh_m[ell] + lsg_m[ell]
        if abs(ls_tot) < 10.0:
            At = Ain_sc[ell] * np.exp(ls_tot)
            Bt = Aout_sc[ell] * np.exp(ls_tot)
            uerrs[ell] = abs(abs(At) ** 2 - abs(Bt) ** 2 - 1.0) / max(1.0, abs(At) ** 2)
        else:
            uerrs[ell] = abs(abs(Ain_sc[ell]) - abs(Aout_sc[ell])) / abs(Ain_sc[ell])

    psi_in = np.zeros((n_ell, len(r_eval)), dtype=np.complex128)
    psi_up = np.zeros((n_ell, len(r_eval)), dtype=np.complex128)
    id_err = 0.0
    for idx, rv in enumerate(r_eval):
        hr, _, lsh_r = h_map[rv]
        gr, _, lsg_r = g_map[rv]
        ex_in = lsh_r - lsh_m - lsg_m
        ex_up = lsg_r - lsg_m - lsh_m
        psi_in[:, idx] = (hr / Ain_sc) * np.where(ex_in > -350, np.exp(np.maximum(ex_in, -350)), 0.0)
        psi_up[:, idx] = (gr / Ain_sc) * np.where(ex_up > -350, np.exp(np.maximum(ex_up, -350)), 0.0)
        # Check exact global near-horizon identity & Wronskian-Green identity for ell <= 3
        n_chk = min(n_ell, 4)
        h_true = hr[:n_chk] * np.exp(lsh_r[:n_chk])
        g_true = gr[:n_chk] * np.exp(lsg_r[:n_chk])
        Ain_true = Ain_sc[:n_chk] * np.exp(lsh_m[:n_chk] + lsg_m[:n_chk])
        if np.all(np.abs(Ain_true) < 1e6):
            lhs_sum = np.abs(psi_up[:n_chk, idx]) ** 2 + np.abs(psi_in[:n_chk, idx]) ** 2
            rhs_nh = 2.0 * np.abs(h_true) ** 2 + 2.0 * np.real(Rup[:n_chk] * h_true * h_true)
            gR_diag = -(h_true * g_true) / (2.0j * w * Ain_true)
            rhs_gR = 4.0 * w * np.imag(gR_diag)
            id_err = max(
                id_err,
                float(np.max(np.abs(lhs_sum - rhs_nh) / np.maximum(lhs_sum, 1e-12))),
                float(np.max(np.abs(lhs_sum - rhs_gR) / np.maximum(lhs_sum, 1e-12))),
            )

    w_ell = (2.0 * ells + 1.0) / (4.0 * np.pi)
    sum_up = np.sum(w_ell[:, None] * np.abs(psi_up) ** 2, axis=0) / (2.0 * w * r_eval * r_eval)
    sum_in = np.sum(w_ell[:, None] * np.abs(psi_in) ** 2, axis=0) / (2.0 * w * r_eval * r_eval)
    last_frac = float(np.max((w_ell[-1] * (np.abs(psi_up[-1]) ** 2 + np.abs(psi_in[-1]) ** 2)) /
                             np.maximum(np.sum(w_ell[:, None] * (np.abs(psi_up) ** 2 + np.abs(psi_in) ** 2), axis=0), 1e-30)))

    if return_modes:
        return w, sum_up, sum_in, float(np.max(uerrs)), id_err, last_frac, psi_in[:6], psi_up[:6]
    return w, sum_up, sum_in, float(np.max(uerrs)), id_err, last_frac, None, None



def check():
    rad=np.array([2.0002,2.05,2.2,2.5,2.8,2.95,3.])
    def spectrum(w):
        _,_,_,err,_,_,pi,pu=solve_omega_vec((w,2,rad,True))
        assert err<2e-7
        x=abs(pu)**2/(2*w*rad**2)
        m=x/np.expm1(8*np.pi*w)
        return x+abs(pi)**2/(2*w*rad**2)+m,m
    w=np.arange(10,141)/200.
    pp,mm=map(np.array,zip(*(spectrum(t) for t in w)))
    for ell,seed in [(1,.293-.098j),(2,.484-.097j)]:
        data=worker_qnm_table((ell,0,seed))
        wr=float(data[2])
        print('ell, QNM Re, Im, abs(Ain)',ell,*data[2:5])
        assert data[4]<1e-8
        # Compare vector DOP853 and independent complex-contour Taylor integration.
        pp0,mm0=spectrum(wr)
        for j,row in enumerate(data[-2],1):
            assert abs(float(row[0])-rad[j])<1e-11
            p,bp,m,bm,_=row[-1]
            assert np.allclose([p,m],[pp0[ell,j],mm0[ell,j]],atol=1e-14,rtol=1e-6)
            k=pp[:,ell,j].argmax()
            print('r, max-grid-w, peak, excitation/positive at peak, signed pole fractions at Re (+,-), max excitation forward diff',rad[j],w[k],pp[k,ell,j],mm[k,ell,j]/pp[k,ell,j],bp/p,bm/m,np.diff(mm[:,ell,j]).max())
            if j>=2:
                assert np.all(np.diff(mm[:,ell,j])<0)
                assert bp/p>.5 and bm<0
            if j==3:
                assert abs(w[k]-wr)<abs(float(data[3])) and 0<k<len(w)-1
                assert mm[k,ell,j]/pp[k,ell,j]<.001
    a,b=mm[30,1,0],mm[40,1,0]
    print('ell=1 r=2.0002 S(-.20), S(-.25)',a,b)
    assert b>500*a>0

if __name__=='__main__':check()
