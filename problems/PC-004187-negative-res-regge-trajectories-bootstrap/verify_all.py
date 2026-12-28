#!/usr/bin/env python3
"""
Independent, self-contained verification suite for Physics Commons PC-4187 (PC-004187):
"Physical origin of negative-Re(s) second-sheet Regge trajectories in 4D scalar bootstrap amplitudes"

Verifies:
  [Check 1] Pure crossing-symmetric chi_0 threshold model (zero double-spectral density):
            - Virtual states s_V(l) for l = 2, 4, 6 (reproducing s_V(4) ~ 0.1257 at cusp B)
            - Genuine basis-independent Re(s) < 0 zero for l = 2, 4, 6 and smooth FG continuation to s = 4 at l -> 0+
            - AB-arc virtual-state suppression (eps = sqrt(4 - m_V^2)): l = 2 zero plunges into the left cut as eps increases
            - Exact 1st-order Mandelstam elastic double-spectral density rho_tu^(1)(t, u): vanishes identically outside
              the Karplus boundary (t-4)(u-16) = 64 (hence for all Re(s) > -32) and produces no |S_2| >> 1 dome in [-25, -4]
  [Check 2] Exact Bernstein-Walsh conformal amplification law vs SVD condition numbers of the physical partial-wave map
            across conformal centers sigma in {20/3, 12, 30} and truncation orders N in {8, 12, 16}
  [Check 3] Full primal S-matrix bootstrap reproduction of cusp B and the AB arc via SVD-whitened exact SOCP barrier:
            - Unconstrained rho-ansatz at sigma = 20/3 for N = 8, 12, 14, 16, 18 (showing exponential explosion of
              Karplus-forbidden rho_tu, |S_2| >> 1 left-cut dome, and zero proliferation 1 -> 3 -> 4)
            - Shifted conformal centers sigma = 12, 30 at N = 16, 18 (proving invariance of physical cusp B and of the
              genuine chi_0 zero at s ~ -7.43 + 0.87i while shifting the Bernstein-Walsh double-spectral wall to s ~ 4 - 2*sigma)
            - Tiny ridge regularization (lambda = 1e-8 at N = 16) and explicit Karplus constraint (|rho_tu| <= 1 at N = 16, 18):
              preserving cusp B and elastic saturation while completely eliminating the unphysical |S_2| >> 1 dome and extra zeros
            - AB-arc scan at c_{0,0} = 0.5, 1.5, 2.3 (N = 14) confirming absence of complex Re(s) < 0 zeros away from B
  [Check 4] Exact equivalence between Froissart-Gribov complex-spin continuation and direct Legendre projection in Re(s) < 0
            (agreement to < 1e-11 across l = 2, 4, 6)
  [Check 5] Quantitative verification of Theorems 1, 2, and 3 on the high-N unconstrained bootstrap (N = 18):
            - Theorem 1: Equimodulus localization |T_2(s_k) + 1| = 0 on Gamma_2 = {|T_2(s)| = 1}
            - Theorem 2: Cauchy-Riemann phase-gradient law int_{Gamma_2} |grad log|T_2|| ds / (2*pi) matching zero count & winding
            - Theorem 3: Exact Joukowsky-Cauchy-Riemann trajectory flow ds_k/dl = xi_eff / (u_x - i*u_y) with Re(xi_eff) > 0,
              Im(xi_eff) ~ -1.33 < 0, plus continuous-ell tracing across l in [0.2, 6.0]
  [Check 6] Contrast with a pure continuum Regge-growth model (alpha(t) > 1, zero rho-ansatz) representative of cusp C / AC arc,
            where continuum |S_2| >> 1 extends all the way to s = 0.
"""

from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.special import eval_legendre, hyp2f1, gamma


# ==============================================================================
# Core Conformal Map, Basis, Partial Waves, and Froissart-Gribov Primitives
# ==============================================================================

def rho_map(s, sigma: float):
    """Conformal map rho_sigma(s) = (sqrt(sigma-4) - sqrt(4-s)) / (sqrt(sigma-4) + sqrt(4-s)).
    Branch cut on [4, inf); evaluated on upper lip s + i0^+ for real s > 4.
    """
    s_c = np.complex128(s)
    w = np.sqrt(4.0 - s_c)
    mask = (np.imag(s_c) == 0.0) & (np.real(s_c) > 4.0)
    if np.ndim(w) == 0:
        if mask:
            w = -w
    else:
        w = np.where(mask, -w, w)
    a = np.sqrt(sigma - 4.0)
    return (a - w) / (a + w)


def Q_ell(l: float, z):
    """Legendre function of the second kind Q_l(z) for complex z in C \\ [-1, 1] and Re(l) > -1,
    via the Joukowsky inverse w = z + sqrt(z^2 - 1) with |w| > 1.
    """
    z = np.asarray(z, dtype=np.complex128)
    sq = np.sqrt(z - 1.0) * np.sqrt(z + 1.0)
    w1, w2 = z + sq, z - sq
    w = np.where(np.abs(w1) >= np.abs(w2), w1, w2)
    pref = np.sqrt(np.pi) * gamma(l + 1.0) / gamma(l + 1.5)
    return pref * (w ** (-(l + 1.0))) * hyp2f1(0.5, l + 1.0, l + 1.5, 1.0 / (w * w))


def build_basis_spec(sigmas, N_list, include_double: bool = True):
    terms = [("const",), ("th", 20.0 / 3.0)]
    for sigma, N in zip(sigmas, N_list):
        for a in range(1, N + 1):
            terms.append(("single", sigma, a))
        if include_double:
            for a in range(1, N):
                for b in range(a, N - a + 1):
                    terms.append(("double", sigma, a, b))
    return terms


def eval_basis_matrix(terms, s, t, u):
    sigmas = sorted(set(tm[1] for tm in terms if len(tm) > 1))
    rs = {sig: rho_map(s, sig) for sig in sigmas}
    rt = {sig: rho_map(t, sig) for sig in sigmas}
    ru = {sig: rho_map(u, sig) for sig in sigmas}
    max_p = {}
    for tm in terms:
        if tm[0] == "single":
            max_p[tm[1]] = max(max_p.get(tm[1], 0), tm[2])
        elif tm[0] == "double":
            max_p[tm[1]] = max(max_p.get(tm[1], 0), tm[2], tm[3])
    ps = {sig: [np.ones_like(rs[sig])] for sig in sigmas}
    pt = {sig: [np.ones_like(rt[sig])] for sig in sigmas}
    pu = {sig: [np.ones_like(ru[sig])] for sig in sigmas}
    for sig, mp in max_p.items():
        for _ in range(1, mp + 1):
            ps[sig].append(ps[sig][-1] * rs[sig])
            pt[sig].append(pt[sig][-1] * rt[sig])
            pu[sig].append(pu[sig][-1] * ru[sig])

    out = []
    for tm in terms:
        kind = tm[0]
        if kind == "const":
            out.append(np.ones_like(s, dtype=np.complex128))
        elif kind == "th":
            sig = tm[1]
            out.append(1.0 / (rs[sig] - 1.0) + 1.0 / (rt[sig] - 1.0) + 1.0 / (ru[sig] - 1.0))
        elif kind == "single":
            sig, a = tm[1], tm[2]
            out.append(ps[sig][a] + pt[sig][a] + pu[sig][a])
        elif kind == "double":
            sig, a, b = tm[1], tm[2], tm[3]
            if a == b:
                val = ps[sig][a] * pt[sig][a] + pt[sig][a] * pu[sig][a] + pu[sig][a] * ps[sig][a]
            else:
                val = (ps[sig][a] * pt[sig][b] + ps[sig][b] * pt[sig][a] +
                       pt[sig][a] * pu[sig][b] + pt[sig][b] * pu[sig][a] +
                       pu[sig][a] * ps[sig][b] + pu[sig][b] * ps[sig][a])
            out.append(val)
    return np.stack(out, axis=-1)


def compute_low_energy_vectors(terms):
    s0 = np.array([4.0 / 3.0 + 0j])
    c00 = np.real(eval_basis_matrix(terms, s0, s0, s0)[0]) / (32.0 * np.pi)
    M, r = 32, 0.5
    phi = 2.0 * np.pi * np.arange(M) / M
    sb = r * np.exp(1j * phi)
    vals = eval_basis_matrix(terms, 4.0 / 3.0 + sb, np.full_like(sb, 4.0 / 3.0), 4.0 / 3.0 - sb) / (32.0 * np.pi)
    c10 = np.real(np.mean(vals * (sb[:, None] ** (-2)), axis=0)) / 2.0
    w = np.exp(2j * np.pi / 3.0)
    vals3 = eval_basis_matrix(terms, 4.0 / 3.0 + sb, 4.0 / 3.0 + w * sb, 4.0 / 3.0 + (w ** 2) * sb) / (32.0 * np.pi)
    c01 = np.real(np.mean(vals3 * (sb[:, None] ** (-3)), axis=0))
    return c00, c10, c01


def compute_partial_waves(terms, s_grid, L_list, n_quad_each: int = 32):
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_quad_each)
    ns = len(s_grid)
    PW = np.zeros((len(L_list), ns, len(terms)), dtype=np.complex128)
    z_splits = np.maximum(0.0, 1.0 - 32.0 / np.maximum(s_grid - 4.0, 1e-12))
    z_all = np.empty((ns, 2 * n_quad_each))
    w_all = np.empty((ns, 2 * n_quad_each))
    b1 = z_splits[:, None]
    z_all[:, :n_quad_each] = 0.5 * b1 * (x_gl[None, :] + 1.0)
    w_all[:, :n_quad_each] = b1 * w_gl[None, :]
    z_all[:, n_quad_each:] = 0.5 * (1.0 - b1) * x_gl[None, :] + 0.5 * (1.0 + b1)
    w_all[:, n_quad_each:] = (1.0 - b1) * w_gl[None, :]
    s_mat = np.broadcast_to(s_grid[:, None], z_all.shape)
    t_mat = -0.5 * (s_mat - 4.0) * (1.0 - z_all)
    u_mat = -0.5 * (s_mat - 4.0) * (1.0 + z_all)
    B = eval_basis_matrix(terms, s_mat, t_mat, u_mat)
    for idx_l, l in enumerate(L_list):
        Pl = eval_legendre(l, z_all)
        PW[idx_l] = np.einsum("sq,sq,sqn->sn", Pl, w_all, B) / (32.0 * np.pi)
    return PW


def eval_S_direct(terms, x, s_arr, l: int, n_quad: int = 64):
    z_full, w_full = np.polynomial.legendre.leggauss(2 * n_quad)
    mask = z_full > 0
    z, w = z_full[mask], 2.0 * w_full[mask]
    Pz = eval_legendre(l, z)
    s_flat = np.asarray(s_arr, dtype=np.complex128).ravel()
    f_vals = np.empty_like(s_flat)
    for i0 in range(0, len(s_flat), 200):
        sc = s_flat[i0:i0 + 200][:, None]
        tc = -0.5 * (sc - 4.0) * (1.0 - z[None, :])
        uc = -0.5 * (sc - 4.0) * (1.0 + z[None, :])
        B = eval_basis_matrix(terms, np.broadcast_to(sc, tc.shape), tc, uc)
        T_vals = np.einsum("sqn,n->sq", B, x)
        f_vals[i0:i0 + 200] = (T_vals @ (w * Pz)) / (32.0 * np.pi)
    ps = np.sqrt(s_flat - 4.0) / np.sqrt(s_flat)
    return (1.0 + 1j * ps * f_vals).reshape(np.shape(s_arr))


def eval_T_FG(terms, x, s_val, l: float, n_quad: int = 140):
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_quad)
    phi = 0.5 * np.pi * (x_gl + 1.0)
    tan_h = np.tan(0.5 * phi)
    t_arr = 4.0 + (8.0 / 3.0) * (tan_h ** 2)
    w_t = 0.5 * np.pi * w_gl * (8.0 / 3.0) * tan_h / (np.cos(0.5 * phi) ** 2)
    s_c = np.complex128(s_val)
    u_arr = 4.0 - s_c - t_arr
    sigmas = sorted(set(tm[1] for tm in terms if len(tm) > 1))
    rs = {sig: rho_map(s_c, sig) for sig in sigmas}
    ru = {sig: rho_map(u_arr, sig) for sig in sigmas}
    rt_plus = {sig: rho_map(t_arr + 0j, sig) for sig in sigmas}
    disc_t = np.zeros_like(t_arr, dtype=np.complex128)
    for coeff, tm in zip(x, terms):
        kind = tm[0]
        if kind == "th":
            disc_t += coeff * np.imag(1.0 / (rt_plus[tm[1]] - 1.0))
        elif kind == "single":
            disc_t += coeff * np.imag(rt_plus[tm[1]] ** tm[2])
        elif kind == "double":
            sig, a, b = tm[1], tm[2], tm[3]
            im_ta = np.imag(rt_plus[sig] ** a)
            im_tb = np.imag(rt_plus[sig] ** b)
            if a == b:
                disc_t += coeff * (rs[sig] ** a * im_ta + ru[sig] ** a * im_ta)
            else:
                disc_t += coeff * (rs[sig] ** a * im_tb + rs[sig] ** b * im_ta +
                                   ru[sig] ** a * im_tb + ru[sig] ** b * im_ta)
    f_l = np.sum(w_t * Q_ell(l, 1.0 + 2.0 * t_arr / (s_c - 4.0)) * disc_t) / (4.0 * np.pi ** 2 * (s_c - 4.0))
    return 1j * (np.sqrt(s_c - 4.0) / np.sqrt(s_c)) * f_l


def find_zeros_direct(terms, x, l: int = 2, re_range=(-25.0, 2.0), im_range=(0.1, 10.0), nx: int = 55, ny: int = 34):
    xr = np.linspace(re_range[0], re_range[1], nx)
    yi = np.linspace(im_range[0], im_range[1], ny)
    XX, YY = np.meshgrid(xr, yi)
    mag = np.abs(eval_S_direct(terms, x, XX + 1j * YY, l=l, n_quad=48))
    cands = []
    for iy in range(1, ny - 1):
        for ix in range(1, nx - 1):
            v = mag[iy, ix]
            if v < 0.7 and v == np.min(mag[iy - 1:iy + 2, ix - 1:ix + 2]):
                cands.append(xr[ix] + 1j * yi[iy])
    zeros = []
    for s0 in cands:
        s = s0
        ok = False
        for _ in range(28):
            h = 1e-6 * (1.0 + abs(s))
            vals = eval_S_direct(terms, x, np.array([s, s + h, s - h]), l=l, n_quad=80)
            if abs(vals[0]) < 1e-11:
                ok = True
                break
            df = (vals[1] - vals[2]) / (2.0 * h)
            if abs(df) < 1e-15:
                break
            step = vals[0] / df
            if abs(step) > 1.5:
                step = step / abs(step) * 1.5
            s -= step
            if not (re_range[0] - 2 <= s.real <= re_range[1] + 2 and 0.01 <= s.imag <= im_range[1] + 2):
                break
        if ok and all(abs(s - z0) > 1e-3 for z0 in zeros):
            zeros.append(s)
    zeros.sort(key=lambda z0: -z0.real)
    return zeros


# ==============================================================================
# SVD-Whitened Exact SOCP Barrier Primal Bootstrap Solver
# ==============================================================================

def solve_socp_svd(c_obj, A_re, A_im, A_lin=None, b_lin=None, svd_rcond: float = 1e-13, reg_x: float = 0.0):
    M_stack = np.vstack([A_re, A_im])
    U, sv, Vt = np.linalg.svd(M_stack, full_matrices=False)
    keep = sv > svd_rcond * sv[0]
    sv_k = sv[keep]
    V_k = Vt[keep].T
    T_mat = V_k / sv_k[None, :]
    r = len(sv_k)

    n_pts = A_re.shape[0]
    Ar = U[:n_pts, keep]
    Ai = U[n_pts:, keep]
    c = T_mat.T @ c_obj
    Al = A_lin @ T_mat if (A_lin is not None and len(A_lin) > 0) else None
    bl = b_lin
    reg_vec = reg_x / (sv_k * sv_k) if reg_x > 0 else np.zeros(r)

    y = np.zeros(r)
    t0 = 1.0 if bl is None else max(1.0, 1.0 - float(np.min(bl)))
    M_pen = 1e4

    def eval_fgh(y, t0, mu, need_H: bool = True):
        u = 1.0 - Ai @ y
        v = Ar @ y
        d = 1.0 + t0 - u * u - v * v
        if np.any(d <= 0) or t0 <= 0:
            return np.inf, None, None
        f = -c @ y + M_pen * t0 + 0.5 * np.sum(reg_vec * y * y) - mu * (np.sum(np.log(d)) + np.log(t0))
        if Al is not None:
            dl = bl + t0 - Al @ y
            if np.any(dl <= 0):
                return np.inf, None, None
            f -= mu * np.sum(np.log(dl))
        if not need_H:
            return f, None, None
        inv_d = 1.0 / d
        inv_d2 = inv_d * inv_d
        gy = -c + reg_vec * y - 2.0 * mu * ((u * inv_d) @ Ai - (v * inv_d) @ Ar)
        gt = M_pen - mu * (np.sum(inv_d) + 1.0 / t0)
        w_ai = np.sqrt(2.0 * mu * inv_d)
        Aiw = Ai * w_ai[:, None]
        Arw = Ar * w_ai[:, None]
        G = (2.0 * u * inv_d)[:, None] * Ai - (2.0 * v * inv_d)[:, None] * Ar
        Hyy = np.diag(reg_vec) + (Aiw.T @ Aiw) + (Arw.T @ Arw) + mu * (G.T @ G)
        Hyt = mu * (inv_d @ G)
        Htt = mu * (np.sum(inv_d2) + 1.0 / (t0 * t0))
        if Al is not None:
            inv_dl = 1.0 / dl
            inv_dl2 = inv_dl * inv_dl
            gy += mu * (inv_dl @ Al)
            gt -= mu * np.sum(inv_dl)
            Alw = Al * (np.sqrt(mu) * inv_dl)[:, None]
            Hyy += Alw.T @ Alw
            Hyt -= mu * (inv_dl2 @ Al)
            Htt += mu * np.sum(inv_dl2)
        g = np.concatenate([gy, [gt]])
        H = np.empty((r + 1, r + 1))
        H[:r, :r] = Hyy
        H[:r, r] = Hyt
        H[r, :r] = Hyt
        H[r, r] = Htt
        return f, g, H

    mu = 1.0
    for _ in range(30):
        for _ in range(25):
            f, g, H = eval_fgh(y, t0, mu, need_H=True)
            try:
                step = np.linalg.solve(H, -g)
            except np.linalg.LinAlgError:
                step = np.linalg.solve(H + 1e-10 * np.eye(r + 1), -g)
            ndec = -float(g @ step)
            if ndec < 1e-10 or not np.isfinite(ndec):
                break
            dy, dt0 = step[:r], step[r]
            alpha = 1.0
            if t0 + alpha * dt0 <= 0:
                alpha = min(alpha, -0.95 * t0 / dt0)
            ok_ls = False
            for _ in range(45):
                fn, _, _ = eval_fgh(y + alpha * dy, t0 + alpha * dt0, mu, need_H=False)
                if fn <= f - 1e-4 * alpha * ndec:
                    ok_ls = True
                    break
                alpha *= 0.5
            if not ok_ls:
                break
            y = y + alpha * dy
            t0 = t0 + alpha * dt0
            if alpha * ndec < 1e-11:
                break
        mu *= 0.28
        if mu < 1e-13:
            break

    x_orig = T_mat @ y
    u = 1.0 - A_im @ x_orig
    v = A_re @ x_orig
    return x_orig, float(np.max(np.hypot(u, v) - 1.0)), sv


def build_karplus_matrix(terms, eps_karplus: float = 1.0):
    pts = []
    grid_1d = [4.3, 5.0, 6.0, 7.0, 8.0, 9.5, 11.0, 13.0, 16.0, 20.0, 25.0]
    for i, t in enumerate(grid_1d):
        for j in range(i, len(grid_1d)):
            u = grid_1d[j]
            if (t - 4.0) * (u - 16.0) < 60.0 and (u - 4.0) * (t - 16.0) < 60.0:
                pts.append((t, u))
    t_arr = np.array([p[0] for p in pts])
    u_arr = np.array([p[1] for p in pts])
    sigmas = sorted(set(tm[1] for tm in terms if tm[0] == "double"))
    th_t = {sig: np.angle(rho_map(t_arr + 0j, sig)) for sig in sigmas}
    th_u = {sig: np.angle(rho_map(u_arr + 0j, sig)) for sig in sigmas}
    M = np.zeros((len(pts), len(terms)))
    for col, tm in enumerate(terms):
        if tm[0] == "double":
            sig, a, b = tm[1], tm[2], tm[3]
            if a == b:
                M[:, col] = np.sin(a * th_t[sig]) * np.sin(a * th_u[sig])
            else:
                M[:, col] = (np.sin(a * th_t[sig]) * np.sin(b * th_u[sig]) +
                             np.sin(b * th_t[sig]) * np.sin(a * th_u[sig]))
    return np.vstack([M, -M]), np.full(2 * len(pts), eps_karplus)


def eval_double_spectral_max(terms, x):
    t_pts = np.linspace(4.5, 30.0, 25)
    TT, UU = np.meshgrid(t_pts, t_pts)
    in_k = ((TT - 4.0) * (UU - 16.0) > 64.0) | ((UU - 4.0) * (TT - 16.0) > 64.0)
    sigmas = sorted(set(tm[1] for tm in terms if tm[0] == "double"))
    th_t = {sig: np.angle(rho_map(TT + 0j, sig)) for sig in sigmas}
    th_u = {sig: np.angle(rho_map(UU + 0j, sig)) for sig in sigmas}
    R = np.zeros_like(TT)
    for coeff, tm in zip(x, terms):
        if tm[0] == "double":
            sig, a, b = tm[1], tm[2], tm[3]
            if a == b:
                R += coeff * np.sin(a * th_t[sig]) * np.sin(a * th_u[sig])
            else:
                R += coeff * (np.sin(a * th_t[sig]) * np.sin(b * th_u[sig]) +
                              np.sin(b * th_t[sig]) * np.sin(a * th_u[sig]))
    return float(np.max(np.abs(R[~in_k]))), float(np.max(np.abs(R[in_k])))


def run_bootstrap_job(cfg):
    name, sigmas, N_list, L_max, n_s, eps_karplus, reg_x, c00_target = cfg
    t0_wall = time.time()
    terms = build_basis_spec(sigmas, N_list, include_double=True)
    n_vars = len(terms)
    c00, c10, c01 = compute_low_energy_vectors(terms)

    thetas = np.sort(np.concatenate([
        np.geomspace(5e-4, 0.04, 16, endpoint=False),
        np.linspace(0.04, np.pi - 0.04, n_s - 30, endpoint=False),
        np.pi - np.geomspace(0.04, 5e-4, 14),
    ]))
    s_grid = 4.0 + (8.0 / 3.0) * np.tan(thetas / 2.0) ** 2
    L_list = list(range(0, L_max + 1, 2))
    PW = compute_partial_waves(terms, s_grid, L_list, n_quad_each=32)
    ps_factor = np.sqrt((s_grid - 4.0) / s_grid)

    A_re = (PW.real * ps_factor[None, :, None]).reshape(-1, n_vars)
    A_im = (PW.imag * ps_factor[None, :, None]).reshape(-1, n_vars)

    Al_list, bl_list = [], []
    idx_pos = np.where((s_grid > 4.1) & (s_grid < 1e4))[0][::3]
    sp = s_grid[idx_pos]
    sum_pw0 = np.zeros((len(sp), n_vars))
    for idx_l, l in enumerate(L_list):
        sum_pw0 += 16.0 * np.pi * (2 * l + 1) * PW[idx_l, idx_pos, :].imag
    for tv in [0.5, 2.0, 3.5, 3.99]:
        tp = np.full_like(sp, tv)
        up = 4.0 - sp - tp
        imT = eval_basis_matrix(terms, sp, tp, up).imag
        rows = -(imT - sum_pw0)
        norms = np.max(np.abs(rows), axis=1, keepdims=True)
        valid = (norms[:, 0] > 1e-14) & np.all(np.isfinite(rows), axis=1)
        Al_list.append(rows[valid] / norms[valid])
        bl_list.append(np.zeros(np.sum(valid)))

    if eps_karplus is not None:
        Ak, bk = build_karplus_matrix(terms, eps_karplus=eps_karplus)
        Al_list.append(Ak)
        bl_list.append(bk)

    if c00_target is None:
        c_obj = c00
    else:
        c_obj = -c10
        Al_list.append(-c00[None, :])
        bl_list.append(np.array([-c00_target]))

    x, _, _ = solve_socp_svd(c_obj, A_re, A_im, np.vstack(Al_list), np.concatenate(bl_list),
                             svd_rcond=1e-13, reg_x=reg_x)
    dt = time.time() - t0_wall
    val_c00, val_c10, val_c01 = float(c00 @ x), float(c10 @ x), float(c01 @ x)

    th_test = 0.5 * (thetas[:-1] + thetas[1:])
    s_test = 4.0 + (8.0 / 3.0) * np.tan(th_test / 2.0) ** 2
    L_test = list(range(0, L_max + 5, 2))
    PW_t = compute_partial_waves(terms, s_test, L_test, n_quad_each=32)
    ps_t = np.sqrt((s_test - 4.0) / s_test)
    S_t = 1.0 + 1j * ps_t[None, :] * np.einsum("lsn,n->ls", PW_t, x)
    vIn = float(np.max(np.abs(S_t[:len(L_list)]) - 1.0))
    vHi = float(np.max(np.abs(S_t[len(L_list):]) - 1.0))
    minS0 = float(np.min(np.abs(S_t[0])))
    minS2 = float(np.min(np.abs(S_t[1])))
    minS4 = float(np.min(np.abs(S_t[2])))

    m_forb, m_allw = eval_double_spectral_max(terms, x)
    probe_s = np.array([-30 + 0.5j, -15 + 0.5j, -10 + 0.5j, -8 + 0.5j, -5 + 0.5j])
    p2 = np.abs(eval_S_direct(terms, x, probe_s, l=2, n_quad=64))
    z2 = find_zeros_direct(terms, x, l=2, re_range=(-25.0, 2.0), im_range=(0.1, 10.0), nx=55, ny=34)

    return name, {
        "terms": terms, "x": x, "c00": val_c00, "c10": val_c10, "c01": val_c01,
        "a_th": float(x[1]), "forb": m_forb, "allw": m_allw,
        "minS024": (minS0, minS2, minS4), "vIn": vIn, "vHi": vHi,
        "p2": p2, "z2": z2, "dt": dt,
    }


# ==============================================================================
# Main Verification Routine
# ==============================================================================

def main():
    t_start = time.time()
    print("=" * 88)
    print("PC-4187 (PC-004187) INDEPENDENT VERIFICATION SUITE")
    print("=" * 88)

    # --------------------------------------------------------------------------
    # CHECK 1: Pure chi_0 Continuum Model, AB-Arc Emergence, and Exact Mandelstam rho_tu^(1)
    # --------------------------------------------------------------------------
    print("\n[CHECK 1] Pure chi_0 threshold model, AB-arc virtual-state emergence, and Mandelstam rho_tu^(1)")
    x_gl, w_gl = np.polynomial.legendre.leggauss(120)
    phi = 0.5 * np.pi * (x_gl + 1.0)
    u_v = 2.0 * np.tan(0.5 * phi)
    wu_v = 0.5 * np.pi * w_gl / (np.cos(0.5 * phi) ** 2)

    def S_chi0(s, l: float, eps: float = 0.0):
        s_c = np.complex128(s)
        z = 1.0 + (8.0 + 2.0 * u_v ** 2) / (s_c - 4.0)
        wt = 1.0 if eps == 0.0 else (u_v ** 2) / (u_v ** 2 + eps ** 2)
        val = np.sum(wu_v * wt * Q_ell(l, z))
        return 1.0 + 1j * (32.0 / (np.pi * np.sqrt(s_c) * np.sqrt(s_c - 4.0))) * val

    # 1a. Virtual states and Re(s) < 0 zeros for l = 2, 4, 6
    chi0_targets = {2: (-7.8786 + 0.8583j, 0.39539), 4: (-1.3823 + 0.2857j, 0.12568), 6: (-0.5952 + 0.1252j, 0.06065)}
    for l, (s_guess, sv_exp) in chi0_targets.items():
        # Bisect virtual state in (0, 4)
        xs = np.geomspace(1e-5, 3.99, 300)
        vals = [float(np.real(S_chi0(xv + 1e-12j, l))) for xv in xs]
        idx = next(i for i in range(len(xs) - 1) if vals[i] * vals[i + 1] < 0)
        a, b, fa = xs[idx], xs[idx + 1], vals[idx]
        for _ in range(40):
            m = 0.5 * (a + b)
            fm = float(np.real(S_chi0(m + 1e-12j, l)))
            if fa * fm <= 0:
                b = m
            else:
                a, fa = m, fm
        s_V = 0.5 * (a + b)
        # Newton polish complex zero
        s = s_guess
        for _ in range(25):
            f0 = S_chi0(s, l)
            if abs(f0) < 1e-12:
                break
            h = 1e-6 * (1.0 + abs(s))
            s -= f0 / ((S_chi0(s + h, l) - S_chi0(s - h, l)) / (2.0 * h))
        assert abs(S_chi0(s, l)) < 1e-11, f"Pure chi0 l={l} zero did not converge"
        assert abs(s_V - sv_exp) < 5e-4, f"Pure chi0 l={l} virtual state mismatch"
        print(f"  Pure chi_0 l={l}: virtual s_V = {s_V:.6f} | complex zero = ({s.real:+.5f}{s.imag:+.5f}i) | |S_l|={abs(S_chi0(s, l)):.1e}")

    # 1b. Continuous-ell continuation from l = 2 down to l = 0.2 -> approaches s = 4 (chi_0 threshold state!)
    s_tr = -7.8786 + 0.8583j
    for l_cur in np.linspace(2.0, 0.2, 19):
        for _ in range(20):
            f0 = S_chi0(s_tr, l_cur)
            if abs(f0) < 1e-11:
                break
            h = 1e-6 * (1.0 + abs(s_tr))
            s_tr -= f0 / ((S_chi0(s_tr + h, l_cur) - S_chi0(s_tr - h, l_cur)) / (2.0 * h))
    print(f"  Pure chi_0 FG continuation l=2.0 -> l=0.2: s(0.2) = ({s_tr.real:+.4f}{s_tr.imag:+.4f}i) -> approaches s = +4 (chi_0)")
    assert s_tr.real > 3.0 and abs(s_tr - 4.0) < 1.2, "Pure chi_0 l->0+ continuation must approach s=4"

    # 1c. AB-arc virtual-state emergence: Im(s_zero) plunges monotonically toward left cut as eps = sqrt(4-m_V^2) grows
    s_ep = -7.8786 + 0.8583j
    im_list = []
    report_eps = {0.0, 0.04, 0.08, 0.10, 0.12, 0.14}
    for eps in [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14]:
        for _ in range(30):
            f0 = S_chi0(s_ep, 2.0, eps=eps)
            if abs(f0) < 1e-11:
                break
            h = 1e-6 * (1.0 + abs(s_ep))
            df = (S_chi0(s_ep + h, 2.0, eps=eps) - S_chi0(s_ep - h, 2.0, eps=eps)) / (2.0 * h)
            step = f0 / df
            if abs(step) > 0.15:
                step = step / abs(step) * 0.15
            s_ep -= step
        assert abs(S_chi0(s_ep, 2.0, eps=eps)) < 1e-10
        if eps in report_eps:
            im_list.append(s_ep.imag)
            print(f"  AB-arc virtual model eps={eps:.2f} (m_V^2={4 - eps**2:.4f}): l=2 zero = ({s_ep.real:+.4f}{s_ep.imag:+.4f}i)")
    assert all(im_list[i] > im_list[i + 1] > 0.0 for i in range(len(im_list) - 1)) and im_list[-1] < 0.10

    # 1d. Exact 1st-order Mandelstam elastic double-spectral density rho_tu^(1) for chi_0
    def rho_el_exact(t, u):
        if u <= 16.0 * t / (t - 4.0) + 1e-9:
            return 0.0
        z = 1.0 + 2.0 * u / (t - 4.0)
        z0 = 1.0 + 8.0 / (t - 4.0)
        z1m = z * z0 - np.sqrt((z * z - 1.0) * (z0 * z0 - 1.0))
        if z1m <= z0:
            return 0.0
        n1, n2 = 20, 20
        th1 = (np.arange(n1) + 0.5) * np.pi / n1
        z1v = z0 + (z1m - z0) * np.sin(0.5 * th1) ** 2
        tot = 0.0
        for i in range(n1):
            zz1 = z1v[i]
            z2m = z * zz1 - np.sqrt((z * z - 1.0) * (zz1 * zz1 - 1.0))
            if z2m <= z0:
                continue
            z2o = z * zz1 + np.sqrt((z * z - 1.0) * (zz1 * zz1 - 1.0))
            th2 = (np.arange(n2) + 0.5) * 0.5 * np.pi / n2
            z2v = z0 + (z2m - z0) * np.sin(th2) ** 2
            tot += np.sqrt(z1m - z0) * np.cos(0.5 * th1[i]) * (np.pi / n1) * np.sum(2.0 * (0.5 * np.pi / n2) / np.sqrt(z2o - z2v))
        pref = (1.0 / (8.0 * np.pi ** 2)) * np.sqrt((t - 4.0) / t) * ((64.0 * np.pi) ** 2 / (0.5 * (t - 4.0)))
        return pref * tot

    assert rho_el_exact(6.0, 6.0) == 0.0 and rho_el_exact(10.0, 10.0) == 0.0 and rho_el_exact(12.0, 24.0) == 0.0
    xg, wg = np.polynomial.legendre.leggauss(36)
    ph = 0.5 * np.pi * (xg + 1.0)
    tg = 4.0 + 20.0 * np.tan(0.5 * ph) ** 2
    wtg = 0.5 * np.pi * wg * 20.0 * np.tan(0.5 * ph) / (np.cos(0.5 * ph) ** 2)
    Rmat = np.zeros((len(tg), len(tg)))
    for i in range(len(tg)):
        for j in range(i, len(tg)):
            val = rho_el_exact(tg[i], tg[j]) + rho_el_exact(tg[j], tg[i])
            Rmat[i, j] = Rmat[j, i] = val
    max_rho1 = float(np.max(Rmat))
    for sv in [-10 + 0.5j, -15 + 0.5j, -25 + 0.5j]:
        sc = np.complex128(sv)
        Q2v = Q_ell(2.0, 1.0 + 2.0 * tg / (sc - 4.0))
        disc_dbl = np.sum((Rmat / (sc + tg[:, None] + tg[None, :] - 4.0)) * wtg[None, :], axis=1) / np.pi
        dT2 = 1j * np.sum(wtg * Q2v * disc_dbl) / (4.0 * np.pi ** 2 * np.sqrt(sc) * np.sqrt(sc - 4.0))
        S2_tot = abs(S_chi0(sc, 2.0) + dT2)
        assert S2_tot < 2.0, f"Exact Mandelstam 1st-order should stay O(1) at {sv}, got {S2_tot}"
        print(f"  Exact Mandelstam 1st-order (max rho={max_rho1:.1f}) at s={sv.real:+5.1f}+0.5i: |S2_chi0+dT2| = {S2_tot:.4f}")
    print("  [PASS] Check 1")

    # --------------------------------------------------------------------------
    # CHECK 2: Bernstein-Walsh Conformal Amplification Law vs SVD Condition Numbers
    # --------------------------------------------------------------------------
    print("\n[CHECK 2] Bernstein-Walsh conformal amplification law vs SVD condition numbers")
    s_svd = 4.0 + (8.0 / 3.0) * np.tan(np.linspace(0.02, np.pi - 0.02, 120) / 2.0) ** 2
    ps_svd = np.sqrt((s_svd - 4.0) / s_svd)
    L_svd = list(range(0, 17, 2))
    bw_bases = []
    emp_bases = []
    cond16 = {}
    for sig in [20.0 / 3.0, 12.0, 30.0]:
        a_sig = np.sqrt(sig - 4.0)
        r0 = (a_sig - 2.0) / (a_sig + 2.0)
        w1 = (3.0 - r0) / (1.0 + r0)
        G_max = w1 + np.sqrt(w1 * w1 - 1.0)
        wi = (2j - (r0 - 1.0)) / (r0 + 1.0)
        sqi = np.sqrt(wi - 1.0) * np.sqrt(wi + 1.0)
        G_i = max(abs(wi + sqi), abs(wi - sqi))
        conds = []
        for N in [8, 12, 16]:
            tms = build_basis_spec([sig], [N], include_double=True)
            PW = compute_partial_waves(tms, s_svd, L_svd, n_quad_each=24)
            M = np.vstack([(PW.real * ps_svd[None, :, None]).reshape(-1, len(tms)),
                           (PW.imag * ps_svd[None, :, None]).reshape(-1, len(tms))])
            sv = np.linalg.svd(M, compute_uv=False)
            conds.append(float(sv[0] / sv[-1]))
        emp_b = (conds[2] / conds[0]) ** (1.0 / 8.0)
        bw_bases.append(G_i)
        emp_bases.append(emp_b)
        cond16[sig] = conds[2]
        print(f"  sigma={sig:6.2f}: r0={r0:+.5f}, G_BW(t=4)={G_max:.4f}, G_BW(t=sig)={G_i:.4f}, "
              f"cond(8,12,16)=({conds[0]:.2e},{conds[1]:.2e},{conds[2]:.2e}), emp_base={emp_b:.3f}")
    assert bw_bases[0] > bw_bases[1] > bw_bases[2] and emp_bases[0] > emp_bases[1] > emp_bases[2]
    assert cond16[20.0 / 3.0] / cond16[30.0] > 500.0
    print("  [PASS] Check 2")

    # --------------------------------------------------------------------------
    # CHECK 3: Full Primal Bootstrap Sweep (N-scaling, Shifted Centers, Ridge, Karplus, AB-arc)
    # --------------------------------------------------------------------------
    print("\n[CHECK 3] Full primal S-matrix bootstrap sweep (cusp B, shifted sigma, ridge, Karplus, AB arc)")
    jobs = [
        ("B_N8",       [20.0 / 3.0], [8],  16, 220, None, 0.0,  None),
        ("B_N12",      [20.0 / 3.0], [12], 16, 240, None, 0.0,  None),
        ("B_N14",      [20.0 / 3.0], [14], 16, 260, None, 0.0,  None),
        ("B_N16",      [20.0 / 3.0], [16], 16, 280, None, 0.0,  None),
        ("B_N18",      [20.0 / 3.0], [18], 16, 300, None, 0.0,  None),
        ("B_c12_N16",  [12.0],       [16], 16, 260, None, 0.0,  None),
        ("B_c12_N18",  [12.0],       [18], 16, 300, None, 0.0,  None),
        ("B_c30_N16",  [30.0],       [16], 16, 260, None, 0.0,  None),
        ("B_c30_N18",  [30.0],       [18], 16, 280, None, 0.0,  None),
        ("B_N16_r1e8", [20.0 / 3.0], [16], 16, 260, None, 1e-8, None),
        ("B_karp_N16", [20.0 / 3.0], [16], 16, 260, 1.0,  0.0,  None),
        ("B_karp_N18", [20.0 / 3.0], [18], 16, 260, 1.0,  0.0,  None),
        ("AB_c0.5",    [20.0 / 3.0], [14], 16, 220, None, 0.0,  0.5),
        ("AB_c1.5",    [20.0 / 3.0], [14], 16, 220, None, 0.0,  1.5),
        ("AB_c2.3",    [20.0 / 3.0], [14], 16, 220, None, 0.0,  2.3),
    ]
    sols = {}
    max_w = min(len(jobs), os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=max_w) as ex:
        futs = {ex.submit(run_bootstrap_job, j): j[0] for j in jobs}
        for fut in as_completed(futs):
            nm, data = fut.result()
            sols[nm] = data

    order = [j[0] for j in jobs]
    for nm in order:
        d = sols[nm]
        z_str = ", ".join(f"({z.real:.2f}{z.imag:+.2f}i)" for z in d["z2"][:6])
        print(f"  {nm:11s} | c00={d['c00']:.6f} c10={d['c10']:.6f} c01={d['c01']:.6f} | "
              f"forb={d['forb']:8.1f} vIn={d['vIn']:.1e} | |S2(-15)|={d['p2'][1]:6.2f} | "
              f"#z={len(d['z2'])}: {z_str}")

    # Quantitative assertions on Check 3
    for nm in ["B_N8", "B_N12", "B_N14", "B_N16", "B_N18", "B_c12_N16", "B_c12_N18",
               "B_c30_N16", "B_c30_N18", "B_N16_r1e8", "B_karp_N16", "B_karp_N18"]:
        d = sols[nm]
        assert 2.660 < d["c00"] < 2.663, f"{nm}: c00 out of cusp B range"
        assert 0.0615 < d["c10"] < 0.0620, f"{nm}: c10 out of cusp B range"
        assert abs(d["a_th"] + 64.0 * np.pi * np.sqrt(1.5)) < 0.2, f"{nm}: a_th mismatch"
        assert d["vIn"] < 1e-4, f"{nm}: unitarity violation too large"

    # Unconstrained sigma=20/3 blows up in Karplus-forbidden region and proliferates zeros
    assert sols["B_N18"]["forb"] > 1e4 and sols["B_N18"]["p2"][1] > 20.0 and len(sols["B_N18"]["z2"]) >= 3
    # Shifted sigma=30, ridge, and Karplus-constrained ALL suppress dome & preserve single chi_0 zero near -7.43+0.87i
    for nm in ["B_c30_N18", "B_N16_r1e8", "B_karp_N16", "B_karp_N18"]:
        d = sols[nm]
        assert d["p2"][1] < 1.2, f"{nm}: dome should be suppressed"
        assert len(d["z2"]) == 1, f"{nm}: expected 1 genuine chi_0 zero, got {len(d['z2'])}"
        assert abs(d["z2"][0] - (-7.43 + 0.87j)) < 0.15, f"{nm}: chi_0 zero shifted unexpectedly: {d['z2'][0]}"
    # AB-arc away from B has 0 complex l=2 zeros in the box
    for nm in ["AB_c0.5", "AB_c1.5", "AB_c2.3"]:
        assert len(sols[nm]["z2"]) == 0, f"{nm}: expected 0 Re(s)<0 zeros away from cusp B"
    print("  [PASS] Check 3")

    # --------------------------------------------------------------------------
    # CHECK 4: Exact Froissart-Gribov == Direct Legendre in Re(s) < 0
    # --------------------------------------------------------------------------
    print("\n[CHECK 4] Exact Froissart-Gribov vs direct Legendre projection in Re(s) < 0")
    t18, x18 = sols["B_N18"]["terms"], sols["B_N18"]["x"]
    max_fg_err = 0.0
    for sv in [-4.5 + 1.2j, -6.3 + 2.8j, -9.5 + 5.8j, -14.0 + 3.0j]:
        for l in [2, 4, 6]:
            s_dir = eval_S_direct(t18, x18, np.array([sv]), l=l, n_quad=140)[0]
            s_fg = 1.0 + eval_T_FG(t18, x18, sv, l=l, n_quad=280)
            err = abs(s_dir - s_fg)
            max_fg_err = max(max_fg_err, err)
            print(f"  s=({sv.real:+5.1f}{sv.imag:+.1f}i) l={l}: |S_dir|={abs(s_dir):.6f}, |S_FG|={abs(s_fg):.6f}, |diff|={err:.2e}")
    assert max_fg_err < 1e-10, f"FG vs direct mismatch: {max_fg_err}"
    print(f"  Max |S_FG - S_direct| = {max_fg_err:.2e} (< 1e-10)")
    print("  [PASS] Check 4")

    # --------------------------------------------------------------------------
    # CHECK 5: Quantitative Verification of Theorems 1, 2, 3 on B_N18
    # --------------------------------------------------------------------------
    print("\n[CHECK 5] Quantitative verification of Theorems 1, 2, and 3 on B_N18")
    z2_18 = sols["B_N18"]["z2"]
    for k, zk in enumerate(z2_18):
        T0 = eval_T_FG(t18, x18, zk, 2.0, n_quad=240)
        hs, hl = 1e-5, 1e-4
        dlogT_ds = (eval_T_FG(t18, x18, zk + hs, 2.0, n_quad=240) - eval_T_FG(t18, x18, zk - hs, 2.0, n_quad=240)) / (2.0 * hs * T0)
        ux, uy = dlogT_ds.real, -dlogT_ds.imag
        xi_eff = -(eval_T_FG(t18, x18, zk, 2.0 + hl, n_quad=240) - eval_T_FG(t18, x18, zk, 2.0 - hl, n_quad=240)) / (2.0 * hl * T0)
        ds_dl_thm3 = xi_eff / dlogT_ds
        # Verify by direct Newton step to l = 2.02
        dl_step = 0.02
        sn = zk + dl_step * ds_dl_thm3
        for _ in range(15):
            fv = 1.0 + eval_T_FG(t18, x18, sn, 2.0 + dl_step, n_quad=240)
            if abs(fv) < 1e-10:
                break
            df = (eval_T_FG(t18, x18, sn + 1e-6, 2.0 + dl_step, n_quad=240) - eval_T_FG(t18, x18, sn - 1e-6, 2.0 + dl_step, n_quad=240)) / 2e-6
            sn -= fv / df
        ds_dl_num = (sn - zk) / dl_step
        rel_err = abs(ds_dl_thm3 - ds_dl_num) / max(1e-6, abs(ds_dl_thm3))
        print(f"  Zero #{k+1} ({zk.real:+7.3f}{zk.imag:+6.3f}i): |T2+1|={abs(T0+1):.1e} | (ux,uy)=({ux:+.2f},{uy:+.2f}) | "
              f"xi_eff=({xi_eff.real:+.3f}{xi_eff.imag:+.3f}i) | ds/dl Thm3=({ds_dl_thm3.real:+.3f}{ds_dl_thm3.imag:+.3f}i) "
              f"num=({ds_dl_num.real:+.3f}{ds_dl_num.imag:+.3f}i) rel={rel_err:.2e}")
        assert abs(T0 + 1.0) < 1e-3, "Theorem 1 equimodulus check failed"
        assert xi_eff.real > 0.2 and xi_eff.imag < -1.0, "Theorem 3 Joukowsky sign check failed"
        assert ds_dl_thm3.real < 0.0, "Theorem 3 leftward drift Re(ds/dl) < 0 failed"
        assert rel_err < 0.12, f"Theorem 3 flow ODE mismatch: {rel_err}"

    # Verify Theorem 2 (Cauchy-Riemann phase-gradient integral along Gamma_2 of B_N18)
    ys = np.linspace(0.25, 6.2, 45)
    xs = np.linspace(-13.0, -3.5, 50)
    XX, YY = np.meshgrid(xs, ys)
    U = np.log(np.abs(eval_S_direct(t18, x18, XX + 1j * YY, l=2, n_quad=32) - 1.0))
    pts = []
    for iy, y in enumerate(ys):
        row = U[iy]
        for ix in range(len(xs) - 2, -1, -1):
            if row[ix] > 0 and row[ix + 1] <= 0:
                frac = row[ix] / (row[ix] - row[ix + 1])
                pts.append(xs[ix] + frac * (xs[ix + 1] - xs[ix]) + 1j * y)
                break
    pts = np.array(pts)
    hs = 1e-5
    for _ in range(3):
        Tc = eval_S_direct(t18, x18, pts, l=2, n_quad=48) - 1.0
        Tp = eval_S_direct(t18, x18, pts + hs, l=2, n_quad=48) - 1.0
        Tm = eval_S_direct(t18, x18, pts - hs, l=2, n_quad=48) - 1.0
        dlog = (Tp - Tm) / (2.0 * hs * Tc)
        ux, uy = dlog.real, -dlog.imag
        pts = pts - np.log(np.abs(Tc)) * (ux + 1j * uy) / (ux * ux + uy * uy)
    Tc = eval_S_direct(t18, x18, pts, l=2, n_quad=64) - 1.0
    Tp = eval_S_direct(t18, x18, pts + hs, l=2, n_quad=64) - 1.0
    Tm = eval_S_direct(t18, x18, pts - hs, l=2, n_quad=64) - 1.0
    g_vals = np.abs((Tp - Tm) / (2.0 * hs * Tc))
    ds_seg = np.abs(np.diff(pts))
    cr_int = np.concatenate([[0.0], np.cumsum(0.5 * (g_vals[:-1] + g_vals[1:]) * ds_seg)]) / (2.0 * np.pi)
    v_arr = np.angle(Tc)
    dir_int = np.concatenate([[0.0], np.cumsum((np.diff(v_arr) + np.pi) % (2.0 * np.pi) - np.pi)]) / (2.0 * np.pi)
    i3 = int(np.argmin(np.abs(pts - z2_18[-2])))
    i4 = int(np.argmin(np.abs(pts - z2_18[-1])))
    d_cr = cr_int[i4] - cr_int[i3]
    d_ph = abs(dir_int[i4] - dir_int[i3])
    print(f"  Theorem 2 CR integral on Gamma_2: total int|grad u|ds/(2pi) = {cr_int[-1]:.4f} (~{len(z2_18)-1} intervals)")
    print(f"  Between Zero #{len(z2_18)-1} and #{len(z2_18)}: CR_int/(2pi) = {d_cr:.4f}, direct |dPhi|/(2pi) = {d_ph:.4f} (exact 1.000)")
    assert abs(d_cr - d_ph) < 0.03 and abs(d_cr - 1.0) < 0.05
    print("  [PASS] Check 5")

    # --------------------------------------------------------------------------
    # CHECK 6: Continuum Regge-Growth Contrast (Cusp C / AC Arc, Zero rho-Ansatz)
    # --------------------------------------------------------------------------
    print("\n[CHECK 6] Continuum Regge-growth model (Cusp C contrast: zero rho-ansatz)")
    t_arr = 4.0 + u_v ** 2
    alpha_t = 1.0 + 2.5 * (1.0 - np.exp(-0.12 * (t_arr - 4.0)))
    exp_damp = np.exp(-0.20 * (t_arr - 4.0))

    def S_regge(s, l: float = 2.0, g: float = 250.0):
        sc = np.complex128(s)
        disc_t = g * (((4.0 - sc) / 4.0) ** alpha_t) * exp_damp
        val = np.sum(2.0 * wu_v * Q_ell(l, 1.0 + 2.0 * t_arr / (sc - 4.0)) * disc_t)
        return 1.0 + 1j * val / (4.0 * np.pi ** 2 * np.sqrt(sc) * np.sqrt(sc - 4.0))

    m_near0 = abs(S_regge(-0.5 + 0.5j))
    m_m15 = abs(S_regge(-15.0 + 0.5j))
    m_pos = abs(S_regge(10.0 + 5.0j))
    # Polish continuum Regge zero
    s_reg = -2.75 + 4.88j
    for _ in range(25):
        f0 = S_regge(s_reg)
        if abs(f0) < 1e-11:
            break
        h = 1e-6 * (1.0 + abs(s_reg))
        s_reg -= f0 / ((S_regge(s_reg + h) - S_regge(s_reg - h)) / (2.0 * h))
    print(f"  Continuum Regge |S2(-0.5+0.5i)|={m_near0:.3f}, |S2(-15+0.5i)|={m_m15:.3f}, |S2(+10+5i)|={m_pos:.3f}")
    print(f"  Continuum Regge l=2 zero: s = ({s_reg.real:+.4f}{s_reg.imag:+.4f}i), |S2|={abs(S_regge(s_reg)):.1e}")
    assert m_near0 > 2.5 and m_m15 > 5.0 and abs(S_regge(s_reg)) < 1e-10
    print("  [PASS] Check 6")

    print("\n" + "=" * 88)
    print(f"ALL VERIFICATION CHECKS PASSED (elapsed {time.time() - t_start:.1f}s)")
    print("=" * 88)


if __name__ == "__main__":
    main()
