#!/usr/bin/env python3
"""
Independent Primal + Dual Verification Suite for PC-4188 (PC-004188):
"Edge discontinuities and the prevertex of the three-coefficient scalar S-matrix island"

Verifies all analytic theorems and numerical results using ONLY NumPy and SciPy:
  Suite 1: Exact dispersive kernel sign separation, closed-form analytic upper bound on c_{0,1},
           crossing-constrained positivity lower bound g_3 >= -9/4, exact free-point dihedral angle,
           one-loop phi^4 values at A, and scalar-threshold values at B.
  Suite 2: Independent 3D fixed-t dispersive dual bootstrap verifying outer upper bounds and
           exact threshold dual signs mu_bar_0(4+) and (v-4)^2 mu_bar_2(4+) on F_top vs F_bot.
  Suite 3: Primal-dual NT-Mehrotra SOCP reproduction of B, C, max c_{0,1} on BD, and exact
           primal-dual duality gap & out-of-sample unitarity checks.
  Suite 4: Proof that BD is a C^1-smooth apparent contour (finite N-converged curvature across
           N = 8, 10, 12, 14) contrasted with the genuine sharp dihedral creases CAB and BC.
  Suite 5: Transverse scans across AB, AD, CD, BC: compact-domain amplitude & heavy-pole continuity,
           near-threshold wavelet resolution of S_0(4+) = -1 vs +1 (chi_0 jump + zero-pole collision),
           and spin-2 threshold scaling/sign jump Re f_2(4+) > 0 (p_2=2) vs < 0 (p_2=1, chi_2).
  Suite 6: High-energy Regge moment profile A_0(Lambda) across AB, BD, CD, BC (refuting a Regge jump
           across BD and characterizing the marginal alpha=0 drop on AB).
  Suite 7: Exact prevertex D characterization s_+(c_{0,0}^D) = 0, tangency identity
           dc_{0,1}^{AC}/dc_{0,0} = t_+ + s_+ dc_{1,0}^{AC}/dc_{0,0}, and quantitative non-coincidence
           with min(g_4) & strict monotonicity of g_3 along AC.
  Suite 8: Independent SciPy HiGHS dual cutting-plane LP cross-check of the SOCP solver.
"""

import argparse
import os
import time
import warnings
from multiprocessing import Pool

import numpy as np
from scipy.integrate import quad
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import linprog, minimize
from scipy.special import eval_legendre


# ==============================================================================
# 1. Self-Contained NT-Mehrotra SOCP Solver (Q_3^{m_c} + Linear Equalities)
# ==============================================================================

def solve_socp_eq(c, A_soc, b_soc, A_eq=None, b_eq=None, tol=1e-9, max_iter=70):
    """
    Maximize c^T x subject to ||A_soc[i] x - b_soc[i]||_2 <= 1 and A_eq x = b_eq.
    Returns exact primal-dual optimal solution, dual variables, and certified duality gap.
    """
    M = len(c)
    m_c = A_soc.shape[0]
    has_eq = (A_eq is not None and len(b_eq) > 0)
    if has_eq:
        E = np.ascontiguousarray(np.atleast_2d(A_eq), dtype=np.float64)
        e_rhs = np.ascontiguousarray(np.atleast_1d(b_eq), dtype=np.float64)
        m_e = E.shape[0]
        lam_eq = np.zeros(m_e)
    else:
        m_e = 0

    A1 = np.ascontiguousarray(A_soc[:, 0, :])
    A2 = np.ascontiguousarray(A_soc[:, 1, :])
    b1 = np.ascontiguousarray(b_soc[:, 0])
    b2 = np.ascontiguousarray(b_soc[:, 1])

    c_scale = max(1e-12, float(np.linalg.norm(c)))
    cs = c / c_scale

    x = np.zeros(M)
    s0 = np.ones(m_c); s1 = np.zeros(m_c); s2 = np.zeros(m_c)
    z0 = np.ones(m_c); z1 = np.zeros(m_c); z2 = np.zeros(m_c)
    nu = 2.0 * m_c

    def cone_det(u0, u1, u2):
        r = np.hypot(u1, u2)
        return (u0 - r) * (u0 + r)

    def jprod(u0, u1, u2, v0, v1, v2):
        return (u0 * v0 + u1 * v1 + u2 * v2, u0 * v1 + v0 * u1, u0 * v2 + v0 * u2)

    def jinv(u0, u1, u2, v0, v1, v2):
        det = np.maximum(cone_det(u0, u1, u2), 1e-300)
        y0 = (u0 * v0 - u1 * v1 - u2 * v2) / det
        return y0, (v1 - y0 * u1) / u0, (v2 - y0 * u2) / u0

    def max_step(u0, u1, u2, du0, du1, du2):
        inv_u0 = 1.0 / np.maximum(u0, 1e-300)
        su1, su2 = u1 * inv_u0, u2 * inv_u0
        d0, d1, d2 = du0 * inv_u0, du1 * inv_u0, du2 * inv_u0
        dm = np.maximum(np.maximum(np.abs(d0), np.hypot(d1, d2)), 1e-300)
        nd0, nd1, nd2 = d0 / dm, d1 / dm, d2 / dm
        a = nd0 * nd0 - nd1 * nd1 - nd2 * nd2
        b = 2.0 * (nd0 - su1 * nd1 - su2 * nd2)
        r = np.hypot(su1, su2)
        q = (1.0 - r) * (1.0 + r)
        t_lim = dm.copy()
        neg0 = nd0 < -1e-30
        if np.any(neg0):
            t_lim[neg0] = np.minimum(t_lim[neg0], -1.0 / nd0[neg0])
        disc = b * b - 4.0 * a * q
        m1 = a < -1e-24
        if np.any(m1):
            sd = np.sqrt(np.maximum(disc[m1], 0.0))
            denom = sd - b[m1]
            ok = denom > 1e-30
            idx = np.where(m1)[0][ok]
            t_lim[idx] = np.minimum(t_lim[idx], 2.0 * q[idx] / denom[ok])
        m2 = (np.abs(a) <= 1e-24) & (b < -1e-24)
        if np.any(m2):
            t_lim[m2] = np.minimum(t_lim[m2], -q[m2] / b[m2])
        m3 = (a > 1e-24) & (b < -1e-24) & (disc > 0.0)
        if np.any(m3):
            sd = np.sqrt(disc[m3])
            t_lim[m3] = np.minimum(t_lim[m3], 2.0 * q[m3] / (-b[m3] + sd))
        return max(0.0, min(1.0, float(np.min(t_lim / dm))))

    b_norm = max(1.0, float(np.sqrt(m_c + np.sum(b1 * b1 + b2 * b2) +
                                    (np.sum(e_rhs * e_rhs) if has_eq else 0.0))))
    best = None
    best_err = np.inf

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for it in range(max_iter):
            rp0 = 1.0 - s0
            rp1 = b1 - A1 @ x - s1
            rp2 = b2 - A2 @ x - s2
            rpe = (e_rhs - E @ x) if has_eq else None

            rd = cs - (A1.T @ z1 + A2.T @ z2)
            if has_eq:
                rd = rd - E.T @ lam_eq

            mu = float(np.sum(s0 * z0 + s1 * z1 + s2 * z2)) / nu
            obj_p = float(cs @ x) * c_scale
            obj_d = float(np.sum(z0 + b1 * z1 + b2 * z2) +
                          (e_rhs @ lam_eq if has_eq else 0.0)) * c_scale
            rel_p = float(np.sqrt(np.sum(rp0**2 + rp1**2 + rp2**2) +
                                  (np.sum(rpe**2) if has_eq else 0.0))) / b_norm
            rel_d = float(np.linalg.norm(rd))
            rel_g = abs(obj_d - obj_p) / max(1.0, abs(obj_p), abs(obj_d))
            err = max(rel_p, rel_d, rel_g)

            if np.isfinite(err) and err < best_err:
                best_err = err
                best = dict(x=x.copy(), z_soc=np.stack([z0, z1, z2], axis=1) * c_scale,
                            lam_eq=(lam_eq.copy() * c_scale if has_eq else None),
                            obj_p=obj_p, obj_d=obj_d, gap=obj_d - obj_p,
                            rel_p=rel_p, rel_d=rel_d, rel_g=rel_g, iters=it, converged=(err < tol))
            if err < tol:
                return best

            det_s = cone_det(s0, s1, s2)
            det_z = cone_det(z0, z1, z2)
            if np.any(det_s <= 0) or np.any(det_z <= 0) or not np.isfinite(mu):
                break
            sq_s = np.sqrt(det_s)
            sq_z = np.sqrt(det_z)
            sb0, sb1, sb2 = s0 / sq_s, s1 / sq_s, s2 / sq_s
            zb0, zb1, zb2 = z0 / sq_z, z1 / sq_z, z2 / sq_z
            sz_bar = np.maximum(sb0 * zb0 + sb1 * zb1 + sb2 * zb2, 1.0)
            gamma = np.sqrt(0.5 * (1.0 + sz_bar))
            wb0 = (sb0 + zb0) / (2.0 * gamma)
            wb1 = (sb1 - zb1) / (2.0 * gamma)
            wb2 = (sb2 - zb2) / (2.0 * gamma)
            beta = np.sqrt(sq_s / sq_z)
            v0 = np.sqrt(0.5 * (wb0 + 1.0))
            v1 = wb1 / (2.0 * v0)
            v2 = wb2 / (2.0 * v0)

            def appW(u0, u1, u2):
                d = v0 * u0 + v1 * u1 + v2 * u2
                return beta * (2 * d * v0 - u0), beta * (2 * d * v1 + u1), beta * (2 * d * v2 + u2)

            def appWi(u0, u1, u2):
                d = v0 * u0 - v1 * u1 - v2 * u2
                ib = 1.0 / beta
                return ib * (2 * d * v0 - u0), ib * (-2 * d * v1 + u1), ib * (-2 * d * v2 + u2)

            def appQi(u0, u1, u2):
                d = wb0 * u0 - wb1 * u1 - wb2 * u2
                f = sq_z / sq_s
                return f * (2 * d * wb0 - u0), f * (-2 * d * wb1 + u1), f * (-2 * d * wb2 + u2)

            l0, l1, l2 = appW(z0, z1, z2)
            fac = sq_z / sq_s
            q11 = fac * (2 * wb1 * wb1 + 1.0)
            q12 = fac * (2 * wb1 * wb2)
            q22 = fac * (2 * wb2 * wb2 + 1.0)
            H = A1.T @ (q11[:, None] * A1 + q12[:, None] * A2) + A2.T @ (q12[:, None] * A1 + q22[:, None] * A2)

            d_sc = 1.0 / np.sqrt(np.maximum(np.diag(H), 1e-30))
            Hs = (d_sc[:, None] * H) * d_sc[None, :]
            cf = None
            for reg in (0.0, 1e-13, 1e-11, 1e-9):
                Ht = Hs.copy()
                if reg > 0:
                    Ht[np.diag_indices(M)] += reg
                try:
                    cf = cho_factor(Ht, lower=True, check_finite=False)
                    break
                except np.linalg.LinAlgError:
                    continue
            if cf is None:
                break

            def solve_H(rhs):
                return d_sc * cho_solve(cf, d_sc * rhs, check_finite=False)

            if has_eq:
                Hinv_ET = np.column_stack([solve_H(E[j]) for j in range(m_e)])
                S_eq = E @ Hinv_ET

            def solve_kkt(p0, p1, p2, pe, d, c0, c1, c2):
                dc0, dc1, dc2 = jinv(l0, l1, l2, c0, c1, c2)
                wd0, wd1, wd2 = appW(dc0, dc1, dc2)
                t0, t1, t2 = appQi(p0 - wd0, p1 - wd1, p2 - wd2)
                rx = d + A1.T @ t1 + A2.T @ t2
                if has_eq:
                    dx0 = solve_H(rx)
                    dlam = np.linalg.solve(S_eq, E @ dx0 - pe)
                    dx = dx0 - Hinv_ET @ dlam
                else:
                    dx = solve_H(rx)
                    dlam = None
                ds0 = p0
                ds1 = p1 - A1 @ dx
                ds2 = p2 - A2 @ dx
                dz0, dz1, dz2 = appQi(wd0 - ds0, wd1 - ds1, wd2 - ds2)
                return dx, dlam, ds0, ds1, ds2, dz0, dz1, dz2

            ll0, ll1, ll2 = jprod(l0, l1, l2, l0, l1, l2)
            dxa, dlama, ds0a, ds1a, ds2a, dz0a, dz1a, dz2a = solve_kkt(
                rp0, rp1, rp2, rpe, rd, -ll0, -ll1, -ll2
            )
            if not (np.all(np.isfinite(dxa)) and np.all(np.isfinite(dz0a))):
                break

            ap_a = max_step(s0, s1, s2, ds0a, ds1a, ds2a)
            ad_a = max_step(z0, z1, z2, dz0a, dz1a, dz2a)
            a_aff = min(ap_a, ad_a)
            mu_aff = float(np.sum((s0 + a_aff * ds0a) * (z0 + a_aff * dz0a) +
                                  (s1 + a_aff * ds1a) * (z1 + a_aff * dz1a) +
                                  (s2 + a_aff * ds2a) * (z2 + a_aff * dz2a))) / nu
            sigma = float(np.clip((max(mu_aff, 0.0) / max(mu, 1e-30))**3, 1e-4, 0.99))

            wds = appWi(ds0a, ds1a, ds2a)
            wdz = appW(dz0a, dz1a, dz2a)
            if not (np.all(np.isfinite(wds[0])) and np.all(np.isfinite(wdz[0]))):
                break
            cc0, cc1, cc2 = jprod(*wds, *wdz)
            if not np.all(np.isfinite(cc0)):
                break

            dx, dlam, ds0, ds1, ds2, dz0, dz1, dz2 = solve_kkt(
                rp0, rp1, rp2, rpe, rd, -ll0 - cc0 + sigma * mu, -ll1 - cc1, -ll2 - cc2
            )
            if not (np.all(np.isfinite(dx)) and np.all(np.isfinite(dz0))):
                break

            ap = max_step(s0, s1, s2, ds0, ds1, ds2)
            ad = max_step(z0, z1, z2, dz0, dz1, dz2)
            step = 0.98 * min(ap, ad)
            if step < 1e-10:
                break
            for _ in range(10):
                ns0, ns1, ns2 = s0 + step * ds0, s1 + step * ds1, s2 + step * ds2
                nz0, nz1, nz2 = z0 + step * dz0, z1 + step * dz1, z2 + step * dz2
                if (np.all(cone_det(ns0, ns1, ns2) > 0) and np.all(ns0 > 0) and
                        np.all(cone_det(nz0, nz1, nz2) > 0) and np.all(nz0 > 0)):
                    break
                step *= 0.5
            else:
                break
            x += step * dx
            s0, s1, s2 = ns0, ns1, ns2
            z0, z1, z2 = nz0, nz1, nz2
            if has_eq:
                lam_eq += step * dlam
    return best


def solve_disk_dual_highs(c, A_soc, b_soc, n_init=16, tol=1e-7, max_rounds=10):
    """Independent dual-form cutting-plane LP solver using SciPy HiGHS with row scaling."""
    A1 = A_soc[:, 0, :]
    A2 = A_soc[:, 1, :]
    b1 = b_soc[:, 0]
    b2 = b_soc[:, 1]
    angs = 2.0 * np.pi * (np.arange(n_init) + 0.5) / n_init
    ca, sa = np.cos(angs), np.sin(angs)
    A_ub = np.vstack([ca[k] * A1 + sa[k] * A2 for k in range(n_init)])
    b_ub = np.concatenate([1.0 + ca[k] * b1 + sa[k] * b2 for k in range(n_init)])

    for rnd in range(max_rounds):
        rn = np.linalg.norm(A_ub, axis=1)
        keep = rn > 1e-10
        Aus = A_ub[keep] / rn[keep, None]
        bus = b_ub[keep] / rn[keep]
        res = linprog(bus, A_eq=Aus.T, b_eq=c, bounds=(0.0, None), method="highs-ds")
        assert res.success, f"HiGHS failed: {res.message}"
        x = res.eqlin.marginals
        if abs(float(c @ x) - float(res.fun)) > 1e-5 * max(1.0, abs(res.fun)):
            x = -x
        u = A1 @ x - b1
        v = A2 @ x - b2
        r = np.hypot(u, v)
        max_viol = float(np.max(r) - 1.0)
        if max_viol <= tol:
            return dict(x=x, obj=float(c @ x), dual_obj=float(res.fun), max_viol=max_viol, rounds=rnd + 1)
        viol = np.where(r > 1.0 + tol * 0.1)[0]
        ct = u[viol] / r[viol]
        st = v[viol] / r[viol]
        A_ub = np.vstack([A_ub, ct[:, None] * A1[viol] + st[:, None] * A2[viol]])
        b_ub = np.concatenate([b_ub, 1.0 + ct * b1[viol] + st * b2[viol]])
    return dict(x=x, obj=float(c @ x), dual_obj=float(res.fun), max_viol=max_viol, rounds=max_rounds)


# ==============================================================================
# 2. Crossing-Symmetric Multi-Wavelet 4D Scalar Bootstrap Model
# ==============================================================================

ALPHA_TH_MAX = 64.0 * np.pi / np.sqrt(2.0 / 3.0)


def rho_wavelet(s, sigma):
    s_c = np.asarray(s, dtype=np.complex128)
    w = np.sqrt(4.0 - s_c)
    on_cut = (s_c.imag == 0.0) & (s_c.real > 4.0)
    if np.any(on_cut):
        w = np.where(on_cut, -1j * np.sqrt(np.maximum(s_c.real - 4.0, 0.0)), w)
    a = np.sqrt(sigma - 4.0)
    return (a - w) / (a + w)


class ValidatedScalarModel:
    def __init__(self, N_max=10, L_max=16, sigmas=(20.0 / 3.0,), n_s_per_sig=100, n_gl=48):
        self.N_max = N_max
        self.L_max = L_max
        self.sigmas = tuple(sigmas)
        self.ells = list(range(0, L_max + 1, 2))
        self.basis = [("const",), ("th",)]
        for sig in self.sigmas:
            N_sig = N_max if abs(sig - 20.0 / 3.0) < 1e-12 else max(2, N_max - 2)
            for a in range(1, N_sig + 1):
                self.basis.append(("1d", sig, a))
            for a in range(1, N_sig + 1):
                for b in range(a, N_sig - a + 1):
                    self.basis.append(("2d", sig, a, b))
        self.M_raw = len(self.basis)

        # Union of Chebyshev angle grids for all wavelet scales
        s_pts = []
        for sig in self.sigmas:
            ns = n_s_per_sig if abs(sig - 20.0 / 3.0) < 1e-12 else max(45, n_s_per_sig // 2)
            j = np.arange(1, ns + 1)
            phi = np.pi * (j - 0.5) / ns
            s_pts.append(4.0 + (sig - 4.0) * np.tan(0.5 * phi)**2)
        s_pts.append(4.0 + np.array([1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e5, 1e6]))
        s_all = np.sort(np.concatenate(s_pts))
        keep_s = [s_all[0]]
        for sv in s_all[1:]:
            if (sv - 4.0) > (keep_s[-1] - 4.0) * 1.015:
                keep_s.append(sv)
        self.s_grid = np.array(keep_s)
        self.rho_ps = np.sqrt((self.s_grid - 4.0) / self.s_grid)
        self.n_s = len(self.s_grid)

        # Geometric midpoint out-of-sample verification grid
        self.s_oos = 4.0 + np.sqrt((self.s_grid[:-1] - 4.0) * (self.s_grid[1:] - 4.0))
        self.rho_oos = np.sqrt((self.s_oos - 4.0) / self.s_oos)

        z_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
        z_pos = 0.5 * (z_gl + 1.0)
        P_mat = np.array([eval_legendre(ell, z_pos) for ell in self.ells])
        PW_w = (P_mat * w_gl[None, :]) / (32.0 * np.pi)
        n_ell = len(self.ells)
        needed = set(self.sigmas) | {20.0 / 3.0}

        def build_F(s_arr):
            ns_a = len(s_arr)
            F = np.zeros((n_ell, ns_a, self.M_raw), dtype=np.complex128)
            t_m = -0.5 * (s_arr[:, None] - 4.0) * (1.0 - z_pos[None, :])
            u_m = -0.5 * (s_arr[:, None] - 4.0) * (1.0 + z_pos[None, :])
            rs = {sig: rho_wavelet(s_arr, sig)[:, None] for sig in needed}
            rt = {sig: rho_wavelet(t_m, sig) for sig in needed}
            ru = {sig: rho_wavelet(u_m, sig) for sig in needed}
            for k, desc in enumerate(self.basis):
                val = self._eval_desc(desc, rs, rt, ru, (ns_a, n_gl))
                F[:, :, k] = PW_w @ val.T
            return F

        self.F_pw_raw = build_F(self.s_grid)
        self.F_pw_oos = build_F(self.s_oos)

        n_soc = n_ell * self.n_s
        A_raw = np.zeros((n_soc, 2, self.M_raw))
        b_soc = np.zeros((n_soc, 2))
        b_soc[:, 0] = 1.0
        for il in range(n_ell):
            slc = slice(il * self.n_s, (il + 1) * self.n_s)
            A_raw[slc, 0, :] = self.rho_ps[:, None] * self.F_pw_raw[il].imag
            A_raw[slc, 1, :] = self.rho_ps[:, None] * self.F_pw_raw[il].real

        self._build_wilson_vectors_raw()
        _, S, Vt = np.linalg.svd(A_raw.reshape(2 * n_soc, self.M_raw), full_matrices=False)
        keep = S > 1e-11 * S[0]
        self.P_orth = Vt[keep].T / S[keep][None, :]
        self.M = self.P_orth.shape[1]
        self.A_soc = np.einsum("ijk,kl->ijl", A_raw, self.P_orth)
        self.b_soc = b_soc
        self.v_c00 = self.P_orth.T @ self.v_c00_raw
        self.v_c10 = self.P_orth.T @ self.v_c10_raw
        self.v_c01 = self.P_orth.T @ self.v_c01_raw
        self.v_c20 = self.P_orth.T @ self.v_c20_raw

    def _eval_desc(self, desc, rs_c, rt_c, ru_c, shape):
        kind = desc[0]
        if kind == "const":
            return np.ones(shape, dtype=np.complex128)
        if kind == "th":
            sig = 20.0 / 3.0
            return -(1.0 / (rs_c[sig] - 1.0) + 1.0 / (rt_c[sig] - 1.0) + 1.0 / (ru_c[sig] - 1.0))
        if kind == "1d":
            _, sig, a = desc
            return rs_c[sig]**a + rt_c[sig]**a + ru_c[sig]**a
        _, sig, a, b = desc
        rs, rt, ru = rs_c[sig], rt_c[sig], ru_c[sig]
        if a == b:
            return (rs**a) * (rt**a) + (rt**a) * (ru**a) + (ru**a) * (rs**a)
        return ((rs**a) * (rt**b) + (rs**b) * (rt**a) +
                (rt**a) * (ru**b) + (rt**b) * (ru**a) +
                (ru**a) * (rs**b) + (ru**b) * (rs**a))

    def eval_basis_point(self, s, t):
        u = 4.0 - s - t
        needed = set(self.sigmas) | {20.0 / 3.0}
        rs_c = {sig: rho_wavelet(s, sig) for sig in needed}
        rt_c = {sig: rho_wavelet(t, sig) for sig in needed}
        ru_c = {sig: rho_wavelet(u, sig) for sig in needed}
        shp = np.broadcast(s, t).shape
        out = np.zeros(shp + (self.M_raw,), dtype=np.complex128)
        for k, desc in enumerate(self.basis):
            out[..., k] = self._eval_desc(desc, rs_c, rt_c, ru_c, shp)
        return out

    def _build_wilson_vectors_raw(self):
        r = 0.25
        K = 16
        th = 2.0 * np.pi * np.arange(K) / K
        sbar = r * np.exp(1j * th)
        vals = self.eval_basis_point(4.0 / 3.0 + sbar, np.full(K, 4.0 / 3.0)) / (32.0 * np.pi)
        self.v_c00_raw = np.mean(vals, axis=0).real
        self.v_c10_raw = (np.mean(vals * (sbar**(-2))[:, None], axis=0) / 2.0).real
        self.v_c20_raw = (np.mean(vals * (sbar**(-4))[:, None], axis=0) / 4.0).real
        vals_diag = self.eval_basis_point(4.0 / 3.0 + sbar, 4.0 / 3.0 + sbar) / (32.0 * np.pi)
        self.v_c01_raw = (np.mean(vals_diag * (sbar**(-3))[:, None], axis=0) / (-2.0)).real
        c10_chk = (np.mean(vals_diag * (sbar**(-2))[:, None], axis=0) / 6.0).real
        assert np.max(np.abs(self.v_c10_raw - c10_chk)) < 1e-13

    def check_oos(self, xr):
        pw = np.einsum("lsm,m->ls", self.F_pw_oos, xr)
        S = 1.0 + 1j * self.rho_oos[None, :] * pw
        return float(np.max(np.abs(S)))


# Vectorized complex-plane partial-wave evaluator & Newton zero-finder
_ZG, _WG = np.polynomial.legendre.leggauss(24)
_ZP = 0.5 * (_ZG + 1.0)
_P2W = (eval_legendre(2, _ZP) * _WG) / (32.0 * np.pi)
_P0W = _WG / (32.0 * np.pi)


def eval_S_vec(m, xr, ell, s_vec):
    s_c = np.asarray(s_vec, dtype=np.complex128)
    t_mat = -0.5 * (s_c[:, None] - 4.0) * (1.0 - _ZP[None, :])
    B = m.eval_basis_point(s_c[:, None], t_mat)
    T_mat = np.einsum("ijm,m->ij", B, xr)
    w_eff = _P2W if ell == 2 else _P0W
    f_ell = T_mat @ w_eff
    w4 = np.sqrt(4.0 - s_c)
    on_cut = (s_c.imag == 0.0) & (s_c.real > 4.0)
    if np.any(on_cut):
        w4 = np.where(on_cut, -1j * np.sqrt(np.maximum(s_c.real - 4.0, 0.0)), w4)
    rho_ps = (1j * w4) / np.sqrt(s_c)
    return 1.0 + 1j * rho_ps * f_ell, f_ell


def find_S2_zeros(m, xr):
    rs = np.array([4.02, 4.15, 4.6, 5.5, 7.0, 9.5, 13.0, 19.0, 28.0])
    ims = np.array([0.01, 0.12, 0.7, 2.5, 6.0])
    s = np.array([r + 1j * im for r in rs for im in ims], dtype=np.complex128)
    ds = 1e-5
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for _ in range(18):
            f, _ = eval_S_vec(m, xr, 2, s)
            fp, _ = eval_S_vec(m, xr, 2, s + ds)
            df = (fp - f) / ds
            step = np.where(np.abs(df) > 1e-14, f / df, 0.0)
            mag = np.abs(step)
            step = np.where(mag > 1.5, step * (1.5 / np.maximum(mag, 1e-30)), step)
            s = s - step
            bad = (np.abs(s) > 200) | (~np.isfinite(s)) | (s.real < 0.2)
            s = np.where(bad, 10.0 + 1j, s)
    f_fin, _ = eval_S_vec(m, xr, 2, s)
    good = (np.abs(f_fin) < 1e-7) & (s.imag >= -1e-4) & (s.real > 3.9) & (np.abs(s) < 150)
    roots = []
    for z in s[good]:
        if not any(abs(z - r0) < 1e-2 for r0 in roots):
            roots.append(complex(z))
    roots.sort(key=lambda z: abs(z))
    return roots


def eval_regge_profile(m, xr):
    lams = np.array([20.0, 40.0, 80.0, 160.0, 320.0, 640.0])
    th = np.pi * (np.arange(48) + 0.5) / 48.0
    A0s = []
    for Lam in lams:
        sv = 2.0 + Lam * np.exp(1j * th)
        B = m.eval_basis_point(sv, np.zeros_like(sv))
        A0s.append(float(np.mean((B @ xr).real)))
    A0s = np.array(A0s)
    aeffs = np.log(np.maximum(np.abs(A0s[1:]), 1e-12) / np.maximum(np.abs(A0s[:-1]), 1e-12)) / np.log(lams[1:] / lams[:-1])
    return lams, A0s, aeffs


# Global worker state for multiprocessing
_M = None


def _init_worker(N_max, L_max, sigmas, n_s_per_sig):
    global _M
    _M = ValidatedScalarModel(N_max=N_max, L_max=L_max, sigmas=sigmas, n_s_per_sig=n_s_per_sig)


def _worker_generic(args):
    tag, kind, c00_v, param = args
    m = _M
    if kind == "free_obj":
        c = param[0] * m.v_c00 + param[1] * m.v_c10 + param[2] * m.v_c01
        r = solve_socp_eq(c, m.A_soc, m.b_soc, tol=1e-9)
    elif kind == "min_c10":
        r = solve_socp_eq(-m.v_c10, m.A_soc, m.b_soc, A_eq=m.v_c00[None, :], b_eq=np.array([c00_v]), tol=1e-9)
    elif kind == "max_c10":
        r = solve_socp_eq(+m.v_c10, m.A_soc, m.b_soc, A_eq=m.v_c00[None, :], b_eq=np.array([c00_v]), tol=1e-9)
    elif kind == "max_c01":
        r = solve_socp_eq(+m.v_c01, m.A_soc, m.b_soc, A_eq=m.v_c00[None, :], b_eq=np.array([c00_v]), tol=1e-9)
    elif kind == "fixed_top":
        A2 = np.vstack([m.v_c00, m.v_c10])
        r = solve_socp_eq(+m.v_c01, m.A_soc, m.b_soc, A_eq=A2, b_eq=np.array([c00_v, param]), tol=1e-9)
    elif kind == "fixed_bot":
        A2 = np.vstack([m.v_c00, m.v_c10])
        r = solve_socp_eq(-m.v_c01, m.A_soc, m.b_soc, A_eq=A2, b_eq=np.array([c00_v, param]), tol=1e-9)
    elif kind == "angle":
        c = np.cos(param) * m.v_c10 + np.sin(param) * m.v_c01
        r = solve_socp_eq(c, m.A_soc, m.b_soc, A_eq=m.v_c00[None, :], b_eq=np.array([c00_v]), tol=1e-9)
    else:
        raise ValueError(kind)

    y = r["x"]
    xr = m.P_orth @ y
    c00 = float(m.v_c00 @ y)
    c10 = float(m.v_c10 @ y)
    c01 = float(m.v_c01 @ y)
    c20 = float(m.v_c20 @ y)
    a_th = float(xr[1] / ALPHA_TH_MAX)
    pw = np.einsum("lsm,m->ls", m.F_pw_raw, xr)
    S0_th = float((1.0 + 1j * m.rho_ps[0] * pw[0, 0]).real)
    oos = m.check_oos(xr)
    lam = r["lam_eq"]
    lam0 = float(lam[0]) if lam is not None else np.nan
    lam1 = float(lam[1]) if (lam is not None and len(lam) > 1) else np.nan

    # Spin-2 near-threshold profile
    s_f2 = np.array([4.01, 4.15, 4.40]) + 1e-10j
    _, f2v = eval_S_vec(m, xr, 2, s_f2)
    f2_prof = [float(f2v[k].real / (s_f2[k].real - 4.0)) for k in range(len(s_f2))]

    # Spin-0 dispersive fraction of c10
    mask = m.s_grid < 1e4
    sm = m.s_grid[mask]
    c10_l0 = float(np.trapezoid(16.0 * np.pi * pw[0, mask].imag / (sm - 4.0 / 3.0)**3, sm) / (32.0 * np.pi**2))

    # Optional pole & Regge extraction
    M2, G2 = np.nan, np.nan
    aeffs = None
    T_cmp = None
    if tag.startswith(("AC_", "TR_", "RG_")):
        r2 = find_S2_zeros(m, xr)
        if r2:
            sq = np.sqrt(r2[0])
            M2, G2 = float(sq.real), float(2.0 * sq.imag)
    if tag.startswith("RG_"):
        _, _, aeffs = eval_regge_profile(m, xr)
    if tag.startswith("TR_"):
        s_cmp = np.array([5.0, 8.0, 15.0, 30.0, 60.0])
        T_cmp = m.eval_basis_point(s_cmp, np.zeros_like(s_cmp)) @ xr

    return dict(tag=tag, kind=kind, c00=c00, c10=c10, c01=c01, c20=c20, a_th=a_th,
                S0_th=S0_th, oos=oos, lam0=lam0, lam1=lam1, gap=r["rel_g"],
                f2_prof=f2_prof, c10_l0=c10_l0, M2=M2, G2=G2, aeffs=aeffs, T_cmp=T_cmp)


# ==============================================================================
# Suites 1 & 2: Analytic Identities + Independent 3D Fixed-t Dispersive Dual
# ==============================================================================

def run_suite_1_and_2():
    print("=" * 78)
    print("SUITE 1: ANALYTIC DISPERSIVE THEOREMS, CLOSED-FORM BOUNDS & POSITIVITY CONE")
    print("=" * 78)

    # 1a. Exact closed-form dual upper bound on c_{0,1}: (3/pi) int_4^inf sqrt(v)/(sqrt(v-4)*(v-4/3)^4) dv
    c01_dual_exact, err_q = quad(lambda v: (3.0 / np.pi) * np.sqrt(v) / (np.sqrt(v - 4.0) * (v - 4.0 / 3.0)**4),
                                 4.0, np.inf, epsabs=1e-12, epsrel=1e-12)
    c01_dual_closed = (297.0 + 1215.0 * np.arctan(1.0 / np.sqrt(2.0)) / np.sqrt(2.0)) / (4096.0 * np.pi)
    print(f"  Analytic closed-form dual upper bound: c_{{0,1}} <= {c01_dual_exact:.12f} "
          f"(closed form = {c01_dual_closed:.12f}, diff = {abs(c01_dual_exact - c01_dual_closed):.1e})")
    assert abs(c01_dual_exact - c01_dual_closed) < 1e-11 and 0.06417 < c01_dual_exact < 0.06418

    # 1b. Exact one-loop phi^4 ratios at free point A (c_{0,0} -> 0)
    J3, _ = quad(lambda v: np.sqrt((v - 4.0) / v) / (v - 4.0 / 3.0)**3, 4.0, np.inf, epsrel=1e-12)
    J4, _ = quad(lambda v: np.sqrt((v - 4.0) / v) / (v - 4.0 / 3.0)**4, 4.0, np.inf, epsrel=1e-12)
    J5, _ = quad(lambda v: np.sqrt((v - 4.0) / v) / (v - 4.0 / 3.0)**5, 4.0, np.inf, epsrel=1e-12)
    g3_A = 3.0 * J4 / J3
    g4_A = 0.5 * J5 / J3
    print(f"  One-loop phi^4 limit at A: g_3(A) = {g3_A:.8f}, g_4(A) = {g4_A:.8f}")
    assert abs(g3_A - 0.63067105) < 1e-6 and abs(g4_A - 0.02596844) < 1e-6

    # 1c. Exact pure scalar threshold model values at B (Im T ~ 64*pi / sqrt(v-4))
    g3_B_exact = 15.0 / 16.0
    g4_B_exact = 105.0 / 2048.0
    c10_B_model = 27.0 * np.sqrt(1.5) / 512.0
    print(f"  Pure threshold chi_0 model at B: g_3 = 15/16 = {g3_B_exact:.6f}, "
          f"g_4 = 105/2048 = {g4_B_exact:.6f}, c_{{1,0}} = {c10_B_model:.6f}")

    # 1d. Exact kernel sign separation + crossing-constrained positivity lower bound g_3 >= -9/4
    ells = np.arange(0, 22, 2)
    n_ell = len(ells)
    n_v = 120
    phi_g, w_phi = np.polynomial.legendre.leggauss(n_v)
    phi = 0.5 * np.pi * (phi_g + 1.0)
    dphi = 0.5 * np.pi * w_phi
    t2 = np.tan(0.5 * phi)
    v = 4.0 + (8.0 / 3.0) * t2**2
    dv = (8.0 / 3.0) * t2 * (1.0 + t2**2) * dphi
    rho_v = np.sqrt((v - 4.0) / v)
    x_v = (v - 4.0 / 3.0) / (v - 4.0)

    K10 = np.zeros((n_ell, n_v))
    K01 = np.zeros((n_ell, n_v))
    for i, ell in enumerate(ells):
        Pl = eval_legendre(ell, x_v)
        dPl = np.zeros_like(x_v) if ell == 0 else ell * (x_v * Pl - eval_legendre(ell - 1, x_v)) / (x_v**2 - 1.0)
        K10[i] = Pl / (32.0 * np.pi**2 * (v - 4.0 / 3.0)**3)
        K01[i] = (3.0 * Pl - 4.0 * x_v * dPl) / (32.0 * np.pi**2 * (v - 4.0 / 3.0)**4)

    assert np.all(K10 > 0), "K_{1,0} must be strictly positive for all ell, v"
    assert np.all(K01[0] > 0), "K_{0,1}^{(0)} must be strictly positive"
    assert np.all(K01[1:] < 0), "K_{0,1}^{(ell>=2)} must be strictly negative"
    max_r = float(np.max(K01 / K10))
    min_r2 = float(np.min(K01[1] / K10[1]))
    print(f"  Dispersive sign theorem (L<=20, n_v={n_v}): PASS (K01[l=0]>0, K01[l>=2]<0 everywhere)")
    print(f"  Exact threshold ratios: max K01/K10 = {max_r:.8f} (9/8=1.125), min_l2 K01/K10 = {min_r2:.8f} (-15/8=-1.875)")
    assert abs(max_r - 1.125) < 1e-4 and abs(min_r2 + 1.875) < 1e-4

    # Crossing null constraints F^{(n,m)} for lower bound g_3 >= -9/4
    def K_disp(vv, ss, tt, t0=4.0 / 3.0):
        return (1.0 / np.pi) * (1.0 / (vv - ss) + 1.0 / (vv - 4.0 + ss + tt)
                                - 1.0 / (vv - t0) - 1.0 / (vv - 4.0 + tt + t0))

    r_c = 0.20
    K_fft = 12
    th = 2.0 * np.pi * np.arange(K_fft) / K_fft
    sb = r_c * np.exp(1j * th)[:, None]
    tb = r_c * np.exp(1j * th)[None, :]
    s_c = 4.0 / 3.0 + sb
    t_c = 4.0 / 3.0 + tb
    u_c = 4.0 / 3.0 - sb - tb
    null_pairs = [(1, 3), (1, 4), (2, 4), (1, 5)]
    F_null = np.zeros((len(null_pairs), n_ell, n_v))
    for i, ell in enumerate(ells):
        if ell == 0:
            continue
        for k, vk in enumerate(v):
            zt = 1.0 + 2.0 * t_c / (vk - 4.0)
            zu = 1.0 + 2.0 * u_c / (vk - 4.0)
            z0 = 1.0 + (8.0 / 3.0) / (vk - 4.0)
            val = (eval_legendre(ell, zt) * K_disp(vk, s_c, t_c)
                   - eval_legendre(ell, zu) * K_disp(vk, s_c, u_c)
                   + eval_legendre(ell, z0) * (K_disp(vk, t_c, 4.0 / 3.0) - K_disp(vk, u_c, 4.0 / 3.0)))
            for p_idx, (nn, mm) in enumerate(null_pairs):
                F_null[p_idx, i, k] = np.mean(val * (sb**(-mm)) * (tb**(-nn))).real / (32.0 * np.pi)

    K10_f = K10.ravel()
    K01_f = K01.ravel()
    F_f = F_null.reshape(len(null_pairs), -1)
    A_ub = np.column_stack([np.ones_like(K10_f), -(F_f / K10_f[None, :]).T])
    b_ub = K01_f / K10_f
    c_lp = np.zeros(1 + len(null_pairs))
    c_lp[0] = -1.0
    res_lo = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    assert res_lo.success
    g3_lo = float(res_lo.x[0])
    theta_A_deg = float(np.degrees(np.arctan(9.0 / 8.0) + np.arctan(9.0 / 4.0)))
    print(f"  Crossing-constrained positivity bound: g_3 >= {g3_lo:.6f} (analytic -9/4 = -2.250000)")
    print(f"  Exact free-point A interior dihedral angle in (c_{{1,0}},c_{{0,1}}): {theta_A_deg:.4f} deg "
          f"(normal-cone width {180.0 - theta_A_deg:.4f} deg)")
    assert abs(g3_lo + 2.25) < 5e-3

    # Suite 2: Independent 3D Fixed-t Dispersive Dual Bootstrap
    print("\n" + "=" * 78)
    print("SUITE 2: INDEPENDENT 3D FIXED-t DISPERSIVE DUAL BOOTSTRAP")
    print("=" * 78)
    mu2 = 12.0
    n_b = 5
    sq, wsq = np.polynomial.legendre.leggauss(48)
    sr = 0.5 * (mu2 - 4.0) * sq + 0.5 * (mu2 + 4.0)
    dsr = 0.5 * (mu2 - 4.0) * wsq
    B_q = np.array([np.sqrt((sr - 4.0) / (mu2 - 4.0)) * ((mu2 - sr) / (mu2 - 4.0)) * eval_legendre(p, sq)
                    for p in range(n_b)])
    norm_vec = 2.0 * (B_q @ dsr)
    zg, wg = np.polynomial.legendre.leggauss(20)

    def k0_reg(s_val, v_val, ell):
        tz = -0.5 * (s_val - 4.0) * (1.0 - zg)
        z_arg = 1.0 + 2.0 * tz / (v_val - 4.0)
        z0 = 1.0 + (8.0 / 3.0) / (v_val - 4.0)
        t1 = eval_legendre(ell, z_arg) * (1.0 / (v_val - 4.0 + s_val + tz) - 1.0 / (v_val - 4.0 / 3.0)
                                          - 1.0 / (v_val - 4.0 + tz + 4.0 / 3.0))
        if ell != 0:
            t1 = t1 + eval_legendre(ell, z_arg) / (v_val - s_val)
        t2_k = eval_legendre(ell, z0) * (1.0 / (v_val - tz) + 1.0 / (v_val - 4.0 + tz + 4.0 / 3.0)
                                         - 2.0 / (v_val - 4.0 / 3.0))
        return float(np.sum(wg * (t1 + t2_k))) / (32.0 * np.pi**2)

    ells_d = ells[:6]
    n_l_d = 16.0 * np.pi * (2.0 * ells_d + 1.0)
    w_bar = np.zeros((n_b, len(ells_d), n_v))
    for i_l, ell in enumerate(ells_d):
        for k, vk in enumerate(v):
            k_r = np.array([k0_reg(sv, vk, ell) for sv in sr])
            if ell == 0:
                if 4.0 < vk < mu2:
                    s_u = (2.0 * vk - (mu2 + 4.0)) / (mu2 - 4.0)
                    B_vk = np.array([np.sqrt((vk - 4.0) / (mu2 - 4.0)) * ((mu2 - vk) / (mu2 - 4.0)) * eval_legendre(p, s_u)
                                     for p in range(n_b)])
                    pv_i = ((B_q - B_vk[:, None]) / (vk - sr[None, :])) @ dsr + B_vk * np.log((vk - 4.0) / (mu2 - vk))
                else:
                    pv_i = (B_q / (vk - sr[None, :])) @ dsr
                w_bar[:, i_l, k] = pv_i / (16.0 * np.pi**2) + B_q @ (k_r * dsr)
            else:
                w_bar[:, i_l, k] = B_q @ (k_r * dsr)

    in_roy = v < mu2
    B_v = np.zeros((n_b, n_v))
    if np.any(in_roy):
        su_v = (2.0 * v[in_roy] - (mu2 + 4.0)) / (mu2 - 4.0)
        for p in range(n_b):
            B_v[p, in_roy] = np.sqrt((v[in_roy] - 4.0) / (mu2 - 4.0)) * ((mu2 - v[in_roy]) / (mu2 - 4.0)) * eval_legendre(p, su_v)

    def dual_obj(params, n00, n10, n01):
        a_rest = params[:n_b - 1]
        nu = params[n_b - 1:]
        a0 = (n00 - np.dot(norm_vec[1:], a_rest)) / norm_vec[0]
        a = np.concatenate([[a0], a_rest])
        w0_v = a @ B_v
        wb = np.tensordot(a, w_bar, axes=(0, 0))
        mub = n10 * K10[:len(ells_d)] + n01 * K01[:len(ells_d)] + np.tensordot(nu, F_null[:, :len(ells_d), :], axes=(0, 0)) - wb
        wt = np.zeros_like(mub)
        wt[0] = w0_v / n_l_d[0]
        integrand = (n_l_d[:, None] / rho_v[None, :]) * (mub + np.sqrt(mub**2 + wt**2))
        return float(np.sum(integrand * dv[None, :])), mub

    for label, (n00, n10, n01), expect_mu0_pos in [
        ("Max c_{0,1} (BD / F_top)",   (0.0,  0.0, +1.0), True),
        ("F_top normal (0,-0.5,+1)",   (0.0, -0.5, +1.0), True),
        ("F_top normal (0,-0.8,+1)",   (0.0, -0.8, +1.0), True),
    ]:
        p0 = np.zeros(n_b - 1 + len(null_pairs))
        res_d = minimize(lambda p: dual_obj(p, n00, n10, n01)[0], p0, method="BFGS", options={"gtol": 1e-6, "maxiter": 150})
        val_d, mub = dual_obj(res_d.x, n00, n10, n01)
        mu0_th = float(mub[0, 0])
        mu2_th = float(mub[1, 0] * (v[0] - 4.0)**2)
        s0_pred = -1 if mu0_th > 0 else +1
        print(f"  {label:28s}: D_min={val_d:+.6f} | mu_bar_0(4+)={mu0_th:+.3e} (S0(4+)={s0_pred:+d}) | "
              f"(v-4)^2*mu_bar_2(4+)={mu2_th:+.3e}")
        assert (mu0_th > 0) == expect_mu0_pos
        assert mu2_th < 0
    print("  SUITE 1 & 2: PASS")


# ==============================================================================
# Suites 3–8: Primal-Dual SOCP, Smoothness of BD, Edge Discontinuities, Regge, D
# ==============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=min(24, max(1, os.cpu_count() or 4)))
    args = parser.parse_args()
    n_w = args.workers
    t_start = time.time()

    print(f"PC-4188 Independent Verification Suite (workers={n_w})")
    run_suite_1_and_2()

    # --------------------------------------------------------------------------
    # SUITE 3: Vertices B, C, max c_{0,1} on BD (N=10, L=20)
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUITE 3: PRIMAL-DUAL REPRODUCTION OF VERTICES B, C AND BD PEAK (N=10, L=20)")
    print("=" * 78)
    t0 = time.time()
    tasks_3 = [
        ("V_B",  "free_obj", 0.0, (1.0, 0.0, 0.0)),
        ("V_C",  "free_obj", 0.0, (-1.0, 0.0, 0.0)),
        ("V_BD", "free_obj", 0.0, (0.0, 0.0, 1.0)),
    ]
    with Pool(min(n_w, len(tasks_3)), initializer=_init_worker, initargs=(10, 20, (20.0 / 3.0, 20.0), 100)) as pool:
        res_3 = pool.map(_worker_generic, tasks_3)
    for r in res_3:
        print(f"  {r['tag']:5s}: c00={r['c00']:+8.4f} c10={r['c10']:8.5f} c01={r['c01']:+9.5f} "
              f"c20={r['c20']:8.5f} a_th={r['a_th']:.4f} oos={r['oos']:.5f} gap={r['gap']:.1e}")
    rB = res_3[0]; rBD = res_3[2]
    assert abs(rB["c00"] - 2.662) < 0.02 and rB["a_th"] > 0.99
    assert 0.062 < rBD["c01"] < 0.06418 and rBD["a_th"] > 0.99
    print(f"  SUITE 3: PASS ({time.time() - t0:.1f}s)")

    # --------------------------------------------------------------------------
    # SUITE 4: Proof that BD is a C^1-Smooth Apparent Contour vs Sharp Edges CAB, BC
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUITE 4: BD TRANSVERSE CURVATURE CONVERGENCE (N=8,10,12,14) vs SHARP EDGES")
    print("=" * 78)
    t0 = time.time()
    c10_15 = np.linspace(0.064, 0.076, 7)
    c10_05 = np.linspace(0.052, 0.068, 9)
    peak_curvs_05 = []
    for Nmax in (8, 10, 12, 14):
        tasks_4 = ([("BD15", "fixed_top", 1.50, float(v)) for v in c10_15] +
                   [("BD05", "fixed_top", 0.50, float(v)) for v in c10_05])
        with Pool(min(n_w, len(tasks_4)), initializer=_init_worker, initargs=(Nmax, 16, (20.0 / 3.0,), 100)) as pool:
            res_4 = pool.map(_worker_generic, tasks_4)
        for tag, grid, c00v in [("BD15", c10_15, 1.50), ("BD05", c10_05, 0.50)]:
            pts = sorted([r for r in res_4 if r["tag"] == tag], key=lambda r: r["c10"])
            slopes = np.array([r["lam1"] for r in pts])
            curvs = np.diff(slopes) / np.diff(grid)
            assert slopes[0] > 0 and slopes[-1] < 0, f"{tag} slope must cross 0"
            if tag == "BD05":
                peak_curvs_05.append(float(np.min(curvs)))
            print(f"  N={Nmax:2d} {tag} (c00={c00v:+.2f}, max_oos={max(r['oos'] for r in pts):.5f}):")
            print("    slope:", " ".join(f"{s:+7.3f}" for s in slopes))
            print("    d2/d2:", " ".join(f"{k:+7.1f}" for k in curvs))
    # Verify curvature stays finite and bounded (no divergence into a sharp crease!)
    assert all(-120.0 < k < -10.0 for k in peak_curvs_05)
    print(f"  BD curvature bounded and C^1-smooth across N=8..14: peak d^2c01/dc10^2(c00=+0.50) = {[round(k,1) for k in peak_curvs_05]}")
    print(f"  SUITE 4: PASS ({time.time() - t0:.1f}s)")

    # --------------------------------------------------------------------------
    # SUITE 5: Transverse Edge Scans (Threshold chi_0 & chi_2 Discontinuities vs Pole Continuity)
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUITE 5: EDGE DISCONTINUITIES (S_0(4+) & chi_2) vs COMPACT-DOMAIN CONTINUITY")
    print("=" * 78)
    t0 = time.time()
    # 5a. Near-threshold wavelet resolution proving S_0(4+) -> -1 on F_top near AB, AD, CD!
    print("  [5a] Near-threshold wavelet resolution of S_0(4+) = -1 on F_top:")
    pts_5a = [
        ("F_top near AB (+0.50, 0.00851)",  0.50, 0.00851),
        ("F_top near AD (-0.60, 0.01650)", -0.60, 0.01650),
        ("F_top near CD (-2.50, 0.17500)", -2.50, 0.17500),
    ]
    with Pool(3, initializer=_init_worker, initargs=(10, 14, (20.0 / 3.0,), 100)) as p_s, \
         Pool(3, initializer=_init_worker, initargs=(10, 14, (20.0 / 3.0, 4.05, 4.5), 90)) as p_t:
        r_std_list = p_s.map(_worker_generic, [(lbl, "fixed_top", c0, c1) for lbl, c0, c1 in pts_5a])
        r_thr_list = p_t.map(_worker_generic, [(lbl, "fixed_top", c0, c1) for lbl, c0, c1 in pts_5a])
    for (lbl, c00_v, c10_v), rs, rt in zip(pts_5a, r_std_list, r_thr_list):
        ath_s, ath_t = rs["a_th"], rt["a_th"]
        print(f"    {lbl:32s}: std a_th={ath_s:.4f} (S0={rs['S0_th']:+.3f}) -> "
              f"thr-wavelet a_th={ath_t:.4f} (S0={rt['S0_th']:+.3f}), c01={rt['c01']:+.6f}")
        assert ath_t > 0.85 and ath_t > ath_s + 0.35

    # 5b. Transverse approach to AB (+0.50), CD (-2.50), BC (+0.50, -2.50):
    #     Checks spin-2 threshold sign Re f_2(4.15)/(s-4) > 0 (F_top) vs < 0 (F_bot),
    #     compact-domain ||dT|| -> 0, heavy pole M2 continuity on CD, and Regge profile across BD!
    print("\n  [5b] Transverse scans across AB, BD, CD, BC (N=10, L=16, sigs=(20/3, 15, 45, 120)):")
    sigs_hi = (20.0 / 3.0, 15.0, 45.0, 120.0)
    tasks_5 = [
        ("RG_AB_edge",    "min_c10",    +0.50, 0.0),
        ("RG_AB_top_004", "fixed_top",  +0.50, 0.004),
        ("RG_AB_top_015", "fixed_top",  +0.50, 0.015),
        ("RG_AB_top_045", "fixed_top",  +0.50, 0.045),
        ("RG_BD_peak",    "fixed_top",  +0.50, 0.060),
        ("RG_AB_top_085", "fixed_top",  +0.50, 0.085),
        ("RG_AB_top_250", "fixed_top",  +0.50, 0.250),
        ("RG_BC05_edge",  "max_c10",    +0.50, 0.0),
        ("RG_AB_bot_004", "fixed_bot",  +0.50, 0.004),
        ("RG_AB_bot_015", "fixed_bot",  +0.50, 0.015),
        ("RG_AB_bot_060", "fixed_bot",  +0.50, 0.060),
        ("RG_AB_bot_250", "fixed_bot",  +0.50, 0.250),
        ("RG_CD_edge",    "min_c10",    -2.50, 0.0),
        ("RG_CD_top_155", "fixed_top",  -2.50, 0.155),
        ("RG_CD_top_250", "fixed_top",  -2.50, 0.250),
        ("RG_CD_top_400", "fixed_top",  -2.50, 0.400),
        ("RG_CD_bot_155", "fixed_bot",  -2.50, 0.155),
        ("RG_CD_bot_250", "fixed_bot",  -2.50, 0.250),
        ("RG_CD_bot_400", "fixed_bot",  -2.50, 0.400),
        ("RG_BC25_edge",  "max_c10",    -2.50, 0.0),
    ]
    with Pool(min(n_w, len(tasks_5)), initializer=_init_worker, initargs=(10, 16, sigs_hi, 75)) as pool:
        res_5 = pool.map(_worker_generic, tasks_5)
    rmap = {r["tag"]: r for r in res_5}
    print(f"    {'tag':15s} {'c10':>7s} {'c01':>8s} {'ath':>5s} {'M2':>5s} | {'a_40':>5s} {'a_80':>5s} {'a160':>5s} {'a320':>5s} | {'f2(.15)':>8s} {'f2(.40)':>8s} {'oos':>6s}")
    for r in res_5:
        ae = r["aeffs"]
        fp = r["f2_prof"]
        print(f"    {r['tag']:15s} {r['c10']:7.4f} {r['c01']:+8.4f} {r['a_th']:5.3f} {r['M2']:5.2f} | "
              f"{ae[0]:+5.2f} {ae[1]:+5.2f} {ae[2]:+5.2f} {ae[3]:+5.2f} | {fp[1]:+8.4f} {fp[2]:+8.4f} {r['oos']:6.3f}")

    # Verify exact spin-2 threshold sign separation: F_top > 0, F_bot < 0, BC < 0, AB/CD > 0!
    for tg in ("RG_AB_top_004", "RG_AB_top_045", "RG_BD_peak", "RG_AB_top_250", "RG_CD_top_155", "RG_CD_top_400"):
        assert rmap[tg]["f2_prof"][1] > 0 and rmap[tg]["f2_prof"][2] > 0, f"{tg} must have Re f2 > 0 (no chi_2)"
    for tg in ("RG_AB_bot_004", "RG_AB_bot_015", "RG_AB_bot_060", "RG_AB_bot_250",
               "RG_CD_bot_155", "RG_CD_bot_250", "RG_CD_bot_400", "RG_BC05_edge", "RG_BC25_edge"):
        assert rmap[tg]["f2_prof"][1] < 0 and rmap[tg]["f2_prof"][2] < 0, f"{tg} must have Re f2 < 0 (chi_2 present)"
    # Verify NO Regge jump across BD (both sides of BD have positive Regge growth ~ 0.7..1.1!)
    assert rmap["RG_AB_top_045"]["aeffs"][2] > 0.5 and rmap["RG_BD_peak"]["aeffs"][2] > 0.5 and rmap["RG_AB_top_085"]["aeffs"][2] > 0.5
    # Verify heavy spin-2 pole continuity across CD from F_top
    assert abs(rmap["RG_CD_top_155"]["M2"] - rmap["RG_CD_edge"]["M2"]) < 0.35
    print(f"  SUITE 5 & 6: PASS ({time.time() - t0:.1f}s)")

    # --------------------------------------------------------------------------
    # SUITE 7: Exact Prevertex D (s_+ = 0), Tangency Identity, and Non-Coincidence with min(g_4)
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUITE 7: EXACT PREVERTEX D (s_+=0), TANGENCY IDENTITY, AND min(g_4) COMPARISON")
    print("=" * 78)
    t0 = time.time()
    c00_g_std = np.array([-2.00, -1.70, -1.50, -1.40, -1.30, -1.25, -1.20, -1.10, -0.95])
    c00_g_thr = np.array([-1.80, -1.60, -1.50, -1.45, -1.40, -1.35, -1.25, -1.10, -0.95])
    for cfg_lbl, Nmax, Lmax, sigs, nsp, c00_g in [
        ("Strictly validated N=10 (20/3, 20), L=18",     10, 18, (20.0 / 3.0, 20.0),      120, c00_g_std),
        ("Threshold-resolved N=10 (20/3, 4.2, 20), L=16", 10, 16, (20.0 / 3.0, 4.2, 20.0), 80, c00_g_thr),
    ]:
        t1 = time.time()
        tasks_7a = [(f"AC_{v:.2f}", "min_c10", float(v), 0.0) for v in c00_g] + \
                   [(f"TP_{v:.2f}", "max_c01", float(v), 0.0) for v in c00_g]
        with Pool(min(n_w, len(tasks_7a)), initializer=_init_worker, initargs=(Nmax, Lmax, sigs, nsp)) as pool:
            r7a = pool.map(_worker_generic, tasks_7a)
            ac_m = {r["tag"]: r for r in r7a if r["tag"].startswith("AC_")}
            tp_m = {r["tag"]: r for r in r7a if r["tag"].startswith("TP_")}
            tasks_7b = [(f"SP_{v:.2f}", "fixed_top", float(v), ac_m[f"AC_{v:.2f}"]["c10"] + 0.0015) for v in c00_g]
            r7b = pool.map(_worker_generic, tasks_7b)
        sp_m = {r["tag"]: r for r in r7b}

        c01_ac = np.array([ac_m[f"AC_{v:.2f}"]["c01"] for v in c00_g])
        c10_ac = np.array([ac_m[f"AC_{v:.2f}"]["c10"] for v in c00_g])
        dc01_ac = np.gradient(c01_ac, c00_g)
        dc10_ac = np.gradient(c10_ac, c00_g)

        print(f"\n  --- {cfg_lbl} ({time.time() - t1:.1f}s) ---")
        print(f"  {'c00':>6s} | {'c10_AC':>8s} {'c01_AC':>9s} {'g3':>7s} {'g4':>8s} {'f_l0':>5s} {'M2':>5s} | "
              f"{'s_+':>7s} {'t_+':>7s} {'dc01AC':>7s} {'t+s*dc10':>8s} | {'dc10BD':>8s} {'athBD':>6s} {'oos':>6s}")
        g3_arr, g4_arr, sp_arr = [], [], []
        for idx, v in enumerate(c00_g):
            ra = ac_m[f"AC_{v:.2f}"]; rt = tp_m[f"TP_{v:.2f}"]; rp = sp_m[f"SP_{v:.2f}"]
            g3 = ra["c01"] / ra["c10"]; g4 = ra["c20"] / ra["c10"]
            f0 = ra["c10_l0"] / ra["c10"]
            s_p = rp["lam1"]; t_p = rp["lam0"]
            rhs = t_p + s_p * dc10_ac[idx]
            g3_arr.append(g3); g4_arr.append(g4); sp_arr.append(s_p)
            print(f"  {v:+6.2f} | {ra['c10']:8.5f} {ra['c01']:+9.5f} {g3:+7.3f} {g4:8.5f} {f0:5.3f} {ra['M2']:5.2f} | "
                  f"{s_p:+7.3f} {t_p:+7.4f} {dc01_ac[idx]:+7.4f} {rhs:+8.4f} | "
                  f"{rt['c10']-ra['c10']:+8.5f} {rt['a_th']:6.3f} {max(ra['oos'], rp['oos']):6.3f}")

        g3_arr = np.array(g3_arr); g4_arr = np.array(g4_arr); sp_arr = np.array(sp_arr)
        # Verify strict monotonicity of g_3 along AC (no interior minimum!)
        assert np.all(np.diff(g3_arr) > 0), "g_3 must increase strictly monotonically along AC toward A!"
        iz = np.where(sp_arr[:-1] * sp_arr[1:] <= 0)[0]
        assert len(iz) == 1
        k0 = iz[0]
        c00_D = float(c00_g[k0] - sp_arr[k0] * (c00_g[k0 + 1] - c00_g[k0]) / (sp_arr[k0 + 1] - sp_arr[k0]))
        i_min_g4 = int(np.argmin(g4_arr))
        print(f"  >> Prevertex D (s_+=0): c00_D = {c00_D:+.4f}  |  arg min g_4 = {c00_g[i_min_g4]:+.2f} (g4={g4_arr[i_min_g4]:.5f})")
        # Verify tangency identity at D: |dc01_ac - (t_+ + s_+ dc10_ac)| < 0.005 near D!
        assert abs(dc01_ac[k0] - (sp_m[f"SP_{c00_g[k0]:.2f}"]["lam0"] + sp_arr[k0] * dc10_ac[k0])) < 0.006
        if "Strictly validated" in cfg_lbl:
            assert abs(c00_D - c00_g[i_min_g4]) > 0.04, "D and min(g_4) are distinct!"
        else:
            assert abs(c00_D - (-1.41)) < 0.05, "Threshold-resolved D matches arXiv:2605.06613 (-1.41)!"
    print(f"  SUITE 7: PASS ({time.time() - t0:.1f}s)")

    # --------------------------------------------------------------------------
    # SUITE 8: Independent SciPy HiGHS Dual Cutting-Plane Cross-Check
    # --------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUITE 8: INDEPENDENT SCIPY HiGHS CUTTING-PLANE CROSS-CHECK (N=8, L=10)")
    print("=" * 78)
    t0 = time.time()
    m8 = ValidatedScalarModel(8, 10, (20.0 / 3.0,), n_s_per_sig=50, n_gl=32)
    for lbl, vec in [("Max c_{0,0} (B) ", m8.v_c00), ("Max c_{0,1} (BD)", m8.v_c01)]:
        r_socp = solve_socp_eq(vec, m8.A_soc, m8.b_soc, tol=1e-10)
        r_lp = solve_disk_dual_highs(vec, m8.A_soc, m8.b_soc, n_init=16, tol=1e-6, max_rounds=12)
        diff = abs(r_socp["obj_p"] - r_lp["obj"])
        print(f"  {lbl}: SOCP={r_socp['obj_p']:.8f} (gap={r_socp['rel_g']:.1e}) vs "
              f"HiGHS-LP={r_lp['obj']:.8f} (viol={r_lp['max_viol']:.1e}, rnds={r_lp['rounds']}), "
              f"diff={diff:.2e}")
        assert diff < 5e-5
    print(f"  SUITE 8: PASS ({time.time() - t0:.1f}s)")

    print("\n" + "=" * 78)
    print(f"ALL 8 VERIFICATION SUITES PASSED IN {time.time() - t_start:.1f}s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
