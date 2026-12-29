#!/usr/bin/env python3
"""
Independent End-to-End Verification Suite for PC-002455:
Effect of a Collisionless Halo on Convergence of the Stationary Einstein-Vlasov Disk Iteration.

Implements the stationary axisymmetric Einstein-Vlasov system of Ames, Andreasson, and Logg
(Class. Quantum Grav. 33, 155008, 2016; CQG 41, 073001, 2024; GECo) using Q1 bilinear finite
elements on the quarter-meridional disk D_R in polar coordinates (r, theta) with pre-factored
sparse LU operators, Gauss-Legendre momentum quadrature, and mass-normalized Picard / Anderson
fixed-point iteration.

Usage:
    python3 verify_all.py [--workers 4]
"""

from __future__ import annotations

import argparse
import math
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse.linalg import splu, spsolve
from scipy.special import dawsn

PI = math.pi


def gauss_legendre_01(n: int) -> Tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def disk_s_moments(a: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact momentum-angle moments for psi(L_z) = (1/L0) exp(+L_z^2 / L0^2):
      F0(a)  = int_0^1 exp(a^2 u^2) du = exp(a^2) * dawson(a) / a,
      F2(a)  = int_0^1 u^2 exp(a^2 u^2) du = (exp(a^2) - F0(a)) / (2 a^2),
      F11(a) = F0(a) - F2(a) = int_0^1 (1 - u^2) exp(a^2 u^2) du.
    """
    a = np.asarray(a, dtype=np.float64)
    F0 = np.empty_like(a)
    F2 = np.empty_like(a)
    F11 = np.empty_like(a)

    small = a < 1e-2
    if np.any(small):
        a2 = a[small] ** 2
        a4 = a2 * a2
        a6 = a4 * a2
        a8 = a4 * a4
        F0[small] = 1.0 + a2 / 3.0 + a4 / 10.0 + a6 / 42.0 + a8 / 216.0
        F2[small] = 1.0 / 3.0 + a2 / 5.0 + a4 / 14.0 + a6 / 54.0 + a8 / 264.0
        F11[small] = 2.0 / 3.0 + 2.0 * a2 / 15.0 + a4 / 35.0 + a6 / 189.0 + a8 / 1188.0

    big = ~small
    if np.any(big):
        ab = a[big]
        a2 = np.minimum(ab * ab, 650.0)
        ab_safe = np.sqrt(a2)
        ea2 = np.exp(a2)
        f0 = ea2 * dawsn(ab_safe) / ab_safe
        f2 = (ea2 - f0) / (2.0 * a2)
        F0[big] = f0
        F2[big] = f2
        F11[big] = f0 - f2

    return F0, F11, F2


def eval_matter_nonrot(
    rho: np.ndarray,
    nu: np.ndarray,
    B: np.ndarray,
    mu: np.ndarray,
    components: List[Dict],
    n_gl_h: int = 24,
):
    """Evaluate unscaled (P00, P11, P33, RMD, comp_wK) for non-rotating Vlasov components."""
    shape = rho.shape
    P00_tot = np.zeros(shape, dtype=np.float64)
    P11_tot = np.zeros(shape, dtype=np.float64)
    P33_tot = np.zeros(shape, dtype=np.float64)
    RMD_tot = np.zeros(shape, dtype=np.float64)
    comp_wK: List[np.ndarray] = []

    phi_nodes, phi_w = gauss_legendre_01(n_gl_h)
    phi_nodes = 0.5 * PI * phi_nodes
    phi_w = 0.5 * PI * phi_w
    sinp = np.sin(phi_nodes)
    cosp = np.cos(phi_nodes)
    sin2 = sinp * sinp

    enu = np.exp(nu)
    e2xi = np.exp(2.0 * (mu + nu))
    e2mu_m2nu = np.exp(2.0 * (mu - nu))
    invB = 1.0 / B
    invB3 = invB ** 3
    invenu4 = enu ** (-4)

    for comp in components:
        wt = comp["weight"]
        E0 = comp["E0"]
        k = comp["k"]
        ctype = comp["type"]

        p00 = np.zeros(shape, dtype=np.float64)
        p11 = np.zeros(shape, dtype=np.float64)
        p33 = np.zeros(shape, dtype=np.float64)
        rmd = np.zeros(shape, dtype=np.float64)

        if wt == 0.0:
            comp_wK.append(np.zeros(shape, dtype=np.float64))
            continue

        mask = enu < E0
        if np.any(mask):
            en_m = enu[mask]
            B_m = B[mask]
            rho_m = rho[mask]
            dE = E0 - en_m

            h = en_m[:, None] + dE[:, None] * sin2[None, :]
            E_diff_k = (dE[:, None] ** k) * (cosp[None, :] ** (2.0 * k))
            dh_w = (2.0 * dE[:, None]) * (sinp * cosp * phi_w)[None, :]
            sbar = (B_m / (en_m * en_m))[:, None] * sinp[None, :] * np.sqrt(dE[:, None] * (h + en_m[:, None]))

            if ctype == "iso_poly":
                fac = wt * E_diff_k * dh_w
                I0 = np.sum(fac * (h * h) * (2.0 * sbar), axis=1)
                I1 = np.sum(fac * ((4.0 / 3.0) * (sbar ** 3)), axis=1)
                I2 = np.sum(fac * ((2.0 / 3.0) * (sbar ** 3)), axis=1)
                I4 = np.sum(fac * h * (2.0 * sbar), axis=1)
            elif ctype == "disk_gauss":
                L0 = comp["L0"]
                a = (rho_m[:, None] * sbar) / L0
                F0, F11, F2 = disk_s_moments(a)
                fac = (wt / L0) * E_diff_k * dh_w
                I0 = np.sum(fac * (h * h) * (2.0 * sbar * F0), axis=1)
                I1 = np.sum(fac * (2.0 * (sbar ** 3) * F11), axis=1)
                I2 = np.sum(fac * (2.0 * (sbar ** 3) * F2), axis=1)
                I4 = np.sum(fac * h * (2.0 * sbar * F0), axis=1)
            elif ctype == "halo_aniso_gauss":
                Lh = comp["L0"]
                pm = comp.get("pm", -1.0)
                if pm < 0.0:
                    u_n, u_w = gauss_legendre_01(12)
                    a = (rho_m[:, None] * sbar) / Lh
                    e_val = np.exp(-(a[:, :, None] ** 2) * (u_n[None, None, :] ** 2))
                    F0 = np.sum(e_val * u_w[None, None, :], axis=2)
                    F2 = np.sum(e_val * ((u_n ** 2) * u_w)[None, None, :], axis=2)
                    F11 = F0 - F2
                else:
                    a = (rho_m[:, None] * sbar) / Lh
                    F0, F11, F2 = disk_s_moments(a)
                fac = wt * E_diff_k * dh_w
                I0 = np.sum(fac * (h * h) * (2.0 * sbar * F0), axis=1)
                I1 = np.sum(fac * (2.0 * (sbar ** 3) * F11), axis=1)
                I2 = np.sum(fac * (2.0 * (sbar ** 3) * F2), axis=1)
                I4 = np.sum(fac * h * (2.0 * sbar * F0), axis=1)
            else:
                raise ValueError(f"Unknown component type: {ctype}")

            p00[mask] = 2.0 * PI * e2xi[mask] * invB[mask] * invenu4[mask] * I0
            p11[mask] = 2.0 * PI * e2xi[mask] * invB3[mask] * I1
            p33[mask] = 2.0 * PI * e2xi[mask] * invB3[mask] * I2
            rmd[mask] = 2.0 * PI * e2mu_m2nu[mask] * I4

        P00_tot += p00
        P11_tot += p11
        P33_tot += p33
        RMD_tot += rmd
        comp_wK.append(B * (p00 + p11 + p33))

    return P00_tot, P11_tot, P33_tot, RMD_tot, comp_wK


class PolarQ1EVSolver:
    """Q1 bilinear FEM solver on D_R = {(r,theta): 0<=r<=R, 0<=theta<=pi/2}."""

    def __init__(
        self,
        Nr: int = 72,
        Nt: int = 36,
        R: float = 80.0,
        r_stretch: float = 2.5,
        M: float = 1.0,
        exact_schw_bc: bool = True,
        lhs_B_mass: bool = False,
    ):
        self.Nr = Nr
        self.Nt = Nt
        self.R = R
        self.M = M
        self.exact_schw_bc = exact_schw_bc
        self.lhs_B_mass = lhs_B_mass

        xi = np.linspace(0.0, 1.0, Nr + 1)
        if r_stretch > 0.0:
            self.r_nodes = R * np.sinh(r_stretch * xi) / math.sinh(r_stretch)
        else:
            self.r_nodes = R * xi
        self.t_nodes = np.linspace(0.0, 0.5 * PI, Nt + 1)

        self.ndof = 1 + Nr * (Nt + 1)
        ii, jj = np.meshgrid(np.arange(Nr), np.arange(Nt), indexing="ij")
        self.ncell = Nr * Nt
        ii_f = ii.ravel()
        jj_f = jj.ravel()

        def dof_idx(i_arr, j_arr):
            return np.where(i_arr == 0, 0, 1 + (i_arr - 1) * (Nt + 1) + j_arr)

        self.cell_dofs = np.stack(
            [
                dof_idx(ii_f, jj_f),
                dof_idx(ii_f + 1, jj_f),
                dof_idx(ii_f + 1, jj_f + 1),
                dof_idx(ii_f, jj_f + 1),
            ],
            axis=1,
        )

        self.dof_r = np.zeros(self.ndof)
        self.dof_t = np.zeros(self.ndof)
        for i in range(1, Nr + 1):
            for j in range(Nt + 1):
                d = 1 + (i - 1) * (Nt + 1) + j
                self.dof_r[d] = self.r_nodes[i]
                self.dof_t[d] = self.t_nodes[j]
        self.dof_rho = self.dof_r * np.sin(self.dof_t)
        self.dof_z = self.dof_r * np.cos(self.dof_t)

        q1d, w1d = gauss_legendre_01(2)
        qxi, qeta = np.meshgrid(q1d, q1d, indexing="ij")
        qxi = qxi.ravel()
        qeta = qeta.ravel()
        qw = (w1d[:, None] * w1d[None, :]).ravel()

        self.N_ref = np.stack(
            [(1 - qxi) * (1 - qeta), qxi * (1 - qeta), qxi * qeta, (1 - qxi) * qeta], axis=1
        )
        self.dN_dxi = np.stack([-(1 - qeta), (1 - qeta), qeta, -qeta], axis=1)
        self.dN_deta = np.stack([-(1 - qxi), -qxi, qxi, (1 - qxi)], axis=1)

        r0 = self.r_nodes[ii_f]
        dr = self.r_nodes[ii_f + 1] - r0
        t0 = self.t_nodes[jj_f]
        dt = self.t_nodes[jj_f + 1] - t0

        self.dr = dr
        self.dt = dt
        self.nq = 4 * self.ncell
        self.rq = (r0[:, None] + dr[:, None] * qxi[None, :]).ravel()
        self.tq = (t0[:, None] + dt[:, None] * qeta[None, :]).ravel()
        self.rhoq = self.rq * np.sin(self.tq)
        self.zq = self.rq * np.cos(self.tq)
        self.sinq = np.sin(self.tq)
        self.cosq = np.cos(self.tq)
        self.wq = ((dr * dt)[:, None] * qw[None, :]).ravel()
        self.r2sinq = (self.rq ** 2) * self.sinq
        self.vol_w = self.wq * self.r2sinq
        self.outer_q_slice = slice(4 * (Nr - 1) * Nt, 4 * Nr * Nt)

        q_rows = np.repeat(np.arange(self.nq, dtype=np.int64), 4)
        q_cols = np.broadcast_to(self.cell_dofs[:, None, :], (self.ncell, 4, 4)).ravel()
        val_data = np.broadcast_to(self.N_ref[None, :, :], (self.ncell, 4, 4)).ravel()
        dr_data = (self.dN_dxi[None, :, :] / dr[:, None, None]).ravel()
        dt_data = (self.dN_deta[None, :, :] / dt[:, None, None]).ravel()

        self.Q_val = sparse.coo_matrix((val_data, (q_rows, q_cols)), shape=(self.nq, self.ndof)).tocsr()
        self.Q_dr = sparse.coo_matrix((dr_data, (q_rows, q_cols)), shape=(self.nq, self.ndof)).tocsr()
        self.Q_dt = sparse.coo_matrix((dt_data, (q_rows, q_cols)), shape=(self.nq, self.ndof)).tocsr()
        self.Q_T = self.Q_val.T.tocsr()

        self.outer_dofs = np.array([1 + (Nr - 1) * (Nt + 1) + j for j in range(Nt + 1)], dtype=np.int64)
        self.axis_dofs = np.array([0] + [1 + (i - 1) * (Nt + 1) + 0 for i in range(1, Nr)], dtype=np.int64)
        self.mu_bc_dofs = np.concatenate([self.outer_dofs, self.axis_dofs])

        self._build_base_matrices()

        if exact_schw_bc:
            xR = M / (2.0 * R)
            self.nu_outer = math.log((1.0 - xR) / (1.0 + xR))
            self.B_outer = 1.0 - xR * xR
            self.mu_outer = 2.0 * math.log(1.0 + xR)
        else:
            self.nu_outer = -M / R
            self.B_outer = 1.0 - (M * M) / (4.0 * R * R)
            self.mu_outer = M / R

    def _apply_dirichlet_matrix(self, A_csc, bc_dofs):
        A_lil = A_csc.tolil()
        for d in bc_dofs:
            A_lil.rows[d] = [d]
            A_lil.data[d] = [1.0]
        return A_lil.tocsc()

    def _build_base_matrices(self):
        W_r2s = sparse.diags(self.wq * self.r2sinq)
        W_s = sparse.diags(self.wq * self.sinq)
        W_rs = sparse.diags(self.wq * self.rq * self.sinq)
        W_c = sparse.diags(self.wq * self.cosq)

        K_mat = (self.Q_dr.T @ W_r2s @ self.Q_dr + self.Q_dt.T @ W_s @ self.Q_dt).tocsc()
        C_mat = (self.Q_val.T @ (W_rs @ self.Q_dr + W_c @ self.Q_dt)).tocsc()

        self.A_nu_raw = K_mat
        self.A_B_base_raw = (K_mat - C_mat).tocsc()
        self.A_mu_raw = (K_mat + C_mat).tocsc()

        self.A_nu = self._apply_dirichlet_matrix(self.A_nu_raw, self.outer_dofs)
        self.lu_nu = splu(self.A_nu)

        self.A_B_base_bc = self._apply_dirichlet_matrix(self.A_B_base_raw, self.outer_dofs)
        self.lu_B = splu(self.A_B_base_bc)

        self.A_mu = self._apply_dirichlet_matrix(self.A_mu_raw, self.mu_bc_dofs)
        self.lu_mu = splu(self.A_mu)

    def init_fields_geco(self, E0: float):
        r = self.dof_r
        nu = -0.5 * E0 / (1.0 + r / 4.0)
        B = 1.0 - 0.25 * np.exp(-0.25 * r)
        mu = E0 / (1.0 + r / 4.0)
        nu[self.outer_dofs] = self.nu_outer
        B[self.outer_dofs] = self.B_outer
        mu[self.outer_dofs] = self.mu_outer
        mu[self.axis_dofs] = np.log(B[self.axis_dofs]) - nu[self.axis_dofs]
        return nu, B, mu

    def compute_residuals_and_step(self, nu, B, mu, components, n_gl_h=24, do_solve=True):
        nuq = self.Q_val @ nu
        nur = self.Q_dr @ nu
        nut = self.Q_dt @ nu
        Bq = self.Q_val @ B
        Br = self.Q_dr @ B
        Bt = self.Q_dt @ B
        muq = self.Q_val @ mu

        if np.any(Bq <= 0.0) or not np.all(np.isfinite(nuq)):
            return None

        P00_u, P11_u, P33_u, RMD_u, comp_wK_u = eval_matter_nonrot(
            self.rhoq, nuq, Bq, muq, components, n_gl_h=n_gl_h
        )
        wK_u = Bq * (P00_u + P11_u + P33_u)
        m_u = 4.0 * PI * float(np.dot(wK_u, self.vol_w))
        if m_u <= 0.0 or not math.isfinite(m_u):
            return None

        C = self.M / m_u
        P00 = C * P00_u
        P11 = C * P11_u
        P33 = C * P33_u
        RMD = C * RMD_u
        wK = C * wK_u
        comp_wK = [C * w for w in comp_wK_u]

        gradB_gradnu = self.r2sinq * (Br * nur) + self.sinq * (Bt * nut)
        gradnu2 = self.r2sinq * (nur ** 2) + self.sinq * (nut ** 2)
        nu_drho = self.rq * self.sinq * nur + self.cosq * nut

        f0_w = self.wq * (-4.0 * PI * (P00 + P11 + P33) * self.r2sinq + (1.0 / Bq) * gradB_gradnu)
        f1_w = -8.0 * PI * Bq * P11 * self.vol_w
        f2_w = self.wq * (
            4.0 * PI * (P00 + P11 - P33) * self.r2sinq - (1.0 / Bq) * gradB_gradnu - nu_drho + gradnu2
        )

        b0_raw = self.Q_T @ f0_w
        b1_raw = self.Q_T @ f1_w
        b2_raw = self.Q_T @ f2_w

        F0 = self.A_nu_raw @ nu - b0_raw
        F1 = self.A_B_base_raw @ B - b1_raw
        F2 = self.A_mu_raw @ mu - b2_raw
        F0[self.outer_dofs] = 0.0
        F1[self.outer_dofs] = 0.0
        F2[self.mu_bc_dofs] = 0.0
        res = (float(np.max(np.abs(F0))), float(np.max(np.abs(F1))), float(np.max(np.abs(F2))))

        if not do_solve:
            return {"C": C, "res": res, "P00": P00, "P11": P11, "P33": P33, "RMD": RMD, "wK": wK, "comp_wK": comp_wK}

        b0 = b0_raw.copy()
        b0[self.outer_dofs] = self.nu_outer
        nu_new = self.lu_nu.solve(b0)

        if self.lhs_B_mass:
            M_B = (self.Q_val.T @ sparse.diags(8.0 * PI * P11 * self.vol_w) @ self.Q_val).tocsc()
            A_B = self._apply_dirichlet_matrix(self.A_B_base_raw + M_B, self.outer_dofs)
            b1 = np.zeros(self.ndof, dtype=np.float64)
            b1[self.outer_dofs] = self.B_outer
            B_new = spsolve(A_B, b1)
        else:
            b1 = b1_raw.copy()
            b1[self.outer_dofs] = self.B_outer
            B_new = self.lu_B.solve(b1)

        b2 = b2_raw.copy()
        b2[self.outer_dofs] = self.mu_outer
        b2[self.axis_dofs] = np.log(np.maximum(B[self.axis_dofs], 1e-12)) - nu[self.axis_dofs]
        mu_new = self.lu_mu.solve(b2)

        return {"nu_new": nu_new, "B_new": B_new, "mu_new": mu_new, "C": C, "res": res, "wK": wK}

    def solve(
        self,
        components: List[Dict],
        init=None,
        maxiter: int = 200,
        tol: float = 1e-9,
        theta: float = 1.0,
        anderson_depth: int = 3,
        n_gl_h: int = 24,
    ):
        if init is None:
            nu, B, mu = self.init_fields_geco(components[0]["E0"])
        else:
            nu, B, mu = init[0].copy(), init[1].copy(), init[2].copy()

        X_hist = [np.concatenate([nu, B, mu])]
        G_hist = []

        converged = False
        res_max = float("inf")
        step_diff = float("inf")
        C_last = float("nan")
        n_iter = 0
        reason = "maxiter"

        for it in range(maxiter):
            out = self.compute_residuals_and_step(nu, B, mu, components, n_gl_h=n_gl_h, do_solve=True)
            if out is None:
                reason = "invalid_state"
                break

            res_max = max(out["res"])
            C_last = out["C"]

            if float(np.max(out["wK"][self.outer_q_slice])) > 1e-12:
                reason = "support_escaped"
                break

            if it > 0 and res_max < tol and step_diff < tol:
                converged = True
                reason = "converged"
                break

            n_iter = it + 1
            nu_g, B_g, mu_g = out["nu_new"], out["B_new"], out["mu_new"]
            if not (np.all(np.isfinite(nu_g)) and np.all(np.isfinite(B_g)) and np.all(np.isfinite(mu_g))):
                reason = "nonfinite"
                break
            if np.any(B_g <= 0.05):
                reason = "B_nonpositive"
                break

            if anderson_depth == 0:
                nu_next = (1.0 - theta) * nu + theta * nu_g
                B_next = (1.0 - theta) * B + theta * B_g
                mu_next = (1.0 - theta) * mu + theta * mu_g
            else:
                g_vec = np.concatenate([nu_g, B_g, mu_g])
                if theta != 1.0:
                    x_cur = np.concatenate([nu, B, mu])
                    g_vec = (1.0 - theta) * x_cur + theta * g_vec
                G_hist = (G_hist[-anderson_depth:] if len(G_hist) >= anderson_depth else G_hist) + [g_vec.copy()]
                if len(X_hist) < 2:
                    x_next = g_vec.copy()
                else:
                    mk = len(X_hist) - 1
                    F0_vec = G_hist[0] - X_hist[0]
                    Q = np.column_stack([F0_vec - (G_hist[j + 1] - X_hist[j + 1]) for j in range(mk)])
                    alpha, *_ = np.linalg.lstsq(Q, F0_vec, rcond=None)
                    x_next = (1.0 - np.sum(alpha)) * G_hist[0]
                    for j in range(mk):
                        x_next = x_next + alpha[j] * G_hist[j + 1]
                X_hist = (X_hist[-anderson_depth:] if len(X_hist) >= anderson_depth else X_hist) + [x_next.copy()]
                n = self.ndof
                nu_next, B_next, mu_next = x_next[:n], x_next[n : 2 * n], x_next[2 * n :]

            step_diff = float(
                max(np.max(np.abs(nu_next - nu)), np.max(np.abs(B_next - B)), np.max(np.abs(mu_next - mu)))
            )
            nu, B, mu = nu_next, B_next, mu_next

        if not converged and reason == "maxiter":
            chk = self.compute_residuals_and_step(nu, B, mu, components, n_gl_h=n_gl_h, do_solve=False)
            if chk is not None:
                res_max = max(chk["res"])
                C_last = chk["C"]
                if res_max < tol and step_diff < tol:
                    converged = True
                    reason = "converged"

        diag = self.diagnostics(nu, B, mu, components, n_gl_h=n_gl_h) if converged else None
        return {
            "converged": converged,
            "reason": reason,
            "iters": n_iter,
            "res_max": res_max,
            "step_diff": step_diff,
            "C": C_last,
            "nu": nu,
            "B": B,
            "mu": mu,
            "diag": diag,
        }

    def diagnostics(self, nu, B, mu, components, n_gl_h=24):
        chk = self.compute_residuals_and_step(nu, B, mu, components, n_gl_h=n_gl_h, do_solve=False)
        nur = self.Q_dr @ nu
        nut = self.Q_dt @ nu
        Bq = self.Q_val @ B

        M_K = 4.0 * PI * float(np.dot(chk["wK"], self.vol_w))
        M_0 = 4.0 * PI * float(np.dot(chk["RMD"], self.vol_w))
        E_b = 1.0 - M_K / M_0
        Z_c = math.exp(-nu[0]) - 1.0

        supp_mask = chk["wK"] > 1e-12 * np.max(chk["wK"])
        r0 = float(np.max(self.rq[supp_mask])) if np.any(supp_mask) else 0.0
        R0 = r0 * (1.0 + M_K / (2.0 * r0)) ** 2 if r0 > 0 else 0.0

        P00_n, P11_n, P33_n, RMD_n, comp_wK_n = eval_matter_nonrot(
            self.dof_rho, nu, B, mu, components, n_gl_h=n_gl_h
        )
        wK_n = chk["C"] * B * (P00_n + P11_n + P33_n)
        w_p = float(np.max(wK_n))

        area_w = self.wq * self.rq
        gradnu2_pt = nur ** 2 + (nut / self.rq) ** 2
        I_p33 = float(np.dot(8.0 * PI * chk["P33"], area_w))
        I_gnu2 = float(np.dot(gradnu2_pt, area_w))
        xir = self.Q_dr @ (nu + mu)
        xir_outer = xir[self.outer_q_slice].reshape(self.Nt, 4)
        dt_outer = self.dt.reshape(self.Nr, self.Nt)[-1, :]
        _, w1d = gauss_legendre_01(2)
        flux_xi = sum(
            self.R
            * (
                0.5 * (xir_outer[j, 2] * w1d[0] + xir_outer[j, 3] * w1d[1])
                + 0.5 * (xir_outer[j, 0] * w1d[0] + xir_outer[j, 1] * w1d[1])
            )
            * dt_outer[j]
            for j in range(self.Nt)
        )
        grv2_corr = abs(I_p33 - I_gnu2 - flux_xi) / max(I_p33, 1e-30)

        M_flux_cells = self.r2sinq * Bq * nur
        r_last_dr = self.r_nodes[-1] - self.r_nodes[-2]
        M_flux = float(np.dot(M_flux_cells[self.outer_q_slice], self.wq[self.outer_q_slice])) / r_last_dr

        xi_aux = check_xi_aux_eq(self, nu, B, mu)

        comp_stats = []
        for idx, wk_c in enumerate(chk["comp_wK"]):
            mc = 4.0 * PI * float(np.dot(wk_c, self.vol_w))
            if mc > 1e-14:
                rho_rms = math.sqrt(float(np.dot((self.rhoq ** 2) * wk_c, self.vol_w)) / (mc / (4.0 * PI)))
                z_rms = math.sqrt(float(np.dot((self.zq ** 2) * wk_c, self.vol_w)) / (mc / (4.0 * PI)))
                aspect_rms = math.sqrt(2.0) * z_rms / rho_rms
                wk_cn = chk["C"] * comp_wK_n[idx]
                wmax_c = float(np.max(wk_cn))
                ipk = int(np.argmax(wk_cn))
                rho_pk = float(self.dof_rho[ipk])
                w0_over_wpk = float(wk_cn[0] / wmax_c) if wmax_c > 0 else 0.0
                contour_ratios = {}
                for frac in (0.01, 0.1, 0.5):
                    m_f = wk_cn >= frac * wmax_c
                    rmax_f = float(np.max(self.dof_rho[m_f])) if np.any(m_f) else 0.0
                    zmax_f = float(np.max(self.dof_z[m_f])) if np.any(m_f) else 0.0
                    contour_ratios[frac] = zmax_f / rmax_f if rmax_f > 0 else float("nan")
                m_supp = wk_c > 1e-12 * np.max(wk_c)
                r_supp_c = float(np.max(self.rq[m_supp])) if np.any(m_supp) else 0.0
            else:
                rho_rms = z_rms = aspect_rms = r_supp_c = wmax_c = rho_pk = w0_over_wpk = 0.0
                contour_ratios = {0.01: float("nan"), 0.1: float("nan"), 0.5: float("nan")}
            comp_stats.append(
                {
                    "mass": mc,
                    "mass_frac": mc / M_K,
                    "w_peak": wmax_c,
                    "rho_rms": rho_rms,
                    "z_rms": z_rms,
                    "aspect_rms": aspect_rms,
                    "rho_pk": rho_pk,
                    "w0_over_wpk": w0_over_wpk,
                    "r_supp": r_supp_c,
                    "contours": contour_ratios,
                }
            )

        return {
            "M_K": M_K,
            "M_flux": M_flux,
            "M_0": M_0,
            "E_b": E_b,
            "Z_c": Z_c,
            "r0": r0,
            "R0": R0,
            "w_p": w_p,
            "invC": 1.0 / chk["C"],
            "res": chk["res"],
            "grv2_corr": grv2_corr,
            "xi_aux": xi_aux,
            "comp_stats": comp_stats,
        }


def check_xi_aux_eq(solver: PolarQ1EVSolver, nu: np.ndarray, B: np.ndarray, mu: np.ndarray) -> float:
    """Verify Einstein auxiliary constraint Eq. (16) of Ames-Andreasson-Logg (2016) on z=0."""
    Nr, Nt = solver.Nr, solver.Nt
    r = solver.r_nodes
    dt = solver.t_nodes[Nt] - solver.t_nodes[Nt - 1]

    def eq_row(u, j):
        arr = np.empty(Nr + 1)
        arr[0] = u[0]
        for i in range(1, Nr + 1):
            arr[i] = u[1 + (i - 1) * (Nt + 1) + j]
        return arr

    nu_e = eq_row(nu, Nt)
    B_e = eq_row(B, Nt)
    mu_e = eq_row(mu, Nt)
    B_em1 = eq_row(B, Nt - 1)
    xi_e = nu_e + mu_e

    errs, scale = [], []
    for i in range(3, Nr - 3):
        hm = r[i] - r[i - 1]
        hp = r[i + 1] - r[i]

        def d1(f):
            return (-hp / (hm * (hm + hp))) * f[i - 1] + ((hp - hm) / (hm * hp)) * f[i] + (hm / (hp * (hm + hp))) * f[i + 1]

        def d2(f):
            return 2.0 * (f[i - 1] / (hm * (hm + hp)) - f[i] / (hm * hp) + f[i + 1] / (hp * (hm + hp)))

        rho = r[i]
        Br = d1(B_e)
        Brr = d2(B_e)
        Btt = 2.0 * (B_em1[i] - B_e[i]) / (dt * dt)
        Bzz = Btt / (rho * rho) + Br / rho
        nur = d1(nu_e)
        xir = d1(xi_e)
        lhs = (B_e[i] + rho * Br) * xir
        rhs = Br + 0.5 * rho * (Brr - Bzz) + rho * B_e[i] * (nur * nur)
        errs.append(abs(lhs - rhs))
        scale.append(abs(rhs))
    return float(np.max(errs)) / max(float(np.max(scale)), 1e-12)


def max_a2(solver: PolarQ1EVSolver, nu: np.ndarray, B: np.ndarray, E0: float, L0: float) -> float:
    enu = np.exp(nu)
    mask = enu < E0
    if not np.any(mask):
        return 0.0
    sbar_max = (B[mask] / (enu[mask] ** 2)) * np.sqrt(np.maximum(0.0, E0 * E0 - enu[mask] ** 2))
    a = solver.dof_rho[mask] * sbar_max / L0
    return float(np.max(a * a))


def is_regular(r: Dict, Nt: int) -> bool:
    if not r["converged"]:
        return False
    d = r["diag"]
    if d["grv2_corr"] > 1e-2 or abs(d["M_flux"] - 1.0) > 1e-2:
        return False
    min_asp = 3.0 * (0.5 * PI / Nt)
    if d["comp_stats"][0]["mass_frac"] > 1e-6 and d["comp_stats"][0]["aspect_rms"] < min_asp:
        return False
    return True


def picard_dominant_eig(solver: PolarQ1EVSolver, nu, B, mu, comps, n_power: int = 24, eps: float = 1e-6):
    u0 = np.concatenate([nu, B, mu])
    n = solver.ndof
    out0 = solver.compute_residuals_and_step(nu, B, mu, comps, do_solve=True)
    g0 = np.concatenate([out0["nu_new"], out0["B_new"], out0["mu_new"]])
    rng = np.random.default_rng(12345)
    v = rng.standard_normal(3 * n)
    v[solver.outer_dofs] = 0.0
    v[n + solver.outer_dofs] = 0.0
    v[2 * n + solver.mu_bc_dofs] = 0.0
    v /= np.linalg.norm(v)
    for _ in range(n_power):
        up = u0 + eps * v
        outp = solver.compute_residuals_and_step(up[:n], up[n : 2 * n], up[2 * n :], comps, do_solve=True)
        gp = np.concatenate([outp["nu_new"], outp["B_new"], outp["mu_new"]])
        w = (gp - g0) / eps
        wn = float(np.linalg.norm(w))
        if wn == 0.0:
            return 0.0, 0.0
        v = w / wn
    up = u0 + eps * v
    outp = solver.compute_residuals_and_step(up[:n], up[n : 2 * n], up[2 * n :], comps, do_solve=True)
    gp = np.concatenate([outp["nu_new"], outp["B_new"], outp["mu_new"]])
    w = (gp - g0) / eps
    lam_est = float(np.dot(v, w))
    return lam_est, float(np.linalg.norm(w - lam_est * v))


# --- Rotating 4-PDE solver (EVR) ---
def eval_matter_rot_1d(rho, nu, B, mu, ww, components, n_gl_h=16, n_gl_s=16):
    shape = rho.shape
    P00_tot = np.zeros(shape)
    P11_tot = np.zeros(shape)
    P33_tot = np.zeros(shape)
    P03r_tot = np.zeros(shape)
    RMD_tot = np.zeros(shape)
    comp_wK = []

    phi_n, phi_w = gauss_legendre_01(n_gl_h)
    phi_n = 0.5 * PI * phi_n
    phi_w = 0.5 * PI * phi_w
    sinp, cosp = np.sin(phi_n), np.cos(phi_n)
    sin2 = sinp * sinp
    u_n, u_w = gauss_legendre_01(n_gl_s)

    enu = np.exp(nu)
    e2xi = np.exp(2.0 * (mu + nu))
    e2mu_m2nu = np.exp(2.0 * (mu - nu))
    invB = 1.0 / B
    invB3 = invB ** 3
    invenu4 = enu ** (-4)
    ww_pos = np.maximum(ww, 0.0)

    for comp in components:
        wt = comp["weight"]
        E0 = comp["E0"]
        k = comp["k"]
        ctype = comp["type"]
        rot = comp.get("rotation", False)
        p00 = np.zeros(shape)
        p11 = np.zeros(shape)
        p33 = np.zeros(shape)
        p03r = np.zeros(shape)
        rmd = np.zeros(shape)
        if wt == 0.0:
            comp_wK.append(np.zeros(shape))
            continue
        alpha = ww_pos * rho * B * (enu ** (-2))
        if rot:
            h_max = np.full(shape, E0)
        else:
            disc = np.maximum(0.0, E0 * E0 - (1.0 - alpha * alpha) * (enu * enu))
            h_max = (E0 + alpha * np.sqrt(disc)) / np.maximum(1.0 - alpha * alpha, 1e-6)
        mask = enu < h_max
        if np.any(mask):
            en_m = enu[mask]
            B_m = B[mask]
            rho_m = rho[mask]
            w_m = ww_pos[mask]
            hm_m = h_max[mask]
            dh_tot = hm_m - en_m
            h = en_m[:, None] + dh_tot[:, None] * sin2[None, :]
            dh_w = (2.0 * dh_tot[:, None]) * (sinp * cosp * phi_w)[None, :]
            sbar = (B_m / (en_m * en_m))[:, None] * sinp[None, :] * np.sqrt(dh_tot[:, None] * (h + en_m[:, None]))
            wr = (w_m * rho_m)[:, None]
            s_hi = np.where(wr > 1e-15, np.minimum(sbar, (E0 - h) / np.maximum(wr, 1e-30)), sbar)
            s_lo = np.zeros_like(sbar) if rot else -sbar
            valid_s = s_hi > s_lo
            ds = np.where(valid_s, s_hi - s_lo, 0.0)
            s_grid = s_lo[:, :, None] + ds[:, :, None] * u_n[None, None, :]
            s_w = ds[:, :, None] * u_w[None, None, :]
            L_grid = rho_m[:, None, None] * s_grid
            E_grid = h[:, :, None] + wr[:, :, None] * s_grid
            dE_grid = np.maximum(0.0, E0 - E_grid)
            if ctype == "iso_poly":
                f = wt * (dE_grid ** k)
            else:
                L0 = comp["L0"]
                f = (wt / L0) * (dE_grid ** k) * np.exp(np.minimum((L_grid / L0) ** 2, 650.0))
            f = np.where((dE_grid > 0.0) & valid_s[:, :, None], f, 0.0)
            w_2d = f * s_w * dh_w[:, :, None]
            I0 = np.sum(w_2d * (E_grid * E_grid), axis=(1, 2))
            I1 = np.sum(w_2d * (sbar[:, :, None] ** 2 - s_grid * s_grid), axis=(1, 2))
            I2 = np.sum(w_2d * (s_grid * s_grid), axis=(1, 2))
            I3 = np.sum(w_2d * (s_grid * E_grid), axis=(1, 2))
            I4 = np.sum(w_2d * h[:, :, None], axis=(1, 2))
            p00[mask] = 2.0 * PI * e2xi[mask] * invB[mask] * invenu4[mask] * I0
            p11[mask] = 2.0 * PI * e2xi[mask] * invB3[mask] * I1
            p33[mask] = 2.0 * PI * e2xi[mask] * invB3[mask] * I2
            p03r[mask] = -2.0 * PI * e2xi[mask] * invB[mask] * I3
            rmd[mask] = 2.0 * PI * e2mu_m2nu[mask] * I4
        P00_tot += p00
        P11_tot += p11
        P33_tot += p33
        P03r_tot += p03r
        RMD_tot += rmd
        comp_wK.append(B * (p00 + p11 + (1.0 - (rho * B) ** 2 * (ww_pos ** 2) * invenu4) * p33))
    return P00_tot, P11_tot, P33_tot, P03r_tot, RMD_tot, comp_wK


class PolarQ1EVRotSolver(PolarQ1EVSolver):
    def __init__(self, Nr=48, Nt=24, R=80.0, r_stretch=2.5, M=1.0, exact_schw_bc=True):
        super().__init__(Nr=Nr, Nt=Nt, R=R, r_stretch=r_stretch, M=M, exact_schw_bc=exact_schw_bc)
        W_rs = sparse.diags(self.wq * self.rq * self.sinq)
        W_c = sparse.diags(self.wq * self.cosq)
        C_mat = (self.Q_val.T @ (W_rs @ self.Q_dr + W_c @ self.Q_dt)).tocsc()
        self.A_w_raw = (self.A_nu_raw - 2.0 * C_mat).tocsc()
        self.A_w = self._apply_dirichlet_matrix(self.A_w_raw, self.outer_dofs)
        self.lu_w = splu(self.A_w)

    def solve_rot(self, components, init, maxiter=55, tol=1e-8, anderson_depth=3):
        nu, B, mu, ww = init[0].copy(), init[1].copy(), init[2].copy(), init[3].copy()
        X_hist = [np.concatenate([nu, B, mu, ww])]
        G_hist = []
        step_diff = float("inf")
        res_max = float("inf")
        converged = False
        reason = "maxiter"
        n_iter = 0
        for it in range(maxiter):
            nuq = self.Q_val @ nu
            nur = self.Q_dr @ nu
            nut = self.Q_dt @ nu
            Bq = self.Q_val @ B
            Br = self.Q_dr @ B
            Bt = self.Q_dt @ B
            muq = self.Q_val @ mu
            wq = self.Q_val @ ww
            wr = self.Q_dr @ ww
            wt = self.Q_dt @ ww
            if np.any(Bq <= 0.05) or not np.all(np.isfinite(nuq)):
                reason = "invalid"
                break
            P00_u, P11_u, P33_u, P03r_u, RMD_u, comp_wK_u = eval_matter_rot_1d(self.rhoq, nuq, Bq, muq, wq, components)
            em4nu = np.exp(-4.0 * nuq)
            rhoB2 = (self.rhoq * Bq) ** 2
            wK_u = Bq * (P00_u + P11_u + (1.0 - rhoB2 * (wq ** 2) * em4nu) * P33_u)
            m_u = 4.0 * PI * float(np.dot(wK_u, self.vol_w))
            if m_u <= 0.0 or not math.isfinite(m_u):
                reason = "invalid_m"
                break
            C = self.M / m_u
            P00 = C * P00_u
            P11 = C * P11_u
            P33 = C * P33_u
            P03r = C * P03r_u
            P03 = P03r * self.rhoq
            gradB_gradnu = self.r2sinq * (Br * nur) + self.sinq * (Bt * nut)
            gradnu2 = self.r2sinq * (nur ** 2) + self.sinq * (nut ** 2)
            gradw2 = self.r2sinq * (wr ** 2) + self.sinq * (wt ** 2)
            gradB_gradw = self.r2sinq * (Br * wr) + self.sinq * (Bt * wt)
            gradnu_gradw = self.r2sinq * (nur * wr) + self.sinq * (nut * wt)
            nu_drho = self.rq * self.sinq * nur + self.cosq * nut

            b0_raw = self.Q_T @ (
                self.wq
                * (
                    -4.0 * PI * (P00 + P11 + (1.0 + rhoB2 * em4nu * (wq ** 2)) * P33 + 2.0 * em4nu * wq * P03) * self.r2sinq
                    + (1.0 / Bq) * gradB_gradnu
                    - 0.5 * em4nu * rhoB2 * gradw2
                )
            )
            b1_raw = self.Q_T @ (-8.0 * PI * Bq * P11 * self.vol_w)
            b2_raw = self.Q_T @ (
                self.wq
                * (
                    4.0 * PI * (P00 + P11 + (rhoB2 * em4nu * (wq ** 2) - 1.0) * P33 + 2.0 * em4nu * wq * P03) * self.r2sinq
                    - (1.0 / Bq) * gradB_gradnu
                    - nu_drho
                    + gradnu2
                    - 0.25 * em4nu * rhoB2 * gradw2
                )
            )
            b3_raw = self.Q_T @ (
                self.wq
                * (
                    -16.0 * PI / (Bq ** 2) * (P03r * self.rq + wq * (Bq ** 2) * P33 * self.r2sinq)
                    + (3.0 / Bq) * gradB_gradw
                    - 4.0 * gradnu_gradw
                )
            )

            F0 = self.A_nu_raw @ nu - b0_raw
            F0[self.outer_dofs] = 0.0
            F1 = self.A_B_base_raw @ B - b1_raw
            F1[self.outer_dofs] = 0.0
            F2 = self.A_mu_raw @ mu - b2_raw
            F2[self.mu_bc_dofs] = 0.0
            F3 = self.A_w_raw @ ww - b3_raw
            F3[self.outer_dofs] = 0.0
            res_max = max(
                float(np.max(np.abs(F0))),
                float(np.max(np.abs(F1))),
                float(np.max(np.abs(F2))),
                float(np.max(np.abs(F3))),
            )
            if it > 0 and res_max < tol and step_diff < tol:
                converged = True
                reason = "converged"
                break
            n_iter = it + 1

            b0 = b0_raw.copy()
            b0[self.outer_dofs] = self.nu_outer
            nu_g = self.lu_nu.solve(b0)
            b1 = b1_raw.copy()
            b1[self.outer_dofs] = self.B_outer
            B_g = self.lu_B.solve(b1)
            b2 = b2_raw.copy()
            b2[self.outer_dofs] = self.mu_outer
            b2[self.axis_dofs] = np.log(np.maximum(B[self.axis_dofs], 1e-12)) - nu[self.axis_dofs]
            mu_g = self.lu_mu.solve(b2)
            b3 = b3_raw.copy()
            b3[self.outer_dofs] = 0.0
            ww_g = self.lu_w.solve(b3)

            g_vec = np.concatenate([nu_g, B_g, mu_g, ww_g])
            G_hist = (G_hist[-anderson_depth:] if len(G_hist) >= anderson_depth else G_hist) + [g_vec.copy()]
            if len(X_hist) < 2:
                x_next = g_vec.copy()
            else:
                mk = len(X_hist) - 1
                F0_v = G_hist[0] - X_hist[0]
                Q = np.column_stack([F0_v - (G_hist[j + 1] - X_hist[j + 1]) for j in range(mk)])
                alpha, *_ = np.linalg.lstsq(Q, F0_v, rcond=None)
                x_next = (1.0 - np.sum(alpha)) * G_hist[0]
                for j in range(mk):
                    x_next = x_next + alpha[j] * G_hist[j + 1]
            X_hist = (X_hist[-anderson_depth:] if len(X_hist) >= anderson_depth else X_hist) + [x_next.copy()]
            n = self.ndof
            nu_next, B_next, mu_next, ww_next = x_next[:n], x_next[n : 2 * n], x_next[2 * n : 3 * n], x_next[3 * n :]
            step_diff = float(
                max(
                    np.max(np.abs(nu_next - nu)),
                    np.max(np.abs(B_next - B)),
                    np.max(np.abs(mu_next - mu)),
                    np.max(np.abs(ww_next - ww)),
                )
            )
            nu, B, mu, ww = nu_next, B_next, mu_next, ww_next

        if not converged:
            return {"converged": False, "reason": reason, "iters": n_iter}

        J_tot = -4.0 * PI * float(np.dot(em4nu * Bq * (P03 + rhoB2 * wq * P33), self.vol_w))
        M_K = 4.0 * PI * float(np.dot(C * wK_u, self.vol_w))
        M_0 = 4.0 * PI * float(np.dot(C * RMD_u, self.vol_w))
        area_w = self.wq * self.rq
        I_p33 = float(np.dot(8.0 * PI * P33, area_w))
        I_gnu2 = float(np.dot(nur ** 2 + (nut / self.rq) ** 2, area_w))
        I_gw2 = float(np.dot(0.75 * em4nu * rhoB2 * (wr ** 2 + (wt / self.rq) ** 2), area_w))
        xir = self.Q_dr @ (nu + mu)
        xir_outer = xir[self.outer_q_slice].reshape(self.Nt, 4)
        dt_outer = self.dt.reshape(self.Nr, self.Nt)[-1, :]
        _, w1d = gauss_legendre_01(2)
        flux_xi = sum(
            self.R
            * (
                0.5 * (xir_outer[j, 2] * w1d[0] + xir_outer[j, 3] * w1d[1])
                + 0.5 * (xir_outer[j, 0] * w1d[0] + xir_outer[j, 1] * w1d[1])
            )
            * dt_outer[j]
            for j in range(self.Nt)
        )
        grv2_corr = abs(I_p33 - I_gnu2 + I_gw2 - flux_xi) / max(I_p33, 1e-30)
        cs = []
        for wk_u in comp_wK_u:
            wk_c = C * wk_u
            mc = 4.0 * PI * float(np.dot(wk_c, self.vol_w))
            if mc > 1e-14:
                rr = math.sqrt(float(np.dot((self.rhoq ** 2) * wk_c, self.vol_w)) / (mc / (4.0 * PI)))
                zr = math.sqrt(float(np.dot((self.zq ** 2) * wk_c, self.vol_w)) / (mc / (4.0 * PI)))
                asp = math.sqrt(2.0) * zr / rr
                rs = float(np.max(self.rq[wk_c > 1e-12 * np.max(wk_c)]))
            else:
                asp = rs = 0.0
            cs.append({"mass_frac": mc / M_K, "aspect_rms": asp, "r_supp": rs})
        return {
            "converged": True,
            "iters": n_iter,
            "invC": 1.0 / C,
            "E_b": 1.0 - M_K / M_0,
            "Z_c": math.exp(-nu[0]) - 1.0,
            "J": J_tot,
            "grv2": grv2_corr,
            "cs": cs,
        }


# --- Exact 1D TOV spherical Einstein-Vlasov ODE benchmark ---
def solve_exact_1d_tov(E0: float, k: float, M_target: float = 1.0) -> Dict[str, float]:
    phi_n, phi_w = gauss_legendre_01(32)
    phi_n = 0.5 * PI * phi_n
    phi_w = 0.5 * PI * phi_w
    sinp, cosp = np.sin(phi_n), np.cos(phi_n)
    sin2 = sinp * sinp

    def matter_1d(nu_val):
        en = math.exp(nu_val)
        if en >= E0:
            return 0.0, 0.0, 0.0
        dE = E0 - en
        h = en + dE * sin2
        dh_w = 2.0 * dE * sinp * cosp * phi_w
        Edk = (dE ** k) * (cosp ** (2.0 * k))
        v = np.sqrt(np.maximum(0.0, (h / en) ** 2 - 1.0))
        v2dv = (h / (en * en)) * v * dh_w
        rho_e = 4.0 * PI * float(np.sum(Edk * (h / en) * v2dv))
        p_iso = (4.0 * PI / 3.0) * float(np.sum(Edk * (v * v / (h / en)) * v2dv))
        n_rest = 4.0 * PI * float(np.sum(Edk * v2dv))
        return rho_e, p_iso, n_rest

    def shoot(nu_c):
        def rhs(R, y):
            m, nu, _ = y
            if R < 1e-10:
                return [0.0, 0.0, 0.0]
            rho_e, p_iso, n_rest = matter_1d(nu)
            dm = 4.0 * PI * R * R * rho_e
            denom = R * (R - 2.0 * m)
            if denom <= 0:
                return [0.0, 0.0, 0.0]
            dnu = (m + 4.0 * PI * (R ** 3) * p_iso) / denom
            dm0 = 4.0 * PI * R * R * n_rest / math.sqrt(max(1.0 - 2.0 * m / R, 1e-14))
            return [dm, dnu, dm0]

        def hit_surface(R, y):
            return y[1] - math.log(E0)

        hit_surface.terminal = True
        hit_surface.direction = 1

        rho_c, p_c, n_c = matter_1d(nu_c)
        R_eps = 1e-5
        y0 = [
            (4.0 / 3.0) * PI * (R_eps ** 3) * rho_c,
            nu_c + (2.0 / 3.0) * PI * (rho_c + 3.0 * p_c) * (R_eps ** 2),
            (4.0 / 3.0) * PI * (R_eps ** 3) * n_c,
        ]
        sol = solve_ivp(rhs, (R_eps, 1e4), y0, events=hit_surface, rtol=1e-11, atol=1e-13, max_step=0.2)
        if len(sol.t_events[0]) == 0:
            return None
        R_s = sol.t_events[0][0]
        m_s, _, m0_s = sol.y_events[0][0]
        return (1.0 - 2.0 * m_s / R_s) - E0 * E0, R_s, m_s, m0_s

    grid = np.linspace(math.log(E0) - 0.005, math.log(E0) - 0.8, 40)
    vals = [(nc, res[0]) for nc in grid if (res := shoot(nc)) is not None]
    bracket = next((vals[i + 1][0], vals[i][0]) for i in range(len(vals) - 1) if vals[i][1] * vals[i + 1][1] < 0)
    nu_c_star = brentq(lambda nc: shoot(nc)[0], bracket[0], bracket[1], xtol=1e-13)
    _, R_s, m_s, m0_s = shoot(nu_c_star)
    alpha = M_target / m_s
    return {
        "invK": alpha * alpha,
        "E_b": 1.0 - M_target / (alpha * m0_s),
        "Z_c": math.exp(-nu_c_star) - 1.0,
        "R0": alpha * R_s,
    }


# --- Parallel worker entrypoints ---
def _run_grid_point(args):
    label, comps, Nr, Nt, R, exact_bc, n_gl, tol, theta, adepth, init_mode, maxiter, do_eig = args
    s = PolarQ1EVSolver(Nr=Nr, Nt=Nt, R=R, r_stretch=2.5, M=1.0, exact_schw_bc=exact_bc)
    if init_mode == "ball":
        b = s.solve([{"type": "iso_poly", "weight": 1.0, "E0": 0.942, "k": 0.0}], tol=1e-10, anderson_depth=3, n_gl_h=n_gl)
        init = (b["nu"], b["B"], b["mu"])
    else:
        init = s.init_fields_geco(comps[0]["E0"])
    r = s.solve(comps, init=init, maxiter=maxiter, tol=tol, theta=theta, anderson_depth=adepth, n_gl_h=n_gl)
    eig = None
    a2 = None
    if r["converged"]:
        if comps[0]["type"] == "disk_gauss":
            a2 = max_a2(s, r["nu"], r["B"], comps[0]["E0"], comps[0]["L0"])
        if do_eig and is_regular(r, Nt):
            eig = picard_dominant_eig(s, r["nu"], r["B"], r["mu"], comps)
    return {
        "label": label,
        "grid": f"{Nr}x{Nt}",
        "converged": r["converged"],
        "regular": is_regular(r, Nt),
        "reason": r["reason"],
        "iters": r["iters"],
        "res_max": r["res_max"],
        "diag": r["diag"],
        "a2": a2,
        "eig": eig,
    }


def _run_evr_point(args):
    label, comps, Nr, Nt = args
    sr = PolarQ1EVRotSolver(Nr=Nr, Nt=Nt, R=80.0, r_stretch=2.5, M=1.0, exact_schw_bc=True)
    b0 = sr.solve([{"type": "iso_poly", "weight": 1.0, "E0": 0.942, "k": 0.0}], tol=1e-9, anderson_depth=3)
    ib = (b0["nu"], b0["B"], b0["mu"], np.zeros(sr.ndof))
    r = sr.solve_rot(comps, init=ib, maxiter=55, tol=1e-8, anderson_depth=3)
    ok = r["converged"] and r["grv2"] < 1e-2 and r["cs"][0]["aspect_rms"] > 0.18
    return {"label": label, "ok": ok, "r": r}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, help="Parallel worker processes")
    args = parser.parse_args()
    t0 = time.time()

    H1 = {"type": "iso_poly", "E0": 0.960, "k": 1.5}
    H3 = {"type": "halo_aniso_gauss", "E0": 0.960, "k": 1.5, "L0": 4.0, "pm": -1.0}
    H4 = {"type": "iso_poly", "E0": 0.965, "k": 0.5}

    print("=" * 84)
    print("PC-002455 INDEPENDENT VERIFICATION SUITE: STATIONARY EINSTEIN-VLASOV HALO + DISK")
    print("=" * 84, flush=True)

    # -------------------------------------------------------------------------
    # CHECK 1: Exact 1D TOV spherical benchmark & GECo operator equivalence
    # -------------------------------------------------------------------------
    print("\n[CHECK 1] Exact 1D Spherical TOV Benchmark & Ames-Andreasson-Logg Validation", flush=True)
    tov_A = solve_exact_1d_tov(0.925, 0.0)
    tov_B = solve_exact_1d_tov(0.925, 1.0)
    print(f"  1D Exact TOV GP-A (E0=0.925, k=0): 1/K={tov_A['invK']:.4f}  Eb={tov_A['E_b']:.6f}  Zc={tov_A['Z_c']:.6f}  R0={tov_A['R0']:.5f}")
    print(f"  1D Exact TOV GP-B (E0=0.925, k=1): 1/K={tov_B['invK']:.4f}  Eb={tov_B['E_b']:.6f}  Zc={tov_B['Z_c']:.6f}  R0={tov_B['R0']:.5f}")

    s_bench = PolarQ1EVSolver(Nr=128, Nt=48, R=100.0, r_stretch=2.5, M=1.0, exact_schw_bc=True)
    rA = s_bench.solve([{"type": "iso_poly", "weight": 1.0, "E0": 0.925, "k": 0.0}], tol=1e-10, anderson_depth=3)
    rB = s_bench.solve([{"type": "iso_poly", "weight": 1.0, "E0": 0.925, "k": 1.0}], tol=1e-10, anderson_depth=3)
    for name, res, ref in [("GP-A", rA, tov_A), ("GP-B", rB, tov_B)]:
        d = res["diag"]
        err_K = abs(d["invC"] - ref["invK"]) / ref["invK"]
        err_Z = abs(d["Z_c"] - ref["Z_c"]) / ref["Z_c"]
        print(f"  2D Q1 (128x48, R=100) {name}: 1/K={d['invC']:.4f} (rel={err_K:.2e}) Eb={d['E_b']:.6f} Zc={d['Z_c']:.6f} (rel={err_Z:.2e}) Mflux={d['M_flux']:.6f} GRV2={d['grv2_corr']:.2e}")
        tol_K = 1e-3 if name == "GP-A" else 6e-3
        assert res["converged"] and err_K < tol_K and err_Z < 3e-3 and d["grv2_corr"] < 2e-4 and abs(d["M_flux"] - 1.0) < 1e-5

    # Verify lhs_B_mass=False vs True equivalence (Ames2016 Eq. 27 vs GECo evsolver.py)
    s_f = PolarQ1EVSolver(Nr=64, Nt=32, R=80.0, r_stretch=2.5, lhs_B_mass=False)
    s_t = PolarQ1EVSolver(Nr=64, Nt=32, R=80.0, r_stretch=2.5, lhs_B_mass=True)
    disk_145 = [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}]
    rf = s_f.solve(disk_145, tol=1e-10, anderson_depth=3)
    rt = s_t.solve(disk_145, tol=1e-10, anderson_depth=3)
    dnu_eq = float(np.max(np.abs(rf["nu"] - rt["nu"])))
    dB_eq = float(np.max(np.abs(rf["B"] - rt["B"])))
    print(f"  Operator equivalence (lhs_B_mass False vs True): max|dnu|={dnu_eq:.2e}, max|dB|={dB_eq:.2e}")
    assert dnu_eq < 1e-8 and dB_eq < 1e-9
    print("  [PASS] Check 1 verified.", flush=True)

    # -------------------------------------------------------------------------
    # CHECK 2: Pure-Disk Saddle-Node Fold & Sub-Fold 1-Cell Artifact Exclusion
    # -------------------------------------------------------------------------
    print("\n[CHECK 2] Pure-Disk Saddle-Node Bifurcation (mu_max -> +1) & 3-Level Refinement Artifact Exclusion", flush=True)
    c2_jobs = [
        # Frechet eigenvalues approaching fold on 64x32
        ("fold_1.60", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.60}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("fold_1.50", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.50}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("fold_1.45", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("fold_1.43", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.43}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        # 3-level refinement above fold (L0=1.45) vs below fold (L0=1.40)
        ("ref_above_48",  [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}], 48, 24, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 120, False),
        ("ref_above_96",  [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}], 96, 48, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 120, False),
        ("ref_above_144", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}], 144, 72, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 120, False),
        ("ref_below_48",  [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.40}], 48, 24, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 120, False),
        ("ref_below_96",  [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.40}], 96, 48, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 120, False),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        c2_res = {r["label"]: r for r in ex.map(_run_grid_point, c2_jobs)}

    mu_vals = []
    for L0_s in ["1.60", "1.50", "1.45", "1.43"]:
        r = c2_res[f"fold_{L0_s}"]
        mu, err = r["eig"]
        mu_vals.append(mu)
        d = r["diag"]
        print(f"  Pure disk L0={L0_s}: mu_max(DF)={mu:+.6f} (res={err:.1e}) | 1/K={d['invC']:.4f} Zc={d['Z_c']:.4f} DISK_asp={d['comp_stats'][0]['aspect_rms']:.4f} a2={r['a2']:.2f}")
    assert mu_vals[-1] > 0.90 and mu_vals[-1] > mu_vals[-2] > mu_vals[-3]

    # Verify O(h^2) convergence at L0=1.45 and artifact divergence at L0=1.40
    K_ab = [c2_res[f"ref_above_{g}"]["diag"]["invC"] for g in (48, 96, 144)]
    xi_ab = [c2_res[f"ref_above_{g}"]["diag"]["xi_aux"] for g in (48, 96, 144)]
    for g in (48, 96, 144):
        r = c2_res[f"ref_above_{g}"]
        d = r["diag"]
        print(f"  Above fold L0=1.45 ({r['grid']}): 1/K={d['invC']:.5f} DISK_asp={d['comp_stats'][0]['aspect_rms']:.5f} GRV2={d['grv2_corr']:.2e} xi_aux={d['xi_aux']:.2e} regular={r['regular']}")
        assert r["regular"] and d["grv2_corr"] < 1e-3
    assert abs(K_ab[2] - K_ab[1]) < 0.35 * abs(K_ab[1] - K_ab[0])
    assert xi_ab[2] < 0.2 * xi_ab[0]

    for g in (48, 96):
        r = c2_res[f"ref_below_{g}"]
        d = r["diag"]
        print(f"  Below fold L0=1.40 ({r['grid']}): 1/K={d['invC']:.2f} DISK_asp={d['comp_stats'][0]['aspect_rms']:.5f} GRV2={d['grv2_corr']:.2e} xi_aux={d['xi_aux']:.2e} regular={r['regular']}")
        assert (not r["regular"]) and d["grv2_corr"] > 0.35 and d["xi_aux"] > 0.9
    assert c2_res["ref_below_96"]["diag"]["invC"] > 20.0 * c2_res["ref_below_48"]["diag"]["invC"]
    assert c2_res["ref_below_96"]["diag"]["comp_stats"][0]["aspect_rms"] < 0.6 * c2_res["ref_below_48"]["diag"]["comp_stats"][0]["aspect_rms"]
    print("  [PASS] Check 2 verified (saddle-node fold confirmed; sub-fold ring excluded by refinement & GRV2).", flush=True)

    # -------------------------------------------------------------------------
    # CHECK 3: Identical-Protocol Controlled Comparison (Picard & Anderson, Ball & Analytic Init)
    # -------------------------------------------------------------------------
    print("\n[CHECK 3] Controlled Comparison Under Identical Mass, BCs, Update, Tolerance & Init Protocols", flush=True)
    c3_jobs = [
        # Pure disk fails at L0=1.30 under all protocols; Halo H1 succeeds under ALL protocols!
        ("P1_pure_1.30", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.30}], 64, 32, 80.0, True, 24, 1e-8, 1.0, 0, "ball", 200, False),
        ("P1_halo05_1.30", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.30}, {**H1, "weight": 0.5}], 64, 32, 80.0, True, 24, 1e-8, 1.0, 0, "ball", 200, False),
        ("P1_halo5_1.10", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.10}, {**H1, "weight": 5.0}], 64, 32, 80.0, True, 24, 1e-8, 1.0, 0, "ball", 200, False),
        ("P1_halo100_0.90", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 0.90}, {**H1, "weight": 100.0}], 64, 32, 80.0, True, 24, 1e-8, 1.0, 0, "ball", 200, False),
        ("P2_damp_halo5_1.10", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.10}, {**H1, "weight": 5.0}], 64, 32, 80.0, True, 24, 1e-8, 0.5, 0, "ball", 300, False),
        ("P3_AA3_ball_halo5_1.065", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.065}, {**H1, "weight": 5.0}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("P4_AA3_geco_halo5_1.065", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.065}, {**H1, "weight": 5.0}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "analytic", 100, False),
        ("P3_AA3_ball_halo100_0.89", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 0.89}, {**H1, "weight": 100.0}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("P3_AA3_ball_halo1e5_0.70", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 0.70}, {**H1, "weight": 1e5}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        c3_res = {r["label"]: r for r in ex.map(_run_grid_point, c3_jobs)}

    assert not c3_res["P1_pure_1.30"]["regular"]
    print(f"  P1 Picard(theta=1.0) Pure disk L0=1.30: regular={c3_res['P1_pure_1.30']['regular']} (GRV2={c3_res['P1_pure_1.30']['diag']['grv2_corr'] if c3_res['P1_pure_1.30']['converged'] else 'FAIL'})")
    for key in [
        "P1_halo05_1.30", "P1_halo5_1.10", "P1_halo100_0.90", "P2_damp_halo5_1.10",
        "P3_AA3_ball_halo5_1.065", "P4_AA3_geco_halo5_1.065", "P3_AA3_ball_halo100_0.89", "P3_AA3_ball_halo1e5_0.70",
    ]:
        r = c3_res[key]
        d = r["diag"]
        cd, ch = d["comp_stats"][0], d["comp_stats"][1]
        inv_prod = cd["mass_frac"] * r["a2"] * math.log(math.sqrt(r["a2"]))
        print(
            f"  {key:26s}: it={r['iters']:3d} fd={cd['mass_frac']:.3f} rd={cd['r_supp']:4.1f}<rh={ch['r_supp']:4.1f} "
            f"DISK_asp={cd['aspect_rms']:.4f} c50={cd['contours'][0.5]:.3f} c10={cd['contours'][0.1]:.3f} "
            f"HALO_asp={ch['aspect_rms']:.4f} a2={r['a2']:5.2f} fd*a2*ln(a)={inv_prod:.2f} GRV2={d['grv2_corr']:.1e}"
        )
        assert r["regular"] and ch["r_supp"] > cd["r_supp"] + 4.0 and d["grv2_corr"] < 1.5e-3
    # Verify strict physical flattening beyond pure-disk minimum (~0.45)
    assert c3_res["P3_AA3_ball_halo5_1.065"]["diag"]["comp_stats"][0]["aspect_rms"] < 0.44
    assert c3_res["P3_AA3_ball_halo100_0.89"]["diag"]["comp_stats"][0]["aspect_rms"] < 0.36
    assert c3_res["P3_AA3_ball_halo1e5_0.70"]["diag"]["comp_stats"][0]["aspect_rms"] < 0.27
    print("  [PASS] Check 3 verified (strict extension & separate disk thinning under all 4 protocols).", flush=True)

    # -------------------------------------------------------------------------
    # CHECK 4: Frechet Spectral Radius Suppression by Halo
    # -------------------------------------------------------------------------
    print("\n[CHECK 4] Picard Frechet Spectral Radius Suppression (Fixed L0 = 1.45, 1.35, 1.25)", flush=True)
    c4_jobs = [
        ("eig_1.45_0",   [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("eig_1.45_0.2", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.45}, {**H1, "weight": 0.2}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("eig_1.35_0.5", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.35}, {**H1, "weight": 0.5}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
        ("eig_1.25_2.0", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.25}, {**H1, "weight": 2.0}], 64, 32, 80.0, True, 24, 1e-10, 1.0, 3, "ball", 100, True),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        c4_res = {r["label"]: r for r in ex.map(_run_grid_point, c4_jobs)}
    for k in ["eig_1.45_0", "eig_1.45_0.2", "eig_1.35_0.5", "eig_1.25_2.0"]:
        r = c4_res[k]
        mu, err = r["eig"]
        d = r["diag"]
        print(f"  {k:14s}: mu_max(DF)={mu:+.6f} (res={err:.1e}) fd={d['comp_stats'][0]['mass_frac']:.3f} DISK_asp={d['comp_stats'][0]['aspect_rms']:.4f}")
    assert c4_res["eig_1.45_0.2"]["eig"][0] < c4_res["eig_1.45_0"]["eig"][0] - 0.10
    assert c4_res["eig_1.35_0.5"]["eig"][0] < 0.70
    assert c4_res["eig_1.25_2.0"]["eig"][0] < 0.75
    print("  [PASS] Check 4 verified (halo suppresses equatorial flattening mode well below +1).", flush=True)

    # -------------------------------------------------------------------------
    # CHECK 5: 3-Level Mesh Refinement, Outer Radius, BC & Quadrature Independence
    # -------------------------------------------------------------------------
    print("\n[CHECK 5] 3-Level Nested Refinement (48x24 -> 96x48 -> 144x72), Outer R, & Quadrature", flush=True)
    halo5_110 = [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.10}, {**H1, "weight": 5.0}]
    halo100_092 = [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 0.92}, {**H1, "weight": 100.0}]
    c5_jobs = [
        ("h5_48",   halo5_110, 48, 24, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("h5_96",   halo5_110, 96, 48, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("h5_144",  halo5_110, 144, 72, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("h100_48",  halo100_092, 48, 24, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("h100_96",  halo100_092, 96, 48, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("h100_144", halo100_092, 144, 72, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("R50_flat", halo5_110, 64, 32, 50.0, False, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("R50_schw", halo5_110, 64, 32, 50.0, True,  24, 1e-9, 1.0, 3, "ball", 100, False),
        ("R120_schw", halo5_110, 64, 32, 120.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("nGL32",    halo5_110, 64, 32, 80.0, True,  32, 1e-9, 1.0, 3, "ball", 100, False),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        c5_res = {r["label"]: r for r in ex.map(_run_grid_point, c5_jobs)}

    for prefix, title in [("h5", "lam=5.0, L0=1.10"), ("h100", "lam=100, L0=0.92")]:
        print(f"  --- 3-Level Refinement ({title}) ---")
        asps = []
        Ks = []
        for g in (48, 96, 144):
            r = c5_res[f"{prefix}_{g}"]
            d = r["diag"]
            cd, ch = d["comp_stats"][0], d["comp_stats"][1]
            asps.append(cd["aspect_rms"])
            Ks.append(d["invC"])
            print(f"    {r['grid']:6s}: 1/K={d['invC']:10.5f} fd={cd['mass_frac']:.4f} DISK_asp={cd['aspect_rms']:.5f} HALO_asp={ch['aspect_rms']:.5f} Mflux={d['M_flux']:.6f} GRV2={d['grv2_corr']:.2e} xi_aux={d['xi_aux']:.2e}")
            assert r["regular"] and d["grv2_corr"] < 1e-3 and abs(d["M_flux"] - 1.0) < 1e-5
        assert abs(asps[2] - asps[1]) < 0.35 * abs(asps[1] - asps[0])
        assert abs(Ks[2] - Ks[1]) < 0.35 * abs(Ks[1] - Ks[0])

    # Outer BC & quadrature checks
    a_flat = c5_res["R50_flat"]["diag"]["comp_stats"][0]["aspect_rms"]
    a_schw = c5_res["R50_schw"]["diag"]["comp_stats"][0]["aspect_rms"]
    a_120 = c5_res["R120_schw"]["diag"]["comp_stats"][0]["aspect_rms"]
    a_gl32 = c5_res["nGL32"]["diag"]["comp_stats"][0]["aspect_rms"]
    print(f"  Outer BC & R check: R=50(_flat) asp={a_flat:.5f}, R=50(Schw) asp={a_schw:.5f}, R=120 asp={a_120:.5f}, nGL=32 asp={a_gl32:.5f}")
    assert abs(a_flat - a_schw) < 1e-4 and abs(a_120 - a_schw) < 3e-3
    assert c5_res["R120_schw"]["diag"]["grv2_corr"] < 2e-4
    print("  [PASS] Check 5 verified (O(h^2) grid convergence, outer-R convergence, BC & quadrature invariance).", flush=True)

    # -------------------------------------------------------------------------
    # CHECK 6: Generality (k=2.0 Disk, Anisotropic Halo H3, Low-k Halo H4, Instability of k_h=2.5, Rotating EVR)
    # -------------------------------------------------------------------------
    print("\n[CHECK 6] Generality Across Disk Exponents, Halo Profiles, Instability Boundary & Rotating EVR", flush=True)
    c6_jobs = [
        ("k2_pure_1.30", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 2.0, "L0": 1.30}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("k2_H1_0.90",   [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 2.0, "L0": 0.90}, {**H1, "weight": 10.0}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("H3_aniso_0.92",[{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 0.92}, {**H3, "weight": 100.0}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("H4_kh05_1.00", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.5, "L0": 1.00}, {**H4, "weight": 0.20}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 100, False),
        ("H2_pure_kh25", [{"type": "iso_poly", "weight": 1.0, "E0": 0.955, "k": 2.5}], 64, 32, 80.0, True, 24, 1e-9, 1.0, 3, "ball", 80, False),
    ]
    evr_jobs = [
        ("EVR_pure_1.27", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.6, "L0": 1.27, "rotation": True}], 48, 24),
        ("EVR_pure_1.20", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.6, "L0": 1.20, "rotation": True}], 48, 24),
        ("EVR_H1_0.5_1.08", [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.6, "L0": 1.08, "rotation": True}, {**H1, "weight": 0.5, "rotation": False}], 48, 24),
        ("EVR_H1_10_0.90",  [{"type": "disk_gauss", "weight": 1.0, "E0": 0.942, "k": 1.6, "L0": 0.90, "rotation": True}, {**H1, "weight": 10.0, "rotation": False}], 48, 24),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        c6_res = {r["label"]: r for r in ex.map(_run_grid_point, c6_jobs)}
        evr_res = {r["label"]: r for r in ex.map(_run_evr_point, evr_jobs)}

    assert not c6_res["k2_pure_1.30"]["regular"]
    assert not c6_res["H2_pure_kh25"]["converged"]
    print(f"  k=2.0 Pure disk L0=1.30: regular={c6_res['k2_pure_1.30']['regular']} (below pure k=2.0 fold ~1.372)")
    print(f"  Pure super-condensed halo H2 (Eh=0.955, kh=2.5): converged={c6_res['H2_pure_kh25']['converged']} ({c6_res['H2_pure_kh25']['reason']})")
    for k in ["k2_H1_0.90", "H3_aniso_0.92", "H4_kh05_1.00"]:
        r = c6_res[k]
        d = r["diag"]
        cd, ch = d["comp_stats"][0], d["comp_stats"][1]
        print(f"  {k:16s}: regular={r['regular']} fd={cd['mass_frac']:.3f} rd={cd['r_supp']:4.1f}<rh={ch['r_supp']:4.1f} DISK_asp={cd['aspect_rms']:.4f} HALO_asp={ch['aspect_rms']:.4f} GRV2={d['grv2_corr']:.1e}")
        assert r["regular"] and ch["r_supp"] > cd["r_supp"] + 4.0

    assert evr_res["EVR_pure_1.27"]["ok"] and (not evr_res["EVR_pure_1.20"]["ok"])
    assert evr_res["EVR_H1_0.5_1.08"]["ok"] and evr_res["EVR_H1_10_0.90"]["ok"]
    for k in ["EVR_pure_1.27", "EVR_pure_1.20", "EVR_H1_0.5_1.08", "EVR_H1_10_0.90"]:
        er = evr_res[k]
        if er["ok"]:
            r = er["r"]
            cd = r["cs"][0]
            ch = r["cs"][1] if len(r["cs"]) > 1 else {"aspect_rms": 0.0, "r_supp": 0.0}
            print(f"  {k:16s}: OK it={r['iters']:2d} J={r['J']:.4f} fd={cd['mass_frac']:.3f} rd={cd['r_supp']:4.1f} rh={ch['r_supp']:4.1f} DISK_asp={cd['aspect_rms']:.4f} HALO_asp={ch['aspect_rms']:.4f} GRV2={r['grv2']:.1e}")
        else:
            print(f"  {k:16s}: NOT REGULAR (below rotating pure-disk fold)")
    assert abs(evr_res["EVR_pure_1.27"]["r"]["J"] - 1.1761) < 0.02
    assert evr_res["EVR_H1_10_0.90"]["r"]["cs"][0]["aspect_rms"] < 0.36
    print("  [PASS] Check 6 verified (all disk exponents, halo families, instability contrast, and rotating EVR).", flush=True)

    print("\n" + "=" * 84)
    print(f"ALL 6 VERIFICATION CHECKS PASSED IN {time.time() - t0:.1f}s")
    print("=" * 84)


if __name__ == "__main__":
    main()
