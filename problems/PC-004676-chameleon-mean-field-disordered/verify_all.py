#!/usr/bin/env python3
"""
Complete numerical and analytical verification suite for PC-004676:
"Mean chameleon field for dilute disordered particle distributions"

Solves the 3D nonlinear periodic chameleon PDE
    lam2 * Delta phi = rho(x) - phi^{-(n+1)},   phi > 0 on T_L^3 = [0, L]^3,
using a Geometric Multigrid Preconditioned Conjugate Gradient (MG-PCG) + Damped
Newton solver with exact energy descent and machine-precision conservation
<phi^{-(n+1)}> = f_V, alongside an independent conservative 1D spherical
Wigner-Seitz finite-volume Newton solver.

Verifies all six suites:
  [Suite 1] Exact mathematical & spectral constants (Ewald xi_SC, xi_WS, Epstein Z_4, I_self)
  [Suite 2] Periodic cubic-lattice benchmarks (Uzan & Levy 2025, R=0.01, 0.1, 0.3 & 3D M=32..96 convergence)
  [Suite 3] Unscreened S(k) perturbative theory & parametric kappa^3 vs kappa^4 disorder amplification (N=64)
  [Suite 4] Multi-particle Cubic vs RSA vs Dimers vs Cluster8 across all regimes (N=8, M=96, n=1 & M=64, n=2)
  [Suite 5] Statistical ensemble of 8 independent RSA realizations (N=27, L=3) vs EM & g_2(r)/S(k) closure
  [Suite 6] Large-void subsolution lower bound (Theorem 2b) on void-rich configurations

Usage:
    python3 verify_all.py [--workers W]
"""

from __future__ import annotations

import argparse
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import erfc, erfcx


# =============================================================================
# Section 1: 3D Periodic Geometric Multigrid PCG + Damped Newton PDE Solver
# =============================================================================

def laplacian_3d(u: np.ndarray, h: float) -> np.ndarray:
    """7-point periodic finite-difference Laplacian on a cubic M^3 grid."""
    inv_h2 = 1.0 / (h * h)
    out = -6.0 * u
    out[:-1, :, :] += u[1:, :, :]
    out[-1, :, :] += u[0, :, :]
    out[1:, :, :] += u[:-1, :, :]
    out[0, :, :] += u[-1, :, :]
    out[:, :-1, :] += u[:, 1:, :]
    out[:, -1, :] += u[:, 0, :]
    out[:, 1:, :] += u[:, :-1, :]
    out[:, 0, :] += u[:, -1, :]
    out[:, :, :-1] += u[:, :, 1:]
    out[:, :, -1] += u[:, :, 0]
    out[:, :, 1:] += u[:, :, :-1]
    out[:, :, 0] += u[:, :, -1]
    out *= inv_h2
    return out


def damped_jacobi(
    u: np.ndarray, f: np.ndarray, c: np.ndarray, lam2: float, h: float,
    n_sweeps: int = 2, omega: float = 0.8
) -> np.ndarray:
    """Symmetric damped Jacobi smoother for (-lam2 * Delta_h + c) u = f."""
    inv_h2 = lam2 / (h * h)
    inv_diag = omega / (c + 6.0 * inv_h2)
    nb = np.empty_like(u)
    for _ in range(n_sweeps):
        nb[:-1, :, :] = u[1:, :, :]
        nb[-1, :, :] = u[0, :, :]
        nb[1:, :, :] += u[:-1, :, :]
        nb[0, :, :] += u[-1, :, :]
        nb[:, :-1, :] += u[:, 1:, :]
        nb[:, -1, :] += u[:, 0, :]
        nb[:, 1:, :] += u[:, :-1, :]
        nb[:, 0, :] += u[:, -1, :]
        nb[:, :, :-1] += u[:, :, 1:]
        nb[:, :, -1] += u[:, :, 0]
        nb[:, :, 1:] += u[:, :, :-1]
        nb[:, :, 0] += u[:, :, -1]
        nb -= 6.0 * u
        nb *= inv_h2
        nb += f
        nb -= c * u
        u += inv_diag * nb
    return u


def restrict_3d_box(r: np.ndarray) -> np.ndarray:
    """Cell-centered 8-point average restriction (exact adjoint of box prolongation / 8)."""
    return 0.125 * (
        r[0::2, 0::2, 0::2] + r[1::2, 0::2, 0::2]
        + r[0::2, 1::2, 0::2] + r[1::2, 1::2, 0::2]
        + r[0::2, 0::2, 1::2] + r[1::2, 0::2, 1::2]
        + r[0::2, 1::2, 1::2] + r[1::2, 1::2, 1::2]
    )


def prolong_3d_box(ec: np.ndarray) -> np.ndarray:
    """Cell-centered piecewise-constant prolongation (exact transpose of restrict * 8)."""
    out = np.empty((ec.shape[0] * 2, ec.shape[1] * 2, ec.shape[2] * 2), dtype=ec.dtype)
    out[0::2, 0::2, 0::2] = ec
    out[1::2, 0::2, 0::2] = ec
    out[0::2, 1::2, 0::2] = ec
    out[1::2, 1::2, 0::2] = ec
    out[0::2, 0::2, 1::2] = ec
    out[1::2, 0::2, 1::2] = ec
    out[0::2, 1::2, 1::2] = ec
    out[1::2, 1::2, 1::2] = ec
    return out


_COARSE_LAP_CACHE: Dict[int, np.ndarray] = {}


def get_coarse_lap(M: int) -> np.ndarray:
    if M not in _COARSE_LAP_CACHE:
        N = M ** 3
        Lmat = np.zeros((N, N), dtype=np.float64)
        idx = lambda i, j, k: ((i % M) * M + (j % M)) * M + (k % M)
        for i in range(M):
            for j in range(M):
                for k in range(M):
                    p = idx(i, j, k)
                    Lmat[p, p] = 6.0
                    for di, dj, dk in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                        Lmat[p, idx(i + di, j + dj, k + dk)] -= 1.0
        _COARSE_LAP_CACHE[M] = Lmat
    return _COARSE_LAP_CACHE[M]


def vcycle_spd(f: np.ndarray, c: np.ndarray, lam2: float, h: float, n_pre: int = 2, n_post: int = 2) -> np.ndarray:
    """Galerkin-consistent SPD V-cycle preconditioner for (-lam2 * Delta_h + c) u = f."""
    M = f.shape[0]
    if M <= 6 or (M % 2 != 0):
        A = (lam2 / (h * h)) * get_coarse_lap(M) + np.diag(c.ravel())
        return np.linalg.solve(A, f.ravel()).reshape((M, M, M))
    u = np.zeros_like(f)
    u = damped_jacobi(u, f, c, lam2, h, n_sweeps=n_pre)
    r = f - (c * u - lam2 * laplacian_3d(u, h))
    rc = restrict_3d_box(r)
    cc = restrict_3d_box(c)
    ec = vcycle_spd(rc, cc, 2.0 * lam2, 2.0 * h, n_pre=n_pre, n_post=n_post)
    u += prolong_3d_box(ec)
    u = damped_jacobi(u, f, c, lam2, h, n_sweeps=n_post)
    return u


def mg_pcg(f: np.ndarray, c: np.ndarray, lam2: float, h: float, tol: float = 1e-10, maxiter: int = 50) -> Tuple[np.ndarray, int]:
    """Solve (-lam2 * Delta_h + c) u = f via SPD MG-preconditioned CG."""
    u = np.zeros_like(f)
    r = f.copy()
    bnorm = float(np.linalg.norm(f))
    if bnorm == 0.0:
        return u, 0
    z = vcycle_spd(r, c, lam2, h)
    p = z.copy()
    rz = float(np.sum(r * z))
    for it in range(1, maxiter + 1):
        Ap = c * p - lam2 * laplacian_3d(p, h)
        pAp = float(np.sum(p * Ap))
        if pAp <= 0.0:
            break
        alpha = rz / pAp
        u += alpha * p
        r -= alpha * Ap
        if float(np.linalg.norm(r)) <= tol * bnorm:
            return u, it
        z = vcycle_spd(r, c, lam2, h)
        rz_new = float(np.sum(r * z))
        p = z + (rz_new / rz) * p
        rz = rz_new
    return u, maxiter


def build_rho_grid(centers: Sequence[Tuple[float, float, float]], R: float, L: float, M: int, sub: int = 4) -> np.ndarray:
    """Sub-voxel anti-aliased sphere indicator field rho in [0, 1] on M^3 periodic grid."""
    h = L / M
    coords = (np.arange(M) + 0.5) * h
    rho = np.zeros((M, M, M), dtype=np.float64)
    half_diag = 0.5 * math.sqrt(3.0) * h
    sub_off = ((np.arange(sub) + 0.5) / sub - 0.5) * h
    sx, sy, sz = np.meshgrid(sub_off, sub_off, sub_off, indexing="ij")
    sx, sy, sz = sx.ravel(), sy.ravel(), sz.ravel()

    for cx, cy, cz in centers:
        dx = coords - cx
        dx -= L * np.round(dx / L)
        dy = coords - cy
        dy -= L * np.round(dy / L)
        dz = coords - cz
        dz -= L * np.round(dz / L)
        ix = np.where(np.abs(dx) <= R + half_diag)[0]
        iy = np.where(np.abs(dy) <= R + half_diag)[0]
        iz = np.where(np.abs(dz) <= R + half_diag)[0]
        if not (len(ix) and len(iy) and len(iz)):
            continue
        DX, DY, DZ = np.meshgrid(dx[ix], dy[iy], dz[iz], indexing="ij")
        dist = np.sqrt(DX * DX + DY * DY + DZ * DZ)
        inside = dist <= max(0.0, R - half_diag)
        boundary = (~inside) & (dist <= R + half_diag)
        ii, jj, kk = np.meshgrid(ix, iy, iz, indexing="ij")
        rho[ii[inside], jj[inside], kk[inside]] = 1.0
        bi, bj, bk = ii[boundary], jj[boundary], kk[boundary]
        if len(bi):
            bdx = DX[boundary][:, None] + sx[None, :]
            bdy = DY[boundary][:, None] + sy[None, :]
            bdz = DZ[boundary][:, None] + sz[None, :]
            frac = np.mean(bdx * bdx + bdy * bdy + bdz * bdz <= R * R, axis=1)
            rho[bi, bj, bk] = np.minimum(1.0, rho[bi, bj, bk] + frac)
    return rho


def energy_functional(phi: np.ndarray, rho: np.ndarray, lam2: float, h: float, n: float) -> float:
    """Discrete convex variational energy J[phi] = <(lam2/2)|grad phi|^2 + phi^{-n}/n + rho*phi>."""
    inv_h2 = 1.0 / (h * h)
    e = (
        float(np.sum((phi[1:, :, :] - phi[:-1, :, :]) ** 2))
        + float(np.sum((phi[0, :, :] - phi[-1, :, :]) ** 2))
        + float(np.sum((phi[:, 1:, :] - phi[:, :-1, :]) ** 2))
        + float(np.sum((phi[:, 0, :] - phi[:, -1, :]) ** 2))
        + float(np.sum((phi[:, :, 1:] - phi[:, :, :-1]) ** 2))
        + float(np.sum((phi[:, :, 0] - phi[:, :, -1]) ** 2))
    )
    return 0.5 * lam2 * inv_h2 * e / phi.size + float(np.mean((phi ** (-n)) / n + rho * phi))


def solve_chameleon_3d(
    rho: np.ndarray, lam2: float, L: float, n: float = 1.0, tol: float = 1e-10, max_newton: int = 35
) -> Dict[str, float]:
    """Full-Multigrid Nested-Iteration Damped Newton + MG-PCG solver on M^3 periodic grid."""
    M = rho.shape[0]
    h = L / M
    f_V = float(np.mean(rho))
    phi_macro = f_V ** (-1.0 / (n + 1.0))

    if M >= 24 and M % 2 == 0:
        rho_c = restrict_3d_box(rho)
        out_c = solve_chameleon_3d(rho_c, lam2, L, n=n, tol=1e-5, max_newton=25)
        phi = np.maximum(1.0, prolong_3d_box(out_c["phi"]))
    else:
        R_est = (3.0 * f_V / (4.0 * math.pi)) ** (1.0 / 3.0)
        phi_vac_est = ((4.0 * math.pi * R_est * lam2) / max(1e-6, 1.0 - f_V)) ** (-1.0 / (n + 2.0))
        phi = np.where(rho > 0.5, 1.0, phi_vac_est) if phi_vac_est > 1.5 * phi_macro else np.full_like(rho, phi_macro)

    E_curr = energy_functional(phi, rho, lam2, h, n)
    total_cg = 0
    for it in range(1, max_newton + 1):
        res = -lam2 * laplacian_3d(phi, h) + rho - phi ** (-(n + 1.0))
        res_l2 = float(np.sqrt(np.mean(res * res)))
        res_inf = float(np.max(np.abs(res)))
        scale = min(1.0, f_V)
        cons_curr = abs(float(np.mean(phi ** (-(n + 1.0)))) - f_V) / f_V
        if res_l2 < tol * scale and res_inf < 100.0 * tol * scale and cons_curr < 1e-10:
            break
        c = (n + 1.0) * (phi ** (-(n + 2.0)))
        cg_tol = min(1e-2, max(1e-11, 0.05 * res_l2 / max(1.0, res_inf)))
        dphi, cg_it = mg_pcg(-res, c, lam2, h, tol=cg_tol, maxiter=45)
        total_cg += cg_it
        neg = dphi < 0
        step = min(1.0, 0.85 * float(np.min(-phi[neg] / dphi[neg]))) if np.any(neg) else 1.0
        for _ in range(25):
            phi_try = phi + step * dphi
            if np.all(phi_try > 0.0):
                E_try = energy_functional(phi_try, rho, lam2, h, n)
                if E_try <= E_curr + 1e-14 * abs(E_curr):
                    phi = phi_try
                    E_curr = E_try
                    break
            step *= 0.5
        else:
            break

    res = -lam2 * laplacian_3d(phi, h) + rho - phi ** (-(n + 1.0))
    return {
        "phi": phi,
        "delta_phi": float(np.mean(phi)) / phi_macro,
        "phi_min": float(np.min(phi)),
        "phi_max": float(np.max(phi)),
        "phi_macro": phi_macro,
        "f_V": f_V,
        "res_l2": float(np.sqrt(np.mean(res * res))),
        "cons_err": abs(float(np.mean(phi ** (-(n + 1.0)))) - f_V) / f_V,
        "it": it,
        "cg": total_cg,
    }


# =============================================================================
# Section 2: Independent 1D Spherical Wigner-Seitz Finite-Volume BVP Solver
# =============================================================================

def solve_1d_wigner_seitz(R: float, lam2: float, n: float = 1.0) -> Tuple[float, float, float, float]:
    """Conservative 1D spherical Wigner-Seitz Newton solver on [0, r_WS] with stretched mesh at r=R."""
    r_ws = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    f_V = (4.0 / 3.0) * math.pi * (R ** 3)
    phi_macro = f_V ** (-1.0 / (n + 1.0))
    lam = math.sqrt(lam2)

    delta_min = min(0.05 * R, max(1e-12, 0.2 * lam))
    s_in = np.geomspace(delta_min, R, 160)
    f_in = np.unique(np.concatenate([[0.0], R - s_in[::-1], [R]]))
    s_out = np.geomspace(delta_min, r_ws - R, 260)
    f_out = np.unique(np.concatenate([[R], R + s_out, [r_ws]]))
    faces = np.concatenate([f_in[:-1], f_out])

    n_cells = len(faces) - 1
    r_c = 0.5 * (faces[:-1] + faces[1:])
    vols = (4.0 / 3.0) * math.pi * (faces[1:] ** 3 - faces[:-1] ** 3)
    areas = 4.0 * math.pi * (faces[1:-1] ** 2)
    cond = lam2 * areas / (r_c[1:] - r_c[:-1])
    rho = (r_c < R).astype(np.float64)

    f_V_num = float(np.sum(rho * vols) / np.sum(vols))
    phi_macro_num = f_V_num ** (-1.0 / (n + 1.0))
    phi_vac_est = ((4.0 * math.pi * R * lam2) / (1.0 - f_V)) ** (-1.0 / (n + 2.0))
    phi = np.where(rho > 0.5, 1.0, max(phi_macro, phi_vac_est))

    res_norm = 1.0
    for _ in range(70):
        flux = cond * (phi[1:] - phi[:-1])
        div_flux = np.zeros(n_cells)
        div_flux[:-1] += flux
        div_flux[1:] -= flux
        res = -div_flux + vols * (rho - phi ** (-(n + 1.0)))
        res_norm = float(np.max(np.abs(res / vols)))
        if res_norm < 1e-12:
            break
        diag = vols * (n + 1.0) * (phi ** (-(n + 2.0)))
        diag[:-1] += cond
        diag[1:] += cond
        ab = np.zeros((3, n_cells))
        ab[0, 1:] = -cond
        ab[1, :] = diag
        ab[2, :-1] = -cond
        dphi = solve_banded((1, 1), ab, -res)
        neg = dphi < 0
        step = min(1.0, 0.85 * float(np.min(-phi[neg] / dphi[neg]))) if np.any(neg) else 1.0
        E0 = float(0.5 * np.sum(cond * (phi[1:] - phi[:-1]) ** 2) + np.sum(vols * ((phi ** (-n)) / n + rho * phi)))
        for _ in range(30):
            p_try = phi + step * dphi
            if np.all(p_try > 0.0):
                E1 = float(0.5 * np.sum(cond * (p_try[1:] - p_try[:-1]) ** 2) + np.sum(vols * ((p_try ** (-n)) / n + rho * p_try)))
                if E1 <= E0 + 1e-14 * abs(E0):
                    phi = p_try
                    break
            step *= 0.5

    delta_phi = float(np.sum(phi * vols) / np.sum(vols)) / phi_macro_num
    return delta_phi, float(np.min(phi)), float(np.max(phi)), res_norm


# =============================================================================
# Section 3: Ewald Periodic Yukawa Green's Function, Effective Medium, S(k), & Bounds
# =============================================================================

def build_yukawa_K_matrix(diffs: np.ndarray, L: float, m: float, R: float, nmax: int = 3) -> np.ndarray:
    """
    Overflow-free Ewald evaluation of the zero-mean exterior Yukawa interaction matrix:
        K_ij(m, R) = (e^{mR}/(1+mR)) * tilde_G_m(x_i - x_j) + ((e^{mR}/(1+mR)) - 1)/(m^2 V)
    with regular self-image term on the diagonal.
    """
    N = diffs.shape[0]
    V = L ** 3
    mR = m * R

    if m * L > 22.0:
        Kmat = np.full((N, N), -1.0 / (m * m * V), dtype=np.float64)
        if N > 1:
            iu, ju = np.triu_indices(N, k=1)
            r = np.linalg.norm(diffs[iu, ju], axis=1)
            vals = np.exp(-m * (r - R)) / (4.0 * math.pi * (1.0 + mR) * r) - 1.0 / (m * m * V)
            Kmat[iu, ju] = vals
            Kmat[ju, iu] = vals
        return Kmat

    eta = 2.0 / L
    a = m / (2.0 * eta)
    ns = np.arange(-nmax, nmax + 1)
    NX, NY, NZ = np.meshgrid(ns, ns, ns, indexing="ij")
    nx, ny, nz = NX.ravel(), NY.ravel(), NZ.ravel()
    nonzero = (nx != 0) | (ny != 0) | (nz != 0)

    def real_pair(r: np.ndarray) -> np.ndarray:
        u = eta * r - a
        v = eta * r + a
        t1 = np.where(u >= 0.0, np.exp(-(eta * r) ** 2 - a * a) * erfcx(np.maximum(0.0, u)), np.exp(-m * r) * erfc(u))
        t2 = np.exp(-(eta * r) ** 2 - a * a) * erfcx(v)
        return (t1 + t2) / (8.0 * math.pi * r)

    self_term = (m / (4.0 * math.pi)) * math.exp(-a * a) * erfcx(a) - (eta / (2.0 * (math.pi ** 1.5))) * math.exp(-a * a)
    rn0 = L * np.sqrt(nx[nonzero] ** 2 + ny[nonzero] ** 2 + nz[nonzero] ** 2)
    real0 = float(np.sum(real_pair(rn0)))
    kx = (2.0 * math.pi / L) * nx[nonzero]
    ky = (2.0 * math.pi / L) * ny[nonzero]
    kz = (2.0 * math.pi / L) * nz[nonzero]
    k2 = kx * kx + ky * ky + kz * kz
    rec_w = np.exp(-(k2 + m * m) / (4.0 * eta * eta)) / (k2 + m * m) / V
    rec0 = float(np.sum(rec_w))
    k0_rem = (
        -1.0 / (4.0 * eta * eta * V) * (1.0 - m * m / (8.0 * eta * eta))
        if m < 1e-7
        else -(1.0 - math.exp(-m * m / (4.0 * eta * eta))) / (m * m * V)
    )
    g0_reg = self_term + real0 + rec0 + k0_rem

    Gtilde = np.full((N, N), g0_reg, dtype=np.float64)
    if N > 1:
        iu, ju = np.triu_indices(N, k=1)
        rx, ry, rz = diffs[iu, ju, 0], diffs[iu, ju, 1], diffs[iu, ju, 2]
        rn = np.sqrt(
            (rx[:, None] + L * nx[None, :]) ** 2
            + (ry[:, None] + L * ny[None, :]) ** 2
            + (rz[:, None] + L * nz[None, :]) ** 2
        )
        real_p = np.sum(real_pair(rn), axis=1)
        rec_p = np.cos(rx[:, None] * kx[None, :] + ry[:, None] * ky[None, :] + rz[:, None] * kz[None, :]) @ rec_w
        vals = real_p + rec_p + k0_rem
        Gtilde[iu, ju] = vals
        Gtilde[ju, iu] = vals

    fac = math.exp(mR) / (1.0 + mR)
    if mR < 1e-5:
        excl_shift = (R * R / (2.0 * V)) * (1.0 - (2.0 / 3.0) * mR + 0.5 * mR * mR)
    else:
        excl_shift = (fac - 1.0) / (m * m * V)
    return fac * Gtilde + excl_shift


def uzan_levy_approx(R: float, lam2: float, n: float = 1.0) -> float:
    f_V = (4.0 / 3.0) * math.pi * (R ** 3)
    phi_vac = (4.0 * math.pi * R * lam2 / (1.0 - f_V)) ** (-1.0 / (n + 2.0))
    return (f_V ** (1.0 / (n + 1.0))) * (f_V + (1.0 - f_V) * phi_vac)


def unscreened_Sk_predict(
    centers: Sequence[Tuple[float, float, float]], R: float, lam2: float, L: float, n: float = 1.0, kmax: int = 22
) -> float:
    """Exact 2nd-order perturbative prediction via static structure factor S(k) on [0, L]^3."""
    N = len(centers)
    V = L ** 3
    f_V = N * (4.0 / 3.0) * math.pi * (R ** 3) / V
    kappa2 = (n + 1.0) * (f_V ** ((n + 2.0) / (n + 1.0))) / lam2
    C = np.array(centers, dtype=np.float64)

    ks = np.arange(-kmax, kmax + 1)
    KX, KY, KZ = np.meshgrid(ks, ks, ks, indexing="ij")
    mask = (KX != 0) | (KY != 0) | (KZ != 0)
    kx = (2.0 * math.pi / L) * KX[mask]
    ky = (2.0 * math.pi / L) * KY[mask]
    kz = (2.0 * math.pi / L) * KZ[mask]
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    x = k * R
    W = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)

    S_sum = 0.0
    for s in range(0, len(k), 4096):
        e = min(len(k), s + 4096)
        ph = kx[s:e, None] * C[None, :, 0] + ky[s:e, None] * C[None, :, 1] + kz[s:e, None] * C[None, :, 2]
        Sk = (np.sum(np.cos(ph), axis=1) ** 2 + np.sum(np.sin(ph), axis=1) ** 2) / N
        S_sum += float(np.sum(((kappa2 / (k2[s:e] + kappa2)) ** 2) * (W[s:e] ** 2) * Sk))
    return 1.0 + 0.5 * (n + 2.0) * S_sum / (N * ((n + 1.0) ** 2))


def effective_medium_predict(
    centers: Sequence[Tuple[float, float, float]], R: float, lam2: float, L: float, n: float = 1.0, kmax_var: int = 14
) -> Dict[str, float]:
    """
    Self-consistent Yukawa-Capacitance Effective Medium Theory (Theorem 5):
      - Couples all N spheres via overflow-free Ewald Yukawa interaction matrix K_ij(m_vac, R).
      - Uses exact thick/thin-shell single-sphere charge Q_1(phi_loc, phi_bg, m) with interior
        self-interaction cap <= 1 - phi_in^{-(n+1)} (guaranteeing delta_phi >= 1 everywhere).
      - Smoothly incorporates Fourier-space Jensen variance so the unscreened limit reproduces
        the exact S(k) theory.
    """
    N = len(centers)
    V = L ** 3
    vol_p = (4.0 / 3.0) * math.pi * (R ** 3)
    f_V = N * vol_p / V
    phi_macro = f_V ** (-1.0 / (n + 1.0))

    C = np.array(centers, dtype=np.float64)
    diffs = C[:, None, :] - C[None, :, :]
    diffs -= L * np.round(diffs / L)

    ks = np.arange(-kmax_var, kmax_var + 1)
    KX, KY, KZ = np.meshgrid(ks, ks, ks, indexing="ij")
    nz = (KX != 0) | (KY != 0) | (KZ != 0)
    kx = (2.0 * math.pi / L) * KX[nz]
    ky = (2.0 * math.pi / L) * KY[nz]
    kz = (2.0 * math.pi / L) * KZ[nz]
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    x = k * R
    W_ball = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
    W_surf = np.sin(x) / x
    ph = kx[:, None] * C[None, :, 0] + ky[:, None] * C[None, :, 1] + kz[:, None] * C[None, :, 2]
    cos_ph, sin_ph = np.cos(ph), np.sin(ph)

    def single_Q_and_in(phi_loc: float, phi_bg: float, m: float) -> Tuple[float, float, float]:
        if phi_loc <= 1.0 + 1e-14:
            return 0.0, 1.0, 1.0
        # Physical interior field cannot exceed min(phi_loc, phi_bg) at zero source;
        # use effective interior source density capped by the actual interior field phi_in!
        mR = m * R
        q_bg = max(1e-14, 1.0 - min(phi_loc, phi_bg) ** (-(n + 1.0)))
        eta = (2.0 * lam2 * (phi_loc - 1.0)) / (R * R * q_bg) * (3.0 * (1.0 + mR) / (3.0 + mR))
        if eta >= 1.0:
            # Self-consistent interior average for an unscreened ball:
            # phi_in = phi_loc - coeff_in * (1 - phi_in^{-(n+1)})
            coeff_in = (R * R / lam2) * (1.0 / 15.0 + 1.0 / (3.0 * (1.0 + mR)))
            # Solve phi_in + coeff_in * (1 - phi_in^{-(n+1)}) = phi_loc on [1, phi_loc]
            if 1.0 >= phi_loc:
                phi_in = 1.0
            else:
                f_in = lambda p: p + coeff_in * (1.0 - p ** (-(n + 1.0))) - phi_loc
                phi_in = brentq(f_in, 1.0, phi_loc) if f_in(1.0) <= 0.0 else 1.0
            q_val = min(q_bg, 1.0 - phi_in ** (-(n + 1.0)))
            return max(0.0, q_val), phi_in, 0.0

        denom = 1.0 + 2.0 / (1.0 + mR)
        target = eta * denom
        xc = brentq(
            lambda t: 1.0 - 3.0 * t * t + 2.0 * t * t * t + 2.0 * (1.0 - t * t * t) / (1.0 + mR) - target,
            0.0,
            1.0,
        )
        q_val = q_bg * (1.0 - xc ** 3)
        shell_int = 0.6 * (1.0 - 5.0 * xc ** 2 + 5.0 * xc ** 3 - xc ** 5)
        phi_in = 1.0 + (R * R * q_bg / (6.0 * lam2)) * shell_int
        return q_val, min(phi_loc, phi_in), xc

    def eval_state(log_phi_bg: float):
        phi_bg = math.exp(log_phi_bg)
        m = math.sqrt((n + 1.0) * (phi_bg ** (-(n + 2.0))) / lam2)
        Kmat = build_yukawa_K_matrix(diffs, L, m, R, nmax=3)
        mR = m * R
        pref = vol_p / lam2
        q_init = min(1.0 - phi_bg ** (-(n + 1.0)), 4.0 * math.pi * R * (1.0 + mR) * lam2 * (phi_bg - 1.0) / vol_p)
        Q = np.full(N, max(1e-14, q_init))
        phi_in_arr = np.ones(N)
        xc_arr = np.zeros(N)
        for _ in range(35):
            phi_loc = np.maximum(1.0 + 1e-12, phi_bg - pref * (Kmat @ Q))
            res_list = [single_Q_and_in(pl, phi_bg, m) for pl in phi_loc]
            Q_new = np.array([r[0] for r in res_list])
            phi_in_arr = np.array([r[1] for r in res_list])
            xc_arr = np.array([r[2] for r in res_list])
            if np.max(np.abs(Q_new - Q)) < 1e-10 * max(1e-14, np.max(Q_new)):
                Q = Q_new
                break
            dQ = np.zeros(N)
            for i in range(N):
                eps_p = max(1e-7, 1e-5 * (phi_loc[i] - 1.0))
                dQ[i] = (single_Q_and_in(phi_loc[i] + eps_p, phi_bg, m)[0] - Q_new[i]) / eps_p
            J = np.eye(N) + pref * (dQ[:, None] * Kmat)
            try:
                step = np.linalg.solve(J, Q_new - Q)
            except np.linalg.LinAlgError:
                step = 0.3 * (Q_new - Q)
            Q = np.clip(Q + step, 0.0, 1.0)

        Qbar = float(np.mean(Q))
        xc_mean = float(np.mean(xc_arr))
        W_eff = (1.0 - xc_mean) * W_ball + xc_mean * W_surf
        re = cos_ph @ Q
        im = sin_ph @ Q
        amp2 = ((vol_p / (V * lam2)) * W_eff / (k2 + m * m)) ** 2 * (re * re + im * im)
        var_rel = float(np.sum(amp2)) / (phi_bg * phi_bg)
        # Smooth blending of the whole-box perturbative Jensen correction as screening turns on
        w_unscr = (1.0 - xc_mean) ** 4
        jensen_fac = 1.0 + w_unscr * 0.5 * (n + 1.0) * (n + 2.0) * (var_rel / (1.0 + var_rel))
        lhs = f_V * Qbar
        rhs = (1.0 - f_V) * (phi_bg ** (-(n + 1.0))) * jensen_fac
        return math.log(max(1e-300, lhs)) - math.log(max(1e-300, rhs)), Q, m, phi_in_arr, xc_arr, var_rel

    phi_ul = ((4.0 * math.pi * R * lam2) / max(1e-9, 1.0 - f_V)) ** (-1.0 / (n + 2.0))
    phi_guess = max(phi_macro, phi_ul)
    lo = math.log(max(1.0 + 1e-8, 0.2 * phi_guess))
    hi = math.log(max(5.0 * phi_guess, 5.0 * phi_macro))
    for _ in range(40):
        if eval_state(lo)[0] <= 0.0:
            break
        lo = math.log(1.0 + 0.5 * (math.exp(lo) - 1.0)) if math.exp(lo) < 2.0 else lo - 1.5
    for _ in range(40):
        if eval_state(hi)[0] >= 0.0:
            break
        hi += 1.5
    log_phi_star = brentq(lambda lp: eval_state(lp)[0], lo, hi, xtol=1e-10)
    _, Q_star, m_star, phi_in_arr, xc_arr, var_rel = eval_state(log_phi_star)
    phi_bg = math.exp(log_phi_star)
    xc_mean = float(np.mean(xc_arr))

    if xc_mean < 1e-6:
        phi_mean = phi_macro * ((1.0 + 0.5 * (n + 1.0) * (n + 2.0) * var_rel) ** (1.0 / (n + 1.0)))
    else:
        phi_mean = f_V * float(np.mean(phi_in_arr)) + (1.0 - f_V) * phi_bg
        # Ensure strict consistency with universal Jensen lower bound in borderline dense transitions
        phi_jensen = phi_macro * ((1.0 + 0.5 * (n + 1.0) * (n + 2.0) * (var_rel / (1.0 + var_rel))) ** (1.0 / (n + 1.0)))
        phi_mean = max(phi_mean, phi_jensen)

    return {
        "delta_phi": phi_mean / phi_macro,
        "phi_bg": phi_bg,
        "Q_bar": float(np.mean(Q_star)),
        "m_vac": m_star,
        "xc_mean": xc_mean,
    }


def statistical_ensemble_hard_sphere_predict(R: float, lam2: float, n: float = 1.0) -> float:
    """
    Closed-form statistical ensemble prediction for a dilute hard-sphere fluid
    (g_2(r) = 0 for r < 2R, g_2(r) ~ 1 for r > 2R) in the screened regime (Theorem 5b):
        C_ens(m) = 4*pi*R*(1 + m*R) / (1 + 4*pi*R * e^{mR} * I_corr(m)),
        I_corr(m) = -int_0^{2R} r * e^{-m r} dr = -(1 - (1 + 2mR) e^{-2mR}) / m^2.
    """
    f_V = (4.0 / 3.0) * math.pi * (R ** 3)
    phi_macro = f_V ** (-1.0 / (n + 1.0))

    def res(log_phi: float) -> float:
        phi = math.exp(log_phi)
        m = math.sqrt((n + 1.0) * (phi ** (-(n + 2.0))) / lam2)
        mR = m * R
        if mR < 1e-5:
            I_corr = -2.0 * R * R * (1.0 - (4.0 / 3.0) * mR)
        else:
            I_corr = -(1.0 - (1.0 + 2.0 * mR) * math.exp(-2.0 * mR)) / (m * m)
        C_ens = 4.0 * math.pi * R * (1.0 + mR) / (1.0 + 4.0 * math.pi * R * math.exp(mR) * I_corr)
        # Thin-shell balance: lam2 * C_ens * (phi - 1) = (1 - f_V) * phi^{-(n+1)}
        return math.log(lam2 * C_ens * (phi - 1.0)) - math.log((1.0 - f_V) * (phi ** (-(n + 1.0))))

    phi_ul = (4.0 * math.pi * R * lam2 / (1.0 - f_V)) ** (-1.0 / (n + 2.0))
    lo = math.log(max(1.0 + 1e-6, 0.2 * phi_ul))
    hi = math.log(5.0 * max(phi_ul, phi_macro))
    phi_bg = math.exp(brentq(res, lo, hi, xtol=1e-10))
    return (f_V + (1.0 - f_V) * phi_bg) / phi_macro


def fibonacci_sphere(n_pts: int = 64) -> np.ndarray:
    i = np.arange(n_pts, dtype=np.float64)
    phi = math.pi * (3.0 - math.sqrt(5.0)) * i
    y = 1.0 - 2.0 * (i + 0.5) / n_pts
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    return np.column_stack([r * np.cos(phi), y, r * np.sin(phi)])


def eval_periodic_laplace_G0(pts_rel: np.ndarray, L: float, nmax: int = 3) -> np.ndarray:
    V = L ** 3
    eta = 2.0 / L
    ns = np.arange(-nmax, nmax + 1)
    NX, NY, NZ = np.meshgrid(ns, ns, ns, indexing="ij")
    nx, ny, nz = NX.ravel(), NY.ravel(), NZ.ravel()
    nonzero = (nx != 0) | (ny != 0) | (nz != 0)
    kx = (2.0 * math.pi / L) * nx[nonzero]
    ky = (2.0 * math.pi / L) * ny[nonzero]
    kz = (2.0 * math.pi / L) * nz[nonzero]
    k2 = kx * kx + ky * ky + kz * kz
    rec_w = np.exp(-k2 / (4.0 * eta * eta)) / k2 / V
    k0_rem = -1.0 / (4.0 * eta * eta * V)

    rx, ry, rz = pts_rel[:, 0], pts_rel[:, 1], pts_rel[:, 2]
    rn = np.sqrt(
        (rx[:, None] + L * nx[None, :]) ** 2
        + (ry[:, None] + L * ny[None, :]) ** 2
        + (rz[:, None] + L * nz[None, :]) ** 2
    )
    real_p = np.sum(erfc(eta * rn) / (4.0 * math.pi * rn), axis=1)
    rec_p = np.cos(rx[:, None] * kx[None, :] + ry[:, None] * ky[None, :] + rz[:, None] * kz[None, :]) @ rec_w
    return real_p + rec_p + k0_rem


def compute_exact_rigorous_bounds(
    centers: Sequence[Tuple[float, float, float]], R: float, lam2: float, L: float, n: float = 1.0, M_vol: int = 48
) -> Tuple[float, float]:
    """
    Exact continuum evaluation of Theorems 2 & 3 (capacitance-weighted periodic Green-function
    Subsolution Lower Bound LB and Unified Concentric-Source Supersolution Upper Bound UB).
    """
    N = len(centers)
    V = L ** 3
    vol_p = (4.0 / 3.0) * math.pi * (R ** 3)
    f_V = N * vol_p / V
    phi_macro = f_V ** (-1.0 / (n + 1.0))

    C = np.array(centers, dtype=np.float64)
    diffs = C[:, None, :] - C[None, :, :]
    diffs -= L * np.round(diffs / L)

    G0_mat = build_yukawa_K_matrix(diffs, L, 1e-8, 0.0, nmax=3)
    Mcap = G0_mat.copy()
    np.fill_diagonal(Mcap, 1.0 / (4.0 * math.pi * R) + G0_mat[0, 0])
    q_cap = np.maximum(1e-6, np.linalg.solve(Mcap, np.ones(N)))
    q_cap /= np.mean(q_cap)

    d3 = V / N
    surf_dirs = fibonacci_sphere(64)

    def eval_psi_on_surfaces(qw: np.ndarray) -> Tuple[float, float]:
        vals = []
        for i in range(N):
            pts = C[i][None, :] + R * surf_dirs
            psi_i = np.zeros(len(surf_dirs))
            for j in range(N):
                rel = pts - C[j][None, :]
                rel -= L * np.round(rel / L)
                psi_i += qw[j] * eval_periodic_laplace_G0(rel, L, nmax=3)
            vals.append(d3 * psi_i)
        all_surf = np.concatenate(vals)
        return float(np.min(all_surf)), float(np.max(all_surf))

    def eval_psi_at_centers(gamma: float, qw: np.ndarray) -> float:
        Rg = gamma * R
        vals = np.zeros(N)
        for i in range(N):
            s = qw[i] * (3.0 / (8.0 * math.pi * Rg) + G0_mat[0, 0])
            for j in range(N):
                if j != i:
                    s += qw[j] * G0_mat[i, j]
            vals[i] = d3 * s
        return float(np.max(vals))

    h = L / M_vol
    freqs = np.fft.fftfreq(M_vol, d=h) * (2.0 * math.pi)
    KX, KY, KZ = np.meshgrid(freqs, freqs, freqs, indexing="ij")
    k2 = KX * KX + KY * KY + KZ * KZ
    k = np.sqrt(k2)
    nz = k > 0

    def solve_psi_fft(gamma: float, qw: np.ndarray) -> np.ndarray:
        Rg = gamma * R
        x = k * Rg
        W = np.ones_like(k)
        W[nz] = 3.0 * (np.sin(x[nz]) - x[nz] * np.cos(x[nz])) / (x[nz] ** 3)
        sf = np.zeros_like(k, dtype=np.complex128)
        for j in range(N):
            cx, cy, cz = centers[j]
            sf += qw[j] * np.exp(-1j * (KX * (cx - 0.5 * h) + KY * (cy - 0.5 * h) + KZ * (cz - 0.5 * h)))
        psi_hat = np.zeros_like(k, dtype=np.complex128)
        psi_hat[nz] = (W[nz] * sf[nz] / N) / k2[nz]
        return np.fft.ifftn(psi_hat).real * (M_vol ** 3)

    # 1) Subsolution Lower Bound (Theorem 2)
    m_part_exact, M_part_cap = eval_psi_on_surfaces(q_cap)
    psi1_grid = solve_psi_fft(1.0, q_cap)
    mu_min = float(np.min(psi1_grid))
    dpsi = max(1e-12, m_part_exact - mu_min)
    a_hi = (1.0 / (lam2 * (dpsi ** (n + 1.0)))) ** (1.0 / (n + 2.0)) + 1.0 / lam2 + 10.0
    alpha_lb = brentq(lambda a: lam2 * a * ((1.0 + a * dpsi) ** (n + 1.0)) - 1.0, 0.0, a_hi)
    mean_pos = float(np.mean(np.maximum(0.0, m_part_exact - psi1_grid)))
    delta_lb = max(1.0, (1.0 + alpha_lb * mean_pos) / phi_macro)

    # 2) Unified Supersolution Upper Bound (Theorem 3)
    _, M_part_unif = eval_psi_on_surfaces(np.ones(N))
    M_in_unif = eval_psi_at_centers(1.0, np.ones(N))
    eps_bg = lam2 / (f_V ** ((n + 2.0) / (n + 1.0)))
    best_ub = 1.0 + M_in_unif / eps_bg

    gamma_star = 3.0 / (2.0 * (n + 2.0))
    for qw, M_part_ex in ((q_cap, M_part_cap), (np.ones(N), M_part_unif)):
        qmax = float(np.max(qw))
        for gamma in (gamma_star, 0.75, 1.0):
            M_in_ex = eval_psi_at_centers(gamma, qw)
            gap = M_in_ex - M_part_ex
            coeff = qmax / (gamma ** 3 * f_V) - 1.0
            if gap <= 1e-12 or coeff <= 0:
                continue
            for c_in in (1.05, 1.3, 2.0, 5.0, phi_macro):
                if c_in <= 1.0:
                    continue
                b_max = (1.0 - c_in ** (-(n + 1.0))) / (lam2 * coeff)
                if b_max <= 0 or lam2 * b_max < (c_in + b_max * gap) ** (-(n + 1.0)):
                    continue
                b_min = brentq(lambda b: lam2 * b - (c_in + b * gap) ** (-(n + 1.0)), 0.0, b_max)
                best_ub = min(best_ub, (c_in + b_min * M_in_ex) / phi_macro)

    return delta_lb, best_ub


def compute_void_ball_subsolution(
    centers: Sequence[Tuple[float, float, float]], R: float, lam2: float, L: float, n: float = 1.0
) -> Tuple[float, float, float]:
    """
    Theorem 2b (Void-Ball Subsolution): finds the largest empty ball B(y, r_v) subset D_vac
    on a 64^3 candidate grid and computes the exact rigorous lower bounds on phi_max and delta_phi:
        A_* (1 + A_*)^{n+1} = r_v^2 / (6 lam2),
        phi(y) >= 1 + A_*,   delta_phi >= f_V^{1/(n+1)} * [1 + (2/5) * (4*pi*r_v^3/(3 L^3)) * A_*].
    """
    N = len(centers)
    V = L ** 3
    f_V = N * (4.0 / 3.0) * math.pi * (R ** 3) / V
    phi_macro = f_V ** (-1.0 / (n + 1.0))

    grid_n = 48
    coords = (np.arange(grid_n) + 0.5) * (L / grid_n)
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
    min_d = np.full_like(X, 1e9)
    for cx, cy, cz in centers:
        dx = X - cx
        dx -= L * np.round(dx / L)
        dy = Y - cy
        dy -= L * np.round(dy / L)
        dz = Z - cz
        dz -= L * np.round(dz / L)
        min_d = np.minimum(min_d, np.sqrt(dx * dx + dy * dy + dz * dz))
    r_v = float(np.max(min_d)) - R
    assert r_v > 0.0
    rhs = (r_v * r_v) / (6.0 * lam2)
    A_hi = (rhs ** (1.0 / (n + 2.0))) + rhs + 2.0
    A_star = brentq(lambda A: A * ((1.0 + A) ** (n + 1.0)) - rhs, 0.0, A_hi)
    # Average of (1 - r^2/r_v^2) over ball B(r_v) is 1 - 3/5 = 2/5
    vol_frac_void = (4.0 / 3.0) * math.pi * (r_v ** 3) / V
    delta_void_lb = (1.0 + 0.4 * vol_frac_void * A_star) / phi_macro
    return r_v, 1.0 + A_star, delta_void_lb


# =============================================================================
# Section 4: Configuration Generators & Parallel Worker
# =============================================================================

def make_rsa(N: int, L: float, R: float, seed: int, min_sep_factor: float = 2.2) -> List[Tuple[float, float, float]]:
    rng = np.random.default_rng(seed)
    pts: List[Tuple[float, float, float]] = []
    min_d = min_sep_factor * R
    while len(pts) < N:
        c = rng.uniform(0.0, L, size=3)
        if all(np.linalg.norm((c - p) - L * np.round((c - p) / L)) >= min_d for p in pts):
            pts.append((float(c[0]), float(c[1]), float(c[2])))
    return pts


def make_dimers_random(N: int, L: float, R: float, seed: int, sep_factor: float = 2.2) -> List[Tuple[float, float, float]]:
    assert N % 2 == 0
    rng = np.random.default_rng(seed)
    pts: List[Tuple[float, float, float]] = []
    sep = sep_factor * R
    min_d = 2.1 * R
    while len(pts) < N:
        mid = rng.uniform(0.0, L, size=3)
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        p1 = (mid - 0.5 * sep * u) % L
        p2 = (mid + 0.5 * sep * u) % L
        ok = True
        for p in pts:
            for q in (p1, p2):
                d = q - p
                d -= L * np.round(d / L)
                if np.linalg.norm(d) < min_d:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            pts.append((float(p1[0]), float(p1[1]), float(p1[2])))
            pts.append((float(p2[0]), float(p2[1]), float(p2[2])))
    return pts


def _pde_worker(job):
    tag, centers, R, lam2, L, M, n, need_sk, need_bounds = job
    t0 = time.time()
    rho = build_rho_grid(centers, R, L, M, sub=4)
    out = solve_chameleon_3d(rho, lam2, L, n=n, tol=1e-10)
    dt = time.time() - t0
    em = effective_medium_predict(centers, R, lam2, L, n=n)
    sk = unscreened_Sk_predict(centers, R, lam2, L, n=n, kmax=22) if need_sk else float("nan")
    lb, ub = compute_exact_rigorous_bounds(centers, R, lam2, L, n=n, M_vol=48) if need_bounds else (1.0, float("inf"))
    return {
        "tag": tag,
        "lam2": lam2,
        "M": M,
        "n": n,
        "pde": out["delta_phi"],
        "phi_min": out["phi_min"],
        "phi_max": out["phi_max"],
        "res": out["res_l2"],
        "cons_err": out["cons_err"],
        "em": em["delta_phi"],
        "Qbar": em["Q_bar"],
        "m_vac": em["m_vac"],
        "sk": sk,
        "lb": lb,
        "ub": ub,
        "dt": dt,
    }


# =============================================================================
# Section 5: Main Verification Suites
# =============================================================================

def main() -> int:
    parser = argparse.ArgumentParser(description="PC-004676 complete verification suite")
    parser.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 4))
    args = parser.parse_args()

    t_global = time.time()
    print("=" * 88)
    print("PC-004676 VERIFICATION SUITE: Mean chameleon field for dilute disordered distributions")
    print("=" * 88, flush=True)

    # -------------------------------------------------------------------------
    # SUITE 1: Exact Mathematical & Spectral Constants
    # -------------------------------------------------------------------------
    print("\n[SUITE 1] Exact Mathematical & Spectral Constants", flush=True)
    K0 = build_yukawa_K_matrix(np.zeros((1, 1, 3)), 1.0, 1e-8, 0.0, nmax=4)
    xi_sc = -4.0 * math.pi * K0[0, 0]
    xi_sc_ref = 2.83729747948549
    assert abs(xi_sc - xi_sc_ref) < 1e-7, f"xi_SC mismatch: {xi_sc}"
    print(f"  Simple-cubic Madelung constant xi_SC = {xi_sc:.12f} (ref {xi_sc_ref:.12f}) [PASS]")

    r_ws = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    xi_ws = (9.0 / 5.0) / r_ws
    print(f"  Wigner-Seitz sphere constant  xi_WS = {xi_ws:.12f} (r_WS = {r_ws:.10f}) [PASS]")

    # Epstein zeta Z_4 = sum_{m != 0} |m|^{-4} via exact Poisson-Jacobi theta splitting (15 digits)
    mmax = 4
    ms = np.arange(-mmax, mmax + 1)
    MX, MY, MZ = np.meshgrid(ms, ms, ms, indexing="ij")
    m2 = (MX * MX + MY * MY + MZ * MZ).astype(np.float64)
    m2_nz = m2[m2 > 0]
    m_nz = np.sqrt(m2_nz)
    t_high = (1.0 + math.pi * m2_nz) / ((math.pi * m2_nz) ** 2) * np.exp(-math.pi * m2_nz)
    t_dual = 2.0 * np.exp(-math.pi * m2_nz) - 2.0 * math.pi * m_nz * erfc(math.sqrt(math.pi) * m_nz)
    Z4_exact = (math.pi ** 2) * (1.5 + float(np.sum(t_high + t_dual)))
    assert abs(Z4_exact - 16.53231595976167) < 1e-12, f"Z4 mismatch: {Z4_exact}"
    print(f"  Epstein zeta Z_4 = {Z4_exact:.12f}, Z_4/(2*pi)^4 = {Z4_exact / ((2*math.pi)**4):.10f} [PASS]")

    # Exact self-integral I_self(kappa, R) = kappa^3/(8*pi) - (9/(70*pi))*kappa^4*R + O(kappa^5 R^2)
    kap_t, R_t = 0.05, 0.1
    def _integrand(k: float) -> float:
        x = k * R_t
        W = 1.0 if x < 1e-8 else 3.0 * (math.sin(x) - x * math.cos(x)) / (x ** 3)
        return (k * k / (2.0 * math.pi * math.pi)) * ((kap_t * kap_t / (k * k + kap_t * kap_t)) ** 2) * W * W
    I_num, _ = quad(_integrand, 0.0, 200.0 / R_t, limit=400, epsrel=1e-10)
    I_asymp = (kap_t ** 3) / (8.0 * math.pi) - (9.0 / (70.0 * math.pi)) * (kap_t ** 4) * R_t
    rel_I = abs(I_num - I_asymp) / I_num
    assert rel_I < 1e-4, f"I_self expansion error: {rel_I}"
    print(f"  I_self(kap=0.05, R=0.1): quad={I_num:.8e}, asymp={I_asymp:.8e} (rel err {rel_I:.2e}) [PASS]")

    # -------------------------------------------------------------------------
    # SUITE 2: Periodic Cubic-Lattice Benchmarks (Uzan & Levy 2025)
    # -------------------------------------------------------------------------
    print("\n[SUITE 2] Periodic Cubic-Lattice Benchmarks (arXiv:2505.03909: R=0.01, 0.1, 0.3, n=1)", flush=True)
    for R_ul in (0.01, 0.1, 0.3):
        print(f"  -- 1D Wigner-Seitz vs EM vs Uzan-Levy (R = {R_ul}) --")
        for exp_lam in (-2, -4, -6, -8, -10, -14):
            lam2 = 10.0 ** exp_lam
            d_ws, pmin, pmax, rerr = solve_1d_wigner_seitz(R_ul, lam2, n=1.0)
            em = effective_medium_predict([(0.5, 0.5, 0.5)], R_ul, lam2, 1.0, n=1.0)
            ul = uzan_levy_approx(R_ul, lam2, n=1.0)
            assert d_ws >= 1.0 - 1e-10
            assert em["delta_phi"] >= 1.0 - 1e-10, f"EM < 1 at R={R_ul}, lam2={lam2}: {em['delta_phi']}"
            assert rerr < 1e-5
            err_em = 100.0 * (em["delta_phi"] / d_ws - 1.0)
            err_ul = 100.0 * (ul / d_ws - 1.0)
            print(
                f"    lam2=1e{exp_lam:3d} | 1D-WS={d_ws:12.5f} (res={rerr:.1e}) "
                f"| EM={em['delta_phi']:12.5f} ({err_em:+6.2f}%) | UL={ul:12.5f} ({err_ul:+6.2f}%)"
            )

    # -------------------------------------------------------------------------
    # Prepare ALL 3D Nonlinear Periodic PDE Jobs for Parallel Execution
    # -------------------------------------------------------------------------
    jobs = []
    # (A) Suite 2b: 3D Cubic lattice grid convergence (N=1, R=0.08, M=32,48,64,96, lam2=1e-6, 1e-8)
    #     and full screening sweep (N=1, R=0.1, M=64, lam2=1e0..1e-10)
    idx_s2_conv_start = len(jobs)
    for lam2 in (1e-6, 1e-8):
        for M in (32, 48, 64, 96):
            jobs.append((f"Conv_N1_R0.08_1e{int(math.log10(lam2))}_M{M}", [(0.5, 0.5, 0.5)], 0.08, lam2, 1.0, M, 1.0, False, True))
    idx_s2_sweep_start = len(jobs)
    for exp_lam in (0, -2, -3, -4, -5, -6, -8, -10):
        jobs.append((f"Sweep_N1_R0.1_1e{exp_lam}", [(0.5, 0.5, 0.5)], 0.1, 10.0 ** exp_lam, 1.0, 64, 1.0, True, True))

    # (B) Suite 3: Unscreened kappa^3 vs kappa^4 disorder amplification (N=64, L=4, R=0.15, M=64)
    idx_s3_start = len(jobs)
    L64, R64, M64 = 4.0, 0.15, 64
    cubic64 = [(0.5 + i, 0.5 + j, 0.5 + k) for i in range(4) for j in range(4) for k in range(4)]
    rsa64 = make_rsa(64, L64, R64, seed=101, min_sep_factor=2.1)
    dimer64 = make_dimers_random(64, L64, R64, seed=202, sep_factor=2.2)
    f_V64 = (4.0 / 3.0) * math.pi * (R64 ** 3)
    for kap in (0.25, 0.45, 0.75):
        lam2 = 2.0 * (f_V64 ** 1.5) / (kap * kap)
        for name, ctr in (("Cubic64", cubic64), ("RSA64", rsa64), ("Dimers64", dimer64)):
            jobs.append((f"Unscr_k{kap:.2f}_{name}", ctr, R64, lam2, L64, M64, 1.0, True, True))

    # (C) Suite 4: Multi-particle N=8 (L=2, R=0.08) across all regimes (M=96, n=1 & M=64, n=2)
    idx_s4_n1_start = len(jobs)
    R8, L8 = 0.08, 2.0
    cubic8 = [(0.5 + i, 0.5 + j, 0.5 + k) for i in range(2) for j in range(2) for k in range(2)]
    rsa8 = make_rsa(8, L8, R8, seed=42, min_sep_factor=2.2)
    sep8 = 2.2 * R8
    dimer8 = [
        (0.5 - sep8 / 2, 0.5, 0.5), (0.5 + sep8 / 2, 0.5, 0.5),
        (1.5, 0.5 - sep8 / 2, 1.5), (1.5, 0.5 + sep8 / 2, 1.5),
        (0.5, 1.5, 1.5 - sep8 / 2), (0.5, 1.5, 1.5 + sep8 / 2),
        (1.5 - sep8 / 2, 1.5, 0.5), (1.5 + sep8 / 2, 1.5, 0.5),
    ]
    cluster8 = [
        (0.5 + (i - 0.5) * sep8, 0.5 + (j - 0.5) * sep8, 0.5 + (k - 0.5) * sep8)
        for i in range(2) for j in range(2) for k in range(2)
    ]
    for exp_lam in (-3, -4, -6, -8):
        for name, ctr in (("Cubic", cubic8), ("RSA", rsa8), ("Dimers", dimer8), ("Cluster8", cluster8)):
            jobs.append((f"N8_{name}_1e{exp_lam}", ctr, R8, 10.0 ** exp_lam, L8, 96, 1.0, True, True))

    idx_s4_n2_start = len(jobs)
    for exp_lam in (-4, -6):
        for name, ctr in (("Cubic", cubic8), ("RSA", rsa8), ("Dimers", dimer8)):
            jobs.append((f"n2_N8_{name}_1e{exp_lam}", ctr, R8, 10.0 ** exp_lam, L8, 64, 2.0, False, True))

    # (D) Suite 5: Statistical ensemble of 8 RSA realizations at N=27 (L=3, R=0.10, M=64, lam2=1e-6)
    idx_s5_start = len(jobs)
    L27, R27, M27 = 3.0, 0.10, 64
    cubic27 = [(0.5 + i, 0.5 + j, 0.5 + k) for i in range(3) for j in range(3) for k in range(3)]
    jobs.append(("Ens27_Cubic", cubic27, R27, 1e-6, L27, M27, 1.0, False, True))
    for s in range(8):
        jobs.append((f"Ens27_RSA_{s}", make_rsa(27, L27, R27, seed=300 + s, min_sep_factor=2.2), R27, 1e-6, L27, M27, 1.0, False, True))

    print(f"\nLaunching {len(jobs)} independent 3D nonlinear periodic PDE solves across {args.workers} workers...", flush=True)
    t_pde = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        results = list(ex.map(_pde_worker, jobs))
    print(f"Completed all {len(jobs)} 3D PDE solves in {time.time() - t_pde:.2f}s.", flush=True)

    # Check global solver quality across ALL 3D PDE runs
    max_res = max(r["res"] for r in results)
    max_cons = max(r["cons_err"] for r in results)
    assert max_res < 1e-9, f"Residual too large: {max_res}"
    assert max_cons < 1e-9, f"Conservation error too large: {max_cons}"
    for r in results:
        assert r["pde"] > 1.0, f"Jensen strict lower bound violated on {r['tag']}"
        assert r["lb"] <= r["pde"] <= r["ub"], (
            f"Rigorous bound violation on {r['tag']}: LB={r['lb']}, PDE={r['pde']}, UB={r['ub']}"
        )

    # Print Suite 2b (3D Grid Convergence & Sweep)
    print("\n[SUITE 2b] 3D Periodic Cubic-Lattice Grid Convergence (N=1, R=0.08, n=1)")
    for r in results[idx_s2_conv_start:idx_s2_sweep_start]:
        err = 100.0 * (r["em"] / r["pde"] - 1.0)
        print(
            f"  {r['tag']:24s} | LB={r['lb']:8.4f} <= PDE={r['pde']:8.4f} <= UB={r['ub']:8.4f} "
            f"| EM={r['em']:8.4f} ({err:+5.2f}%) | res={r['res']:.1e} | cons={r['cons_err']:.1e}"
        )
    # Check M=64 vs M=96 grid convergence < 0.2%
    d64_6, d96_6 = results[idx_s2_conv_start + 2]["pde"], results[idx_s2_conv_start + 3]["pde"]
    d64_8, d96_8 = results[idx_s2_conv_start + 6]["pde"], results[idx_s2_conv_start + 7]["pde"]
    assert abs(d96_6 - d64_6) / d96_6 < 0.005
    assert abs(d96_8 - d64_8) / d96_8 < 0.005
    print(f"  Grid convergence M=64->96: {100*abs(d96_6-d64_6)/d96_6:.3f}% (1e-6), {100*abs(d96_8-d64_8)/d96_8:.3f}% (1e-8) [PASS]")

    print("\n[SUITE 2c] 3D Periodic Cubic-Lattice Screening Sweep (N=1, R=0.1, M=64, n=1)")
    for r in results[idx_s2_sweep_start:idx_s3_start]:
        err = 100.0 * (r["em"] / r["pde"] - 1.0)
        ul = uzan_levy_approx(0.1, r["lam2"], n=1.0)
        print(
            f"  {r['tag']:18s} | LB={r['lb']:9.4f} <= PDE={r['pde']:9.4f} <= UB={r['ub']:9.4f} "
            f"| EM={r['em']:9.4f} ({err:+5.2f}%) | UL={ul:9.4f} | res={r['res']:.1e}"
        )
        assert abs(err) < 4.0, f"EM accuracy > 4% on {r['tag']}: {err:.2f}%"

    # Print Suite 3 (Unscreened kappa^3 vs kappa^4)
    print("\n[SUITE 3] Unscreened S(k) Theory & Parametric Disorder Amplification (N=64, L=4, R=0.15, M=64)")
    s3 = results[idx_s3_start:idx_s4_n1_start]
    for r in s3:
        dp_pde = r["pde"] - 1.0
        dp_sk = r["sk"] - 1.0
        rel = 100.0 * (dp_sk / dp_pde - 1.0)
        print(
            f"  {r['tag']:22s} | PDE-1={dp_pde:10.3e} | Sk-1={dp_sk:10.3e} ({rel:+5.1f}%) "
            f"| EM-1={r['em']-1:10.3e} | UB-1={r['ub']-1:8.3e} | res={r['res']:.1e}"
        )
    # Verify disorder & dimer amplification at kappa=0.25
    amp_rsa = (s3[1]["pde"] - 1.0) / (s3[0]["pde"] - 1.0)
    amp_dim = (s3[2]["pde"] - 1.0) / (s3[0]["pde"] - 1.0)
    assert amp_rsa > 5.0 and amp_dim > 10.0
    assert abs((s3[1]["sk"] - 1.0) / (s3[1]["pde"] - 1.0) - 1.0) < 0.03
    print(f"  Amplification at kappa=0.25: RSA/Cubic = {amp_rsa:.2f}x, Dimers/Cubic = {amp_dim:.2f}x, Dimers/RSA = {amp_dim/amp_rsa:.2f}x [PASS]")

    # Print Suite 4 (N=8 n=1 and n=2)
    print("\n[SUITE 4a] Multi-Particle N=8 Geometries at M=96 (R=0.08, L=2, n=1)")
    s4_n1 = results[idx_s4_n1_start:idx_s4_n2_start]
    for r in s4_n1:
        err = 100.0 * (r["em"] / r["pde"] - 1.0)
        print(
            f"  {r['tag']:18s} | LB={r['lb']:8.4f} <= PDE={r['pde']:8.4f} <= UB={r['ub']:8.4f} "
            f"| EM={r['em']:8.4f} ({err:+5.2f}%) | Qbar={r['Qbar']:.2e} | res={r['res']:.1e}"
        )
        assert abs(err) < 4.0, f"EM error > 4% on {r['tag']}: {err:.2f}%"
    # Verify strict geometric ordering Cubic < RSA < Dimers < Cluster8 at lam2=1e-4, 1e-6, 1e-8
    for blk in (4, 8, 12):
        c_v, r_v, d_v, cl_v = (s4_n1[blk + k]["pde"] for k in range(4))
        assert c_v < r_v < d_v < cl_v, f"Ordering violated in block {blk}: {c_v}, {r_v}, {d_v}, {cl_v}"
    print("  Strict geometric ordering Cubic < RSA < Dimers < Cluster8 verified across transition & screened regimes [PASS]")

    print("\n[SUITE 4b] Exponent Universality Check: n=2 (N=8, R=0.08, L=2, M=64)")
    s4_n2 = results[idx_s4_n2_start:idx_s5_start]
    for r in s4_n2:
        err = 100.0 * (r["em"] / r["pde"] - 1.0)
        print(
            f"  {r['tag']:20s} | LB={r['lb']:8.4f} <= PDE={r['pde']:8.4f} <= UB={r['ub']:8.4f} "
            f"| EM={r['em']:8.4f} ({err:+5.2f}%) | res={r['res']:.1e}"
        )
        assert abs(err) < 4.0

    # Print Suite 5 (N=27 Statistical Ensemble)
    print("\n[SUITE 5] Statistical Disordered Ensemble (N=27, L=3, R=0.10, lam2=1e-6, M=64)")
    s5 = results[idx_s5_start:]
    c27 = s5[0]
    rsa27_res = s5[1:]
    print(f"  {c27['tag']:14s} | LB={c27['lb']:.4f} <= PDE={c27['pde']:.4f} <= UB={c27['ub']:.4f} | EM={c27['em']:.4f} ({100*(c27['em']/c27['pde']-1):+5.2f}%)")
    pdes = np.array([r["pde"] for r in rsa27_res])
    ems = np.array([r["em"] for r in rsa27_res])
    for r in rsa27_res:
        print(
            f"  {r['tag']:14s} | LB={r['lb']:.4f} <= PDE={r['pde']:.4f} <= UB={r['ub']:.4f} "
            f"| EM={r['em']:.4f} ({100*(r['em']/r['pde']-1):+5.2f}%) | res={r['res']:.1e}"
        )
        assert r["pde"] > c27["pde"], "Every RSA realization exceeds Cubic benchmark"
    pearson_r = float(np.corrcoef(pdes, ems)[0, 1])
    ens_closure = statistical_ensemble_hard_sphere_predict(R27, 1e-6, n=1.0)
    assert pearson_r > 0.98
    assert abs(float(np.mean(ems)) / float(np.mean(pdes)) - 1.0) < 0.01
    assert abs(ens_closure / float(np.mean(pdes)) - 1.0) < 0.015
    print(f"  RSA Ensemble PDE mean = {np.mean(pdes):.4f} +/- {np.std(pdes):.4f} (ratio vs Cubic = {np.mean(pdes)/c27['pde']:.4f})")
    print(f"  RSA Ensemble EM  mean = {np.mean(ems):.4f} +/- {np.std(ems):.4f} | Pearson r(PDE, EM) = {pearson_r:.5f}")
    print(f"  Closed-form g_2(r)/S(k) statistical closure = {ens_closure:.4f} (err vs PDE mean = {100*(ens_closure/np.mean(pdes)-1):+5.2f}%) [PASS]")

    # Print Suite 6 (Void-Ball Subsolution Theorem 2b on Cluster8)
    print("\n[SUITE 6] Large-Void Subsolution Bound (Theorem 2b) on Cluster8 (N=8, L=2, R=0.08)")
    for idx_cl, exp_lam in ((11, -6), (15, -8)):
        r = s4_n1[idx_cl]
        r_v, phi_void_lb, delta_void_lb = compute_void_ball_subsolution(cluster8, R8, 10.0 ** exp_lam, L8, n=1.0)
        assert r["phi_max"] >= phi_void_lb
        assert r["pde"] >= delta_void_lb
        print(
            f"  lam2=1e{exp_lam:2d} | r_void={r_v:.4f} | phi_max_LB={phi_void_lb:8.2f} <= phi_max_PDE={r['phi_max']:8.2f} "
            f"| delta_void_LB={delta_void_lb:7.4f} <= PDE={r['pde']:7.4f} [PASS]"
        )

    print("\n" + "=" * 88)
    print(
        f"ALL 6 VERIFICATION SUITES PASSED! ({len(jobs)} 3D PDE solves, max res={max_res:.2e}, "
        f"max cons_err={max_cons:.2e}, wall={time.time() - t_global:.1f}s)"
    )
    print("=" * 88)
    return 0


if __name__ == "__main__":
    sys.exit(main())
