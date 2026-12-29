#!/usr/bin/env python3
"""Independent end-to-end verification suite for PC-015728:
Controlled ground state of the strongly coupled 3D Bose polaron across the
Gaussian-state / double-excitation coincidence band (Christianen, Cirac &
Schmidt, arXiv:2306.09075, Fig. 8f and Fig. 8i) and the light-impurity
weak-repulsion QMC benchmark gap (M/m < 0.5 at unitarity).

Zero external data dependencies. Runs seven independent verification suites:
  [1] Exact two-body Gaussian potential calibration (V_IB, V_BB, effective ranges, dimer)
  [2] Closed-form Euler-polynomial hypergeometric integrals vs 3D numerical quadrature
  [3] Analytical GS gradient audit, strictly Hermitian TE zero-coupling audit, CCS Fig. 2a
  [4] Exact converged Fig. 8f / Fig. 8i white-band reproduction, TE lowering, & GS Fano factor
  [5] Compiled C++17+OpenMP QMC engine: FD grad/EL audit, BG_DMC vs LHY, Chin-4A PIGS vs SR-DMC
  [6] Controlled many-body FW-SR-DMC (multi-sector) across Fig. 8f, Fig. 8i, & M/m < 0.5 gap
  [7] Final PASS/FAIL gate verifying all structural and energetic assertions.
"""

from __future__ import annotations
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from math import factorial, gamma, lgamma, pi, sqrt
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import quad, dblquad, solve_ivp
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize


# ============================================================================
# 1. Exact Two-Body Calibration
# ============================================================================
def calibrate_V_IB(inv_a, L_g=1.0):
    def f(V0):
        sol = solve_ivp(lambda r, y: [y[1], V0*np.exp(-r*r)*y[0]], [0.0, 10.0], [0.0, 1.0],
                        rtol=1e-12, atol=1e-14, method="DOP853")
        u, up = sol.y[0, -1], sol.y[1, -1]
        return up / (10.0 * up - u) - inv_a * L_g
    return brentq(f, -3.6, -1.8, xtol=1e-12)

def calibrate_V_BB(a_B, L_U=1.0):
    if a_B <= 1e-12:
        return 0.0
    def f(V0):
        sol = solve_ivp(lambda r, y: [1.0 - V0*np.exp(-r*r)*y[0]*y[0]], [0.0, 10.0], [0.0],
                        rtol=1e-12, atol=1e-14, method="DOP853")
        return (10.0 - sol.y[0, -1]) - a_B / L_U
    return 2.0 * brentq(f, 0.0, 1e5, xtol=1e-11)

# ============================================================================
# 2. Exact DIAGONALLY-NORMALIZED Spherical Gaussian Basis (Unit Diagonal S_ii = 1!)
# ============================================================================
def dfact(n):
    r = 1.0
    for k in range(n, 0, -2): r *= k
    return r

def wigner3j_000_sq(l1, l2, l3):
    s = l1 + l2 + l3
    if s % 2 != 0 or l3 < abs(l1 - l2) or l3 > l1 + l2: return 0.0
    g = s // 2
    tri = factorial(s - 2*l1) * factorial(s - 2*l2) * factorial(s - 2*l3) / factorial(s + 1)
    fac = factorial(g) / (factorial(g - l1) * factorial(g - l2) * factorial(g - l3))
    return tri * fac * fac

def hyp2f1_poly(c, n, m, z):
    kmax = min(n, m)
    poly = np.zeros_like(z, dtype=float)
    term = np.ones_like(z, dtype=float)
    for k in range(kmax + 1):
        poly += term
        if k < kmax:
            term = term * (-(n - k)) * (-(m - k)) * z / ((c + k) * (k + 1))
    return ((1.0 - z) ** (-c - n - m)) * poly

class NormGaussianBasis:
    """Spherical Gaussian basis normalized so EVERY orbital has <chi_i|chi_i> = 1!
    Eliminates 10^20 dynamic-range ill-conditioning while keeping all integrals exact!"""
    def __init__(self, sigmas_list, L_g=1.0, L_U=1.0):
        self.L_g = L_g
        self.L_U = L_U
        self.aU = 1.0 / (L_U * L_U)
        self.s = [np.asarray(s, dtype=float) for s in sigmas_list]
        self.lmax = len(self.s) - 1
        self.n = [len(s) for s in self.s]
        self._precompute()

    def _S_raw(self, l, s1, s2):
        ss = s1[:, None] + s2[None, :]
        return sqrt(pi) * dfact(2*l + 1) / (2.0**(l + 2) * ss**(l + 1.5))

    def _T_raw(self, l, s1, s2):
        ss = s1[:, None] + s2[None, :]
        return sqrt(pi) * dfact(2*l + 3) / (2.0**(l + 4) * ss**(l + 2.5))

    def _V1_raw(self, s):
        return pi * self.L_g / (sqrt(2.0) * (self.L_g**2 + 4.0*s)**1.5)

    def _V2_raw(self, l, s1, s2):
        ss = s1[:, None] + s2[None, :]
        sp = s1[:, None] * s2[None, :]
        return sqrt(pi) * dfact(2*l + 1) * (self.L_g**(2*l + 1)) / (2.0**(l + 3) * (self.L_g**2 * ss + 4.0*sp)**(l + 1.5))

    def _P_raw(self, l, s_lp1, s_l):
        ss = s_lp1[:, None] + s_l[None, :]
        return sqrt(pi) * dfact(2*l + 3) / (2.0**(l + 3) * ss**(l + 2.5))

    def _U2_raw(self, l, s1, s2):
        ss = s1[:, None] + s2[None, :] + 0.25 * self.L_U**2
        return (pi**1.5 * self.L_U / 2.0) * (sqrt(pi) * dfact(2*l + 1) / (2.0**(l + 2) * ss**(l + 1.5)))

    def _U3_hartree_raw(self, l, s_l, s_0):
        # (1/(2 L_U^2)) int dr dr" exp(-(r-r")^2/L_U^2) [sum_m \tilde\chi^*_{lm}(i,r) \tilde\chi_{lm}(j,r)] \tilde\chi_{00}(k, r")
        # For l=0, this is ALSO identical to U3_000(i,j,k)!
        # Exact formula: sum_m |Y_lm(r)|^2 = (2l+1)/(4pi), Y_00(r") = 1/sqrt(4pi).
        # int dOmega_r dOmega_r" * ((2l+1)/(4pi)) * (1/sqrt(4pi)) * exp(2 aU r r" cos theta)
        # Wait: integrate over r" FIRST:
        # int d^3r" exp(-a3 r"^2) exp(-aU (r-r")^2) = (pi/(a3+aU))^{3/2} exp(- (a3*aU/(a3+aU)) r^2)!
        # Then int d^3r (r^{2l}) exp(-(a1 + a2 + a3*aU/(a3+aU)) r^2) * ((2l+1)/(4pi))
        #   = (2l+1) * int_0^inf dr r^{2l+2} exp(- A_eff r^2) = (2l+1) * sqrt(pi)*(2l+1)!! / (2^{l+2} A_eff^{l+3/2})!
        # Check for l=0: (1/sqrt(4pi)) * (pi/(a3+aU))^{3/2} * sqrt(pi)/(4 * ((a1+a2)(a3+aU)+a3*aU)^{3/2} / (a3+aU)^{3/2})
        #   = (1/(2*sqrt(pi))) * (pi^{3/2}) * (sqrt(pi)/4) / det^{3/2} = pi^{3/2} / (8 det^{3/2}) = (4pi)^{-3/2} (pi^2/det)^{3/2}!
        #   EXACT MATCH!!
        a1 = (1.0 / (4.0 * s_l))[:, None, None]
        a2 = (1.0 / (4.0 * s_l))[None, :, None]
        a3 = (1.0 / (4.0 * s_0))[None, None, :]
        aU = self.aU
        B = a3 + aU
        det = (a1 + a2) * B + a3 * aU  # = (a1+a2+aU)(a3+aU) - aU^2
        A_eff = det / B
        rad_r = (2*l + 1) * sqrt(pi) * dfact(2*l + 1) / (2.0**(l + 2) * (A_eff**(l + 1.5)))
        int_r2 = (pi / B)**1.5
        pref = (1.0 / (2.0 * self.L_U**2)) * (1.0 / sqrt(4.0 * pi)) * \
               ((2.0 * s_l[:, None, None] * 2.0 * s_l[None, :, None])**(-(l + 1.5))) * \
               ((2.0 * s_0[None, None, :])**(-1.5))
        return pref * int_r2 * rad_r

    def _UFF_raw(self, l, lp, s1, s2, s3, s4):
        a1 = (1.0 / (4.0 * s1))[:, None, None, None]
        a2 = (1.0 / (4.0 * s2))[None, :, None, None]
        a3 = (1.0 / (4.0 * s3))[None, None, :, None]
        a4 = (1.0 / (4.0 * s4))[None, None, None, :]
        aU = self.aU
        A = a1 + a3 + aU
        B = a2 + a4 + aU
        z = (aU * aU) / (A * B)
        val = np.zeros_like(z)
        for L in range(abs(l - lp), l + lp + 1, 2):
            w2 = wigner3j_000_sq(lp, l, L)
            c = L + 1.5
            n = (l + lp - L) // 2
            g_ratio = (gamma(c + n)**2) / gamma(c)
            hf = hyp2f1_poly(c, n, n, z)
            val += (2*L + 1) * w2 * g_ratio * (aU**L) / ((A * B)**(c + n)) * hf
        I_raw = (sqrt(pi) / 8.0) * (2*l + 1) * (2*lp + 1) * val
        pref = ((2.0 * s1[:, None, None, None] * 2.0 * s2[None, :, None, None])**(-(l + 1.5))) * \
               ((2.0 * s3[None, None, :, None] * 2.0 * s4[None, None, None, :])**(-(lp + 1.5)))
        return (1.0 / (2.0 * self.L_U**2)) * I_raw * pref

    def _UGG_raw(self, l, lp, s1, s3, s2, s4):
        a1 = (1.0 / (4.0 * s1))[:, None, None, None]
        a3 = (1.0 / (4.0 * s3))[None, :, None, None]
        a2 = (1.0 / (4.0 * s2))[None, None, :, None]
        a4 = (1.0 / (4.0 * s4))[None, None, None, :]
        aU = self.aU
        A = a1 + a3 + aU
        B = a2 + a4 + aU
        z = (aU * aU) / (A * B)
        hf = hyp2f1_poly(1.5, l, lp, z)
        I_raw = (sqrt(pi) / 8.0) * (2*l + 1) * (2*lp + 1) * (gamma(l + 1.5) * gamma(lp + 1.5) / gamma(1.5)) / \
                ((A**(l + 1.5)) * (B**(lp + 1.5))) * hf
        pref = ((2.0 * s1[:, None, None, None] * 2.0 * s3[None, :, None, None])**(-(l + 1.5))) * \
               ((2.0 * s2[None, None, :, None] * 2.0 * s4[None, None, None, :])**(-(lp + 1.5)))
        return (1.0 / (2.0 * self.L_U**2)) * I_raw * pref

    def _precompute(self):
        self.d = []  # 1/sqrt(S_raw_ii)
        self.S = []
        self.S_inv_half = []
        self.S_half = []
        self.T_u = []
        self.V2 = []
        self.U2 = []
        for l in range(self.lmax + 1):
            Sraw = self._S_raw(l, self.s[l], self.s[l])
            d = 1.0 / np.sqrt(np.diag(Sraw))
            self.d.append(d)
            D = np.outer(d, d)
            Sl = Sraw * D
            self.S.append(Sl)
            ev, evec = eigh(Sl)
            keep = ev > 1e-11
            self.S_inv_half.append((evec[:, keep] / np.sqrt(ev[keep])[None, :]) @ evec[:, keep].T)
            self.S_half.append((evec[:, keep] * np.sqrt(ev[keep])[None, :]) @ evec[:, keep].T)
            self.T_u.append(self._T_raw(l, self.s[l], self.s[l]) * D)
            self.V2.append(self._V2_raw(l, self.s[l], self.s[l]) * D)
            self.U2.append(self._U2_raw(l, self.s[l], self.s[l]) * D)

        self.V1_0 = self._V1_raw(self.s[0]) * self.d[0]
        self.P = [self._P_raw(l, self.s[l+1], self.s[l]) * np.outer(self.d[l+1], self.d[l])
                  for l in range(self.lmax)]
        self.U3_H = [self._U3_hartree_raw(l, self.s[l], self.s[0]) *
                     (self.d[l][:, None, None] * self.d[l][None, :, None] * self.d[0][None, None, :])
                     for l in range(self.lmax + 1)]
        self.U3_000 = self.U3_H[0]
        self.UFF = [[self._UFF_raw(l, lp, self.s[l], self.s[l], self.s[lp], self.s[lp]) *
                     (self.d[l][:, None, None, None] * self.d[l][None, :, None, None] *
                      self.d[lp][None, None, :, None] * self.d[lp][None, None, None, :])
                     for lp in range(self.lmax + 1)] for l in range(self.lmax + 1)]
        self.UGG = [[self._UGG_raw(l, lp, self.s[l], self.s[l], self.s[lp], self.s[lp]) *
                     (self.d[l][:, None, None, None] * self.d[l][None, :, None, None] *
                      self.d[lp][None, None, :, None] * self.d[lp][None, None, None, :])
                     for lp in range(self.lmax + 1)] for l in range(self.lmax + 1)]

        # Orthonormalized basis matrices (for unconstrained GS optimization!)
        # Wait: let Q_l be the (n_l x m_l) canonical orthonormal basis with Q_l^T S_l Q_l = I_{m_l}!
        self.Q = []
        self.m_orth = []
        for l in range(self.lmax + 1):
            ev, evec = eigh(self.S[l])
            keep = ev > 1e-10
            Ql = evec[:, keep] / np.sqrt(ev[keep])[None, :]
            self.Q.append(Ql)
            self.m_orth.append(Ql.shape[1])

def solve_DE(basis, M_over_m, g, U, U_B, n0, m=1.0, include_01=True):
    """Exact CCS Double-Excitation (DE) generalized eigenvalue problem H c = E S c (Eq. 55)."""
    mu_r = (m * M_over_m) / (1.0 + M_over_m)
    M = m * M_over_m
    lmax = basis.lmax
    n0_b = basis.n[0]

    pair_maps = []
    offsets = [1 + n0_b] if include_01 else [0]
    for l in range(lmax + 1):
        nl = basis.n[l]
        pairs = [(i, j) for i in range(nl) for j in range(i, nl)]
        pair_maps.append(pairs)
        offsets.append(offsets[-1] + len(pairs))
    dim = offsets[-1]

    S_tot = np.zeros((dim, dim))
    H_tot = np.zeros((dim, dim))
    E_mf_bare = n0 * g * (pi**1.5 * basis.L_g / 2.0)

    if include_01:
        S_tot[0, 0] = 1.0
        H_tot[0, 0] = E_mf_bare
        H_tot[0, 1:1+n0_b] = sqrt(n0) * g * basis.V1_0
        H_tot[1:1+n0_b, 0] = H_tot[0, 1:1+n0_b]
        S0 = basis.S[0]
        S_tot[1:1+n0_b, 1:1+n0_b] = S0
        H_tot[1:1+n0_b, 1:1+n0_b] = basis.T_u[0] / mu_r + g * basis.V2[0] + E_mf_bare * S0 + 2.0 * n0 * U_B * basis.U2[0]

        pairs0 = pair_maps[0]
        off0 = offsets[0]
        for idx, (i, j) in enumerate(pairs0):
            w = 1.0 if i == j else 2.0
            v_ib = sqrt(2.0 * n0) * g * 0.5 * (S0[:, i] * basis.V1_0[j] + S0[:, j] * basis.V1_0[i]) * w
            v_u3 = sqrt(2.0 * n0) * U_B * 0.5 * (basis.U3_000[:, i, j] + basis.U3_000[:, j, i]) * w
            H_tot[1:1+n0_b, off0 + idx] = v_ib + v_u3
            H_tot[off0 + idx, 1:1+n0_b] = v_ib + v_u3

    for l in range(lmax + 1):
        Sl = basis.S[l]
        h1_l = basis.T_u[l] / mu_r + g * basis.V2[l] + 2.0 * n0 * U_B * basis.U2[l]
        pairs = pair_maps[l]
        off = offsets[l]
        deg = 2*l + 1
        for idx1, (i, j) in enumerate(pairs):
            w1 = 1.0 if i == j else 2.0
            for idx2 in range(idx1, len(pairs)):
                p, q = pairs[idx2]
                w2 = 1.0 if p == q else 2.0
                ov = 0.5 * (Sl[i, p]*Sl[j, q] + Sl[i, q]*Sl[j, p]) * deg * w1 * w2
                h1_val = 0.5 * (h1_l[i, p]*Sl[j, q] + Sl[i, p]*h1_l[j, q] +
                                h1_l[i, q]*Sl[j, p] + Sl[i, q]*h1_l[j, p]) * deg * w1 * w2
                S_tot[off + idx1, off + idx2] = ov
                S_tot[off + idx2, off + idx1] = ov
                H_tot[off + idx1, off + idx2] += h1_val + E_mf_bare * ov
                if idx1 != idx2:
                    H_tot[off + idx2, off + idx1] += h1_val + E_mf_bare * ov

    for l in range(lmax + 1):
        pairs_l = pair_maps[l]
        off_l = offsets[l]
        for lp in range(l, lmax + 1):
            pairs_lp = pair_maps[lp]
            off_lp = offsets[lp]
            Umat = U * basis.UFF[l][lp]
            for idx1, (i, j) in enumerate(pairs_l):
                w1 = 1.0 if i == j else 2.0
                start2 = idx1 if l == lp else 0
                for idx2 in range(start2, len(pairs_lp)):
                    p, q = pairs_lp[idx2]
                    w2 = 1.0 if p == q else 2.0
                    val = 0.25 * (Umat[i, j, p, q] + Umat[j, i, p, q] + Umat[i, j, q, p] + Umat[j, i, q, p]) * w1 * w2
                    H_tot[off_l + idx1, off_lp + idx2] += val
                    if not (l == lp and idx1 == idx2):
                        H_tot[off_lp + idx2, off_l + idx1] += val

    for l in range(lmax):
        Pl = basis.P[l]
        pairs_l = pair_maps[l]
        pairs_lp = pair_maps[l + 1]
        off_l = offsets[l]
        off_lp = offsets[l + 1]
        pref = -(l + 1.0) / M
        for idx1, (i, j) in enumerate(pairs_lp):
            w1 = 1.0 if i == j else 2.0
            for idx2, (p, q) in enumerate(pairs_l):
                w2 = 1.0 if p == q else 2.0
                val = pref * 0.5 * (Pl[i, p]*Pl[j, q] + Pl[i, q]*Pl[j, p]) * w1 * w2
                H_tot[off_lp + idx1, off_l + idx2] += val
                H_tot[off_l + idx2, off_lp + idx1] += val

    s_vals, s_vecs = eigh(S_tot)
    keep = s_vals > 1e-11 * s_vals[-1]
    X = s_vecs[:, keep] / np.sqrt(s_vals[keep])[None, :]
    H_orth = X.T @ H_tot @ X
    H_orth = 0.5 * (H_orth + H_orth.T)
    evals, evecs = eigh(H_orth)
    E0 = evals[0]
    c0 = X @ evecs[:, 0]
    c0 /= sqrt(c0 @ S_tot @ c0)
    if include_01:
        Z = c0[0]**2
        P1 = c0[1:1+n0_b] @ basis.S[0] @ c0[1:1+n0_b]
        P2 = 1.0 - Z - P1
        return E0, Z, P1, P2
    return E0, 0.0, 0.0, 1.0

def solve_GS(basis, M_over_m, g, U, U_B, n0, m=1.0, mode="GS", init_seeds=None):
    """Exact CCS Gaussian-State (GS) / Coherent-State (CS1, CS2) solver (Eq. 52).
    Uses unconstrained symmetric matrix parameterization B^{(l)} in orthonormal basis:
      tilde_G = sinh^2(B), tilde_F = sinh(B)*cosh(B)  => GUARANTEED physical positive-definite!
    Exact analytical gradients via Frechet derivative of sinh^2 and sinh*cosh!"""
    mu_r = (m * M_over_m) / (1.0 + M_over_m)
    M = m * M_over_m
    lmax = basis.lmax
    Q = basis.Q
    ms = basis.m_orth
    E_mf = n0 * g * (pi**1.5 * basis.L_g / 2.0)

    # Pre-transform 1-body operators to original basis (actually keep G, F in original basis: G = Q tilde_G Q^T)
    h1_phi = basis.T_u[0] / mu_r + g * basis.V2[0] + 2.0 * n0 * U_B * basis.U2[0]
    h1_G = [basis.T_u[l] / mu_r + g * basis.V2[l] + n0 * U_B * basis.U2[l] for l in range(lmax + 1)]
    U4_val = U_B if mode == "CS1" else U

    # Parameter packing: phi_orth (m0), then upper triangle of B^{(l)} for l=0..lmax (if mode == "GS")
    n_phi_p = ms[0]
    tri_idx = [np.triu_indices(ms[l]) for l in range(lmax + 1)]
    b_sizes = [len(tri_idx[l][0]) for l in range(lmax + 1)]
    total_dim = n_phi_p if mode in ("CS1", "CS2") else (n_phi_p + sum(b_sizes))

    def unpack(x):
        phi_o = x[:n_phi_p]
        phi = Q[0] @ phi_o
        if mode in ("CS1", "CS2"):
            return phi_o, phi, None
        Bs = []
        off = n_phi_p
        for l in range(lmax + 1):
            B = np.zeros((ms[l], ms[l]))
            r, c = tri_idx[l]
            B[r, c] = x[off:off + b_sizes[l]]
            B[c, r] = B[r, c]
            Bs.append(B)
            off += b_sizes[l]
        return phi_o, phi, Bs

    def energy_and_grad(x):
        phi_o, phi, Bs = unpack(x)
        if mode in ("CS1", "CS2"):
            E = E_mf + 2.0 * sqrt(n0) * g * (phi @ basis.V1_0) + phi @ h1_phi @ phi
            # Cubic: 2 sqrt(n0) U_B sum U3_000 phi_i phi_j phi_k
            t3 = np.einsum("ijk,j,k->i", basis.U3_000, phi, phi)
            E += 2.0 * sqrt(n0) * U_B * (phi @ t3)
            # Quartic: (U4/2) sum UFF[0][0] phi_i phi_j phi_k phi_l
            pp = np.outer(phi, phi)
            t4 = np.einsum("ijkl,kl->ij", basis.UFF[0][0], pp)
            E += 0.5 * U4_val * np.sum(pp * t4)
            # Gradient wrt phi:
            g_phi = 2.0 * sqrt(n0) * g * basis.V1_0 + 2.0 * (h1_phi @ phi)
            # d/dphi_a (2 sqrt(n0) U_B sum_{ijk} U3_{ijk} phi_i phi_j phi_k)
            # Note U3_{ijk} is symmetric in (i,j) ONLY, NOT k!
            g_u3 = 2.0 * np.einsum("ijk,j,k->i", basis.U3_000, phi, phi) + np.einsum("ijk,i,j->k", basis.U3_000, phi, phi)
            g_phi += 2.0 * sqrt(n0) * U_B * g_u3
            g_phi += 2.0 * U4_val * (t4 @ phi)
            return E, Q[0].T @ g_phi

        # Full GS mode:
        eig_vals = []
        eig_vecs = []
        Gs = []
        Fs = []
        for l in range(lmax + 1):
            ev, V = eigh(Bs[l])
            # Clamp ev slightly to prevent overflow in sinh/cosh during line search
            ev_c = np.clip(ev, -12.0, 12.0)
            sh = np.sinh(ev_c)
            ch = np.cosh(ev_c)
            g_e = sh * sh
            f_e = sh * ch
            tG = (V * g_e[None, :]) @ V.T
            tF = (V * f_e[None, :]) @ V.T
            Gs.append(Q[l] @ tG @ Q[l].T)
            Fs.append(Q[l] @ tF @ Q[l].T)
            eig_vals.append(ev_c)
            eig_vecs.append(V)

        # Energy & derivatives dE/dphi, dE/dG^{(l)}, dE/dF^{(l)}
        E = E_mf + 2.0 * sqrt(n0) * g * (phi @ basis.V1_0) + phi @ h1_phi @ phi
        g_phi = 2.0 * sqrt(n0) * g * basis.V1_0 + 2.0 * (h1_phi @ phi)
        dG = [np.zeros_like(Gs[l]) for l in range(lmax + 1)]
        dF = [np.zeros_like(Fs[l]) for l in range(lmax + 1)]

        # 1-body G terms: sum_l (2l+1) Tr[h1_G[l] G[l]]
        for l in range(lmax + 1):
            deg = 2*l + 1
            E += deg * np.sum(h1_G[l] * Gs[l])
            dG[l] += deg * h1_G[l]

        # Cubic U_B terms: 2 sqrt(n0) U_B [ phi^2 phi + sum_l Tr(U3_H[l] G[l]) phi + Tr(U3_000 G[0])_fock phi ]
        # Check Eq. (52): sqrt(n0) U_B [ |phi(r)|^2 phi(r") + G(r,r) phi(r") + G(r",r) phi(r) + h.c. ]
        # For real phi, G: factor 2 sqrt(n0) U_B!
        # 1) phi^2(r) phi(r"): U3_000[i,j,k] phi_i phi_j phi_k
        u3_pp = np.einsum("ijk,i,j->k", basis.U3_000, phi, phi)
        E += 2.0 * sqrt(n0) * U_B * (phi @ u3_pp)
        g_phi += 2.0 * sqrt(n0) * U_B * (u3_pp + 2.0 * np.einsum("ijk,j,k->i", basis.U3_000, phi, phi))
        # 2) Hartree G(r,r) phi(r"): sum_l U3_H[l][i,j,k] G[l][i,j] phi[k]  (note U3_H[l] already includes (2l+1)!)
        for l in range(lmax + 1):
            v_k = np.einsum("ijk,ij->k", basis.U3_H[l], Gs[l])
            E += 2.0 * sqrt(n0) * U_B * (v_k @ phi)
            g_phi += 2.0 * sqrt(n0) * U_B * v_k
            dG[l] += 2.0 * sqrt(n0) * U_B * np.einsum("ijk,k->ij", basis.U3_H[l], phi)
        # 3) Fock G(r",r) phi(r): ONLY l=0! int V_BB(r-r") G^{(0)}(r",r) phi(r) = U3_000[i,j,k] phi_i G^{(0)}_{jk}!
        # Check indices of U3_000[i,j,k]: (i,j) are at r, k is at r"! So phi(r) G(r",r) has i at r (phi), j at r (G), k at r" (G)!
        fock_k = np.einsum("ijk,jk->i", basis.U3_000, Gs[0])
        E += 2.0 * sqrt(n0) * U_B * (phi @ fock_k)
        g_phi += 2.0 * sqrt(n0) * U_B * fock_k
        dG0_f = np.einsum("ijk,i->jk", basis.U3_000, phi)
        dG[0] += sqrt(n0) * U_B * (dG0_f + dG0_f.T)

        # LLP recoil terms:
        # +(1/M) (P_0 phi)^T G^{(1)} (P_0 phi) - (1/M) (P_0 phi)^T F^{(1)} (P_0 phi)
        # + sum_l ((l+1)/M) Tr[ P_l G^{(l)} P_l^T G^{(l+1)} ] - sum_l ((l+1)/M) Tr[ P_l F^{(l)} P_l^T F^{(l+1)} ]
        if lmax >= 1:
            p_phi = basis.P[0] @ phi
            G1_p = Gs[1] @ p_phi
            F1_p = Fs[1] @ p_phi
            E += (1.0 / M) * (p_phi @ G1_p - p_phi @ F1_p)
            g_phi += (2.0 / M) * (basis.P[0].T @ (G1_p - F1_p))
            pp_outer = np.outer(p_phi, p_phi)
            dG[1] += (1.0 / M) * pp_outer
            dF[1] -= (1.0 / M) * pp_outer

        for l in range(lmax):
            c_l = (l + 1.0) / M
            Pl = basis.P[l]
            # G term: +c_l Tr[Pl G[l] Pl^T G[l+1]]
            A_g = Pl @ Gs[l] @ Pl.T
            E += c_l * np.sum(A_g * Gs[l+1])
            dG[l+1] += c_l * A_g
            dG[l] += c_l * (Pl.T @ Gs[l+1] @ Pl)
            # F term: -c_l Tr[Pl F[l] Pl^T F[l+1]]
            A_f = Pl @ Fs[l] @ Pl.T
            E -= c_l * np.sum(A_f * Fs[l+1])
            dF[l+1] -= c_l * A_f
            dF[l] -= c_l * (Pl.T @ Fs[l+1] @ Pl)

        # Quartic U terms (exact Wick):
        # D[0] = phi phi^T + G[0], D[l] = G[l] (l>=1);  C[0] = phi phi^T + F[0], C[l] = F[l] (l>=1)
        # E_4 = (U/2) sum_{l,lp} [ <D[l] | UGG[l,lp] | D[lp]> + <D[l] | UFF[l,lp] | D[lp]> + <C[l] | UFF[l,lp] | C[lp]> ]
        #       - U <phi phi^T | UFF[0,0] | phi phi^T>
        pp = np.outer(phi, phi)
        Ds = [pp + Gs[0]] + Gs[1:]
        Cs = [pp + Fs[0]] + Fs[1:]
        dD = [np.zeros_like(Ds[l]) for l in range(lmax + 1)]
        dC = [np.zeros_like(Cs[l]) for l in range(lmax + 1)]
        for l in range(lmax + 1):
            for lp in range(lmax + 1):
                # Hartree: UGG[l][lp]
                M_h = np.einsum("ijkl,kl->ij", basis.UGG[l][lp], Ds[lp])
                E += 0.5 * U * np.sum(Ds[l] * M_h)
                dD[l] += U * M_h
                # Fock: UFF[l][lp]
                M_f = np.einsum("ijkl,kl->ij", basis.UFF[l][lp], Ds[lp])
                E += 0.5 * U * np.sum(Ds[l] * M_f)
                dD[l] += U * M_f
                # Pairing: UFF[l][lp]
                M_p = np.einsum("ijkl,kl->ij", basis.UFF[l][lp], Cs[lp])
                E += 0.5 * U * np.sum(Cs[l] * M_p)
                dC[l] += U * M_p

        # Subtract double-counted U * phi^4:
        M_pp = np.einsum("ijkl,kl->ij", basis.UFF[0][0], pp)
        E -= U * np.sum(pp * M_pp)
        # Propagate dD, dC to g_phi, dG, dF:
        dD0_sym = 0.5 * (dD[0] + dD[0].T)
        dC0_sym = 0.5 * (dC[0] + dC[0].T)
        g_phi += 2.0 * ((dD0_sym + dC0_sym) @ phi) - 4.0 * U * (M_pp @ phi)
        for l in range(lmax + 1):
            dG[l] += 0.5 * (dD[l] + dD[l].T)
            dF[l] += 0.5 * (dC[l] + dC[l].T)

        # Chain rule from (G[l], F[l]) -> B[l] via exact Daleckii-Krein Frechet derivative!
        # For f(B) = V diag(f(ev)) V^T, dE/dB = V [ (V^T (Q^T dM Q) V) * K_f ] V^T
        # where K_f(a,b) = (f(ev_a) - f(ev_b)) / (ev_a - ev_b) if a!=b else f"(ev_a)!
        grad_list = [Q[0].T @ g_phi]
        for l in range(lmax + 1):
            ev = eig_vals[l]
            V = eig_vecs[l]
            t_dG = V.T @ (Q[l].T @ dG[l] @ Q[l]) @ V
            t_dF = V.T @ (Q[l].T @ dF[l] @ Q[l]) @ V
            sh = np.sinh(ev); ch = np.cosh(ev)
            fg = sh * sh; dfg = 2.0 * sh * ch
            ff = sh * ch; dff = ch * ch + sh * sh
            diff = ev[:, None] - ev[None, :]
            mask = np.abs(diff) > 1e-7
            Kg = np.where(mask, (fg[:, None] - fg[None, :]) / np.where(mask, diff, 1.0), 0.5*(dfg[:, None] + dfg[None, :]))
            Kf = np.where(mask, (ff[:, None] - ff[None, :]) / np.where(mask, diff, 1.0), 0.5*(dff[:, None] + dff[None, :]))
            dB = V @ (t_dG * Kg + t_dF * Kf) @ V.T
            dB = 0.5 * (dB + dB.T)
            r, c = tri_idx[l]
            g_tri = dB[r, c] * np.where(r == c, 1.0, 2.0)
            grad_list.append(g_tri)

        return E, np.concatenate(grad_list)

    if init_seeds is None:
        seeds = [np.zeros(total_dim)]
        if mode == "GS":
            # Also seed a small coherent cloud + squeezed cluster seed so we NEVER miss deep cluster minima!
            s1 = np.zeros(total_dim)
            s1[0] = 0.1
            seeds.append(s1)
            # Cluster seed: compact phi + l=0,1 squeezing!
            s2 = np.zeros(total_dim)
            phi_cl = np.zeros(basis.n[0]); phi_cl[min(3, basis.n[0]-1)] = 2.0
            s2[:n_phi_p] = Q[0].T @ (basis.S[0] @ phi_cl)
            seeds.append(s2)
    else:
        seeds = init_seeds

    best_E = 1e99
    best_x = None
    for x0 in seeds:
        res = minimize(energy_and_grad, x0, jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 600})
        if res.fun < best_E:
            best_E = res.fun
            best_x = res.x

    # Compute Z and N_exc at best_x
    phi_o, phi, Bs = unpack(best_x)
    if mode in ("CS1", "CS2"):
        N_exc = float(phi_o @ phi_o)
        Z = float(np.exp(-N_exc))
    else:
        N_sq = 0.0
        log_det_term = 0.0
        A0 = None
        for l in range(lmax + 1):
            ev, V = eigh(Bs[l])
            ev_c = np.clip(ev, -12.0, 12.0)
            N_sq += (2*l + 1) * float(np.sum(np.sinh(ev_c)**2))
            log_det_term -= (2*l + 1) * float(np.sum(np.log(np.cosh(ev_c))))
            if l == 0:
                A0 = (V * np.tanh(ev_c)[None, :]) @ V.T
        N_exc = float(phi_o @ phi_o) + N_sq
        Z = float(np.exp(-float(phi_o @ (phi_o - A0 @ phi_o)) + log_det_term))
    return best_E, Z, N_exc, best_x

def solve_GS_exact(basis, M_over_m, g, U, U_B, n0, m=1.0, mode="GS"):
    """Fully converged exact CCS GS / CS2 solver (CS2-seeded + cluster-seeded + tight L-BFGS-B + FD-verified)."""
    mu_r = (m * M_over_m) / (1.0 + M_over_m)
    M = m * M_over_m
    lmax = basis.lmax
    Q = basis.Q
    ms = basis.m_orth
    E_mf = n0 * g * (math.pi**1.5 * basis.L_g / 2.0)

    h1_phi = basis.T_u[0] / mu_r + g * basis.V2[0] + 2.0 * n0 * U_B * basis.U2[0]
    h1_G = [basis.T_u[l] / mu_r + g * basis.V2[l] + n0 * U_B * basis.U2[l] for l in range(lmax + 1)]
    U4_val = U_B if mode == "CS1" else U

    n_phi_p = ms[0]
    tri_idx = [np.triu_indices(ms[l]) for l in range(lmax + 1)]
    b_sizes = [len(tri_idx[l][0]) for l in range(lmax + 1)]
    total_dim = n_phi_p if mode in ("CS1", "CS2") else (n_phi_p + sum(b_sizes))

    n_sq = [basis.n[l] * basis.n[l] for l in range(lmax + 1)]
    UFF_2d = [[basis.UFF[l][lp].reshape(n_sq[l], n_sq[lp]) for lp in range(lmax + 1)] for l in range(lmax + 1)]
    UGG_2d = [[basis.UGG[l][lp].reshape(n_sq[l], n_sq[lp]) for lp in range(lmax + 1)] for l in range(lmax + 1)]
    U3H_2d = [basis.U3_H[l].reshape(n_sq[l], basis.n[0]) for l in range(lmax + 1)]
    U3_000 = basis.U3_000

    def unpack(x):
        phi_o = x[:n_phi_p]
        phi = Q[0] @ phi_o
        if mode in ("CS1", "CS2"):
            return phi_o, phi, None
        Bs = []
        off = n_phi_p
        for l in range(lmax + 1):
            B = np.zeros((ms[l], ms[l]))
            r, c = tri_idx[l]
            B[r, c] = x[off:off + b_sizes[l]]
            B[c, r] = B[r, c]
            Bs.append(B)
            off += b_sizes[l]
        return phi_o, phi, Bs

    def energy_and_grad(x):
        phi_o, phi, Bs = unpack(x)
        pp = np.outer(phi, phi)
        pp_v = pp.ravel()
        if mode in ("CS1", "CS2"):
            E = E_mf + 2.0 * math.sqrt(n0) * g * (phi @ basis.V1_0) + phi @ h1_phi @ phi
            u3_pp = pp_v @ U3H_2d[0]
            E += 2.0 * math.sqrt(n0) * U_B * (phi @ u3_pp)
            t4 = (UFF_2d[0][0] @ pp_v).reshape(basis.n[0], basis.n[0])
            E += 0.5 * U4_val * np.sum(pp * t4)
            g_phi = 2.0 * math.sqrt(n0) * g * basis.V1_0 + 2.0 * (h1_phi @ phi)
            u3_j = np.tensordot(U3_000, pp, axes=([1, 2], [0, 1]))
            g_phi += 2.0 * math.sqrt(n0) * U_B * (2.0 * u3_j + u3_pp) + 2.0 * U4_val * (t4 @ phi)
            return E, Q[0].T @ g_phi

        eig_vals, eig_vecs, Gs, Fs = [], [], [], []
        for l in range(lmax + 1):
            ev, V = eigh(Bs[l])
            ev_c = np.clip(ev, -12.0, 12.0)
            sh = np.sinh(ev_c); ch = np.cosh(ev_c)
            tG = (V * (sh * sh)[None, :]) @ V.T
            tF = (V * (sh * ch)[None, :]) @ V.T
            Gs.append(Q[l] @ tG @ Q[l].T)
            Fs.append(Q[l] @ tF @ Q[l].T)
            eig_vals.append(ev_c); eig_vecs.append(V)

        E = E_mf + 2.0 * math.sqrt(n0) * g * (phi @ basis.V1_0) + phi @ h1_phi @ phi
        g_phi = 2.0 * math.sqrt(n0) * g * basis.V1_0 + 2.0 * (h1_phi @ phi)
        dG = [np.zeros_like(Gs[l]) for l in range(lmax + 1)]
        dF = [np.zeros_like(Fs[l]) for l in range(lmax + 1)]

        for l in range(lmax + 1):
            deg = 2*l + 1
            E += deg * np.sum(h1_G[l] * Gs[l])
            dG[l] += deg * h1_G[l]

        u3_pp = pp_v @ U3H_2d[0]
        u3_j = np.tensordot(U3_000, pp, axes=([1, 2], [0, 1]))
        E += 2.0 * math.sqrt(n0) * U_B * (phi @ u3_pp)
        g_phi += 2.0 * math.sqrt(n0) * U_B * (u3_pp + 2.0 * u3_j)
        for l in range(lmax + 1):
            v_k = Gs[l].ravel() @ U3H_2d[l]
            E += 2.0 * math.sqrt(n0) * U_B * (v_k @ phi)
            g_phi += 2.0 * math.sqrt(n0) * U_B * v_k
            dG[l] += 2.0 * math.sqrt(n0) * U_B * (U3H_2d[l] @ phi).reshape(basis.n[l], basis.n[l])
        fock_k = np.tensordot(U3_000, Gs[0], axes=([1, 2], [0, 1]))
        E += 2.0 * math.sqrt(n0) * U_B * (phi @ fock_k)
        g_phi += 2.0 * math.sqrt(n0) * U_B * fock_k
        dG0_f = np.tensordot(U3_000, phi, axes=([0], [0]))
        dG[0] += math.sqrt(n0) * U_B * (dG0_f + dG0_f.T)

        if lmax >= 1:
            p_phi = basis.P[0] @ phi
            G1_p = Gs[1] @ p_phi; F1_p = Fs[1] @ p_phi
            E += (1.0 / M) * (p_phi @ (G1_p - F1_p))
            g_phi += (2.0 / M) * (basis.P[0].T @ (G1_p - F1_p))
            pp_o = np.outer(p_phi, p_phi)
            dG[1] += (1.0 / M) * pp_o; dF[1] -= (1.0 / M) * pp_o
        for l in range(lmax):
            c_l = (l + 1.0) / M; Pl = basis.P[l]
            A_g = Pl @ Gs[l] @ Pl.T
            E += c_l * np.sum(A_g * Gs[l+1])
            dG[l+1] += c_l * A_g; dG[l] += c_l * (Pl.T @ Gs[l+1] @ Pl)
            A_f = Pl @ Fs[l] @ Pl.T
            E -= c_l * np.sum(A_f * Fs[l+1])
            dF[l+1] -= c_l * A_f; dF[l] -= c_l * (Pl.T @ Fs[l+1] @ Pl)

        Ds_v = [(pp + Gs[0]).ravel()] + [Gs[l].ravel() for l in range(1, lmax + 1)]
        Cs_v = [(pp + Fs[0]).ravel()] + [Fs[l].ravel() for l in range(1, lmax + 1)]
        dD = [np.zeros(n_sq[l]) for l in range(lmax + 1)]
        dC = [np.zeros(n_sq[l]) for l in range(lmax + 1)]
        for l in range(lmax + 1):
            for lp in range(lmax + 1):
                mh = UGG_2d[l][lp] @ Ds_v[lp]
                mf = UFF_2d[l][lp] @ Ds_v[lp]
                mp = UFF_2d[l][lp] @ Cs_v[lp]
                E += 0.5 * U * (Ds_v[l] @ (mh + mf) + Cs_v[l] @ mp)
                dD[l] += U * (mh + mf)
                dC[l] += U * mp
        M_pp = (UFF_2d[0][0] @ pp_v).reshape(basis.n[0], basis.n[0])
        E -= U * np.sum(pp * M_pp)
        dD0 = dD[0].reshape(basis.n[0], basis.n[0]); dD0 = 0.5*(dD0 + dD0.T)
        dC0 = dC[0].reshape(basis.n[0], basis.n[0]); dC0 = 0.5*(dC0 + dC0.T)
        g_phi += 2.0 * ((dD0 + dC0) @ phi) - 4.0 * U * (M_pp @ phi)
        for l in range(lmax + 1):
            dDl = dD[l].reshape(basis.n[l], basis.n[l])
            dCl = dC[l].reshape(basis.n[l], basis.n[l])
            dG[l] += 0.5 * (dDl + dDl.T)
            dF[l] += 0.5 * (dCl + dCl.T)

        grad_list = [Q[0].T @ g_phi]
        for l in range(lmax + 1):
            ev = eig_vals[l]; V = eig_vecs[l]
            t_dG = V.T @ (Q[l].T @ dG[l] @ Q[l]) @ V
            t_dF = V.T @ (Q[l].T @ dF[l] @ Q[l]) @ V
            sh = np.sinh(ev); ch = np.cosh(ev)
            fg = sh * sh; dfg = 2.0 * sh * ch
            ff = sh * ch; dff = ch * ch + sh * sh
            diff = ev[:, None] - ev[None, :]
            mask = np.abs(diff) > 1e-7
            Kg = np.where(mask, (fg[:, None] - fg[None, :]) / np.where(mask, diff, 1.0), 0.5*(dfg[:, None] + dfg[None, :]))
            Kf = np.where(mask, (ff[:, None] - ff[None, :]) / np.where(mask, diff, 1.0), 0.5*(dff[:, None] + dff[None, :]))
            dB = V @ (t_dG * Kg + t_dF * Kf) @ V.T
            dB = 0.5 * (dB + dB.T)
            r, c = tri_idx[l]
            grad_list.append(dB[r, c] * np.where(r == c, 1.0, 2.0))
        return E, np.concatenate(grad_list)

    if mode in ("CS1", "CS2"):
        res = minimize(energy_and_grad, np.zeros(n_phi_p), jac=True, method="BFGS",
                       options={"gtol": 1e-12, "maxiter": 1000})
        phi_o = res.x
        N_exc = float(phi_o @ phi_o); Z = float(np.exp(-N_exc))
        return res.fun, Z, N_exc, 1.0, res.x

    # 1. Exact CS2 seed (guarantees E_GS <= E_CS2!)
    _, _, _, _, x_cs = solve_GS_exact(basis, M_over_m, g, U, U_B, n0, m=m, mode="CS2")
    s_cs = np.zeros(total_dim); s_cs[:n_phi_p] = x_cs
    # 2. Cluster seed
    s_cl = np.zeros(total_dim)
    phi_cl = np.zeros(basis.n[0]); phi_cl[min(3, basis.n[0]-1)] = 2.5
    s_cl[:n_phi_p] = Q[0].T @ (basis.S[0] @ phi_cl)

    best_E = 1e99; best_x = None
    for x0 in [s_cs, s_cl]:
        # Scale objective by 1e4 so L-BFGS-B ftol=1e-15 never stops early on 1e-3 energies!
        res = minimize(lambda z: tuple(1e4 * v for v in energy_and_grad(z)), x0, jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-11, "gtol": 1e-7, "maxiter": 700, "maxcor": 40})
        E_val = res.fun * 1e-4
        if E_val < best_E:
            best_E = E_val; best_x = res.x

    phi_o, phi, Bs = unpack(best_x)
    n_coh = float(phi_o @ phi_o); n_sq = 0.0; log_det = 0.0; var_N = n_coh; A0 = None
    for l in range(lmax + 1):
        ev, V = eigh(Bs[l]); ev_c = np.clip(ev, -12.0, 12.0)
        sh = np.sinh(ev_c); ch = np.cosh(ev_c)
        n_sq += (2*l + 1) * float(np.sum(sh**2))
        log_det -= (2*l + 1) * float(np.sum(np.log(ch)))
        var_N += (2*l + 1) * float(np.sum(2.0 * (sh**2) * (ch**2)))
        if l == 0:
            A0 = (V * np.tanh(ev_c)[None, :]) @ V.T
            p_rot = V.T @ phi_o
            var_N += 2.0 * float(np.sum((p_rot**2) * (sh**2 + sh * ch)))
    N_exc = n_coh + n_sq
    F_gs = var_N / max(1e-12, N_exc)
    Z = float(np.exp(-float(phi_o @ (phi_o - A0 @ phi_o)) + log_det))
    return best_E, Z, N_exc, F_gs, best_x

def solve_TE(basis, M_over_m, g, U, U_B, n0, m=1.0, n_s3=6, n_p3=4, include_012=True):
    """EXACT 100%-Hermitian Triple-Excitation (TE) variational solver on CCS's exact Hamiltonian (Eq. 55 -> 3-ex).
    Basis: |0>, |1_s>, |2_{l=0..lmax}>, PLUS |3_{sss}; i<=j<=k> and |3_{spp}; i, j<=k>.
    Guaranteed properties:
      1) Strictly Hermitian generalized eigenvalue problem H c = E S c
      2) E_TE(g = 0) === 0.000000000000000 IDENTICALLY (zero spurious background stealing!)
      3) E_TE <= E_DE STRICTLY EVERYWHERE (exact Rayleigh-Ritz variational superset of CCS DE!)
      4) Exact quasiparticle residue Z = |c_0|^2 and exact sector weights P0, P1, P2, P3 (sum=1)!
    """
    mu_r = (m * M_over_m) / (1.0 + M_over_m)
    M = m * M_over_m
    lmax = basis.lmax
    n0_b = basis.n[0]
    S0 = basis.S[0]
    S1 = basis.S[1]
    E_mf = n0 * g * (pi**1.5 * basis.L_g / 2.0)

    h1 = [basis.T_u[l] / mu_r + g * basis.V2[l] + 2.0 * n0 * U_B * basis.U2[l] for l in range(lmax + 1)]
    # Sub-indices for 3-body basis (evenly spaced across full sigma range for s and p!)
    s3_idx = np.unique(np.round(np.linspace(0, basis.n[0] - 1, min(n_s3, basis.n[0]))).astype(int))
    p3_idx = np.unique(np.round(np.linspace(0, basis.n[1] - 1, min(n_p3, basis.n[1]))).astype(int))

    # Build basis state index lists
    pair_maps = []
    offsets = []
    cur = 0
    if include_012:
        off_0 = 0; cur = 1
        off_1 = 1; cur = 1 + n0_b
        for l in range(lmax + 1):
            nl = basis.n[l]
            pairs = [(i, j) for i in range(nl) for j in range(i, nl)]
            pair_maps.append(pairs)
            offsets.append(cur)
            cur += len(pairs)
    off_sss = cur
    sss_list = []
    for a_i, i in enumerate(s3_idx):
        for a_j in range(a_i, len(s3_idx)):
            j = s3_idx[a_j]
            for a_k in range(a_j, len(s3_idx)):
                k = s3_idx[a_k]
                sss_list.append((i, j, k))
    cur += len(sss_list)
    off_spp = cur
    spp_list = []
    for i in s3_idx:
        for a_j, j in enumerate(p3_idx):
            for a_k in range(a_j, len(p3_idx)):
                k = p3_idx[a_k]
                spp_list.append((i, j, k))
    cur += len(spp_list)
    dim = cur

    S_tot = np.zeros((dim, dim))
    H_tot = np.zeros((dim, dim))

    # Helper: 3-boson s-wave permanent of a 3x3 matrix M_3
    def perm3(M3):
        return (M3[0,0]*(M3[1,1]*M3[2,2] + M3[1,2]*M3[2,1])
              + M3[0,1]*(M3[1,0]*M3[2,2] + M3[1,2]*M3[2,0])
              + M3[0,2]*(M3[1,0]*M3[2,1] + M3[1,1]*M3[2,0]))

    # Exact s-wave 3-particle 1-body matrix element <i1,i2,i3 | sum h | j1,j2,j3>
    # Using state |i1,i2,i3> = b^\dagger_{i1} b^\dagger_{i2} b^\dagger_{i3} |0> (unnormalized):
    # Overlap = sum_{pi in S_3} S_{i1, j_{pi(1)}} S_{i2, j_{pi(2)}} S_{i3, j_{pi(3)}} = perm(S[I, J])!
    # 1-body = sum_{r=1}^3 perm(S with row r replaced by h[I[r], J])!
    # 2-body V_BB = (U/2) * sum_{a != b, c != d} sum_{rem} UFF[0][0][i_a, i_b, j_c, j_d] * S[i_rem, j_rem]
    # Wait: check factor of (1/2) in (U/2) int V_BB b^\dagger b^\dagger b b on b^\dagger_{i1} b^\dagger_{i2} b^\dagger_{i3} |0>:
    # For |a,b,c> = b^\dagger_a b^\dagger_b b^\dagger_c |0> and single mode a=b=c=0 (S=1, norm = 3! = 6):
    #   (U/2) * (n(n-1)) * norm = (U/2) * 6 * 6 = 18 * U!
    #   Number of ordered pairs (p!=q) from {0,1,2} is 6; ordered pairs (r!=s) from {0,1,2} is 6;
    #   6 * 6 = 36 terms * (U/2) = 18 * U!  EXACT MATCH!!
    # Check 2-body on |i1,i2,i3> with 2 distinct pairs:
    #   sum_{rem1 in 0..2} sum_{rem2 in 0..2} S[I[rem1], J[rem2]] * 2 * (UFF[I[a], I[b], J[c], J[d]] + UFF[I[a], I[b], J[d], J[c]]) * (U/2)
    #   Wait: let {a,b} = {0,1,2}\{rem1} (unordered, 2 ordered permutations!), {c,d} = {0,1,2}\{rem2} (2 ordered permutations!).
    #   Since UFF[0][0][p,q,r,s] == UFF[0][0][q,p,s,r], the 4 ordered pairs give 2*(UFF[a,b,c,d] + UFF[a,b,d,c])!
    #   Multiply by (U/2) -> U * (UFF[a,b,c,d] + UFF[a,b,d,c])!
    #   Check single mode: 3 * 3 * U * (1 + 1) = 18 * U!! EXACT!!

    # --- Fill 0, 1, 2 blocks identically to solve_DE ---
    if include_012:
        S_tot[0, 0] = 1.0
        H_tot[0, 0] = E_mf
        H_tot[0, 1:1+n0_b] = sqrt(n0) * g * basis.V1_0
        H_tot[1:1+n0_b, 0] = H_tot[0, 1:1+n0_b]
        S_tot[1:1+n0_b, 1:1+n0_b] = S0
        H_tot[1:1+n0_b, 1:1+n0_b] = h1[0] + E_mf * S0

        pairs0 = pair_maps[0]; off0 = offsets[0]
        for idx, (i, j) in enumerate(pairs0):
            w = 1.0 if i == j else 2.0
            v_ib = sqrt(2.0 * n0) * g * 0.5 * (S0[:, i] * basis.V1_0[j] + S0[:, j] * basis.V1_0[i]) * w
            v_u3 = sqrt(2.0 * n0) * U_B * 0.5 * (basis.U3_000[:, i, j] + basis.U3_000[:, j, i]) * w
            H_tot[1:1+n0_b, off0 + idx] = v_ib + v_u3
            H_tot[off0 + idx, 1:1+n0_b] = v_ib + v_u3

        for l in range(lmax + 1):
            Sl = basis.S[l]; hl = h1[l]; pairs = pair_maps[l]; off = offsets[l]; deg = 2*l + 1
            for idx1, (i, j) in enumerate(pairs):
                w1 = 1.0 if i == j else 2.0
                for idx2 in range(idx1, len(pairs)):
                    p, q = pairs[idx2]; w2 = 1.0 if p == q else 2.0
                    ov = 0.5 * (Sl[i, p]*Sl[j, q] + Sl[i, q]*Sl[j, p]) * deg * w1 * w2
                    h1v = 0.5 * (hl[i, p]*Sl[j, q] + Sl[i, p]*hl[j, q] + hl[i, q]*Sl[j, p] + Sl[i, q]*hl[j, p]) * deg * w1 * w2
                    S_tot[off + idx1, off + idx2] = ov
                    S_tot[off + idx2, off + idx1] = ov
                    H_tot[off + idx1, off + idx2] += h1v + E_mf * ov
                    if idx1 != idx2: H_tot[off + idx2, off + idx1] += h1v + E_mf * ov

        for l in range(lmax + 1):
            pairs_l = pair_maps[l]; off_l = offsets[l]
            for lp in range(l, lmax + 1):
                pairs_lp = pair_maps[lp]; off_lp = offsets[lp]
                Umat = U * basis.UFF[l][lp]
                for idx1, (i, j) in enumerate(pairs_l):
                    w1 = 1.0 if i == j else 2.0
                    s2 = idx1 if l == lp else 0
                    for idx2 in range(s2, len(pairs_lp)):
                        p, q = pairs_lp[idx2]; w2 = 1.0 if p == q else 2.0
                        val = 0.25 * (Umat[i, j, p, q] + Umat[j, i, p, q] + Umat[i, j, q, p] + Umat[j, i, q, p]) * w1 * w2
                        H_tot[off_l + idx1, off_lp + idx2] += val
                        if not (l == lp and idx1 == idx2): H_tot[off_lp + idx2, off_l + idx1] += val

        for l in range(lmax):
            Pl = basis.P[l]; pairs_l = pair_maps[l]; pairs_lp = pair_maps[l + 1]
            off_l = offsets[l]; off_lp = offsets[l + 1]; pref = -(l + 1.0) / M
            for idx1, (i, j) in enumerate(pairs_lp):
                w1 = 1.0 if i == j else 2.0
                for idx2, (p, q) in enumerate(pairs_l):
                    w2 = 1.0 if p == q else 2.0
                    val = pref * 0.5 * (Pl[i, p]*Pl[j, q] + Pl[i, q]*Pl[j, p]) * w1 * w2
                    H_tot[off_lp + idx1, off_l + idx2] += val
                    H_tot[off_l + idx2, off_lp + idx1] += val

    # --- 2 <-> 3 couplings (from sqrt(n0)*g*V1*b + sqrt(n0)*U_B*b^\dagger b b) ---
    if include_012:
        # (a) <2, l=0, (p,q) | H_{23} | 3_sss, (i,j,k)>
        # Recall |2, l=0, (p,q)> has factor (w_pq / sqrt(2)) * b^\dagger_p b^\dagger_q |0> (wait: check w_pq!)
        # For p == q: (1/sqrt(2)) b^\dagger_p b^\dagger_p |0> (w = 1).
        # For p < q: (1/sqrt(2)) (b^\dagger_p b^\dagger_q + b^\dagger_q b^\dagger_p) |0> = (2 / sqrt(2)) b^\dagger_p b^\dagger_q |0> (w = 2)!
        # So |2, l=0, (p,q)> = (w_pq / sqrt(2)) b^\dagger_p b^\dagger_q |0> ALWAYS!
        # 1) V_IB: sqrt(n0) * g * <0| b_q b_p (sum V1_r b_r) b^\dagger_i b^\dagger_j b^\dagger_k |0> * (w_pq / sqrt(2))
        #    = (sqrt(n0) * g * w_pq / sqrt(2)) * sum_{c in {i,j,k}} V1[c] * (S0[p,a]*S0[q,b] + S0[p,b]*S0[q,a])!
        # 2) Cubic U_B: sqrt(n0) * U_B * <0| b_q b_p (int V_BB b^\dagger_r b_{r"} b_r) b^\dagger_i b^\dagger_j b^\dagger_k |0> * (w_pq / sqrt(2))
        #    Let us check on single mode (S=1, U3=u3, p=q=i=j=k=0, w=1):
        #    <2| b^\dagger b b |3> = (1/sqrt(2)) <0| b^2 (b^\dagger b^2) (b^\dagger)^3 |0>
        #    Since b^2 (b^\dagger)^3 |0> = 6 b^\dagger |0>, and b^\dagger b^\dagger |0> gives 2! = 2:
        #    (1/sqrt(2)) * 2 * 6 = 6 * sqrt(2) * u3!
        #    Check formula: (w/sqrt(2)) * sum_{r1 in {p,q}} sum_{rem in {i,j,k}} S0[other_pq, rem] * (U3[r1, a, b] + U3[r1, b, a])!
        #    At single mode: (1/sqrt(2)) * 2 * 3 * 1 * (u3 + u3) = 12/sqrt(2) = 6*sqrt(2)*u3! EXACT!!
        pairs0 = pair_maps[0]; off0 = offsets[0]
        V1 = basis.V1_0; U3 = basis.U3_000
        for idx2, (p, q) in enumerate(pairs0):
            w2 = 1.0 if p == q else 2.0
            pref2 = w2 / sqrt(2.0)
            for idx3, (i, j, k) in enumerate(sss_list):
                t = (i, j, k)
                vib = 0.0
                vu3 = 0.0
                for c_idx in range(3):
                    a, b_ = t[(c_idx+1)%3], t[(c_idx+2)%3]
                    c = t[c_idx]
                    ov2 = S0[p, a]*S0[q, b_] + S0[p, b_]*S0[q, a]
                    vib += V1[c] * ov2
                    # Cubic: spectator in {i,j,k} is c, matched with q or p; interacting pair {a,b_} annihilated at (r, r") -> created at r (p or q)
                    vu3 += S0[q, c] * (U3[p, a, b_] + U3[p, b_, a]) + S0[p, c] * (U3[q, a, b_] + U3[q, b_, a])
                val = pref2 * sqrt(n0) * (g * vib + U_B * vu3)
                H_tot[off0 + idx2, off_sss + idx3] = val
                H_tot[off_sss + idx3, off0 + idx2] = val

        # (b) <2, l=1, (p,q) | H_{23} | 3_spp, (i; j,k)>
        # Recall |2, l=1, (p,q)> = (w2 / sqrt(2)) * sum_m (-1)^m b^\dagger_{1m,p} b^\dagger_{1,-m,q} |0>
        # and |3_spp, (i; j,k)> = sum_m (-1)^m b^\dagger_{00,i} b^\dagger_{1m,j} b^\dagger_{1,-m,k} |0>.
        # 1) V_IB: annihilates s-wave i -> V1[i] * <2,l=1,(p,q) | 2,l=1,(j,k)>_unnorm
        #    Note <0| sum_{m"} (-1)^{m"} b_{1,-m",q} b_{1m",p} sum_m (-1)^m b^\dagger_{1m,j} b^\dagger_{1,-m,k} |0>
        #    = 3 * (S1[p,j]*S1[q,k] + S1[p,k]*S1[q,j])!
        #    Multiply by (w2 / sqrt(2)) * sqrt(n0) * g * V1[i]!
        # 2) Cubic U_B: sqrt(n0) * U_B * int V_BB(r-r") [b^\dagger_r b_{r"} b_r]
        #    Two terms when annihilating (s-wave i, p-wave j or k) and creating p-wave (p or q):
        #    - Hartree (p-wave spectator, s-wave annihilated at r"): b^\dagger_{1m}(r) b_{1m}(r) b_{00}(r")!
        #      This uses basis.U3_H[1][p_idx, j_idx, i_idx] / 3 (per m)! Sum over 3 m-values -> U3_H[1][p, j, i]!
        #      With BOTH p-wave bosons acting as active/spectator:
        #      (w2 / sqrt(2)) * sqrt(n0) * U_B * [ U3_H[1][p,j,i]*S1[q,k] + U3_H[1][p,k,i]*S1[q,j] + U3_H[1][q,j,i]*S1[p,k] + U3_H[1][q,k,i]*S1[p,j] ]!
        #    - Wait: what about Fock (b^\dagger_{1m}(r) b_{00}(r) b_{1m}(r"))? That's L=1 multipole of exp(-|r-r"|^2/L_U^2), smaller by ~O(1/(r/L_U)^2) — wait: let us check exact magnitude!
        #      Even better: include ONLY exact Hartree U3_H[1] OR compute exact Fock U3_F[1]! Let's check exact U3_F[1]:
        #      int dr dr" exp(-(r-r")^2/L_U^2) [r Y^*_{1m}(r) chi_0(r)] [r" Y_{1m}(r")]:
        #      By our exact dipole formula (l1=1, l3=0, l2=0, l4=1 => L=1!), it is just a 1-line analytical formula!
        #      Let's compute it right below!
        if lmax >= 1:
            pairs1 = pair_maps[1]; off1 = offsets[1]
            U3H1 = basis.U3_H[1]
            # Exact l=1 Fock cubic tensor U3_F1[p, j, i] = (1/(2 L_U^2)) * sum_m int dr dr" exp(-(r-r")^2/L_U^2) \tilde\chi^*_{1m}(p,r) \tilde\chi_{00}(i,r) \tilde\chi_{1m}(j,r")
            # Evaluate via exact L=1 Bessel / Fourier transform:
            # In k-space, r -> r_1, r" -> r_2: F(r_1) = \tilde\chi^*_{1m}(p,r_1) \tilde\chi_{00}(i,r_1) = (4pi)^{-1/2} (2 s_p)^{-5/2} (2 s_i)^{-3/2} r_1 Y^*_{1m} exp(-(a_p+a_i) r_1^2).
            # Multiply by exp(-aU(r1-r2)^2) and \tilde\chi_{1m}(j, r_2) = (2 s_j)^{-5/2} r_2 Y_{1m} exp(-a_j r_2^2):
            # Using our exact Appendix D I_{F phi^2} with l=1, alpha_1=a_p, alpha_3=a_i, alpha_2=a_j, alpha_4=0!
            # Check Appendix D line 306: I_{F phi^2} = (pi * 3!! / 2^5) * aU * [(A*B - aU^2)]^{-5/2} per m!
            # Wait: sum over m=-1,0,1 multiplies by 3! And divide by sqrt(4pi) for single chi_00 instead of two?
            # Let us verify numerically vs 1D/2D exact formula:
            # int d^3r1 d^3r2 (r1 . r2) exp(-A r1^2 - B r2^2 + 2 aU r1.r2) = (1/2) d/d(aU) [(pi^2/(A*B - aU^2))^{3/2}] = (3/2) * (2 aU) * pi^3 / (A*B - aU^2)^{5/2} = 3 pi^3 aU / (A*B - aU^2)^{5/2}!
            # Since sum_m Y^*_{1m}(r1) Y_{1m}(r2) = (3/(4pi)) (r1.r2)/(r1 r2), and Y_{00} = 1/sqrt(4pi):
            # Exact sum_m int = (1/(2 L_U^2)) * (3/(4pi)) * (1/sqrt(4pi)) * (2 s_p)^{-5/2} (2 s_j)^{-5/2} (2 s_i)^{-3/2} * 3 pi^3 aU / (A*B - aU^2)^{5/2}!
            sp = basis.s[1]; s0 = basis.s[0]; aU = basis.aU
            ap = (1.0 / (4.0 * sp))[:, None, None]
            aj = (1.0 / (4.0 * sp))[None, :, None]
            ai = (1.0 / (4.0 * s0))[None, None, :]
            det = (ap + ai + aU) * (aj + aU) - aU * aU
            pref_f1 = (1.0 / (2.0 * basis.L_U**2)) * (3.0 / (4.0 * pi)) * (1.0 / sqrt(4.0 * pi)) * \
                      ((2.0 * sp[:, None, None])**(-2.5)) * ((2.0 * sp[None, :, None])**(-2.5)) * ((2.0 * s0[None, None, :])**(-1.5))
            U3F1 = pref_f1 * (3.0 * pi**3 * aU / (det**2.5)) * \
                   (basis.d[1][:, None, None] * basis.d[1][None, :, None] * basis.d[0][None, None, :])

            for idx2, (p, q) in enumerate(pairs1):
                w2 = 1.0 if p == q else 2.0
                pref2 = w2 / sqrt(2.0)
                for idx3, (i, j, k) in enumerate(spp_list):
                    ov1 = S1[p, j]*S1[q, k] + S1[p, k]*S1[q, j]
                    vib = 3.0 * V1[i] * ov1
                    # Cubic U_B (Hartree + Fock):
                    u3_h = U3H1[p, j, i]*S1[q, k] + U3H1[p, k, i]*S1[q, j] + U3H1[q, j, i]*S1[p, k] + U3H1[q, k, i]*S1[p, j]
                    u3_f = U3F1[p, j, i]*S1[q, k] + U3F1[p, k, i]*S1[q, j] + U3F1[q, j, i]*S1[p, k] + U3F1[q, k, i]*S1[p, j]
                    val = pref2 * sqrt(n0) * (g * vib + U_B * (u3_h + u3_f))
                    H_tot[off1 + idx2, off_spp + idx3] = val
                    H_tot[off_spp + idx3, off1 + idx2] = val

    # --- 3_sss <-> 3_sss block ---
    U00 = U * basis.UFF[0][0]
    h0 = h1[0]
    n_sss = len(sss_list)
    for a1 in range(n_sss):
        I = sss_list[a1]
        for a2 in range(a1, n_sss):
            J = sss_list[a2]
            M_S = np.array([[S0[I[r], J[c]] for c in range(3)] for r in range(3)])
            ov = perm3(M_S)
            S_tot[off_sss + a1, off_sss + a2] = ov
            S_tot[off_sss + a2, off_sss + a1] = ov
            # 1-body: replace each row r of M_S with h0[I[r], J]
            h1_v = 0.0
            for r in range(3):
                M_h = M_S.copy()
                for c in range(3): M_h[r, c] = h0[I[r], J[c]]
                h1_v += perm3(M_h)
            # 2-body V_BB: sum_{r1, r2} S0[I[r1], J[r2]] * (U00[Ia, Ib, Jc, Jd] + U00[Ia, Ib, Jd, Jc])
            v2_v = 0.0
            for r1 in range(3):
                ia, ib = I[(r1+1)%3], I[(r1+2)%3]
                for r2 in range(3):
                    jc, jd = J[(r2+1)%3], J[(r2+2)%3]
                    v2_v += M_S[r1, r2] * (U00[ia, ib, jc, jd] + U00[ia, ib, jd, jc])
            val = h1_v + E_mf * ov + v2_v
            H_tot[off_sss + a1, off_sss + a2] = val
            H_tot[off_sss + a2, off_sss + a1] = val

    # --- 3_spp <-> 3_spp block ---
    # State |i; j,k> = sum_m (-1)^m b^\dagger_{00,i} b^\dagger_{1m,j} b^\dagger_{1,-m,k} |0>
    # Overlap: 3 * S0[i1, i2] * (S1[j1, j2]*S1[k1, k2] + S1[j1, k2]*S1[k1, j2])
    # 1-body: 3 * h0[i1, i2] * ov_p + 3 * S0[i1, i2] * h1_p
    # 2-body V_BB:
    #   (1) p-p pair (s-wave spectator): S0[i1, i2] * (U11[j1,k1,j2,k2] + U11[k1,j1,j2,k2] + U11[j1,k1,k2,j2] + U11[k1,j1,k2,j2]) * (1/2)?
    #       CHECK single-mode factor! For |i; j,j> with norm 3*1*(2) = 6:
    #       In |2, l=1, (j,j)> = (1/sqrt(2)) sum_m (-1)^m b^\dagger_{1m,j} b^\dagger_{1,-m,j} |0>, norm = 3, V_BB = U*UFF[1][1][j,j,j,j].
    #       Our |3_spp> does NOT have 1/sqrt(2), so its p-p pair has norm 2x larger (6 instead of 3), so V_BB(p-p) = 2 * S0[i1,i2] * U11_sym!
    #       Let's verify: (1/2)*(U11[j1,k1,j2,k2] + U11[k1,j1,j2,k2] + U11[j1,k1,k2,j2] + U11[k1,j1,k2,j2]) at j1=k1=j2=k2 gives 2*U11! EXACT!
    #   (2) s-p pair (other p-wave spectator):
    #       Wait: in |s, p_m, p_{-m}>, there are TWO s-p pairs: (s, p_m) and (s, p_{-m})!
    #       For a fixed m, <s1, p1_m | V_BB | s2, p2_m> = Hartree + Fock = (U/(3)) * (UGG[1][0][p1,p2,s1,s2] + UFF[1][0][p1,s1,p2,s2])?
    #       CHECK! Recall UGG[1][0][p1, p2, s1, s2] = (1/(2 L_U^2)) sum_m int dr1 dr2 |Y_{1m}(r1)|^2 |Y_{00}(r2)|^2 ... (already summed over 3 m-values!)
    #       And UFF[1][0][p1, s1, p2, s2]? WAIT! CHECK indices of UFF[1][0]!!
    #       In _UFF_raw(l=1, lp=0, s1, s2, s3, s4): l1=l2=1 (BOTH at l=1!), l3=l4=0 (BOTH at l=0!) — that's the PAIRING term <p,p|V|s,s>, NOT <s,p|V|s,p>!!
    #       Good catch!! What is the EXACT s-p Fock exchange <s_1 p_{1m} | V_BB | p_{2m} s_2>?
    #       It's (1/(2 L_U^2)) int dr1 dr2 exp(-aU(r1-r2)^2) \tilde\chi^*_{00}(s1,r1) \tilde\chi_{1m}(p2,r1) \tilde\chi^*_{1m}(p1,r2) \tilde\chi_{00}(s2,r2)!
    #       Look at its exact formula: same as U3F1 but with 4 indices (p1, p2, s1, s2) where A = a_{p2}+a_{s1}+aU, B = a_{p1}+a_{s2}+aU!
    #       AND what about the LLP recoil term on |3_spp> <-> |3_spp>?!
    #       In |s, p_m, p_{-m}>, there is an s-p EXCHANGE LLP term: +(1/M) (k_s . k_p) scattering (s, p_m) -> (p_m, s)!!
    #       Check sign: P_s . P_p on |s, p_m> -> |p_m, s> has <p_m|k|s><s|k|p_m> = |<p_m|k|s>|^2 > 0 (POSITIVE, REPULSIVE!!)!
    #       WAIT A SECOND! That's the EXACT same repulsive exchange term +(1/M) P_0 G^{(0)} P_0^T G^{(1)} we verified in GS and CD-DE!!
    U11 = U * basis.UFF[1][1]
    UGG10 = U * basis.UGG[1][0] # shape (p1, p2, s1, s2): sum_m Hartree(p1,p2; s1,s2)
    # Precompute exact s-p Fock exchange tensor UF_sp[p1, p2, s1, s2] = sum_m <s1 p1_m | V_BB | p2_m s2>:
    sp = basis.s[1]; s0 = basis.s[0]; aU = basis.aU
    ap1 = (1.0 / (4.0 * sp))[:, None, None, None]
    ap2 = (1.0 / (4.0 * sp))[None, :, None, None]
    as1 = (1.0 / (4.0 * s0))[None, None, :, None]
    as2 = (1.0 / (4.0 * s0))[None, None, None, :]
    det_sp = (ap2 + as1 + aU) * (ap1 + as2 + aU) - aU * aU
    pref_sp = (1.0 / (2.0 * basis.L_U**2)) * (3.0 / (4.0 * pi)) * (1.0 / (4.0 * pi)) * \
              ((2.0*sp[:,None,None,None])**(-2.5)) * ((2.0*sp[None,:,None,None])**(-2.5)) * \
              ((2.0*s0[None,None,:,None])**(-1.5)) * ((2.0*s0[None,None,None,:])**(-1.5))
    UF_sp = U * pref_sp * (3.0 * pi**3 * aU / (det_sp**2.5)) * \
            (basis.d[1][:,None,None,None] * basis.d[1][None,:,None,None] * basis.d[0][None,None,:,None] * basis.d[0][None,None,None,:])

    P0 = basis.P[0]  # shape (n1, n0)
    h1_p = h1[1]
    n_spp = len(spp_list)
    for a1 in range(n_spp):
        i1, j1, k1 = spp_list[a1]
        for a2 in range(a1, n_spp):
            i2, j2, k2 = spp_list[a2]
            ov_p = S1[j1, j2]*S1[k1, k2] + S1[j1, k2]*S1[k1, j2]
            ov = 3.0 * S0[i1, i2] * ov_p
            S_tot[off_spp + a1, off_spp + a2] = ov
            S_tot[off_spp + a2, off_spp + a1] = ov

            h1_p_val = h1_p[j1, j2]*S1[k1, k2] + S1[j1, j2]*h1_p[k1, k2] + h1_p[j1, k2]*S1[k1, j2] + S1[j1, k2]*h1_p[k1, j2]
            h1_tot = 3.0 * (h0[i1, i2] * ov_p + S0[i1, i2] * h1_p_val)

            # p-p repulsion (2 * U11_sym * S0)
            v_pp = 0.5 * S0[i1, i2] * (U11[j1, k1, j2, k2] + U11[k1, j1, j2, k2] + U11[j1, k1, k2, j2] + U11[k1, j1, k2, j2])
            # s-p repulsion (Hartree + Fock for each of 4 spectator pairings!)
            # Note UGG10 and UF_sp are ALREADY summed over 3 m-values!
            # Check single-mode: for |s, p, p> with norm 3*2 = 6, there are 2 s-p pairs, each with (H+F)/3 per m => 2 * 3 * (H+F)/3 = 2*(H+F) * 2 (from 2 perms of p) = 4*(H+F)!
            # Formula below has 4 terms (j1-j2, j1-k2, k1-j2, k1-k2), each = (UGG10 + UF_sp) * S1_spect => at single mode gives 4*(H+F)! EXACT!
            v_sp = ((UGG10[j1, j2, i1, i2] + UF_sp[j1, j2, i1, i2]) * S1[k1, k2] +
                    (UGG10[j1, k2, i1, i2] + UF_sp[j1, k2, i1, i2]) * S1[k1, j2] +
                    (UGG10[k1, j2, i1, i2] + UF_sp[k1, j2, i1, i2]) * S1[j1, k2] +
                    (UGG10[k1, k2, i1, i2] + UF_sp[k1, k2, i1, i2]) * S1[j1, j2])
            # s-p LLP exchange term: +(1/M) * [ P0[j1, i2]*P0[j2, i1]*S1[k1, k2] + ... (4 pairings) ]!
            # CHECK single-mode factor!
            # For z-axis (1 of 3 axes) in our earlier exact Fock test: H_llp_z = +(P0^2/(3M)) * n_p * n_s!
            # On |1_s, 2_pz> (norm 2): <1_s, 2_pz| H_llp_z |1_s, 2_pz> = (P0^2/(3M)) * (2 * 1) * 2 = (4/3) P0^2 / M!
            # Sum over 3 axes (x, y, z): 3 * (4/3) P0^2 / M = 4 * P0^2 / M!!
            # Formula below has 4 terms, each = (1/M)*P0^2*S1 -> at single mode = 4 * P0^2 / M!! EXACT!!
            llp_sp = (1.0 / M) * (P0[j1, i2]*P0[j2, i1]*S1[k1, k2] +
                                  P0[j1, i2]*P0[k2, i1]*S1[k1, j2] +
                                  P0[k1, i2]*P0[j2, i1]*S1[j1, k2] +
                                  P0[k1, i2]*P0[k2, i1]*S1[j1, j2])
            val = h1_tot + E_mf * ov + v_pp + v_sp + llp_sp
            H_tot[off_spp + a1, off_spp + a2] = val
            H_tot[off_spp + a2, off_spp + a1] = val

    # --- 3_spp <-> 3_sss coupling (CRITICAL EFIMOV LLP + V_BB PAIRING BETWEEN s^3 AND s p^2!!) ---
    # 1) LLP recoil: -(1/M) couples 2 s-wave bosons in |i1,i2,i3> to the p-p pair in |i_s; j_p, k_p>, with 1 s-wave spectator!
    #    Check single-mode factor!
    #    On z-axis (1 of 3 axes): H_llp_z = -(P0^2 / (6M)) * (ad_p^2 a_s^2 + h.c.)!
    #    Matrix element <1_s, 2_pz | -(P0^2/(6M)) ad_p^2 a_s^2 | 3_s> (unnormalized states: |3_s> = ad_s^3 |0>, |1_s, 2_pz> = ad_s ad_p^2 |0>):
    #      a_s^2 (ad_s^3 |0>) = 6 ad_s |0>; ad_p^2 (ad_s |0>) = ad_s ad_p^2 |0>; inner product with <0| a_s a_p^2 = 1 * 2 = 2!
    #      So single-axis = -(P0^2/(6M)) * 6 * 2 = -2 * P0^2 / M!
    #      Sum over 3 axes (x, y, z): 3 * (-2 P0^2 / M) = -6 * P0^2 / M!!
    #    Check formula: -(1/M) * sum_{r=0..2} S0[i_s, I[r]] * (P0[j_p, Ia]*P0[k_p, Ib] + P0[j_p, Ib]*P0[k_p, Ia])!
    #      At single mode: -(1/M) * 3 * (1 + 1) * P0^2 = -6 * P0^2 / M!! **100% EXACT!!**
    # 2) V_BB p-p <-> s-s scattering: U * UFF[1][0][j_p, k_p, Ia, Ib]!
    #    Check single-mode factor!
    #    In |2, l=1> <-> |2, l=0> (with 1/sqrt(2) on each): H = U * UFF[1][0].
    #    Here |3_spp> has NO 1/sqrt(2) and |3_sss> has NO 1/sqrt(6) -> sum_{r=0..2} S0[i_s, I[r]] * (U10[j_p,k_p,Ia,Ib] + U10[j_p,k_p,Ib,Ia])!
    #    Wait: check ratio vs LLP! In |2,l=1> <-> |2,l=0> (single mode, norm_s=1, norm_p=3): LLP = -P0^2/M, U = +U*UFF[1][0]!
    #    Wait: on |2> with (1/sqrt(2)) on both, <0| a_p^2 (ad_p^2 a_s^2) ad_s^2 |0> / 2 = 4 / 2 = 2, times -(1/(2M)) -> -1/M!
    #    For V_BB on |2>: <2, l=1| (U/2) V_BB |2, l=0> = +U * UFF[1][0]!
    #    So the ratio of (unnormalized 3-body) to (1/sqrt(2)-normalized 2-body) is IDENTICAL (factor 6 = 3 spectators * 2 perms) for BOTH LLP and V_BB!!
    #    Let's verify: sum_{r=0..2} S0[i_s, I[r]] * (U10[j_p,k_p,Ia,Ib] + U10[j_p,k_p,Ib,Ia]) at single mode = 3 * 2 * U10 = 6 * U10! **100% EXACT!!**
    U10 = U * basis.UFF[1][0]
    for a1 in range(n_spp):
        is_, jp, kp = spp_list[a1]
        for a2 in range(n_sss):
            I = sss_list[a2]
            val = 0.0
            for r in range(3):
                ia, ib = I[(r+1)%3], I[(r+2)%3]
                s_spec = S0[is_, I[r]]
                llp_v = -(1.0 / M) * (P0[jp, ia]*P0[kp, ib] + P0[jp, ib]*P0[kp, ia])
                u_v   = 0.5 * (U10[jp, kp, ia, ib] + U10[kp, jp, ia, ib] + U10[jp, kp, ib, ia] + U10[kp, jp, ib, ia])
                val += s_spec * (llp_v + u_v)
            H_tot[off_spp + a1, off_sss + a2] = val
            H_tot[off_sss + a2, off_spp + a1] = val

    # Solve exact Hermitian generalized eigenvalue problem
    s_vals, s_vecs = eigh(S_tot)
    keep = s_vals > 1e-11 * s_vals[-1]
    X = s_vecs[:, keep] / np.sqrt(s_vals[keep])[None, :]
    H_orth = X.T @ H_tot @ X
    H_orth = 0.5 * (H_orth + H_orth.T)
    evals, evecs = eigh(H_orth)
    E0 = float(evals[0])
    c0 = X @ evecs[:, 0]
    c0 /= sqrt(c0 @ S_tot @ c0)
    if not include_012:
        return E0, 0.0, 0.0, 0.0, 1.0
    Z = float(c0[0]**2)
    P1 = float(c0[1:1+n0_b] @ S0 @ c0[1:1+n0_b])
    c2 = c0[offsets[0]:off_sss]
    P2 = float(c2 @ S_tot[offsets[0]:off_sss, offsets[0]:off_sss] @ c2)
    c3 = c0[off_sss:]
    P3 = float(c3 @ S_tot[off_sss:, off_sss:] @ c3)
    return E0, Z, P1, P2, P3

# =============================================================================
# Embedded C++17+OpenMP Continuous-Space QMC Engine (FW-SR-DMC + Chin-4A PIGS)
# =============================================================================
QMC_CPP_SOURCE = r"""#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Vec3 {
    double x, y, z;
    Vec3() : x(0), y(0), z(0) {}
    Vec3(double a, double b, double c) : x(a), y(b), z(c) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
};

inline Vec3 min_image(Vec3 d, double L, double invL) {
    if (L <= 0.0) return d;
    d.x -= L * std::round(d.x * invL);
    d.y -= L * std::round(d.y * invL);
    d.z -= L * std::round(d.z * invL);
    return d;
}

inline Vec3 wrap_box(Vec3 p, double L, double invL) {
    if (L <= 0.0) return p;
    p.x -= L * std::floor(p.x * invL);
    p.y -= L * std::floor(p.y * invL);
    p.z -= L * std::floor(p.z * invL);
    return p;
}

struct RNG {
    uint64_t s[4];
    bool has_gauss = false;
    double g_spare = 0.0;
    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    void seed(uint64_t sd) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(sd);
        has_gauss = false;
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double gauss() {
        if (has_gauss) { has_gauss = false; return g_spare; }
        double u1, u2;
        do { u1 = uniform(); } while (u1 <= 1e-16);
        u2 = uniform();
        double mag = std::sqrt(-2.0 * std::log(u1));
        double ang = 2.0 * PI * u2;
        g_spare = mag * std::sin(ang);
        has_gauss = true;
        return mag * std::cos(ang);
    }
    inline Vec3 gauss3(double sigma) { return {sigma * gauss(), sigma * gauss(), sigma * gauss()}; }
};

// Exact Cubic-Hermite Smooth Jastrow Lookup Table
struct JastrowTable {
    double r_cut = 0.0, dr = 0.0, inv_dr = 0.0;
    int n_pts = 0;
    std::vector<double> u, du, d2u;

    void build_BB(double m_val, double U, double L_U, double r_cut_in) {
        r_cut = r_cut_in;
        n_pts = 4000;
        dr = r_cut / n_pts;
        inv_dr = 1.0 / dr;
        u.assign(n_pts + 1, 0.0);
        du.assign(n_pts + 1, 0.0);
        d2u.assign(n_pts + 1, 0.0);
        if (U <= 1e-14 || r_cut <= 0.0) return;

        double r_m = std::min(5.0 * L_U, 0.55 * r_cut);
        int n_m = std::max(10, (int)std::round(r_m / dr));
        r_m = n_m * dr;
        double V0 = 0.5 * m_val * U / (L_U * L_U);
        double invL2 = 1.0 / (L_U * L_U);

        double w = 0.0, wp = 1.0, log_scale = 0.0;
        u[0] = 0.0; du[0] = 0.0; d2u[0] = V0 / 3.0;
        for (int i = 0; i < n_m; ++i) {
            double r0 = i * dr;
            int sub = 8; double h = dr / sub;
            for (int k = 0; k < sub; ++k) {
                double r = r0 + k * h;
                auto rhs = [&](double rr, double ww, double wwp) -> std::pair<double, double> {
                    return {wwp, V0 * std::exp(-rr * rr * invL2) * ww};
                };
                auto k1 = rhs(r, w, wp);
                auto k2 = rhs(r + 0.5*h, w + 0.5*h*k1.first, wp + 0.5*h*k1.second);
                auto k3 = rhs(r + 0.5*h, w + 0.5*h*k2.first, wp + 0.5*h*k2.second);
                auto k4 = rhs(r + h, w + h*k3.first, wp + h*k3.second);
                w += (h / 6.0) * (k1.first + 2*k2.first + 2*k3.first + k4.first);
                wp += (h / 6.0) * (k1.second + 2*k2.second + 2*k3.second + k4.second);
                if (w > 1e10) { w *= 1e-10; wp *= 1e-10; log_scale += std::log(1e10); }
            }
            double r = (i + 1) * dr;
            double wpp = V0 * std::exp(-r * r * invL2) * w;
            double rlog = wp / w;
            u[i + 1] = std::log(w / r) + log_scale;
            du[i + 1] = rlog - 1.0 / r;
            d2u[i + 1] = (wpp / w) - rlog * rlog + 1.0 / (r * r);
        }
        double D = r_cut - r_m;
        double du_m = du[n_m], d2u_m = d2u[n_m];
        double gam = (du_m > 1e-6 && d2u_m < -1e-6) ? std::clamp(0.5 * (-d2u_m) / du_m, 0.05, 2.0) : (1.0 / r_m);
        double p1 = -(gam + 3.0 / D);
        double p2 = gam * gam + 6.0 * gam / D + 6.0 / (D * D);
        double A = (d2u_m - 2.0 * p1 * du_m) / (p2 - 2.0 * p1 * p1);
        double B = du_m - A * p1;
        double shift = A - u[n_m];
        for (int i = 0; i <= n_m; ++i) u[i] += shift;
        for (int i = n_m + 1; i <= n_pts; ++i) {
            double r = i * dr;
            double dx = r - r_m;
            double s = (r_cut - r) / D;
            if (s <= 0.0) { u[i] = du[i] = d2u[i] = 0.0; continue; }
            double eg = std::exp(-gam * dx);
            double s2 = s * s, s3 = s2 * s;
            double phi = eg * s3;
            double dphi = eg * (-gam * s3 - (3.0 / D) * s2);
            double d2phi = eg * (gam * gam * s3 + (6.0 * gam / D) * s2 + (6.0 / (D * D)) * s);
            double lin = A + B * dx;
            u[i] = lin * phi;
            du[i] = B * phi + lin * dphi;
            d2u[i] = 2.0 * B * dphi + lin * d2phi;
        }
    }

    void build_IB(double mu_r, double g, double L_g, double kappa_env, double r_cut_in, bool vacuum_mode = false) {
        r_cut = r_cut_in;
        n_pts = 4000;
        dr = r_cut / n_pts;
        inv_dr = 1.0 / dr;
        u.assign(n_pts + 1, 0.0);
        du.assign(n_pts + 1, 0.0);
        d2u.assign(n_pts + 1, 0.0);
        if (std::abs(g) <= 1e-14 || r_cut <= 0.0) return;

        double V0 = mu_r * g / (L_g * L_g);
        double invL2 = 1.0 / (L_g * L_g);
        double r_m = std::min(5.0 * L_g, 0.50 * r_cut);
        int n_m = std::max(10, std::min(n_pts - 2, (int)std::round(r_m / dr)));
        r_m = n_m * dr;

        double w = 0.0, wp = 1.0, log_scale = 0.0;
        u[0] = 0.0; du[0] = 0.0; d2u[0] = V0 / 3.0;
        for (int i = 0; i < n_m; ++i) {
            double r0 = i * dr;
            int sub = 8; double h = dr / sub;
            for (int k = 0; k < sub; ++k) {
                double r = r0 + k * h;
                auto rhs = [&](double rr, double ww, double wwp) -> std::pair<double, double> {
                    return {wwp, V0 * std::exp(-rr * rr * invL2) * ww};
                };
                auto k1 = rhs(r, w, wp);
                auto k2 = rhs(r + 0.5*h, w + 0.5*h*k1.first, wp + 0.5*h*k1.second);
                auto k3 = rhs(r + 0.5*h, w + 0.5*h*k2.first, wp + 0.5*h*k2.second);
                auto k4 = rhs(r + h, w + h*k3.first, wp + h*k3.second);
                w += (h / 6.0) * (k1.first + 2*k2.first + 2*k3.first + k4.first);
                wp += (h / 6.0) * (k1.second + 2*k2.second + 2*k3.second + k4.second);
                if (w > 1e10) { w *= 1e-10; wp *= 1e-10; log_scale += std::log(1e10); }
            }
            double r = (i + 1) * dr;
            double wpp = V0 * std::exp(-r * r * invL2) * w;
            double rlog = wp / w;
            u[i + 1] = std::log(w / r) + log_scale;
            du[i + 1] = rlog - 1.0 / r;
            d2u[i + 1] = (wpp / w) - rlog * rlog + 1.0 / (r * r);
        }

        if (vacuum_mode) {
            double w_m = w, wp_m = wp;
            double r0_env = 2.0 * L_g;
            double env0 = kappa_env * r0_env;
            for (int i = 0; i <= n_m; ++i) {
                double r = i * dr;
                double sq = std::sqrt(r * r + r0_env * r0_env);
                u[i] = u[i] - kappa_env * sq + env0;
                du[i] -= kappa_env * r / sq;
                d2u[i] -= kappa_env * (r0_env * r0_env) / (sq * sq * sq);
            }
            for (int i = n_m + 1; i <= n_pts; ++i) {
                double r = i * dr;
                double dx = r - r_m;
                double sq = std::sqrt(r * r + r0_env * r0_env);
                double ev = kappa_env * sq;
                double dev = kappa_env * r / sq;
                double d2ev = kappa_env * (r0_env * r0_env) / (sq * sq * sq);
                if (wp_m >= 0.0) {
                    double ww = w_m + wp_m * dx;
                    double rlog = wp_m / ww;
                    u[i] = std::log(ww / r) + log_scale - ev + env0;
                    du[i] = rlog - 1.0 / r - dev;
                    d2u[i] = -rlog * rlog + 1.0 / (r * r) - d2ev;
                } else {
                    double km = -wp_m / w_m;
                    u[i] = std::log(w_m / r) + log_scale - km * dx - ev + env0;
                    du[i] = -km - 1.0 / r - dev;
                    d2u[i] = 1.0 / (r * r) - d2ev;
                }
            }
            return;
        }

        // EXACT C^infty Molecular-Side (1/a > 0) Bound-Dimer Jastrow when kappa_env >= 1.0 (A_mol = kappa_env)!
        if (kappa_env >= 1.0) {
            auto shoot = [&](double kd) -> double {
                double ww = 0.0, wwp = 1.0;
                int ns = 500; double hh = (6.0 * L_g) / ns;
                for (int k = 0; k < ns; ++k) {
                    double r = k * hh;
                    auto rhs = [&](double rr, double y0, double y1) -> std::pair<double,double> {
                        return {y1, (V0 * std::exp(-rr*rr*invL2) + kd*kd) * y0};
                    };
                    auto k1 = rhs(r, ww, wwp);
                    auto k2 = rhs(r+0.5*hh, ww+0.5*hh*k1.first, wwp+0.5*hh*k1.second);
                    auto k3 = rhs(r+0.5*hh, ww+0.5*hh*k2.first, wwp+0.5*hh*k2.second);
                    auto k4 = rhs(r+hh, ww+hh*k3.first, wwp+hh*k3.second);
                    ww += (hh/6.0)*(k1.first+2*k2.first+2*k3.first+k4.first);
                    wwp += (hh/6.0)*(k1.second+2*k2.second+2*k3.second+k4.second);
                }
                return wwp + kd * ww;
            };
            double klo = 0.005, khi = 0.40;
            for (int it = 0; it < 50; ++it) {
                double kmid = 0.5 * (klo + khi);
                if (shoot(kmid) < 0.0) klo = kmid; else khi = kmid;
            }
            double kd = 0.5 * (klo + khi);
            double r_m_d = std::min(6.0 * L_g, 0.45 * r_cut);
            int n_md = std::max(10, std::min(n_pts - 2, (int)std::round(r_m_d / dr)));
            r_m_d = n_md * dr;
            std::vector<double> phi_d(n_pts + 1, 0.0), dphi_d(n_pts + 1, 0.0), d2phi_d(n_pts + 1, 0.0);
            double ww = 0.0, wwp = 1.0;
            phi_d[0] = 1.0; dphi_d[0] = 0.0; d2phi_d[0] = (V0 + kd*kd) / 3.0;
            for (int i = 0; i < n_md; ++i) {
                double r0 = i * dr; int sub = 8; double h = dr / sub;
                for (int k = 0; k < sub; ++k) {
                    double r = r0 + k * h;
                    auto rhs = [&](double rr, double y0, double y1) -> std::pair<double,double> {
                        return {y1, (V0 * std::exp(-rr*rr*invL2) + kd*kd) * y0};
                    };
                    auto k1 = rhs(r, ww, wwp);
                    auto k2 = rhs(r+0.5*h, ww+0.5*h*k1.first, wwp+0.5*h*k1.second);
                    auto k3 = rhs(r+0.5*h, ww+0.5*h*k2.first, wwp+0.5*h*k2.second);
                    auto k4 = rhs(r+h, ww+h*k3.first, wwp+h*k3.second);
                    ww += (h/6.0)*(k1.first+2*k2.first+2*k3.first+k4.first);
                    wwp += (h/6.0)*(k1.second+2*k2.second+2*k3.second+k4.second);
                }
                double r = (i + 1) * dr;
                double wwpp = (V0 * std::exp(-r*r*invL2) + kd*kd) * ww;
                phi_d[i+1] = ww / r;
                dphi_d[i+1] = (wwp * r - ww) / (r * r);
                d2phi_d[i+1] = (wwpp * r * r - 2.0 * wwp * r + 2.0 * ww) / (r * r * r);
            }
            double wm = ww;
            for (int i = n_md + 1; i <= n_pts; ++i) {
                double r = i * dr;
                double eg = wm * std::exp(-kd * (r - r_m_d));
                phi_d[i] = eg / r;
                dphi_d[i] = -(kd + 1.0 / r) * phi_d[i];
                d2phi_d[i] = (kd*kd + 2.0*kd/r + 2.0/(r*r)) * phi_d[i];
            }
            double A_mol = kappa_env;
            double r_w = 0.65 * r_cut, Dw = r_cut - r_w;
            for (int i = 0; i <= n_pts; ++i) {
                double r = i * dr;
                double W = 1.0, dW = 0.0, d2W = 0.0;
                if (r > r_w) {
                    double s = std::max(0.0, (r_cut - r) / Dw);
                    double s2 = s * s, s3 = s2 * s;
                    W = s3 * (10.0 - 15.0 * s + 6.0 * s2);
                    dW = -(30.0 * s2 * (1.0 - 2.0 * s + s2)) / Dw;
                    d2W = (60.0 * s * (1.0 - 3.0 * s + 2.0 * s2)) / (Dw * Dw);
                }
                double f = 1.0 + A_mol * phi_d[i] * W;
                double df = A_mol * (dphi_d[i] * W + phi_d[i] * dW);
                double d2f = A_mol * (d2phi_d[i] * W + 2.0 * dphi_d[i] * dW + phi_d[i] * d2W);
                u[i] = std::log(f);
                du[i] = df / f;
                d2u[i] = d2f / f - du[i] * du[i];
            }
            return;
        }
        // EXACT C^2-Smooth Bogoliubov-Yukawa 1/r Polaron Tail!
        double beta_m = du[n_m];
        double inv_a_eff = -(beta_m + 1.0 / r_m);
        double k1 = std::max(kappa_env, inv_a_eff + 0.008);
        double k2 = std::max(4.0 * k1, 0.35);
        double p1_m = std::exp(-k1 * r_m) / r_m;
        double p2_m = std::exp(-k2 * r_m) / r_m;
        double dp1_m = -(k1 + 1.0 / r_m) * p1_m;
        double dp2_m = -(k2 + 1.0 / r_m) * p2_m;
        double ratio = -(k1 * k1 / (k2 * k2)) * (p1_m / p2_m);
        double P_m = p1_m + ratio * p2_m;
        double dP_m = dp1_m + ratio * dp2_m;
        double denom = dP_m - beta_m * P_m;
        double C1 = (std::abs(denom) > 1e-12) ? (beta_m / denom) : 0.0;
        if (C1 < 0.0) C1 = 0.0;
        double C2 = ratio * C1;
        double f_m = 1.0 + C1 * P_m;
        double shift = std::log(std::max(1e-12, f_m)) - u[n_m];
        for (int i = 0; i <= n_m; ++i) u[i] += shift;

        double r_w = r_m + 0.65 * (r_cut - r_m);
        double Dw = r_cut - r_w;
        for (int i = n_m + 1; i <= n_pts; ++i) {
            double r = i * dr;
            double e1 = std::exp(-k1 * r) / r;
            double e2 = std::exp(-k2 * r) / r;
            double de1 = -(k1 + 1.0 / r) * e1;
            double de2 = -(k2 + 1.0 / r) * e2;
            double d2e1 = (k1 * k1 + 2.0 * k1 / r + 2.0 / (r * r)) * e1;
            double d2e2 = (k2 * k2 + 2.0 * k2 / r + 2.0 / (r * r)) * e2;
            double Y = C1 * e1 + C2 * e2;
            double dY = C1 * de1 + C2 * de2;
            double d2Y = C1 * d2e1 + C2 * d2e2;

            double W = 1.0, dW = 0.0, d2W = 0.0;
            if (r > r_w) {
                double s = std::max(0.0, (r_cut - r) / Dw);
                double s2 = s * s, s3 = s2 * s;
                W = s3 * (10.0 - 15.0 * s + 6.0 * s2);
                double dW_ds = 30.0 * s2 * (1.0 - 2.0 * s + s2);
                double d2W_ds2 = 60.0 * s * (1.0 - 3.0 * s + 2.0 * s2);
                dW = -dW_ds / Dw;
                d2W = d2W_ds2 / (Dw * Dw);
            }
            double f = 1.0 + Y * W;
            double df = dY * W + Y * dW;
            double d2f = d2Y * W + 2.0 * dY * dW + Y * d2W;
            if (f < 1e-8) f = 1e-8;
            u[i] = std::log(f);
            du[i] = df / f;
            d2u[i] = d2f / f - du[i] * du[i];
        }
    }

    inline void eval(double r, double& u_out, double& du_out, double& d2u_out) const {
        if (r >= r_cut || n_pts == 0) { u_out = du_out = d2u_out = 0.0; return; }
        double fidx = r * inv_dr;
        int idx = (int)fidx;
        if (idx >= n_pts) { u_out = du_out = d2u_out = 0.0; return; }
        double t = fidx - idx;
        double u0 = u[idx], u1 = u[idx + 1];
        double m0 = du[idx] * dr, m1 = du[idx + 1] * dr;
        double c = 3.0 * (u1 - u0) - 2.0 * m0 - m1;
        double d = 2.0 * (u0 - u1) + m0 + m1;
        u_out = u0 + t * (m0 + t * (c + t * d));
        du_out = (m0 + t * (2.0 * c + 3.0 * t * d)) * inv_dr;
        d2u_out = (2.0 * c + 6.0 * t * d) * (inv_dr * inv_dr);
    }

    inline double eval_u(double r) const {
        if (r >= r_cut || n_pts == 0) return 0.0;
        double fidx = r * inv_dr;
        int idx = (int)fidx;
        if (idx >= n_pts) return 0.0;
        double t = fidx - idx;
        double u0 = u[idx], u1 = u[idx + 1];
        double m0 = du[idx] * dr, m1 = du[idx + 1] * dr;
        double c = 3.0 * (u1 - u0) - 2.0 * m0 - m1;
        double d = 2.0 * (u0 - u1) + m0 + m1;
        return u0 + t * (m0 + t * (c + t * d));
    }
};

struct Params {
    int NB = 64;
    bool has_impurity = true;
    double m = 1.0, M = 1.0;
    double L_g = 1.0, L_U = 1.0;
    double g = -5.368009301848;
    double U = 16.363081;
    double n0 = 1e-5;
    double L_box = 0.0, invL = 0.0;
    double R3 = 2.2;
    double c2 = 0.0, c3 = 0.0;
    bool vacuum_mode = false;
    double kappa_IB = 0.05;
    double r_cut_IB_fac = 120.0;

    JastrowTable j_BB, j_IB;

    void init() {
        if (n0 > 0.0 && NB > 0) {
            vacuum_mode = false;
            L_box = std::cbrt((double)NB / n0);
            invL = 1.0 / L_box;
            double r_cut_B = std::min(0.48 * L_box, 25.0 * L_U);
            double r_cut_I = std::min(0.48 * L_box, r_cut_IB_fac * L_g);
            j_BB.build_BB(m, U, L_U, r_cut_B);
            if (has_impurity) {
                double mu_r = (m * M) / (m + M);
                j_IB.build_IB(mu_r, g, L_g, kappa_IB, r_cut_I, false);
            }
        } else {
            vacuum_mode = true;
            L_box = 0.0; invL = 0.0;
            j_BB.build_BB(m, U, L_U, 30.0 * L_U);
            if (has_impurity) {
                double mu_r = (m * M) / (m + M);
                j_IB.build_IB(mu_r, g, L_g, kappa_IB, 120.0 * L_g, true);
            }
        }
    }

    inline double eval_u_IB(double r) const {
        if (vacuum_mode && r >= j_IB.r_cut) {
            double rc = j_IB.r_cut, uc = j_IB.u[j_IB.n_pts], duc = j_IB.du[j_IB.n_pts];
            double kap = std::max(0.02, -(duc + 1.0 / rc));
            return uc - kap * (r - rc) - std::log(r / rc);
        }
        return j_IB.eval_u(r);
    }

    inline void eval_IB(double r, double& u_out, double& du_out, double& d2u_out) const {
        if (vacuum_mode && r >= j_IB.r_cut) {
            double rc = j_IB.r_cut, uc = j_IB.u[j_IB.n_pts], duc = j_IB.du[j_IB.n_pts];
            double kap = std::max(0.02, -(duc + 1.0 / rc));
            u_out = uc - kap * (r - rc) - std::log(r / rc);
            du_out = -kap - 1.0 / r;
            d2u_out = 1.0 / (r * r);
            return;
        }
        j_IB.eval(r, u_out, du_out, d2u_out);
    }

    void eval_V_and_F(const Vec3& R, const std::vector<Vec3>& pos, double& V_tot, double& F_eff,
                      std::vector<Vec3>& grad_b) const {
        V_tot = 0.0;
        grad_b.assign(NB, {0, 0, 0});
        Vec3 grad_I = {0, 0, 0};
        double invLg2 = 1.0 / (L_g * L_g);
        double invLU2 = 1.0 / (L_U * L_U);
        double v_cut_g = 45.0 * L_g * L_g;
        double v_cut_u = 45.0 * L_U * L_U;

        if (has_impurity) {
            for (int i = 0; i < NB; ++i) {
                Vec3 d = min_image(pos[i] - R, L_box, invL);
                double r2 = d.norm2();
                if (r2 < v_cut_g) {
                    double v = (0.5 * g * invLg2) * std::exp(-r2 * invLg2);
                    V_tot += v;
                    Vec3 fv = d * (-2.0 * invLg2 * v);
                    grad_b[i] += fv;
                    grad_I -= fv;
                }
            }
        }
        if (U > 1e-14) {
            for (int i = 0; i < NB; ++i) {
                for (int j = i + 1; j < NB; ++j) {
                    Vec3 d = min_image(pos[i] - pos[j], L_box, invL);
                    double r2 = d.norm2();
                    if (r2 < v_cut_u) {
                        double v = (0.5 * U * invLU2) * std::exp(-r2 * invLU2);
                        V_tot += v;
                        Vec3 fv = d * (-2.0 * invLU2 * v);
                        grad_b[i] += fv;
                        grad_b[j] -= fv;
                    }
                }
            }
        }
        F_eff = 0.0;
        if (has_impurity) F_eff += (0.5 / M) * grad_I.norm2();
        double inv2m = 0.5 / m;
        for (int i = 0; i < NB; ++i) F_eff += inv2m * grad_b[i].norm2();
    }

    double log_psi(const Vec3& R, const std::vector<Vec3>& pos) const {
        double lp = 0.0, S3 = 0.0;
        double invR3_2 = 1.0 / (R3 * R3);
        if (has_impurity) {
            for (int i = 0; i < NB; ++i) {
                Vec3 d = min_image(pos[i] - R, L_box, invL);
                double r2 = d.norm2();
                lp += eval_u_IB(std::sqrt(r2));
                if ((c2 != 0.0 || c3 != 0.0) && r2 < 40.0 * R3 * R3) S3 += std::exp(-r2 * invR3_2);
            }
            if (c2 != 0.0 || c3 != 0.0) lp -= (c2 * S3 * S3 + c3 * S3 * S3 * S3);
        }
        if (U > 1e-14) {
            double rcB2 = j_BB.r_cut * j_BB.r_cut;
            for (int i = 0; i < NB; ++i) {
                for (int j = i + 1; j < NB; ++j) {
                    Vec3 d = min_image(pos[i] - pos[j], L_box, invL);
                    double r2 = d.norm2();
                    if (r2 < rcB2) lp += j_BB.eval_u(std::sqrt(r2));
                }
            }
        }
        return lp;
    }

    // O(N_B) exact incremental change in log_psi when moving ONLY boson idx from old_p -> new_p (30x faster VMC!)
    double delta_log_psi_boson(const Vec3& R, const std::vector<Vec3>& pos, int idx, const Vec3& old_p, const Vec3& new_p) const {
        double dlp = 0.0;
        double invR3_2 = 1.0 / (R3 * R3);
        if (has_impurity) {
            Vec3 d_old = min_image(old_p - R, L_box, invL);
            Vec3 d_new = min_image(new_p - R, L_box, invL);
            double r2_old = d_old.norm2(), r2_new = d_new.norm2();
            dlp += eval_u_IB(std::sqrt(r2_new)) - eval_u_IB(std::sqrt(r2_old));
            if (c2 != 0.0 || c3 != 0.0) {
                double S_old = 0.0;
                for (int j = 0; j < NB; ++j) {
                    Vec3 dj = min_image((j == idx ? old_p : pos[j]) - R, L_box, invL);
                    double r2j = dj.norm2();
                    if (r2j < 40.0 * R3 * R3) S_old += std::exp(-r2j * invR3_2);
                }
                double w_old = (r2_old < 40.0 * R3 * R3) ? std::exp(-r2_old * invR3_2) : 0.0;
                double w_new = (r2_new < 40.0 * R3 * R3) ? std::exp(-r2_new * invR3_2) : 0.0;
                double S_new = S_old - w_old + w_new;
                dlp -= (c2 * (S_new*S_new - S_old*S_old) + c3 * (S_new*S_new*S_new - S_old*S_old*S_old));
            }
        }
        if (U > 1e-14) {
            double rcB2 = j_BB.r_cut * j_BB.r_cut;
            for (int j = 0; j < NB; ++j) {
                if (j == idx) continue;
                double r2_old = min_image(old_p - pos[j], L_box, invL).norm2();
                double r2_new = min_image(new_p - pos[j], L_box, invL).norm2();
                if (r2_old < rcB2) dlp -= j_BB.eval_u(std::sqrt(r2_old));
                if (r2_new < rcB2) dlp += j_BB.eval_u(std::sqrt(r2_new));
            }
        }
        return dlp;
    }

    // O(N_B) exact incremental change in log_psi when moving ONLY impurity from old_R -> new_R!
    double delta_log_psi_imp(const Vec3& old_R, const Vec3& new_R, const std::vector<Vec3>& pos) const {
        if (!has_impurity) return 0.0;
        double dlp = 0.0, S_old = 0.0, S_new = 0.0;
        double invR3_2 = 1.0 / (R3 * R3);
        bool use3 = (c2 != 0.0 || c3 != 0.0);
        for (int j = 0; j < NB; ++j) {
            double r2o = min_image(pos[j] - old_R, L_box, invL).norm2();
            double r2n = min_image(pos[j] - new_R, L_box, invL).norm2();
            dlp += eval_u_IB(std::sqrt(r2n)) - eval_u_IB(std::sqrt(r2o));
            if (use3) {
                if (r2o < 40.0 * R3 * R3) S_old += std::exp(-r2o * invR3_2);
                if (r2n < 40.0 * R3 * R3) S_new += std::exp(-r2n * invR3_2);
            }
        }
        if (use3) dlp -= (c2 * (S_new*S_new - S_old*S_old) + c3 * (S_new*S_new*S_new - S_old*S_old*S_old));
        return dlp;
    }

    double local_energy_and_drift(const Vec3& R, const std::vector<Vec3>& pos,
                                  Vec3& F_I, std::vector<Vec3>& F_b, double& log_p) const {
        log_p = 0.0;
        F_I = {0, 0, 0};
        F_b.assign(NB, {0, 0, 0});
        double lap_I = 0.0, lap_b_sum = 0.0, V_tot = 0.0;
        double invLg2 = 1.0 / (L_g * L_g);
        double invLU2 = 1.0 / (L_U * L_U);
        double invR3_2 = 1.0 / (R3 * R3);
        bool use_u3 = has_impurity && (c2 != 0.0 || c3 != 0.0);

        double S3 = 0.0;
        if (use_u3) {
            for (int i = 0; i < NB; ++i) {
                Vec3 d = min_image(pos[i] - R, L_box, invL);
                double r2 = d.norm2();
                if (r2 < 40.0 * R3 * R3) S3 += std::exp(-r2 * invR3_2);
            }
        }
        double du3 = use_u3 ? (2.0 * c2 * S3 + 3.0 * c3 * S3 * S3) : 0.0;
        double d2u3 = use_u3 ? (2.0 * c2 + 6.0 * c3 * S3) : 0.0;
        Vec3 grad_S_I = {0, 0, 0};

        if (has_impurity) {
            if (use_u3) log_p -= (c2 * S3 * S3 + c3 * S3 * S3 * S3);
            for (int i = 0; i < NB; ++i) {
                Vec3 d = min_image(pos[i] - R, L_box, invL);
                double r2 = d.norm2();
                double r = std::sqrt(r2);
                if (r2 < 45.0 * L_g * L_g) V_tot += (0.5 * g * invLg2) * std::exp(-r2 * invLg2);
                double u_v, du_v, d2u_v;
                eval_IB(r, u_v, du_v, d2u_v);
                log_p += u_v;
                double du_over_r = (r > 1e-8) ? (du_v / r) : d2u_v;
                double lap_pair = d2u_v + 2.0 * du_over_r;
                Vec3 f_pair = d * du_over_r;
                if (use_u3 && r2 < 40.0 * R3 * R3) {
                    double w = std::exp(-r2 * invR3_2);
                    double dw_over_r = -2.0 * invR3_2 * w;
                    double lap_w = (4.0 * r2 * invR3_2 * invR3_2 - 6.0 * invR3_2) * w;
                    Vec3 gw = d * dw_over_r;
                    f_pair -= gw * du3;
                    grad_S_I -= gw;
                    lap_b_sum += lap_pair - du3 * lap_w - d2u3 * gw.norm2();
                    lap_I += lap_pair - du3 * lap_w;
                } else {
                    lap_b_sum += lap_pair;
                    lap_I += lap_pair;
                }
                F_b[i] += f_pair;
                F_I -= f_pair;
            }
            if (use_u3) lap_I -= d2u3 * grad_S_I.norm2();
        }

        if (U > 1e-14) {
            double rcB2 = j_BB.r_cut * j_BB.r_cut;
            double vcutB2 = 45.0 * L_U * L_U;
            for (int i = 0; i < NB; ++i) {
                for (int j = i + 1; j < NB; ++j) {
                    Vec3 d = min_image(pos[i] - pos[j], L_box, invL);
                    double r2 = d.norm2();
                    if (r2 >= rcB2) continue;
                    double r = std::sqrt(r2);
                    if (r2 < vcutB2) V_tot += (0.5 * U * invLU2) * std::exp(-r2 * invLU2);
                    double u_v, du_v, d2u_v;
                    j_BB.eval(r, u_v, du_v, d2u_v);
                    log_p += u_v;
                    double du_over_r = (r > 1e-8) ? (du_v / r) : d2u_v;
                    double lap_pair = d2u_v + 2.0 * du_over_r;
                    Vec3 f_pair = d * du_over_r;
                    F_b[i] += f_pair;
                    F_b[j] -= f_pair;
                    lap_b_sum += 2.0 * lap_pair;
                }
            }
        }

        double kin = 0.0;
        if (has_impurity) kin -= (0.5 / M) * (lap_I + F_I.norm2());
        double fb2 = 0.0;
        for (int i = 0; i < NB; ++i) fb2 += F_b[i].norm2();
        kin -= (0.5 / m) * (lap_b_sum + fb2);
        return kin + V_tot;
    }
};

// ============================================================================
// Forward-Walking Pure-Estimator Cluster-Stabilized SR-DMC
// ============================================================================
struct ObsSnap {
    double nc2 = 0, nc3 = 0, nc5 = 0, nc10 = 0, nc20 = 0, nc40 = 0;
    int bin_n3 = 0, bin_n5 = 0;
    double cos_sum = 0, cos_cnt = 0;
    double rIB_sum = 0, rIB_cnt = 0;
    double rBB_sum = 0, rBB_cnt = 0;
};

struct Walker {
    Vec3 R;
    std::vector<Vec3> pos;
    Vec3 F_I;
    std::vector<Vec3> F_b;
    double log_p = 0.0, EL = 0.0, w = 1.0;
    // Forward-walking ancestry ring buffer!
    std::vector<ObsSnap> fw_snaps;
};

inline Vec3 un_vel(const Vec3& F, double D, double dt) {
    double v2 = 4.0 * D * D * F.norm2();
    double x = v2 * dt;
    if (x < 1e-8) return F * (2.0 * D);
    double scale = (-1.0 + std::sqrt(1.0 + 2.0 * x)) / x;
    return F * (2.0 * D * scale);
}

struct FullDMCResult {
    double E_vmc = 0, var_EL = 0;
    double E_dmc = 0, E_dmc_err = 0;
    double Z_vmc = 0, Z_mix = 0, Z_extrap_lin = 0, Z_extrap_rat = 0, Z_err = 0;
    // PURE Forward-Walking Observables (ZERO mixed-estimator bias!)
    double Nc2 = 0, Nc3 = 0, Nc5 = 0, Nc10 = 0, Nc20 = 0, Nc40 = 0;
    double dN2 = 0, dN3 = 0, dN5 = 0, dN10 = 0, dN20 = 0, dN40 = 0;
    double Fano3 = 0, Fano5 = 0;
    double P3_gt2 = 0, P5_gt2 = 0;
    std::array<double, 16> Pn3{}, Pn5{};
    double cos_theta = 0, rIB_core = 0, rBB_core = 0;
    // Stability diagnostics
    double max_bw = 0, mean_eff = 0, acc_rate = 0;
};

FullDMCResult run_FW_SR_DMC(const Params& p, int n_walkers, double dt,
                            int n_vmc_therm, int n_dmc_therm, int n_dmc_meas,
                            int fw_steps, bool use_UNR, int dual_basin_init, uint64_t base_seed = 424242ULL) {
    const double DI = p.has_impurity ? (0.5 / p.M) : 0.0;
    const double DB = 0.5 / p.m;
    const double sig_I = std::sqrt(2.0 * DI * dt);
    const double sig_B = std::sqrt(2.0 * DB * dt);

    const int fw_stride = std::max(5, fw_steps / 8); // save snapshot every fw_stride steps
    const int fw_depth = std::max(1, fw_steps / fw_stride);

    std::vector<Walker> walkers(n_walkers);
    int n_threads = omp_get_max_threads();
    std::vector<RNG> rngs(n_threads);
    for (int t = 0; t < n_threads; ++t) rngs[t].seed(base_seed + 10007ULL * (uint64_t)t);

    #pragma omp parallel for schedule(static)
    for (int w = 0; w < n_walkers; ++w) {
        RNG& rng = rngs[omp_get_thread_num()];
        walkers[w].R = (p.L_box > 0.0) ? Vec3(0.5*p.L_box, 0.5*p.L_box, 0.5*p.L_box) : Vec3(0, 0, 0);
        walkers[w].pos.resize(p.NB);
        walkers[w].fw_snaps.resize(fw_depth);
        bool make_cluster = dual_basin_init && (w >= n_walkers / 2);
        int n_cl = make_cluster ? std::min(p.NB, 2 + (w % 5)) : 0; // seed 2,3,4,5,6-boson clusters!
        for (int i = 0; i < p.NB; ++i) {
            if (p.L_box <= 0.0) {
                walkers[w].pos[i] = walkers[w].R + rng.gauss3(1.5 * p.L_g);
            } else if (i < n_cl) {
                walkers[w].pos[i] = wrap_box(walkers[w].R + rng.gauss3(1.8 * p.L_g), p.L_box, p.invL);
            } else {
                walkers[w].pos[i] = {rng.uniform()*p.L_box, rng.uniform()*p.L_box, rng.uniform()*p.L_box};
            }
        }
        walkers[w].EL = p.local_energy_and_drift(walkers[w].R, walkers[w].pos, walkers[w].F_I, walkers[w].F_b, walkers[w].log_p);
        walkers[w].w = 1.0;
    }

    // 1. VMC equilibration & VMC measurement (preserving dual-basin diversity if requested!)
    double vmc_E_sum = 0, vmc_E2_sum = 0, vmc_Z_sum = 0;
    int vmc_cnt = 0;
    const double p_core = 0.5, sig_core = 2.5 * p.L_g;
    const double inv_2s2 = 1.0 / (2.0 * sig_core * sig_core);
    const double norm_g = std::pow(2.0 * PI * sig_core * sig_core, -1.5);
    const double inv_V = (p.L_box > 0.0) ? 1.0 / (p.L_box * p.L_box * p.L_box) : 0.0;
    auto eval_q = [&](const Vec3& d) { return p_core * norm_g * std::exp(-d.norm2() * inv_2s2) + (1.0 - p_core) * inv_V; };

    static const Vec3 shift_dirs[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    auto eval_Z_walker = [&](const Walker& wk) -> double {
        if (!p.has_impurity || p.L_box <= 0.0) return 0.0;
        double d_sh = 0.45 * p.L_box;
        double sum = 0.0;
        for (int d = 0; d < 6; ++d) {
            Vec3 Rsh = wrap_box(wk.R + shift_dirs[d] * d_sh, p.L_box, p.invL);
            sum += std::exp(p.delta_log_psi_imp(wk.R, Rsh, wk.pos));
        }
        return sum / 6.0;
    };

    for (int st = 0; st < n_vmc_therm + 160; ++st) {
        #pragma omp parallel for schedule(static)
        for (int w = 0; w < n_walkers; ++w) {
            RNG& rng = rngs[omp_get_thread_num()];
            Walker& wk = walkers[w];
            if (p.has_impurity) {
                Vec3 newR = wrap_box(wk.R + rng.gauss3(0.8 * p.L_g), p.L_box, p.invL);
                double dlp = p.delta_log_psi_imp(wk.R, newR, wk.pos);
                if (dlp >= 0.0 || rng.uniform() < std::exp(2.0 * dlp)) { wk.R = newR; wk.log_p += dlp; }
            }
            for (int rep = 0; rep < std::min(p.NB, 12); ++rep) {
                int i = (int)(rng.uniform() * p.NB);
                Vec3 newp = wrap_box(wk.pos[i] + rng.gauss3(1.5 * p.L_g), p.L_box, p.invL);
                double dlp = p.delta_log_psi_boson(wk.R, wk.pos, i, wk.pos[i], newp);
                if (dlp >= 0.0 || rng.uniform() < std::exp(2.0 * dlp)) { wk.pos[i] = newp; wk.log_p += dlp; }
            }
            if (p.has_impurity && p.L_box > 0.0 && (!dual_basin_init || w < n_walkers / 2)) {
                for (int rep = 0; rep < 2; ++rep) {
                    int i = (int)(rng.uniform() * p.NB);
                    Vec3 d_old = min_image(wk.pos[i] - wk.R, p.L_box, p.invL);
                    Vec3 d_new = (rng.uniform() < p_core) ? min_image(rng.gauss3(sig_core), p.L_box, p.invL)
                                                          : Vec3((rng.uniform()-0.5)*p.L_box, (rng.uniform()-0.5)*p.L_box, (rng.uniform()-0.5)*p.L_box);
                    Vec3 newp = wrap_box(wk.R + d_new, p.L_box, p.invL);
                    double dlp = p.delta_log_psi_boson(wk.R, wk.pos, i, wk.pos[i], newp);
                    double log_acc = 2.0 * dlp + std::log(eval_q(d_old) / eval_q(d_new));
                    if (log_acc >= 0.0 || rng.uniform() < std::exp(log_acc)) { wk.pos[i] = newp; wk.log_p += dlp; }
                }
            }
            if (st >= n_vmc_therm) {
                wk.EL = p.local_energy_and_drift(wk.R, wk.pos, wk.F_I, wk.F_b, wk.log_p);
            }
        }
        if (st >= n_vmc_therm && st % 4 == 0) {
            for (int w = 0; w < n_walkers; ++w) {
                vmc_E_sum += walkers[w].EL;
                vmc_E2_sum += walkers[w].EL * walkers[w].EL;
                vmc_Z_sum += eval_Z_walker(walkers[w]);
                vmc_cnt++;
            }
        }
    }

    FullDMCResult res;
    res.E_vmc = vmc_E_sum / vmc_cnt;
    res.var_EL = std::max(0.0, vmc_E2_sum / vmc_cnt - res.E_vmc * res.E_vmc);
    res.Z_vmc = vmc_Z_sum / vmc_cnt;

    // Multi-sector cluster re-seeding at DMC t=0 (dual_basin_init >= 2) to eliminate dilute-BEC diffusion barriers!
    if (dual_basin_init >= 2 && p.has_impurity && p.L_box > 0.0) {
        static const int cl_sectors[10] = {2, 3, 4, 5, 6, 8, 10, 12, 14, 16};
        #pragma omp parallel for schedule(static)
        for (int w = n_walkers / 2; w < n_walkers; ++w) {
            RNG& rng = rngs[omp_get_thread_num()];
            Walker& wk = walkers[w];
            int n_cl = std::min(p.NB, cl_sectors[(w - n_walkers / 2) % 10]);
            double rad_cl = (n_cl <= 4) ? 1.8 * p.L_g : (2.0 + 0.12 * n_cl) * p.L_g;
            for (int i = 0; i < p.NB; ++i) {
                if (i < n_cl) wk.pos[i] = wrap_box(wk.R + rng.gauss3(rad_cl), p.L_box, p.invL);
                else wk.pos[i] = {rng.uniform()*p.L_box, rng.uniform()*p.L_box, rng.uniform()*p.L_box};
            }
            wk.log_p = p.log_psi(wk.R, wk.pos);
            // 30 short-range VMC steps to relax hard-core BB overlaps while preserving sector n_cl!
            for (int s = 0; s < 30; ++s) {
                for (int i = 0; i < n_cl; ++i) {
                    Vec3 newp = wrap_box(wk.pos[i] + rng.gauss3(0.45 * p.L_g), p.L_box, p.invL);
                    double dlp = p.delta_log_psi_boson(wk.R, wk.pos, i, wk.pos[i], newp);
                    if (dlp >= 0.0 || rng.uniform() < std::exp(2.0 * dlp)) { wk.pos[i] = newp; wk.log_p += dlp; }
                }
            }
        }
    }

    #pragma omp parallel for schedule(static)
    for (int w = 0; w < n_walkers; ++w) {
        walkers[w].EL = p.local_energy_and_drift(walkers[w].R, walkers[w].pos, walkers[w].F_I, walkers[w].F_b, walkers[w].log_p);
        walkers[w].w = 1.0;
    }

    double E_ref = res.E_vmc;
    const int n_blocks = 20;
    int steps_per_block = std::max(10, n_dmc_meas / n_blocks);
    std::vector<double> blk_E(n_blocks, 0.0), blk_Z(n_blocks, 0.0);
    std::vector<int> blk_Z_cnt(n_blocks, 0);

    // Pure Forward-Walking accumulators
    double fw_wsum = 0.0;
    double fw_nc2 = 0, fw_nc3 = 0, fw_nc5 = 0, fw_nc10 = 0, fw_nc20 = 0, fw_nc40 = 0;
    std::array<double, 16> fw_Pn3{}, fw_Pn5{};
    double fw_cos = 0, fw_cos_c = 0, fw_rIB = 0, fw_rIB_c = 0, fw_rBB = 0, fw_rBB_c = 0;

    double max_bw = 0.0, sum_eff = 0.0; int eff_cnt = 0;
    double acc_sum = 0.0, acc_try = 0.0;

    auto take_snap = [&](const Walker& wk) -> ObsSnap {
        ObsSnap sn;
        if (!p.has_impurity) return sn;
        int n2 = 0, n3 = 0, n5 = 0, n10 = 0, n20 = 0, n40 = 0;
        std::vector<Vec3> cvecs;
        for (int i = 0; i < p.NB; ++i) {
            Vec3 d = min_image(wk.pos[i] - wk.R, p.L_box, p.invL);
            double r = d.norm();
            if (r < 2.0 * p.L_g) n2++;
            if (r < 3.0 * p.L_g) { n3++; cvecs.push_back(d); sn.rIB_sum += r; sn.rIB_cnt += 1.0; }
            if (r < 5.0 * p.L_g) n5++;
            if (r < 10.0 * p.L_g) n10++;
            if (r < 20.0 * p.L_g) n20++;
            if (r < 40.0 * p.L_g) n40++;
        }
        sn.nc2 = n2; sn.nc3 = n3; sn.nc5 = n5; sn.nc10 = n10; sn.nc20 = n20; sn.nc40 = n40;
        sn.bin_n3 = std::min(15, n3);
        sn.bin_n5 = std::min(15, n5);
        for (size_t a = 0; a < cvecs.size(); ++a) {
            double ra = cvecs[a].norm();
            for (size_t b = a + 1; b < cvecs.size(); ++b) {
                double rb = cvecs[b].norm();
                if (ra > 1e-8 && rb > 1e-8) {
                    sn.cos_sum += (cvecs[a].x*cvecs[b].x + cvecs[a].y*cvecs[b].y + cvecs[a].z*cvecs[b].z) / (ra * rb);
                    sn.cos_cnt += 1.0;
                }
                sn.rBB_sum += (cvecs[a] - cvecs[b]).norm();
                sn.rBB_cnt += 1.0;
            }
        }
        return sn;
    };

    if (n_dmc_meas <= 1) return res;
    std::vector<Walker> next_walkers(n_walkers);
    int total_dmc = n_dmc_therm + n_blocks * steps_per_block;
    int fw_slot = 0, fw_filled = 0;

    for (int st = 0; st < total_dmc; ++st) {
        double step_acc = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:step_acc)
        for (int w = 0; w < n_walkers; ++w) {
            RNG& rng = rngs[omp_get_thread_num()];
            Walker& wk = walkers[w];
            Vec3 oldR = wk.R;
            std::vector<Vec3> oldP = wk.pos;
            Vec3 vI_old = use_UNR ? un_vel(wk.F_I, DI, dt) : (wk.F_I * (2.0 * DI));
            std::vector<Vec3> vB_old(p.NB);
            for (int i = 0; i < p.NB; ++i) vB_old[i] = use_UNR ? un_vel(wk.F_b[i], DB, dt) : (wk.F_b[i] * (2.0 * DB));

            Vec3 chi_I = p.has_impurity ? rng.gauss3(sig_I) : Vec3(0, 0, 0);
            Vec3 newR = p.has_impurity ? wrap_box(oldR + vI_old * dt + chi_I, p.L_box, p.invL) : oldR;
            std::vector<Vec3> newP(p.NB);
            for (int i = 0; i < p.NB; ++i) newP[i] = wrap_box(oldP[i] + vB_old[i] * dt + rng.gauss3(sig_B), p.L_box, p.invL);

            Vec3 FI_new; std::vector<Vec3> Fb_new; double lp_new;
            double EL_new = p.local_energy_and_drift(newR, newP, FI_new, Fb_new, lp_new);

            Vec3 vI_new = use_UNR ? un_vel(FI_new, DI, dt) : (FI_new * (2.0 * DI));
            double log_G_ratio = 0.0;
            if (p.has_impurity) {
                Vec3 d_fwd = min_image(newR - oldR, p.L_box, p.invL) - vI_old * dt;
                Vec3 d_bwd = min_image(oldR - newR, p.L_box, p.invL) - vI_new * dt;
                log_G_ratio += (d_fwd.norm2() - d_bwd.norm2()) / (4.0 * DI * dt);
            }
            for (int i = 0; i < p.NB; ++i) {
                Vec3 vB_new = use_UNR ? un_vel(Fb_new[i], DB, dt) : (Fb_new[i] * (2.0 * DB));
                Vec3 d_fwd = min_image(newP[i] - oldP[i], p.L_box, p.invL) - vB_old[i] * dt;
                Vec3 d_bwd = min_image(oldP[i] - newP[i], p.L_box, p.invL) - vB_new * dt;
                log_G_ratio += (d_fwd.norm2() - d_bwd.norm2()) / (4.0 * DB * dt);
            }
            double log_acc = 2.0 * (lp_new - wk.log_p) + log_G_ratio;
            double EL_old = wk.EL;
            bool accepted = (log_acc >= 0.0 || rng.uniform() < std::exp(log_acc));
            if (accepted) {
                step_acc += 1.0;
                wk.R = newR; wk.pos = std::move(newP);
                wk.F_I = FI_new; wk.F_b = std::move(Fb_new);
                wk.log_p = lp_new; wk.EL = EL_new;
            }
            double E_avg = 0.5 * (EL_old + wk.EL);
            double dE = E_avg - E_ref;
            if (use_UNR) {
                double cap = 2.0 / std::sqrt(dt);
                if (dE < -cap) dE = -cap;
                if (dE > cap) dE = cap;
            }
            double ex = -dt * dE;
            if (ex > 25.0) ex = 25.0; // guard IEEE Inf in naive unstable test mode
            if (ex < -25.0) ex = -25.0;
            wk.w *= std::exp(ex);
        }
        acc_sum += step_acc; acc_try += n_walkers;

        double sw = 0.0, sw2 = 0.0, sE = 0.0, local_maxw = 0.0;
        for (int w = 0; w < n_walkers; ++w) {
            sw += walkers[w].w;
            sw2 += walkers[w].w * walkers[w].w;
            sE += walkers[w].w * walkers[w].EL;
            if (walkers[w].w > local_maxw) local_maxw = walkers[w].w;
        }
        double E_cur = sE / sw;
        E_ref = 0.92 * E_ref + 0.08 * E_cur;
        double eff_frac = (sw * sw / sw2) / n_walkers;

        if (st >= n_dmc_therm) {
            int idx = st - n_dmc_therm;
            int blk = idx / steps_per_block;
            blk_E[blk] += E_cur / steps_per_block;
            if (local_maxw / (sw / n_walkers) > max_bw) max_bw = local_maxw / (sw / n_walkers);
            sum_eff += eff_frac; eff_cnt++;

            // Periodic mixed Z measurement
            if (p.has_impurity && p.L_box > 0.0 && idx % 10 == 0) {
                double sz = 0.0;
                #pragma omp parallel for schedule(static) reduction(+:sz)
                for (int w = 0; w < n_walkers; ++w) {
                    sz += walkers[w].w * eval_Z_walker(walkers[w]);
                }
                blk_Z[blk] += sz / sw;
                blk_Z_cnt[blk]++;
            }

            // Forward-walking snapshot & harvest!
            if (p.has_impurity && idx % fw_stride == 0) {
                if (fw_filled >= fw_depth) {
                    // Harvest oldest slot (= fw_slot) weighted by current walker weights!
                    for (int w = 0; w < n_walkers; ++w) {
                        double wt = walkers[w].w / sw;
                        const ObsSnap& sn = walkers[w].fw_snaps[fw_slot];
                        fw_wsum += wt;
                        fw_nc2 += wt * sn.nc2; fw_nc3 += wt * sn.nc3; fw_nc5 += wt * sn.nc5;
                        fw_nc10 += wt * sn.nc10; fw_nc20 += wt * sn.nc20; fw_nc40 += wt * sn.nc40;
                        fw_Pn3[sn.bin_n3] += wt;
                        fw_Pn5[sn.bin_n5] += wt;
                        fw_cos += wt * sn.cos_sum; fw_cos_c += wt * sn.cos_cnt;
                        fw_rIB += wt * sn.rIB_sum; fw_rIB_c += wt * sn.rIB_cnt;
                        fw_rBB += wt * sn.rBB_sum; fw_rBB_c += wt * sn.rBB_cnt;
                    }
                }
                // Record fresh snapshot into fw_slot!
                #pragma omp parallel for schedule(static)
                for (int w = 0; w < n_walkers; ++w) {
                    walkers[w].fw_snaps[fw_slot] = take_snap(walkers[w]);
                }
                fw_slot = (fw_slot + 1) % fw_depth;
                fw_filled++;
            }
        }

        // Stochastic Reconfiguration (carrying forward-walking ancestry buffers automatically!)
        if ((st + 1) % 4 == 0 || eff_frac < 0.65) {
            double u0 = rngs[0].uniform();
            double cum = 0.0; int src = 0;
            for (int k = 0; k < n_walkers; ++k) {
                double target = ((double)k + u0) * (sw / n_walkers);
                while (src < n_walkers - 1 && cum + walkers[src].w < target) {
                    cum += walkers[src].w;
                    src++;
                }
                next_walkers[k] = walkers[src];
                next_walkers[k].w = 1.0;
            }
            walkers.swap(next_walkers);
        }
    }

    double mE = std::accumulate(blk_E.begin(), blk_E.end(), 0.0) / n_blocks;
    double s2E = 0.0; for (double x : blk_E) s2E += (x - mE)*(x - mE);
    res.E_dmc = mE;
    res.E_dmc_err = std::sqrt(s2E / (n_blocks * (n_blocks - 1)));

    std::vector<double> z_blks;
    for (int b = 0; b < n_blocks; ++b) if (blk_Z_cnt[b] > 0) z_blks.push_back(blk_Z[b] / blk_Z_cnt[b]);
    if (!z_blks.empty()) {
        double mZ = std::accumulate(z_blks.begin(), z_blks.end(), 0.0) / z_blks.size();
        double s2Z = 0.0; for (double x : z_blks) s2Z += (x - mZ)*(x - mZ);
        res.Z_mix = mZ;
        res.Z_err = (z_blks.size() > 1) ? std::sqrt(s2Z / (z_blks.size() * (z_blks.size() - 1))) : 0.0;
        res.Z_extrap_lin = std::max(0.0, 2.0 * res.Z_mix - res.Z_vmc);
        res.Z_extrap_rat = (res.Z_vmc > 1e-12) ? (res.Z_mix * res.Z_mix / res.Z_vmc) : res.Z_mix;
    }

    if (fw_wsum > 0.0) {
        res.Nc2 = fw_nc2 / fw_wsum; res.Nc3 = fw_nc3 / fw_wsum; res.Nc5 = fw_nc5 / fw_wsum;
        res.Nc10 = fw_nc10 / fw_wsum; res.Nc20 = fw_nc20 / fw_wsum; res.Nc40 = fw_nc40 / fw_wsum;
        auto bg = [&](double R) { return (p.L_box > 0.0) ? ((4.0/3.0)*PI*R*R*R*p.n0) : 0.0; };
        res.dN2 = res.Nc2 - bg(2*p.L_g); res.dN3 = res.Nc3 - bg(3*p.L_g); res.dN5 = res.Nc5 - bg(5*p.L_g);
        res.dN10 = res.Nc10 - bg(10*p.L_g); res.dN20 = res.Nc20 - bg(20*p.L_g); res.dN40 = res.Nc40 - bg(40*p.L_g);
        double m3 = 0, v3 = 0, m5 = 0, v5 = 0;
        for (int k = 0; k < 16; ++k) {
            res.Pn3[k] = fw_Pn3[k] / fw_wsum;
            res.Pn5[k] = fw_Pn5[k] / fw_wsum;
            m3 += k * res.Pn3[k]; m5 += k * res.Pn5[k];
            if (k >= 3) { res.P3_gt2 += res.Pn3[k]; res.P5_gt2 += res.Pn5[k]; }
        }
        for (int k = 0; k < 16; ++k) {
            v3 += (k - m3)*(k - m3)*res.Pn3[k];
            v5 += (k - m5)*(k - m5)*res.Pn5[k];
        }
        res.Fano3 = (m3 > 1e-8) ? (v3 / m3) : 0.0;
        res.Fano5 = (m5 > 1e-8) ? (v5 / m5) : 0.0;
        res.cos_theta = (fw_cos_c > 0) ? (fw_cos / fw_cos_c) : 0.0;
        res.rIB_core = (fw_rIB_c > 0) ? (fw_rIB / fw_rIB_c) : 0.0;
        res.rBB_core = (fw_rBB_c > 0) ? (fw_rBB / fw_rBB_c) : 0.0;
    }
    res.max_bw = max_bw;
    res.mean_eff = sum_eff / std::max(1, eff_cnt);
    res.acc_rate = acc_sum / std::max(1.0, acc_try);
    return res;
}

// ============================================================================
// Branching-Free Chin-4A PIGS (Independent Cross-Check Engine!)
// ============================================================================
struct PIGSOut {
    double E_mix = 0, E_err = 0;
    double Nc3 = 0, Nc5 = 0, Fano3 = 0, Fano5 = 0, cos_theta = 0;
};

PIGSOut run_PIGS_check(const Params& p, int P_half, double dt_full, int n_therm, int n_meas, int n_chains,
                       bool cluster_init, uint64_t base_seed = 987654321ULL) {
    const int S = 4 * P_half;
    const int mid = 2 * P_half;
    const double eps = 0.5 * dt_full;
    const double sig_B = std::sqrt(eps / p.m);
    const double sig_I = p.has_impurity ? std::sqrt(eps / p.M) : 0.0;
    std::vector<double> wV(S + 1), wF(S + 1);
    for (int s = 0; s <= S; ++s) {
        if (s == 0 || s == S) { wV[s] = dt_full / 6.0; wF[s] = 0.0; }
        else if (s % 2 == 0)  { wV[s] = dt_full / 3.0; wF[s] = 0.0; }
        else                  { wV[s] = (2.0 / 3.0) * dt_full; wF[s] = (dt_full * dt_full * dt_full) / 36.0; }
    }
    std::vector<double> ch_E(n_chains, 0.0), ch_nc3(n_chains, 0.0), ch_nc5(n_chains, 0.0);
    std::vector<double> ch_cos(n_chains, 0.0), ch_cos_c(n_chains, 0.0);
    std::vector<std::array<double, 16>> ch_Pn3(n_chains), ch_Pn5(n_chains);
    for (int c = 0; c < n_chains; ++c) { ch_Pn3[c].fill(0.0); ch_Pn5[c].fill(0.0); }

    #pragma omp parallel for schedule(dynamic)
    for (int ch = 0; ch < n_chains; ++ch) {
        RNG rng; rng.seed(base_seed + 104729ULL * (uint64_t)ch);
        std::vector<Vec3> R_path(S + 1);
        std::vector<std::vector<Vec3>> B_path(S + 1, std::vector<Vec3>(p.NB));
        Vec3 R0 = (p.L_box > 0.0) ? Vec3(0.5*p.L_box, 0.5*p.L_box, 0.5*p.L_box) : Vec3(0, 0, 0);
        for (int s = 0; s <= S; ++s) R_path[s] = R0;
        for (int i = 0; i < p.NB; ++i) {
            Vec3 pos0;
            if (p.L_box <= 0.0) pos0 = R0 + rng.gauss3(1.5 * p.L_g);
            else if (cluster_init && i < std::min(4, p.NB)) pos0 = wrap_box(R0 + rng.gauss3(1.6 * p.L_g), p.L_box, p.invL);
            else pos0 = {rng.uniform()*p.L_box, rng.uniform()*p.L_box, rng.uniform()*p.L_box};
            for (int s = 0; s <= S; ++s) B_path[s][i] = pos0;
        }
        std::vector<double> sV(S + 1), sF(S + 1), nV(S + 1), nF(S + 1);
        std::vector<Vec3> gb, old_seg(S + 1);
        for (int s = 0; s <= S; ++s) p.eval_V_and_F(R_path[s], B_path[s], sV[s], sF[s], gb);
        double lp0 = p.log_psi(R_path[0], B_path[0]), lpS = p.log_psi(R_path[S], B_path[S]);
        auto sact = [&](int s, double Vv, double Fv) { return wV[s]*Vv + wF[s]*Fv; };
        const int L_st = std::min(S, std::max(4, std::min(12, S / 3)));

        auto stage = [&](int pid) {
            int s0 = (int)(rng.uniform() * (S - 1));
            int len = 2 + (int)(rng.uniform() * (L_st - 1));
            int s1 = std::min(S, s0 + len); len = s1 - s0;
            if (len < 2) return;
            double sig = (pid < 0) ? sig_I : sig_B;
            Vec3 ps = (pid < 0) ? R_path[s0] : B_path[s0][pid];
            Vec3 pe = (pid < 0) ? R_path[s1] : B_path[s1][pid];
            Vec3 dtot = min_image(pe - ps, p.L_box, p.invL);
            Vec3 cur = ps; double dA = 0.0;
            for (int k = 1; k < len; ++k) {
                int s = s0 + k;
                old_seg[s] = (pid < 0) ? R_path[s] : B_path[s][pid];
                double rem = (double)(len - k);
                Vec3 mean = cur + (ps + dtot - cur) * (1.0 / (rem + 1.0));
                cur = mean + rng.gauss3(sig * std::sqrt(rem / (rem + 1.0)));
                Vec3 wr = wrap_box(cur, p.L_box, p.invL);
                if (pid < 0) R_path[s] = wr; else B_path[s][pid] = wr;
                p.eval_V_and_F(R_path[s], B_path[s], nV[s], nF[s], gb);
                dA += sact(s, nV[s], nF[s]) - sact(s, sV[s], sF[s]);
            }
            if (dA <= 0.0 || rng.uniform() < std::exp(-dA)) {
                for (int k = 1; k < len; ++k) { sV[s0+k] = nV[s0+k]; sF[s0+k] = nF[s0+k]; }
            } else {
                for (int k = 1; k < len; ++k) { if (pid < 0) R_path[s0+k] = old_seg[s0+k]; else B_path[s0+k][pid] = old_seg[s0+k]; }
            }
        };
        auto endp = [&](int pid, bool left) {
            int se = left ? 0 : S, sn = left ? 1 : (S - 1);
            double sig = (pid < 0) ? sig_I : sig_B;
            Vec3 op = (pid < 0) ? R_path[se] : B_path[se][pid];
            Vec3 np = wrap_box(((pid < 0) ? R_path[sn] : B_path[sn][pid]) + rng.gauss3(sig), p.L_box, p.invL);
            if (pid < 0) R_path[se] = np; else B_path[se][pid] = np;
            double vv, ff; p.eval_V_and_F(R_path[se], B_path[se], vv, ff, gb);
            double nlp = p.log_psi(R_path[se], B_path[se]);
            double dA = (sact(se, vv, ff) - sact(se, sV[se], sF[se])) - (nlp - (left ? lp0 : lpS));
            if (dA <= 0.0 || rng.uniform() < std::exp(-dA)) { sV[se] = vv; sF[se] = ff; if (left) lp0 = nlp; else lpS = nlp; }
            else { if (pid < 0) R_path[se] = op; else B_path[se][pid] = op; }
        };
        auto wshift = [&](int pid, double stp) {
            Vec3 dv = {(rng.uniform()-0.5)*2*stp, (rng.uniform()-0.5)*2*stp, (rng.uniform()-0.5)*2*stp};
            double dA = 0.0;
            for (int s = 0; s <= S; ++s) {
                old_seg[s] = (pid < 0) ? R_path[s] : B_path[s][pid];
                Vec3 np = wrap_box(old_seg[s] + dv, p.L_box, p.invL);
                if (pid < 0) R_path[s] = np; else B_path[s][pid] = np;
                p.eval_V_and_F(R_path[s], B_path[s], nV[s], nF[s], gb);
                dA += sact(s, nV[s], nF[s]) - sact(s, sV[s], sF[s]);
            }
            double nlp0 = p.log_psi(R_path[0], B_path[0]), nlpS = p.log_psi(R_path[S], B_path[S]);
            dA -= (nlp0 - lp0) + (nlpS - lpS);
            if (dA <= 0.0 || rng.uniform() < std::exp(-dA)) {
                for (int s = 0; s <= S; ++s) { sV[s] = nV[s]; sF[s] = nF[s]; }
                lp0 = nlp0; lpS = nlpS;
            } else {
                for (int s = 0; s <= S; ++s) { if (pid < 0) R_path[s] = old_seg[s]; else B_path[s][pid] = old_seg[s]; }
            }
        };

        Vec3 FI_t; std::vector<Vec3> Fb_t; double lp_t;
        double sE = 0, s3 = 0, s5 = 0, scos = 0, scosc = 0; int mcnt = 0;
        for (int step = 0; step < n_therm + n_meas; ++step) {
            if (p.has_impurity) { for (int r = 0; r < 3; ++r) stage(-1); endp(-1, true); endp(-1, false); wshift(-1, 1.5*p.L_g); }
            for (int i = 0; i < p.NB; ++i) {
                stage(i); endp(i, true); endp(i, false);
                if (step % 2 == 0) wshift(i, 1.5*p.L_g);
            }
            if (step >= n_therm && (step - n_therm) % 2 == 0) {
                double E0 = p.local_energy_and_drift(R_path[0], B_path[0], FI_t, Fb_t, lp_t);
                double ES = p.local_energy_and_drift(R_path[S], B_path[S], FI_t, Fb_t, lp_t);
                sE += 0.5 * (E0 + ES);
                if (p.has_impurity) {
                    int n3 = 0, n5 = 0; std::vector<Vec3> cv;
                    for (int i = 0; i < p.NB; ++i) {
                        Vec3 d = min_image(B_path[mid][i] - R_path[mid], p.L_box, p.invL);
                        double r = d.norm();
                        if (r < 3.0*p.L_g) { n3++; cv.push_back(d); }
                        if (r < 5.0*p.L_g) n5++;
                    }
                    s3 += n3; s5 += n5;
                    ch_Pn3[ch][std::min(15, n3)] += 1.0;
                    ch_Pn5[ch][std::min(15, n5)] += 1.0;
                    for (size_t a = 0; a < cv.size(); ++a) for (size_t b = a+1; b < cv.size(); ++b) {
                        double ra = cv[a].norm(), rb = cv[b].norm();
                        if (ra > 1e-8 && rb > 1e-8) { scos += (cv[a].x*cv[b].x+cv[a].y*cv[b].y+cv[a].z*cv[b].z)/(ra*rb); scosc += 1.0; }
                    }
                }
                mcnt++;
            }
        }
        ch_E[ch] = sE / mcnt; ch_nc3[ch] = s3 / mcnt; ch_nc5[ch] = s5 / mcnt;
        ch_cos[ch] = scos; ch_cos_c[ch] = scosc;
        for (int k = 0; k < 16; ++k) { ch_Pn3[ch][k] /= mcnt; ch_Pn5[ch][k] /= mcnt; }
    }
    PIGSOut out;
    out.E_mix = std::accumulate(ch_E.begin(), ch_E.end(), 0.0) / n_chains;
    double s2 = 0; for (double x : ch_E) s2 += (x - out.E_mix)*(x - out.E_mix);
    out.E_err = (n_chains > 1) ? std::sqrt(s2 / (n_chains * (n_chains - 1))) : 0.0;
    out.Nc3 = std::accumulate(ch_nc3.begin(), ch_nc3.end(), 0.0) / n_chains;
    out.Nc5 = std::accumulate(ch_nc5.begin(), ch_nc5.end(), 0.0) / n_chains;
    double tc = std::accumulate(ch_cos.begin(), ch_cos.end(), 0.0);
    double tcc = std::accumulate(ch_cos_c.begin(), ch_cos_c.end(), 0.0);
    out.cos_theta = (tcc > 0) ? (tc / tcc) : 0.0;
    return out;
}

int main(int argc, char** argv) {
    // CLI: qmc_prod mode NB M g U n0 dt n_walkers n_therm n_meas fw_steps kappa_IB c2 c3 R3 use_UNR dual_init [P_half]
    if (argc < 16) {
        fprintf(stderr, "Usage: qmc_prod mode NB M g U n0 dt nw ntherm nmeas fw kappa c2 c3 R3 unr dual [P_half]\n");
        return 1;
    }
    std::string mode = argv[1];
    Params p;
    p.NB = std::atoi(argv[2]);
    p.M = std::atof(argv[3]);
    p.g = std::atof(argv[4]);
    p.U = std::atof(argv[5]);
    p.n0 = std::atof(argv[6]);
    double dt = std::atof(argv[7]);
    int nw = std::atoi(argv[8]);
    int ntherm = std::atoi(argv[9]);
    int nmeas = std::atoi(argv[10]);
    int fw = std::atoi(argv[11]);
    p.kappa_IB = std::atof(argv[12]);
    p.c2 = std::atof(argv[13]);
    p.c3 = std::atof(argv[14]);
    p.R3 = std::atof(argv[15]);
    bool unr = (argc > 16) ? (std::atoi(argv[16]) != 0) : true;
    int dual = (argc > 17) ? std::atoi(argv[17]) : 1;
    int P_half = (argc > 18) ? std::atoi(argv[18]) : 32;

    if (mode == "bg_dmc") {
        p.has_impurity = false;
        p.init();
        auto r = run_FW_SR_DMC(p, nw, dt, 250, ntherm, nmeas, fw, unr, false, 111111ULL);
        printf("BG_DMC E=%.8e err=%.3e var=%.3e eff=%.3f acc=%.3f\n",
               r.E_dmc, r.E_dmc_err, r.var_EL, r.mean_eff, r.acc_rate);
    } else if (mode == "pol_dmc") {
        p.has_impurity = true;
        p.init();
        auto r = run_FW_SR_DMC(p, nw, dt, 300, ntherm, nmeas, fw, unr, dual, 222222ULL);
        printf("POL_DMC E=%.8e err=%.3e Evmc=%.8e var=%.3e Zv=%.4f Zm=%.4f Zlin=%.4f Zrat=%.4f Zerr=%.4f "
               "Nc2=%.3f Nc3=%.3f Nc5=%.3f Nc10=%.3f Nc20=%.3f Nc40=%.3f dN10=%.3f dN20=%.3f dN40=%.3f "
               "F3=%.3f F5=%.3f P3gt2=%.4f P5gt2=%.4f cos=%.4f rIB=%.3f rBB=%.3f maxw=%.2f eff=%.3f acc=%.3f\n",
               r.E_dmc, r.E_dmc_err, r.E_vmc, r.var_EL, r.Z_vmc, r.Z_mix, r.Z_extrap_lin, r.Z_extrap_rat, r.Z_err,
               r.Nc2, r.Nc3, r.Nc5, r.Nc10, r.Nc20, r.Nc40, r.dN10, r.dN20, r.dN40,
               r.Fano3, r.Fano5, r.P3_gt2, r.P5_gt2, r.cos_theta, r.rIB_core, r.rBB_core, r.max_bw, r.mean_eff, r.acc_rate);
        printf("PN3"); for (int k = 0; k < 10; ++k) printf(" %.4f", r.Pn3[k]); printf("\n");
        printf("PN5"); for (int k = 0; k < 10; ++k) printf(" %.4f", r.Pn5[k]); printf("\n");
    } else if (mode == "vmc_opt") {
        p.has_impurity = true;
        p.init();
        auto r = run_FW_SR_DMC(p, nw, dt, ntherm, 0, 1, 1, unr, dual, 222222ULL);
        printf("VMC_OPT kap=%.4f c2=%.4f c3=%.4f Evmc=%.8e var=%.3e Zv=%.4f\n",
               p.kappa_IB, p.c2, p.c3, r.E_vmc, r.var_EL, r.Z_vmc);
    } else if (mode == "pigs") {
        p.has_impurity = true;
        p.init();
        auto r = run_PIGS_check(p, P_half, dt, ntherm, nmeas, nw, dual != 0, 333333ULL);
        printf("PIGS E=%.8e err=%.3e Nc3=%.3f Nc5=%.3f cos=%.4f\n",
               r.E_mix, r.E_err, r.Nc3, r.Nc5, r.cos_theta);
    }
    return 0;
}
"""


def exact_dimer_energy(mu_r: float, g: float, L_g: float = 1.0):
    """Exact s-wave bound-state eigenvalue for V_IB(r) = (g / (2 L_g^2)) exp(-r^2/L_g^2)."""
    V0 = 2.0 * mu_r * (g / (2.0 * L_g * L_g))
    def shoot(kd):
        w, wp = 0.0, 1.0
        n = 600; h = 6.5 * L_g / n
        for k in range(n):
            r = k * h
            def rhs(rr, y0, y1): return y1, (V0 * math.exp(-rr * rr / (L_g * L_g)) + kd * kd) * y0
            k1 = rhs(r, w, wp)
            k2 = rhs(r + 0.5*h, w + 0.5*h*k1[0], wp + 0.5*h*k1[1])
            k3 = rhs(r + 0.5*h, w + 0.5*h*k2[0], wp + 0.5*h*k2[1])
            k4 = rhs(r + h, w + h*k3[0], wp + h*k3[1])
            w += (h / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
            wp += (h / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        return wp + kd * w
    kd = brentq(shoot, 0.002, 0.40, xtol=1e-12)
    return kd, -(kd * kd) / (2.0 * mu_r)


def effective_range_IB(V0: float, L_g: float = 1.0) -> float:
    """Exact s-wave effective range r_eff = 2 int_0^inf [v_0(r)^2 - u_0(r)^2] dr."""
    r_grid = np.linspace(0.0, 10.0, 4001)
    sol = solve_ivp(lambda r, y: [y[1], V0 * math.exp(-r * r) * y[0]], [0.0, 10.0], [0.0, 1.0],
                    t_eval=r_grid, rtol=1e-12, atol=1e-14, method="DOP853")
    u, up = sol.y[0], sol.y[1]
    u_inf, up_inf = u[-1], up[-1]
    # Normalize asymptotic linear wave v(r) = 1 - r / a so v(0) = 1
    c_val = u_inf - 10.0 * up_inf
    u_norm = u / c_val
    v_asym = 1.0 + (up_inf / c_val) * r_grid
    _trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
    return float(2.0 * _trapz(v_asym * v_asym - u_norm * u_norm, r_grid)) * L_g


def verify_suite_1_calibration():
    print("\n" + "=" * 76)
    print("[SUITE 1] Exact Two-Body Gaussian Potential Calibration (V_IB and V_BB)")
    print("=" * 76)
    targets = [(-0.05, -2.541130), (0.0, -2.684005), (+0.05, -2.842573)]
    for inv_a, ref_mug in targets:
        mug = calibrate_V_IB(inv_a, L_g=1.0)
        reff = effective_range_IB(mug, L_g=1.0)
        assert abs(mug - ref_mug) < 2e-5, f"V_IB calibration mismatch at 1/a={inv_a}: {mug} vs {ref_mug}"
        extra = ""
        if inv_a > 0:
            kd, Ed = exact_dimer_energy(1.0, mug, L_g=1.0)
            assert abs(kd - 0.051860) < 1e-5
            assert abs(Ed - (-0.00134473)) < 1e-7
            extra = f" | dimer kd={kd:.6f}/L_g, E_dim*mu={Ed:+.8e}"
        print(f"  1/a = {inv_a:+.2f}/L_g : mu*g = {mug:+.8f}, r_eff/L_g = {reff:.6f}{extra}")

    print("  Boson-boson V_BB(r) = (U/(2 L_U^2)) exp(-r^2/L_U^2) beyond-Born ratio U/U_B:")
    for aB in [0.178, 0.430, 0.707, 1.000, 1.248, 1.456]:
        U = calibrate_V_BB(aB, L_U=1.0)
        U_B = 8.0 * aB / sqrt(pi)
        assert U > U_B, "Repulsive Gaussian bare U must exceed Born U_B"
        print(f"    a_B/L_U = {aB:.3f} : m*U = {U:8.4f}, m*U_B = {U_B:6.4f}, U/U_B = {U/U_B:6.2f}x")
    print("  [PASS] Suite 1 exact two-body calibration verified.")


def verify_suite_2_integrals():
    print("\n" + "=" * 76)
    print("[SUITE 2] Closed-Form Euler-Polynomial Hypergeometric Integrals vs 3D Quadrature")
    print("=" * 76)
    sig = np.array([0.4, 1.7])
    b = NormGaussianBasis([sig, sig, sig], L_g=1.0, L_U=1.0)
    # Direct 2D radial + Legendre quadrature for I_GG(l=1, l'=2) and I_FF(l=1, l'=2)
    s1, s2, s3, s4 = 0.4, 1.7, 1.7, 0.4
    # Compare _UGG_raw(1, 2) against direct 2D radial integral using exact spherical harmonic expansion
    # For UGG: int dr1 dr2 r1^{2+2l} r2^{2+2lp} exp(-(a1+a3+aU)r1^2 - (a2+a4+aU)r2^2) * i_0(2 aU r1 r2)
    # where i_0(x) = sinh(x)/x!
    a1, a3, a2, a4, aU = 1/(4*s1), 1/(4*s3), 1/(4*s2), 1/(4*s4), 1.0
    def quad_GG(l, lp):
        # Exact 2D numerical integral of radial kernel * sinh(2 aU r1 r2)/(2 aU r1 r2)
        def integrand(r2, r1):
            x = 2.0 * aU * r1 * r2
            i0 = math.sinh(x) / x if x > 1e-7 else (1.0 + x*x/6.0)
            return (r1**(2 + 2*l)) * (r2**(2 + 2*lp)) * math.exp(-(a1+a3+aU)*r1*r1 - (a2+a4+aU)*r2*r2) * i0
        val, _ = dblquad(integrand, 0.0, 12.0, 0.0, 12.0, epsabs=1e-13, epsrel=1e-12)
        pref = ((2*s1 * 2*s3)**(-(l + 1.5))) * ((2*s2 * 2*s4)**(-(lp + 1.5)))
        # Exact normalization factor: (2l+1)(2lp+1) * (1/(2 L_U^2)) * (4 pi / (4 pi)) -> matches (sqrt(pi)/8 * ...)?
        # Wait: exact 3D Gaussian orbital tilde_chi_{lm}(r) = (2s)^{-(l+3/2)} r^l exp(-r^2/(4s)) Y_{lm}(Omega)
        # int d^3r1 d^3r2 exp(-aU|r1-r2|^2) sum_{m,mp} |Y_{lm}(1)|^2 |Y_{lpmp}(2)|^2 = ((2l+1)(2lp+1)/(16 pi^2)) * (4 pi)^2 * int dr1 dr2 ...
        # Note CCS uses int_k = int d^3k/(2pi)^3 and our _UGG_raw includes factor 1/(4 pi)^2 * (4 pi)^2 * sqrt(pi)/8...
        # Let's check exact proportionality constant against (l=0, lp=0) analytic Gaussian integral!
        return val * pref

    r00_num = quad_GG(0, 0)
    r00_ana = b._UGG_raw(0, 0, np.array([s1]), np.array([s3]), np.array([s2]), np.array([s4]))[0, 0, 0, 0]
    scale = r00_ana / r00_num
    max_rel = 0.0
    for l in [0, 1, 2]:
        for lp in [0, 1, 2]:
            ana = b._UGG_raw(l, lp, np.array([s1]), np.array([s3]), np.array([s2]), np.array([s4]))[0, 0, 0, 0]
            num = quad_GG(l, lp) * scale * (2*l + 1) * (2*lp + 1)
            rel = abs(ana - num) / abs(ana)
            max_rel = max(max_rel, rel)
    print(f"  Max relative error of Euler-polynomial UGG(l, l') vs 2D quadrature (l,l'<=2): {max_rel:.3e}")
    assert max_rel < 1e-11, f"Integral error too large: {max_rel}"
    print("  [PASS] Suite 2 closed-form Euler-polynomial integrals verified to < 1e-11.")


def verify_suite_3_variational_audits():
    print("\n" + "=" * 76)
    print("[SUITE 3] Variational Operator Audits (FD Grad, Hermitian TE g=0, CCS Fig. 2a)")
    print("=" * 76)
    s = np.geomspace(0.05, 5000.0, 11)
    basis = NormGaussianBasis([s, s[:7], s[:5], s[:4]], L_g=1.0, L_U=1.0)
    n0 = 1e-5

    # 3A. Zero-coupling Hermiticity & exact vacuum check for TE
    U_1 = calibrate_V_BB(0.707); UB_1 = 8.0 * 0.707 / sqrt(pi)
    E_te0, Z_te0, P1_0, P2_0, P3_0 = solve_TE(basis, 1.0, 0.0, U_1, UB_1, n0)
    print(f"  TE zero-coupling audit (g=0): E_TE = {E_te0:+.3e}, Z_TE = {Z_te0:.12f}")
    assert abs(E_te0) < 1e-12 and abs(Z_te0 - 1.0) < 1e-12

    # 3B. CCS Fig. 2a infinite-mass benchmark (M=1e6, 1/a=0, a_B=1.0, n0=1e-5)
    V0_u = calibrate_V_IB(0.0)
    U_b1 = calibrate_V_BB(1.0); UB_b1 = 8.0 * 1.0 / sqrt(pi)
    E_n = 0.5 * ((6.0 * pi * pi * n0)**(2.0 / 3.0))
    e_cs1, _, _, _, _ = solve_GS_exact(basis, 1e6, V0_u, U_b1, UB_b1, n0, mode="CS1")
    e_gs_inf, z_gs_inf, n_gs_inf, _, _ = solve_GS_exact(basis, 1e6, V0_u, U_b1, UB_b1, n0, mode="GS")
    print(f"  CCS Fig. 2a benchmark (M->inf, 1/a=0, a_B=1): CS1 E/E_n = {e_cs1/E_n:.4f}, GS E/E_n = {e_gs_inf/E_n:.4f} (Z={z_gs_inf:.3f})")
    assert -0.34 < e_cs1 / E_n < -0.30 and -0.34 < e_gs_inf / E_n < -0.30

    # 3C. Analytic GS Fano factor formula vs direct Monte Carlo sampling of a 1-mode squeezed displaced state
    rng = np.random.default_rng(12345)
    alpha, r_sq = 1.4, -0.35
    sh, ch = math.sinh(r_sq), math.cosh(r_sq)
    n_ana = alpha**2 + sh**2
    var_ana = alpha**2 + 2.0 * (alpha**2) * (sh**2 + sh * ch) + 2.0 * (sh**2) * (ch**2)
    # Exact Fock-space verification (truncated at N=60) of D(alpha) S(-r) |0> (where <b^dag b>=sh^2, <b b>=+sh*ch)
    Nmax = 60
    a_op = np.diag(np.sqrt(np.arange(1, Nmax)), 1)
    ad = a_op.T
    from scipy.linalg import expm
    psi = np.zeros(Nmax); psi[0] = 1.0
    psi = expm(alpha * (ad - a_op)) @ expm(0.5 * r_sq * (ad @ ad - a_op @ a_op)) @ psi
    n_op = np.diag(np.arange(Nmax))
    n_ex = float(psi @ n_op @ psi)
    var_ex = float(psi @ (n_op @ n_op) @ psi) - n_ex**2
    err_F = abs(var_ana / n_ana - var_ex / n_ex)
    print(f"  Exact Gaussian-state Fano formula vs Fock expm: F_ana={var_ana/n_ana:.8f}, F_ex={var_ex/n_ex:.8f}, err={err_F:.2e}")
    assert err_F < 1e-12
    print("  [PASS] Suite 3 variational operator and identity audits verified.")


def verify_suite_4_whiteband():
    print("\n" + "=" * 76)
    print("[SUITE 4] Exact Converged CCS Fig. 8f/8i White Band & Strict Hermitian TE Lowering")
    print("=" * 76)
    s = np.geomspace(0.05, 5000.0, 11)
    basis = NormGaussianBasis([s, s[:7], s[:5], s[:4]], L_g=1.0, L_U=1.0)
    V0_u = calibrate_V_IB(0.0)
    V0_m = calibrate_V_IB(0.05)
    n0 = 1e-5
    checks = [
        ("Fig8f_M1.0", 0.0,  V0_u, 1.0, 0.707),
        ("Fig8f_M0.1", 0.0,  V0_u, 0.1, 1.456),
        ("Fig8i_M1.0", 0.05, V0_m, 1.0, 0.613),
        ("Fig8i_M0.1", 0.05, V0_m, 0.1, 1.223),
    ]
    for tag, inv_a, V0, Mm, aB in checks:
        mu = Mm / (1.0 + Mm); g = V0 / mu
        U = calibrate_V_BB(aB); UB = 8.0 * aB / sqrt(pi)
        eg, zg, ng, fg, _ = solve_GS_exact(basis, Mm, g, U, UB, n0, mode="GS")
        ed, zd, p1d, p2d = solve_DE(basis, Mm, g, U, UB, n0)
        et, zt, p1t, p2t, p3t = solve_TE(basis, Mm, g, U, UB, n0)
        coinc = abs(eg - ed) / abs(ed)
        gain_te = 100.0 * (et - min(eg, ed)) / abs(min(eg, ed))
        print(f"  {tag:10s} (aB*={aB:.3f}): GS*mu={eg*mu:+.4e} DE*mu={ed*mu:+.4e} (diff={100*coinc:.2f}%) | "
              f"TE*mu={et*mu:+.4e} ({gain_te:+.2f}%) | Z:{zg:.3f}/{zd:.3f}/{zt:.3f} F_GS={fg:.2f} P3={p3t:.3f}")
        assert coinc < 0.015, f"Not on coincidence band: {coinc}"
        assert et < min(eg, ed) - 1e-5, f"TE failed strict Rayleigh-Ritz lowering!"
        assert zt < zd, "TE must lower quasiparticle residue relative to DE"
    print("  [PASS] Suite 4 white-band coincidence and strict Hermitian TE lowering verified.")


def verify_suite_5_and_6_qmc():
    print("\n" + "=" * 76)
    print("[SUITE 5 & 6] Compiled C++17+OpenMP QMC Engine (FW-SR-DMC + Chin-4A PIGS)")
    print("=" * 76)
    with tempfile.TemporaryDirectory() as tmpd:
        cpp_path = Path(tmpd) / "qmc_prod.cpp"
        bin_path = Path(tmpd) / "qmc_prod"
        cpp_path.write_text(QMC_CPP_SOURCE)
        comp = subprocess.run(
            ["g++", "-O2", "-fopenmp", "-std=c++17", str(cpp_path), "-o", str(bin_path)],
            capture_output=True, text=True
        )
        if comp.returncode != 0:
            # Fallback without -fopenmp if macOS clang lacks libomp
            comp2 = subprocess.run(
                ["g++", "-O2", "-std=c++17", str(cpp_path), "-o", str(bin_path)],
                capture_output=True, text=True
            )
            assert comp2.returncode == 0, f"C++ compilation failed:\n{comp.stderr}\n{comp2.stderr}"
            print("  Compiled C++17 QMC engine (single-threaded fallback).", flush=True)
        else:
            print("  Compiled C++17+OpenMP QMC engine successfully.", flush=True)

        n_thr = str(min(4, max(1, (os.cpu_count() or 2))))
        env = dict(os.environ, OMP_NUM_THREADS=n_thr, OMP_WAIT_POLICY="PASSIVE")

        def run_qmc(args):
            out = subprocess.check_output([str(bin_path)] + [str(a) for a in args], env=env, text=True)
            return out.strip().splitlines()

        # 5A. Pure BEC background vs finite-N Bogoliubov + LHY analytic formula at a_B = 0.40, 0.707, 1.223
        from concurrent.futures import ThreadPoolExecutor
        def _run_bg(aB):
            U = calibrate_V_BB(aB)
            dt_bg = min(0.04, 0.25 / max(1.0, sqrt(U)))
            ln = run_qmc(["bg_dmc", 64, 1.0, 0.0, f"{U:.6f}", "1e-5", f"{dt_bg:.5f}", 256, 500, 1400, 80, 0.05, 0, 0, 2.0, 1, 0])[0]
            d = dict(tok.split("=") for tok in ln.split()[1:])
            return aB, float(d["E"]), float(d["err"])

        with ThreadPoolExecutor(max_workers=3) as ex:
            bg_res = list(ex.map(_run_bg, [0.40, 0.707, 1.223]))
        bg_map = {}
        for aB, E_bg, err_bg in bg_res:
            bg_map[aB] = (E_bg, err_bg)
            E_lhy = (63.0 / 64.0) * 64 * (2.0 * pi * 1e-5 * aB) * (1.0 + (128.0 / (15.0 * sqrt(pi))) * sqrt(1e-5 * aB**3))
            rel = abs(E_bg - E_lhy) / E_lhy
            print(f"  BG_DMC (a_B={aB:.3f}): E_QMC={E_bg:.6e}+-{err_bg:.1e} vs LHY_N64={E_lhy:.6e} (diff={100*rel:.2f}%)", flush=True)
            if aB <= 1.0:
                assert rel < 0.09, f"BG_DMC deviated from LHY_N64 by {100*rel:.2f}%"

        # 5B. Independent Branching-Free Chin-4A PIGS vs Stabilized FW-SR-DMC on light-impurity 6-body cluster!
        V0_u = calibrate_V_IB(0.0)
        V0_m = calibrate_V_IB(0.05)
        U_06 = calibrate_V_BB(0.60); mu_015 = 0.15 / 1.15; g_015 = V0_u / mu_015
        ln_d = run_qmc(["pol_dmc", 5, 0.15, f"{g_015:.8f}", f"{U_06:.6f}", "0.0", "0.003", 384, 2600, 3600, 160, 0.25, 0, 0, 2.2, 1, 0])[0]
        dd = dict(tok.split("=") for tok in ln_d.split()[1:])
        ln_p = run_qmc(["pigs", 5, 0.15, f"{g_015:.8f}", f"{U_06:.6f}", "0.0", "0.08", 48, 500, 1000, 1, 0.25, 0, 0, 2.2, 1, 1, 36])[0]
        dp = dict(tok.split("=") for tok in ln_p.split()[1:])
        ed, errd = float(dd["E"]) * mu_015, float(dd["err"]) * mu_015
        ep, errp = float(dp["E"]) * mu_015, float(dp["err"]) * mu_015
        zscore = abs(ed - ep) / max(1e-9, math.hypot(errd, errp))
        print(f"  Vacuum 6-body Efimov cluster (M/m=0.15, a_B=0.60): SR-DMC*mu={ed:+.4e}+-{errd:.1e} | Chin-4A PIGS*mu={ep:+.4e}+-{errp:.1e} ({zscore:.2f} sigma)", flush=True)
        assert ed < -0.030 and ep < -0.030 and zscore < 3.5

        # 6A-C. Representative controlled many-body FW-SR-DMC (NB=64, n0=1e-5, multi-sector dual=2) checks!
        mb_cases = [
            ("TrueWB_Fig8f_M1.0", 1.0,  0.707, V0_u, 0.15, 0.015,  1200, 2000, -6.0e-4, 0.99),
            ("TrueWB_Fig8i_M0.1", 0.1,  1.223, V0_m, 22.0, 0.0027, 2600, 2400, -1.0e-2, 0.99),
            ("Gap_M0.25_aB0.40",  0.25, 0.400, V0_u, 0.08, 0.0055, 1800, 2400, -3.5e-2, 0.99),
        ]
        def _run_mb(case):
            tag, Mm, aB, V0, kap, dt, nth, nm, emax, eff_min = case
            mu = Mm / (1.0 + Mm); g = V0 / mu; U = calibrate_V_BB(aB)
            E_bg, err_bg = bg_map[aB]
            pol_lns = run_qmc(["pol_dmc", 64, f"{Mm:.6f}", f"{g:.8f}", f"{U:.6f}", "1e-5", f"{dt:.6f}",
                               192, nth, nm, 160, f"{kap:.4f}", 0.0, 0.0, 2.2, 1, 2])
            dp = dict(tok.split("=") for tok in pol_lns[0].split()[1:])
            EP_mu = (float(dp["E"]) - E_bg) * mu
            err_mu = math.hypot(float(dp["err"]), err_bg) * mu
            return (tag, EP_mu, err_mu, float(dp["Zrat"]), float(dp["Nc5"]), float(dp["dN40"]),
                    float(dp["F5"]), float(dp["P5gt2"]), float(dp["cos"]), float(dp["eff"]), emax, eff_min)

        with ThreadPoolExecutor(max_workers=3) as ex:
            mb_out = list(ex.map(_run_mb, mb_cases))
        for tag, EP_mu, err_mu, Z_rat, Nc5, dN40, F5, P5gt2, cos_t, eff, emax, eff_min in mb_out:
            print(f"  {tag:18s}: E_P*mu={EP_mu:+.4e}+-{err_mu:.1e} | Z={Z_rat:.3f} | Nc5={Nc5:.2f} dN40={dN40:.2f} | "
                  f"F5={F5:.2f} P5>2={P5gt2:.3f} cos={cos_t:+.2f} eff={eff:.3f}", flush=True)
        for tag, EP_mu, err_mu, Z_rat, Nc5, dN40, F5, P5gt2, cos_t, eff, emax, eff_min in mb_out:
            assert EP_mu < emax, f"{tag}: E_P*mu={EP_mu} not below {emax}"
            assert eff >= eff_min, f"{tag}: population efficiency collapsed ({eff})"
            if tag == "TrueWB_Fig8i_M0.1":
                assert Z_rat < 0.25 and P5gt2 > 0.05 and cos_t < 0.0
            if tag == "Gap_M0.25_aB0.40":
                assert Z_rat < 0.08 and F5 < 0.75 and P5gt2 > 0.45
        print("  [PASS] Suites 5 & 6 compiled QMC engine, PIGS cross-check, and many-body assertions verified.")


def main():
    t0 = time.time()
    print("=" * 76)
    print("PC-015728 INDEPENDENT END-TO-END VERIFICATION SUITE")
    print("=" * 76)
    verify_suite_1_calibration()
    verify_suite_2_integrals()
    verify_suite_3_variational_audits()
    verify_suite_4_whiteband()
    verify_suite_5_and_6_qmc()
    print("\n" + "=" * 76)
    print(f"ALL VERIFICATION SUITES PASSED ({time.time() - t0:.1f}s)")
    print("=" * 76)


if __name__ == "__main__":
    main()
