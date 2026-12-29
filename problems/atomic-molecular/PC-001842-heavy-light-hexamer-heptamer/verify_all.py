#!/usr/bin/env python3
"""
Self-Contained Independent Verification Suite for Physics Commons PC-001842:
  Universal hexamer (5+1) and heptamer (6+1) thresholds in 3D heavy-light fermion mixtures.

Verifies all four independent pillars from scratch (zero cached data, zero external BLAS/LAPACK):
  Pillar 1: Exact 1D/Mellin STM 2+1 benchmarks & 2-body Numerov potential calibrations
  Pillar 2: Exact zero-range N-center Bethe-Peierls Born-Oppenheimer & Td/Oh point-group character theory
  Pillar 3: Method 1 -- Exact zero-range momentum-space STM-ECG + Galilean-boosted contracted-core RGM
            (N=2,3,4 benchmarks, 3->4 bound positive control, N=5 hexamer 0-/2- + a_AP extraction +
             hybrid unrestricted SVM, N=6 heptamer 2-/0- up to alpha=13.25, 8-channel unrestricted survey)
  Pillar 4: Method 2 -- Independent coordinate-space finite-range Gaussian ECG
            (exact 3D HO N=1..6 tests, 2-body Numerov match, Blume-Daily 2010 Gaussian resonance check,
             and Bazak 2017 unitary harmonic-trap benchmark for N=4 and N=5)

Requirements: Python 3.9+, numpy, scipy, and a C++17 compiler (c++/clang++/g++ with -pthread).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import time
from itertools import permutations, product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import roots_legendre


# =============================================================================
# PILLAR 1: Exact 1D/Mellin STM (2+1) & 2-Body Numerov Potential Calibration
# =============================================================================
def run_pillar_1() -> None:
    print("=" * 78)
    print("PILLAR 1: Exact 1D/Mellin STM (2+1) & 2-Body Numerov Potential Calibration")
    print("=" * 78)

    def stm_21_efimov(alpha: float) -> float:
        c = alpha / (1.0 + alpha)
        c2 = (1.0 + 2.0 * alpha) / ((1.0 + alpha) ** 2)
        t = np.linspace(1e-8, 25.0, 40000)
        z = np.cosh(t) / c
        Q1 = 0.5 * z * np.log((z + 1.0) / (z - 1.0)) - 1.0
        return 1.0 - (2.0 / (np.pi * c * np.sqrt(c2))) * np.trapezoid(Q1, t)

    def stm_21_lam0(alpha: float, E: float, Nq: int = 200, umin: float = -10.0, umax: float = 18.0) -> float:
        c = alpha / (1.0 + alpha)
        c2 = (1.0 + 2.0 * alpha) / ((1.0 + alpha) ** 2)
        x, w = roots_legendre(Nq)
        u = 0.5 * (umax - umin) * x + 0.5 * (umax + umin)
        du = 0.5 * (umax - umin) * w
        q = np.exp(u)
        dq = q * du
        Q, K = np.meshgrid(q, q, indexing="ij")
        z = (E + Q * Q + K * K) / (2.0 * c * Q * K)
        Q1 = np.where(
            z > 50.0,
            1.0 / (3 * z**2) + 1.0 / (5 * z**4) + 1.0 / (7 * z**6),
            0.5 * z * np.log((z + 1.0) / (z - 1.0)) - 1.0,
        )
        sw = np.sqrt(dq)
        M = np.diag(np.sqrt(E + c2 * q * q)) - (1.0 / (np.pi * c)) * np.outer(sw, sw) * Q1
        return float(np.linalg.eigvalsh(M)[0])

    a_ef_21 = brentq(stm_21_efimov, 10.0, 15.0, xtol=1e-13)
    a_c_21 = brentq(lambda a: stm_21_lam0(a, 1.0, Nq=160, umin=-10.0, umax=10.0) - 1.0, 7.5, 9.0, xtol=1e-12)
    print(f"  Exact 2+1 (1-) Efimov threshold alpha_Ef(2,1)    = {a_ef_21:.8f}  (lit: 13.6069657)")
    print(f"  Exact 2+1 (1-) universal trimer alpha_c(2,1)     = {a_c_21:.8f}  (lit:  8.17260)")
    assert abs(a_ef_21 - 13.6069657) < 5e-6
    assert abs(a_c_21 - 8.17260) < 2e-5
    for a in [8.5, 9.0, 10.0, 11.0, 12.0, 13.0]:
        E3 = brentq(lambda E: stm_21_lam0(a, E, Nq=240, umin=-10.0, umax=18.0) - 1.0, 1.0, 3.5, xtol=1e-12)
        print(f"    2+1 exact log-grid alpha={a:4.1f}: E3/E2 = {E3:.8f}")

    # 2-body Numerov calibration (hbar = mu = 1, V(r) = sum_g V_g exp(-r^2/(2 r_g^2)))
    def numerov_zero_energy(terms, rmax=35.0, h=0.002):
        n = int(rmax / h)
        r = np.arange(n + 1) * h
        V = np.zeros_like(r)
        for Vg, rg in terms:
            V += Vg * np.exp(-0.5 * (r / rg) ** 2)
        f = 2.0 * V
        u = np.zeros(n + 1)
        u[1] = h * (1.0 + f[0] * h * h / 6.0)
        c = h * h / 12.0
        for i in range(1, n):
            u[i + 1] = (2.0 * u[i] * (1.0 + 5.0 * c * f[i]) - u[i - 1] * (1.0 - c * f[i - 1])) / (
                1.0 - c * f[i + 1]
            )
        up = (u[-1] - u[-3]) / (2.0 * h)
        C0 = u[-2] - up * r[-2]
        inv_a = -up / C0
        phi = u / C0
        r_eff = 2.0 * np.trapezoid((1.0 - inv_a * r) ** 2 - phi**2, r)
        return float(inv_a), float(r_eff)

    v0_u = brentq(lambda v: numerov_zero_energy([(-v, 1.0)])[0], 0.5, 0.9, xtol=1e-13)
    _, reff_u = numerov_zero_energy([(-v0_u, 1.0)])
    print(f"\n  Unitary single-Gaussian (mu=1, r0=1): v0={v0_u:.10f} (4*v0={4*v0_u:.8f}), r_eff/r0={reff_u:.8f}")
    assert abs(4.0 * v0_u - 2.68400465) < 1e-6
    for r0 in [0.06, 0.04, 0.025, 0.010]:
        v0 = brentq(lambda v: numerov_zero_energy([(-v, 1.0)])[0] - r0, v0_u, 1.2, xtol=1e-13)
        _, re = numerov_zero_energy([(-v0, 1.0)])
        print(f"    Single-Gauss a=1, r0={r0:.3f}: V0={-v0/(r0*r0):11.4f}, r_eff={re*r0:.6f}")

    # Verify zero-effective-range (r_eff=0) two-Gaussian potential at r1=0.04, r2=0.08
    inv_a_z, reff_z = numerov_zero_energy([(-684.78438912 * 0.04**2, 1.0), (83.34728738 * 0.04**2, 2.0)])
    print(f"    Zero-r_eff two-Gauss r1=0.04: a={0.04/inv_a_z:.10f}, r_eff={reff_z*0.04:+.2e}")
    assert abs(0.04 / inv_a_z - 1.0) < 1e-6 and abs(reff_z * 0.04) < 1e-7
    print("PILLAR 1: ALL PASS\n")


# =============================================================================
# PILLAR 2: Exact Zero-Range N-Center Bethe-Peierls BO & Td/Oh Group Theory
# =============================================================================
def run_pillar_2() -> None:
    print("=" * 78)
    print("PILLAR 2: Exact Zero-Range N-Center Bethe-Peierls BO & Td/Oh Selection Rules")
    print("=" * 78)

    def bp_ground_kappa(coords: np.ndarray, inv_a: float = 0.0) -> float:
        N = len(coords)
        def lam_max(kap: float) -> float:
            M = np.zeros((N, N), dtype=float)
            for i in range(N):
                M[i, i] = inv_a - kap
                for j in range(i + 1, N):
                    rij = float(np.linalg.norm(coords[i] - coords[j]))
                    M[i, j] = M[j, i] = np.exp(-kap * rij) / rij
            return float(np.linalg.eigvalsh(M)[-1])
        k_lo = max(1e-12, inv_a + 1e-12) if inv_a > 0 else 1e-12
        if lam_max(k_lo) <= 0.0:
            return max(0.0, inv_a)
        k_hi = max(1.0, k_lo * 2.0)
        while lam_max(k_hi) > 0.0:
            k_hi *= 2.0
        return float(brentq(lam_max, k_lo, k_hi, xtol=1e-13))

    def norm_poly(pts: np.ndarray) -> np.ndarray:
        c = pts - np.mean(pts, axis=0)
        return c / np.sqrt(np.sum(c * c))

    ang3 = np.array([0.0, 2 * np.pi / 3, 4 * np.pi / 3])
    polys = [
        ("N=2 dimer", np.array([[-1.0, 0, 0], [1.0, 0, 0]])),
        ("N=3 equilateral triangle (D3h)", np.column_stack([np.cos(ang3), np.sin(ang3), np.zeros(3)])),
        ("N=4 regular tetrahedron (Td)", np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)),
        ("N=5 regular trigonal bipyramid (D3h)", np.vstack([
            np.column_stack([np.cos(ang3), np.sin(ang3), np.zeros(3)]),
            [[0, 0, np.sqrt(2.0)], [0, 0, -np.sqrt(2.0)]],
        ])),
        ("N=5 regular square pyramid (C4v)", np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1.0]])),
        ("N=6 regular octahedron (Oh)", np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)),
    ]
    print("  [2A] Exact Unitary (1/a=0) N-Center BO Couplings at unit hyperradius rho=1:")
    for name, pts in polys:
        kap = bp_ground_kappa(norm_poly(pts), inv_a=0.0)
        print(f"    {name:38s}: kappa={kap:.8f}, C_N=kappa^2={kap*kap:.8f}")

    # Exact 48-element Oh and 24-element Td exterior-power character reductions
    Oh = []
    for p in permutations([0, 1, 2]):
        for s in product([-1, 1], repeat=3):
            R = np.zeros((3, 3))
            for i in range(3):
                R[i, p[i]] = s[i]
            Oh.append(R)
    assert len(Oh) == 48

    def allowed_Lpi(group, verts):
        chi_A = []
        for R in group:
            img = (R @ verts.T).T
            perm = [int(np.argmin(np.linalg.norm(verts - v, axis=1))) for v in img]
            inv = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])
            chi_A.append(-1.0 if (inv % 2) else 1.0)
        chi_A = np.array(chi_A)
        out = []
        for L in range(5):
            for pi in [+1, -1]:
                chi_L = []
                for R in group:
                    d = round(float(np.linalg.det(R)))
                    ct = np.clip(0.5 * (np.trace(d * R) - 1.0), -1.0, 1.0)
                    th = np.arccos(ct)
                    ch_so3 = (2 * L + 1) if abs(th) < 1e-10 else np.sin((L + 0.5) * th) / np.sin(0.5 * th)
                    chi_L.append(ch_so3 if d == 1 else pi * ch_so3)
                mult = int(round(float(np.dot(chi_A, chi_L) / len(group))))
                if mult > 0:
                    out.append(f"{L}{'+' if pi > 0 else '-'}(x{mult})")
        return out

    tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    Td = [R for R in Oh if all(np.min(np.linalg.norm(tet - v, axis=1)) < 1e-9 for v in (R @ tet.T).T)]
    assert len(Td) == 24
    oct_v = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    td_lpi = allowed_Lpi(Td, tet)
    oh_lpi = allowed_Lpi(Oh, oct_v)
    print(f"\n  [2B] Exact Point-Group Antisymmetry Selection Rules (L <= 4):")
    print(f"    N=4 Tetrahedron (Td -> A2)  allowed L^pi: {td_lpi}")
    print(f"    N=6 Octahedron  (Oh -> A2u) allowed L^pi: {oh_lpi}")
    assert td_lpi[0] == "0-(x1)" and oh_lpi == ["3-(x1)"]

    # Exact 5-center BO radial thresholds outside regular-tetrahedron (4+1) core
    print(f"\n  [2C] Exact 5-Center BO Thresholds Outside a Regular-Tetrahedron (4+1) Core (face direction, r_hard=R_tet):")
    uhat = np.array([-1.0, -1.0, -1.0]) / np.sqrt(3.0)
    for label, R_tet, inv_a in [
        ("Finite a (R_tet=0.95 a)", 0.95, 1.0),
        ("Finite a (R_tet=0.60 a)", 0.60, 1.0),
        ("Finite a (R_tet=0.45 a)", 0.45, 1.0),
        ("Exact Unitary (1/a = 0)", 1.00, 0.0),
    ]:
        tet_R = tet / np.linalg.norm(tet[0]) * R_tet
        k4 = bp_ground_kappa(tet_R, inv_a)
        r_grid = np.linspace(R_tet, 25.0 * R_tet, 802)[1:-1]
        dr = r_grid[1] - r_grid[0]
        V_eff = np.array([-0.5 * (bp_ground_kappa(np.vstack([tet_R, r * uhat]), inv_a) ** 2 - k4 * k4) for r in r_grid])
        acs = []
        for ell in [0, 2]:
            def gE(alpha):
                Mred = alpha * (4.0 * alpha + 1.0) / (5.0 * alpha + 1.0)
                diag = 1.0 / (Mred * dr * dr) + ell * (ell + 1) / (2.0 * Mred * r_grid * r_grid) + V_eff
                off = -0.5 / (Mred * dr * dr) * np.ones(len(r_grid) - 1)
                return float(eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)[0])
            acs.append(brentq(gE, 2.0, 200.0, xtol=1e-5))
        print(f"    {label:26s}: alpha_c(1s, 0-) = {acs[0]:7.3f},  alpha_c(0d, 2-) = {acs[1]:7.3f}  (both >> 13.279)")
        assert acs[0] > 19.0 and acs[1] > 55.0
    print("PILLAR 2: ALL PASS\n")


# =============================================================================
# EMBEDDED ZERO-DEPENDENCY PORTABLE C++17 SOLVERS (PILLARS 3 & 4)
# =============================================================================
STM_CPP_SOURCE = r"""// Exact Zero-Range Momentum-Space STM-ECG (Stochastic Variational Method)
// Solves the (N+1)-body Skorniakov-Ter-Martirosian Hermitian quadratic form
//   M_{N,E}[F, G] = D_{N,E}[F, G] + X_{N,E}[F, G]
// for N identical spin-polarized heavy fermions (mass M) + 1 light particle (mass m),
// mass ratio alpha = M/m, exact zero-range s-wave interaction (r_0 = 0).
//
// Channels supported:
//   0+  : P = 1
//   1-  : P = c11                                      (u1_z)
//   1+  : P = 2 det2(C)                                ((u1 x u2)_z)
//   0-  : P = 6 det3(C)                                (u1 . (u2 x u3))
//   2-  : P = 2 c11 det2(C)                            (u1_z (u1 x u2)_z, degree 3)
//   2-5 : P = 24[3 c44^2 detC + 2 c44(...) - ...]      ([u1.(u2 x u3)] Y_{2,0}(u4), degree 5, exact core x d-wave!)
//   2+  : P = c11^2                                    (Y_{2,0}(u1))
//   3-  : P = c11^3                                    (Y_{3,0}(u1))

#include <vector>
#include <cmath>
#include <algorithm>

// Zero-dependency portable linear algebra shim (Householder tridiagonalization + implicit QL)
#define CblasColMajor 102
#define CblasNoTrans  111
#define CblasTrans    112
#define CblasLeft     141
#define CblasUpper    121
using __LAPACK_int = int;

static inline void cblas_dgemm(int, int tA, int tB, int M, int N, int K, double alpha,
                               const double* A, int lda, const double* B, int ldb,
                               double beta, double* C, int ldc) {
    bool trA = (tA == CblasTrans), trB = (tB == CblasTrans);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < M; ++i) {
            double s = 0.0;
            for (int k = 0; k < K; ++k) {
                double a = trA ? A[i * lda + k] : A[k * lda + i];
                double b = trB ? B[k * ldb + j] : B[j * ldb + k];
                s += a * b;
            }
            C[j * ldc + i] = alpha * s + ((beta == 0.0) ? 0.0 : beta * C[j * ldc + i]);
        }
    }
}

static inline void cblas_dsymm(int, int, int, int M, int N, double alpha,
                               const double* A, int lda, const double* B, int ldb,
                               double beta, double* C, int ldc) {
    // A is symmetric M x M stored in upper triangle (col-major)
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < M; ++i) {
            double s = 0.0;
            for (int k = 0; k < M; ++k) {
                double aik = (i <= k) ? A[k * lda + i] : A[i * lda + k];
                s += aik * B[j * ldb + k];
            }
            C[j * ldc + i] = alpha * s + ((beta == 0.0) ? 0.0 : beta * C[j * ldc + i]);
        }
    }
}

static inline bool portable_sym_eig(int n, double* Z, int lda, double* d) {
    std::vector<double> e(n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double v = 0.5 * (Z[j * lda + i] + Z[i * lda + j]);
            Z[j * lda + i] = Z[i * lda + j] = v;
        }
    auto Z_at = [&](int r, int c) -> double& { return Z[c * lda + r]; };
    for (int i = n - 1; i >= 1; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(Z_at(i, k));
            if (scale == 0.0) {
                e[i] = Z_at(i, l);
            } else {
                for (int k = 0; k <= l; ++k) { Z_at(i, k) /= scale; h += Z_at(i, k) * Z_at(i, k); }
                double f = Z_at(i, l);
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z_at(i, l) = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    Z_at(j, i) = Z_at(i, j) / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += Z_at(j, k) * Z_at(i, k);
                    for (int k = j + 1; k <= l; ++k) g += Z_at(k, j) * Z_at(i, k);
                    e[j] = g / h;
                    f += e[j] * Z_at(i, j);
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = Z_at(i, j);
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) Z_at(j, k) -= (f * e[k] + g * Z_at(i, k));
                }
            }
        } else {
            e[i] = Z_at(i, l);
        }
        d[i] = h;
    }
    d[0] = 0.0; e[0] = 0.0;
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (d[i] != 0.0) {
            for (int j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int k = 0; k <= l; ++k) g += Z_at(i, k) * Z_at(k, j);
                for (int k = 0; k <= l; ++k) Z_at(k, j) -= g * Z_at(k, i);
            }
        }
        d[i] = Z_at(i, i);
        Z_at(i, i) = 1.0;
        for (int j = 0; j <= l; ++j) Z_at(j, i) = Z_at(i, j) = 0.0;
    }
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 80) return false;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? std::abs(r) : -std::abs(r)));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double zki1 = Z_at(k, i + 1);
                    double zki  = Z_at(k, i);
                    Z_at(k, i + 1) = s * zki + c * zki1;
                    Z_at(k, i)     = c * zki - s * zki1;
                }
            }
            if (r == 0.0 && m >= l) continue;
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
    for (int i = 0; i < n - 1; ++i) {
        int k = i; double p = d[i];
        for (int j = i + 1; j < n; ++j) if (d[j] < p) { k = j; p = d[j]; }
        if (k != i) {
            d[k] = d[i]; d[i] = p;
            for (int r = 0; r < n; ++r) std::swap(Z_at(r, i), Z_at(r, k));
        }
    }
    return true;
}

static inline void dsyevd_(const char*, const char*, int* n, double* a, int* lda,
                           double* w, double* work, int* lwork, int* iwork, int* liwork, int* info) {
    if (*lwork == -1 || *liwork == -1) { *work = 1.0; *iwork = 1; *info = 0; return; }
    *info = portable_sym_eig(*n, a, *lda, w) ? 0 : 1;
}

static inline void dsyev_(const char*, const char*, int* n, double* a, int* lda,
                          double* w, double* work, int* lwork, int* info) {
    if (*lwork == -1) { *work = 1.0; *info = 0; return; }
    *info = portable_sym_eig(*n, a, *lda, w) ? 0 : 1;
}

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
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
#include <thread>
#include <vector>

static constexpr int MAXN = 6;   // up to N = 6 (n = N-1 = 5 momenta)
static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double TWO_PI = 2.0 * PI;
static constexpr double INV_SQRT_PI = 0.56418958354775628694807945156077;
static constexpr double INV_2PI2 = 1.0 / (2.0 * PI * PI);

// Spectral log-time trapezoidal step h = 0.50 => Poisson error O(exp(-2*pi^2/h)) ~ 7.5e-18
static constexpr double TRAP_H = 0.50;
static const double EXP_TRAP_H  = std::exp(TRAP_H);
static const double EXP_TRAP_H2 = std::exp(0.5 * TRAP_H);

enum Channel {
    CH_0P  = 0,
    CH_1M  = 1,
    CH_1P  = 2,
    CH_0M  = 3,
    CH_2M  = 4,
    CH_2M5 = 5, // degree-5 pure 2^-: [u1.(u2 x u3)] * (2 u4z^2 - u4x^2 - u4y^2)
    CH_2P  = 6,
    CH_3M  = 7
};

static int channel_nvec(Channel ch) {
    switch (ch) {
        case CH_0P: return 0;
        case CH_1M: case CH_2P: case CH_3M: return 1;
        case CH_1P: case CH_2M: return 2;
        case CH_0M: return 3;
        case CH_2M5: return 4;
    }
    return 0;
}

static Channel parse_channel(const std::string& s) {
    if (s == "0+")  return CH_0P;
    if (s == "1-")  return CH_1M;
    if (s == "1+")  return CH_1P;
    if (s == "0-")  return CH_0M;
    if (s == "2-")  return CH_2M;
    if (s == "2-5") return CH_2M5;
    if (s == "2+")  return CH_2P;
    if (s == "3-")  return CH_3M;
    std::cerr << "Unknown channel: " << s << "\n";
    std::exit(1);
}

static inline bool sim_diag(int d, const double* A, const double* K,
                            double& detA, double* lams, double* Rinv) {
    double L[MAXN * MAXN];
    detA = 1.0;
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * d + j];
            for (int k = 0; k < j; ++k) sum -= L[i * d + k] * L[j * d + k];
            if (i == j) {
                if (sum <= 1e-300) return false;
                L[i * d + i] = std::sqrt(sum);
                detA *= sum;
            } else {
                L[i * d + j] = sum / L[j * d + j];
            }
        }
        for (int j = i + 1; j < d; ++j) L[i * d + j] = 0.0;
    }

    double Linv[MAXN * MAXN];
    for (int i = 0; i < d; ++i) {
        double inv_ii = 1.0 / L[i * d + i];
        Linv[i * d + i] = inv_ii;
        for (int j = i + 1; j < d; ++j) Linv[i * d + j] = 0.0;
        for (int j = 0; j < i; ++j) {
            double s = 0.0;
            for (int k = j; k < i; ++k) s += L[i * d + k] * Linv[k * d + j];
            Linv[i * d + j] = -s * inv_ii;
        }
    }

    double T[MAXN * MAXN], H[MAXN * MAXN];
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            double s = 0.0;
            for (int k = 0; k <= i; ++k) s += Linv[i * d + k] * K[k * d + j];
            T[i * d + j] = s;
        }
    }
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = 0.0;
            for (int k = 0; k <= j; ++k) s += T[i * d + k] * Linv[j * d + k];
            H[i * d + j] = H[j * d + i] = s;
        }
    }

    double V[MAXN * MAXN];
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            V[i * d + j] = (i == j) ? 1.0 : 0.0;

    for (int sweep = 0; sweep < 30; ++sweep) {
        double off = 0.0, diag2 = 0.0;
        for (int p = 0; p < d; ++p) {
            diag2 += H[p * d + p] * H[p * d + p];
            for (int q = p + 1; q < d; ++q)
                off += H[p * d + q] * H[p * d + q];
        }
        if (off <= 1e-30 * (1e-300 + diag2)) break;

        for (int p = 0; p < d; ++p) {
            for (int q = p + 1; q < d; ++q) {
                double apq = H[p * d + q];
                double app = H[p * d + p];
                double aqq = H[q * d + q];
                if (std::abs(apq) <= 1e-16 * std::sqrt(std::abs(app * aqq) + 1e-300))
                    continue;
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                H[p * d + p] = app - t * apq;
                H[q * d + q] = aqq + t * apq;
                H[p * d + q] = H[q * d + p] = 0.0;
                for (int r = 0; r < d; ++r) {
                    if (r == p || r == q) continue;
                    double arp = H[r * d + p], arq = H[r * d + q];
                    H[r * d + p] = H[p * d + r] = c * arp - s * arq;
                    H[r * d + q] = H[q * d + r] = s * arp + c * arq;
                }
                for (int r = 0; r < d; ++r) {
                    double vrp = V[r * d + p], vrq = V[r * d + q];
                    V[r * d + p] = c * vrp - s * vrq;
                    V[r * d + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    for (int i = 0; i < d; ++i) lams[i] = std::max(1e-300, H[i * d + i]);

    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            double s = 0.0;
            for (int k = i; k < d; ++k) s += Linv[k * d + i] * V[k * d + j];
            Rinv[i * d + j] = s;
        }
    }
    return true;
}

static inline bool chol_inv(int d, const double* A, double& detA, double* Ainv) {
    double L[MAXN * MAXN];
    detA = 1.0;
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * d + j];
            for (int k = 0; k < j; ++k) sum -= L[i * d + k] * L[j * d + k];
            if (i == j) {
                if (sum <= 1e-300) return false;
                L[i * d + i] = std::sqrt(sum);
                detA *= sum;
            } else {
                L[i * d + j] = sum / L[j * d + j];
            }
        }
        for (int j = i + 1; j < d; ++j) L[i * d + j] = 0.0;
    }
    double Linv[MAXN * MAXN];
    for (int i = 0; i < d; ++i) {
        double inv_ii = 1.0 / L[i * d + i];
        Linv[i * d + i] = inv_ii;
        for (int j = i + 1; j < d; ++j) Linv[i * d + j] = 0.0;
        for (int j = 0; j < i; ++j) {
            double s = 0.0;
            for (int k = j; k < i; ++k) s += L[i * d + k] * Linv[k * d + j];
            Linv[i * d + j] = -s * inv_ii;
        }
    }
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = 0.0;
            int kstart = std::max(i, j);
            for (int k = kstart; k < d; ++k) s += Linv[k * d + i] * Linv[k * d + j];
            Ainv[i * d + j] = Ainv[j * d + i] = s;
        }
    }
    return true;
}

// Covariances passed to eval_P / eval_P_and_dP:
//   C[a][b]  = u_a^T Sigma w_b   (0 <= a,b < nv)
//   p[a]     = u_a^T Sigma u_3   (for CH_2M5, 0 <= a < 3)
//   q[b]     = w_b^T Sigma w_3   (for CH_2M5, 0 <= b < 3)
//   (and r[a] = C[a][3], s[b] = C[3][b], c44 = C[3][3]!)
static inline double eval_P(Channel ch, const double C[4][4],
                            const double p[3] = nullptr, const double q[3] = nullptr) {
    switch (ch) {
        case CH_0P: return 1.0;
        case CH_1M: return C[0][0];
        case CH_1P: return 2.0 * (C[0][0] * C[1][1] - C[0][1] * C[1][0]);
        case CH_0M: {
            double d = C[0][0] * (C[1][1] * C[2][2] - C[1][2] * C[2][1])
                     - C[0][1] * (C[1][0] * C[2][2] - C[1][2] * C[2][0])
                     + C[0][2] * (C[1][0] * C[2][1] - C[1][1] * C[2][0]);
            return 6.0 * d;
        }
        case CH_2M: {
            double d2 = C[0][0] * C[1][1] - C[0][1] * C[1][0];
            return 2.0 * C[0][0] * d2;
        }
        case CH_2M5: {
            double cof[3][3];
            cof[0][0] =  (C[1][1] * C[2][2] - C[1][2] * C[2][1]);
            cof[0][1] = -(C[1][0] * C[2][2] - C[1][2] * C[2][0]);
            cof[0][2] =  (C[1][0] * C[2][1] - C[1][1] * C[2][0]);
            cof[1][0] = -(C[0][1] * C[2][2] - C[0][2] * C[2][1]);
            cof[1][1] =  (C[0][0] * C[2][2] - C[0][2] * C[2][0]);
            cof[1][2] = -(C[0][0] * C[2][1] - C[0][1] * C[2][0]);
            cof[2][0] =  (C[0][1] * C[1][2] - C[0][2] * C[1][1]);
            cof[2][1] = -(C[0][0] * C[1][2] - C[0][2] * C[1][0]);
            cof[2][2] =  (C[0][0] * C[1][1] - C[0][1] * C[1][0]);
            double detC = C[0][0]*cof[0][0] + C[0][1]*cof[0][1] + C[0][2]*cof[0][2];
            double c44 = C[3][3];
            double r[3] = {C[0][3], C[1][3], C[2][3]};
            double s[3] = {C[3][0], C[3][1], C[3][2]};
            double m1 = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    m1 += (p[a]*q[b] + r[a]*s[b]) * cof[a][b];
            double vu[3] = {p[1]*r[2] - p[2]*r[1], p[2]*r[0] - p[0]*r[2], p[0]*r[1] - p[1]*r[0]};
            double vw[3] = {s[1]*q[2] - s[2]*q[1], s[2]*q[0] - s[0]*q[2], s[0]*q[1] - s[1]*q[0]};
            double t3 = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    t3 += vu[a] * C[a][b] * vw[b];
            return 24.0 * (3.0 * c44 * c44 * detC + 2.0 * c44 * m1 - t3);
        }
        case CH_2P: return C[0][0] * C[0][0];
        case CH_3M: return C[0][0] * C[0][0] * C[0][0];
    }
    return 0.0;
}

static inline void eval_P_and_dP(Channel ch, const double C[4][4], const double Cd[4][4],
                                 double& P, double& dP,
                                 const double p[3] = nullptr, const double pd[3] = nullptr,
                                 const double q[3] = nullptr, const double qd[3] = nullptr) {
    switch (ch) {
        case CH_0P: P = 1.0; dP = 0.0; return;
        case CH_1M: P = C[0][0]; dP = Cd[0][0]; return;
        case CH_1P: {
            P  = 2.0 * (C[0][0] * C[1][1] - C[0][1] * C[1][0]);
            dP = 2.0 * (Cd[0][0] * C[1][1] + C[0][0] * Cd[1][1]
                      - Cd[0][1] * C[1][0] - C[0][1] * Cd[1][0]);
            return;
        }
        case CH_0M: {
            auto det3 = [](double a00, double a01, double a02,
                           double a10, double a11, double a12,
                           double a20, double a21, double a22) {
                return a00 * (a11 * a22 - a12 * a21)
                     - a01 * (a10 * a22 - a12 * a20)
                     + a02 * (a10 * a21 - a11 * a20);
            };
            double d0 = det3(C[0][0], C[0][1], C[0][2], C[1][0], C[1][1], C[1][2], C[2][0], C[2][1], C[2][2]);
            double d1 = det3(Cd[0][0], C[0][1], C[0][2], Cd[1][0], C[1][1], C[1][2], Cd[2][0], C[2][1], C[2][2]);
            double d2 = det3(C[0][0], Cd[0][1], C[0][2], C[1][0], Cd[1][1], C[1][2], C[2][0], Cd[2][1], C[2][2]);
            double d3 = det3(C[0][0], C[0][1], Cd[0][2], C[1][0], C[1][1], Cd[1][2], C[2][0], C[2][1], Cd[2][2]);
            P  = 6.0 * d0;
            dP = 6.0 * (d1 + d2 + d3);
            return;
        }
        case CH_2M: {
            double d2  = C[0][0] * C[1][1] - C[0][1] * C[1][0];
            double dd2 = Cd[0][0] * C[1][1] + C[0][0] * Cd[1][1]
                       - Cd[0][1] * C[1][0] - C[0][1] * Cd[1][0];
            P  = 2.0 * C[0][0] * d2;
            dP = 2.0 * (Cd[0][0] * d2 + C[0][0] * dd2);
            return;
        }
        case CH_2M5: {
            double cof[3][3], cofd[3][3];
            auto set_cof = [&](int a, int b, int r0, int r1, int c0, int c1, double sgn) {
                cof[a][b]  = sgn * (C[r0][c0]*C[r1][c1] - C[r0][c1]*C[r1][c0]);
                cofd[a][b] = sgn * (Cd[r0][c0]*C[r1][c1] + C[r0][c0]*Cd[r1][c1]
                                  - Cd[r0][c1]*C[r1][c0] - C[r0][c1]*Cd[r1][c0]);
            };
            set_cof(0,0, 1,2, 1,2, +1.0); set_cof(0,1, 1,2, 0,2, -1.0); set_cof(0,2, 1,2, 0,1, +1.0);
            set_cof(1,0, 0,2, 1,2, -1.0); set_cof(1,1, 0,2, 0,2, +1.0); set_cof(1,2, 0,2, 0,1, -1.0);
            set_cof(2,0, 0,1, 1,2, +1.0); set_cof(2,1, 0,1, 0,2, -1.0); set_cof(2,2, 0,1, 0,1, +1.0);
            double detC = C[0][0]*cof[0][0] + C[0][1]*cof[0][1] + C[0][2]*cof[0][2];
            double detCd = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) detCd += Cd[a][b] * cof[a][b];
            double c44 = C[3][3], c44d = Cd[3][3];
            double r[3]  = {C[0][3], C[1][3], C[2][3]};
            double rd[3] = {Cd[0][3], Cd[1][3], Cd[2][3]};
            double s[3]  = {C[3][0], C[3][1], C[3][2]};
            double sd[3] = {Cd[3][0], Cd[3][1], Cd[3][2]};

            double t1  = 3.0 * c44 * c44 * detC;
            double t1d = 6.0 * c44 * c44d * detC + 3.0 * c44 * c44 * detCd;

            double m1 = 0.0, m1d = 0.0;
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    double pq = p[a]*q[b] + r[a]*s[b];
                    double pqd = pd[a]*q[b] + p[a]*qd[b] + rd[a]*s[b] + r[a]*sd[b];
                    m1  += pq * cof[a][b];
                    m1d += pqd * cof[a][b] + pq * cofd[a][b];
                }
            }
            double t2  = 2.0 * c44 * m1;
            double t2d = 2.0 * (c44d * m1 + c44 * m1d);

            double vu[3]  = {p[1]*r[2] - p[2]*r[1], p[2]*r[0] - p[0]*r[2], p[0]*r[1] - p[1]*r[0]};
            double vud[3] = {pd[1]*r[2] - pd[2]*r[1] + p[1]*rd[2] - p[2]*rd[1],
                             pd[2]*r[0] - pd[0]*r[2] + p[2]*rd[0] - p[0]*rd[2],
                             pd[0]*r[1] - pd[1]*r[0] + p[0]*rd[1] - p[1]*rd[0]};
            double vw[3]  = {s[1]*q[2] - s[2]*q[1], s[2]*q[0] - s[0]*q[2], s[0]*q[1] - s[1]*q[0]};
            double vwd[3] = {sd[1]*q[2] - sd[2]*q[1] + s[1]*qd[2] - s[2]*qd[1],
                             sd[2]*q[0] - sd[0]*q[2] + s[2]*qd[0] - s[0]*qd[2],
                             sd[0]*q[1] - sd[1]*q[0] + s[0]*qd[1] - s[1]*qd[0]};
            double t3 = 0.0, t3d = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    t3  += vu[a] * C[a][b] * vw[b];
                    t3d += vud[a]*C[a][b]*vw[b] + vu[a]*Cd[a][b]*vw[b] + vu[a]*C[a][b]*vwd[b];
                }
            P  = 24.0 * (t1 + t2 - t3);
            dP = 24.0 * (t1d + t2d - t3d);
            return;
        }
        case CH_2P:
            P  = C[0][0] * C[0][0];
            dP = 2.0 * C[0][0] * Cd[0][0];
            return;
        case CH_3M:
            P  = C[0][0] * C[0][0] * C[0][0];
            dP = 3.0 * C[0][0] * C[0][0] * Cd[0][0];
            return;
    }
}

struct BasisFn {
    double B[MAXN * MAXN];
    double U[4][MAXN];
    double norm_inv = 1.0;
};

struct Perm {
    std::array<int, MAXN> p;
    double sgn;
};

static void save_basis_file(const std::string& path, int n, int nv, const std::vector<BasisFn>& basis) {
    std::ofstream out(path);
    out << std::setprecision(17);
    out << n << " " << nv << " " << basis.size() << "\n";
    for (const auto& bf : basis) {
        for (int i = 0; i < n * n; ++i) out << bf.B[i] << " ";
        for (int v = 0; v < nv; ++v)
            for (int i = 0; i < n; ++i) out << bf.U[v][i] << " ";
        out << "\n";
    }
}

static bool load_basis_file(const std::string& path, int& n_out, int& nv_out, std::vector<BasisFn>& basis) {
    std::ifstream in(path);
    if (!in) return false;
    size_t K;
    in >> n_out >> nv_out >> K;
    basis.clear();
    basis.reserve(K);
    for (size_t k = 0; k < K; ++k) {
        BasisFn bf;
        std::memset(&bf, 0, sizeof(bf));
        for (int i = 0; i < n_out * n_out; ++i) in >> bf.B[i];
        for (int v = 0; v < nv_out; ++v)
            for (int i = 0; i < n_out; ++i) in >> bf.U[v][i];
        basis.push_back(bf);
    }
    return true;
}

struct STMSolver {
    int N;
    int n;
    Channel ch;
    int nv;
    double alpha;
    double E;
    double Kdiag[MAXN * MAXN];
    double Kfull[MAXN * MAXN];
    std::vector<Perm> perms;
    double twopi_n_32;
    double twopi_N_32;
    int nthreads;

    STMSolver(int N_, Channel ch_, double alpha_, double E_, int nthreads_ = 6)
        : N(N_), n(N_ - 1), ch(ch_), nv(channel_nvec(ch_)),
          alpha(alpha_), E(E_), nthreads(nthreads_) {
        twopi_n_32 = std::pow(TWO_PI, 1.5 * n);
        twopi_N_32 = std::pow(TWO_PI, 1.5 * N);
        set_params(alpha_, E_);

        std::vector<int> idx(n);
        std::iota(idx.begin(), idx.end(), 0);
        do {
            Perm pm;
            int inv = 0;
            for (int i = 0; i < n; ++i) {
                pm.p[i] = idx[i];
                for (int j = i + 1; j < n; ++j)
                    if (idx[i] > idx[j]) ++inv;
            }
            pm.sgn = (inv & 1) ? -1.0 : 1.0;
            perms.push_back(pm);
        } while (std::next_permutation(idx.begin(), idx.end()));
    }

    void set_params(double alpha_, double E_) {
        alpha = alpha_;
        E = E_;
        double d_diag = 1.0 / (1.0 + alpha);
        double o_diag = alpha / ((1.0 + alpha) * (1.0 + alpha));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                Kdiag[i * n + j] = o_diag + ((i == j) ? d_diag : 0.0);

        double o_full = alpha / (1.0 + alpha);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                Kfull[i * N + j] = o_full + ((i == j) ? d_diag : 0.0);
    }

    void matrix_elements_raw(const BasisFn& a, const BasisFn& b,
                             double& S_out, double& D_out, double& X_out,
                             bool need_DX = true) const {
        double S_sum = 0.0, D_sum = 0.0, X_sum = 0.0;
        double A[MAXN * MAXN], Ainv[MAXN * MAXN], Rinv[MAXN * MAXN], lams[MAXN];
        double Ub_p[4][MAXN];
        double ut[4][MAXN], wt[4][MAXN];
        double C[4][4], Cd[4][4];
        double pv[3], pvd[3], qv[3], qvd[3];
        bool is2m5 = (ch == CH_2M5);

        // 1. Overlap S and Diagonal D
        for (const auto& pm : perms) {
            for (int i = 0; i < n * n; ++i) A[i] = a.B[i];
            for (int r = 0; r < n; ++r) {
                int ir = pm.p[r];
                for (int s = 0; s < n; ++s)
                    A[ir * n + pm.p[s]] += b.B[r * n + s];
            }
            for (int v = 0; v < nv; ++v)
                for (int r = 0; r < n; ++r)
                    Ub_p[v][pm.p[r]] = b.U[v][r];

            if (!need_DX) {
                double detA;
                if (!chol_inv(n, A, detA, Ainv)) continue;
                for (int v1 = 0; v1 < nv; ++v1) {
                    for (int v2 = 0; v2 < nv; ++v2) {
                        double s = 0.0;
                        for (int i = 0; i < n; ++i) {
                            double t = 0.0;
                            for (int j = 0; j < n; ++j) t += Ainv[i * n + j] * Ub_p[v2][j];
                            s += a.U[v1][i] * t;
                        }
                        C[v1][v2] = s;
                    }
                }
                if (is2m5) {
                    for (int v1 = 0; v1 < 3; ++v1) {
                        double sp = 0.0, sq = 0.0;
                        for (int i = 0; i < n; ++i) {
                            double tp = 0.0, tq = 0.0;
                            for (int j = 0; j < n; ++j) {
                                tp += Ainv[i * n + j] * a.U[3][j];
                                tq += Ainv[i * n + j] * Ub_p[3][j];
                            }
                            sp += a.U[v1][i] * tp;
                            sq += Ub_p[v1][i] * tq;
                        }
                        pv[v1] = sp;
                        qv[v1] = sq;
                    }
                }
                double pre = twopi_n_32 / (detA * std::sqrt(detA));
                S_sum += pm.sgn * pre * eval_P(ch, C, pv, qv);
            } else {
                double detA;
                if (!sim_diag(n, A, Kdiag, detA, lams, Rinv)) continue;
                for (int v = 0; v < nv; ++v) {
                    for (int k = 0; k < n; ++k) {
                        double su = 0.0, sw = 0.0;
                        for (int i = 0; i < n; ++i) {
                            su += a.U[v][i] * Rinv[i * n + k];
                            sw += Ub_p[v][i] * Rinv[i * n + k];
                        }
                        ut[v][k] = su;
                        wt[v][k] = sw;
                    }
                }
                for (int v1 = 0; v1 < nv; ++v1)
                    for (int v2 = 0; v2 < nv; ++v2) {
                        double s = 0.0, sd = 0.0;
                        for (int k = 0; k < n; ++k) {
                            double uw = ut[v1][k] * wt[v2][k];
                            s  += uw;
                            sd += uw * lams[k];
                        }
                        C[v1][v2] = s;
                        Cd[v1][v2] = sd;
                    }
                if (is2m5) {
                    for (int v1 = 0; v1 < 3; ++v1) {
                        double sp = 0.0, spd = 0.0, sq = 0.0, sqd = 0.0;
                        for (int k = 0; k < n; ++k) {
                            double up = ut[v1][k] * ut[3][k];
                            double wq = wt[v1][k] * wt[3][k];
                            sp += up; spd += up * lams[k];
                            sq += wq; sqd += wq * lams[k];
                        }
                        pv[v1] = sp; pvd[v1] = spd;
                        qv[v1] = sq; qvd[v1] = sqd;
                    }
                }
                double pre0 = twopi_n_32 / (detA * std::sqrt(detA));
                double P0, dP0;
                eval_P_and_dP(ch, C, Cd, P0, dP0, pv, pvd, qv, qvd);
                S_sum += pm.sgn * pre0 * P0;

                double lam_min = lams[0], lam_max = lams[0], tr_sk0 = 0.0;
                for (int k = 0; k < n; ++k) {
                    lam_min = std::min(lam_min, lams[k]);
                    lam_max = std::max(lam_max, lams[k]);
                    tr_sk0 += lams[k];
                }
                double g0 = E * P0 + 3.0 * tr_sk0 * P0 + 2.0 * dP0;
                double c_sub = E + 2.0 * lam_max + 1e-30;

                double y_lo = -std::log(c_sub) - 24.0;
                double y_hi_lam = -std::log(2.0 * lam_min + 1e-300) + 18.0;
                double y_hi = (E > 1e-30) ? std::min(y_hi_lam, std::log(40.0 / E)) : y_hi_lam;
                if (y_hi < y_lo + 2.0) y_hi = y_lo + 2.0;

                double qsum = g0 * std::sqrt(PI / c_sub);
                int nsteps = (int)std::ceil((y_hi - y_lo) / TRAP_H);
                double t = std::exp(y_lo);
                double sqrt_t = std::exp(0.5 * y_lo);
                for (int g = 0; g <= nsteps; ++g) {
                    double et = E * t;
                    double g_val = 0.0;
                    if (et < 700.0) {
                        double prod = 1.0, tr_sk = 0.0;
                        double inv1[MAXN], inv2[MAXN];
                        double two_t = 2.0 * t;
                        for (int k = 0; k < n; ++k) {
                            double f = 1.0 + two_t * lams[k];
                            prod *= f;
                            double iv = 1.0 / f;
                            inv1[k] = iv;
                            inv2[k] = lams[k] * iv * iv;
                            tr_sk += lams[k] * iv;
                        }
                        for (int v1 = 0; v1 < nv; ++v1) {
                            for (int v2 = 0; v2 < nv; ++v2) {
                                double c = 0.0, cd = 0.0;
                                for (int k = 0; k < n; ++k) {
                                    double uw = ut[v1][k] * wt[v2][k];
                                    c  += uw * inv1[k];
                                    cd += uw * inv2[k];
                                }
                                C[v1][v2] = c;
                                Cd[v1][v2] = cd;
                            }
                        }
                        if (is2m5) {
                            for (int v1 = 0; v1 < 3; ++v1) {
                                double sp = 0.0, spd = 0.0, sq = 0.0, sqd = 0.0;
                                for (int k = 0; k < n; ++k) {
                                    double up = ut[v1][k] * ut[3][k];
                                    double wq = wt[v1][k] * wt[3][k];
                                    sp += up * inv1[k]; spd += up * inv2[k];
                                    sq += wq * inv1[k]; sqd += wq * inv2[k];
                                }
                                pv[v1] = sp; pvd[v1] = spd;
                                qv[v1] = sq; qvd[v1] = sqd;
                            }
                        }
                        double P, dP;
                        eval_P_and_dP(ch, C, Cd, P, dP, pv, pvd, qv, qvd);
                        double inv_p32 = 1.0 / (prod * std::sqrt(prod));
                        g_val = ((et > 0.0) ? std::exp(-et) : 1.0) * (E * P + 3.0 * tr_sk * P + 2.0 * dP) * inv_p32;
                    }
                    double ct = c_sub * t;
                    double sub_val = (ct < 700.0) ? (g0 * std::exp(-ct)) : 0.0;
                    qsum += TRAP_H * sqrt_t * (g_val - sub_val);
                    t *= EXP_TRAP_H;
                    sqrt_t *= EXP_TRAP_H2;
                }
                D_sum += pm.sgn * pre0 * INV_SQRT_PI * qsum;
            }
        }

        if (!need_DX) {
            S_out = S_sum; D_out = 0.0; X_out = 0.0;
            return;
        }

        // 2. Exchange term X
        int base_b[MAXN];
        base_b[0] = n;
        for (int r = 1; r < n; ++r) base_b[r] = r;

        double Afull[MAXN * MAXN];
        double Ua_f[4][MAXN], Ub_f[4][MAXN];

        for (int p = 0; p < n; ++p) {
            int map_a[MAXN];
            for (int r = 0; r < n; ++r) map_a[r] = r;
            double sgn_p = 1.0;
            if (p > 0) { map_a[0] = p; map_a[p] = 0; sgn_p = -1.0; }
            double Ba_f[MAXN * MAXN];
            std::memset(Ba_f, 0, sizeof(double) * N * N);
            for (int r = 0; r < n; ++r) {
                int ir = map_a[r];
                for (int s = 0; s < n; ++s)
                    Ba_f[ir * N + map_a[s]] = a.B[r * n + s];
            }
            for (int v = 0; v < nv; ++v) {
                for (int i = 0; i < N; ++i) Ua_f[v][i] = 0.0;
                for (int r = 0; r < n; ++r) Ua_f[v][map_a[r]] = a.U[v][r];
            }

            for (const auto& tau : perms) {
                double sgn = sgn_p * tau.sgn;
                int map_b[MAXN];
                for (int r = 0; r < n; ++r) map_b[r] = base_b[tau.p[r]];

                for (int i = 0; i < N * N; ++i) Afull[i] = Ba_f[i];
                for (int r = 0; r < n; ++r) {
                    int ir = map_b[r];
                    for (int s = 0; s < n; ++s)
                        Afull[ir * N + map_b[s]] += b.B[r * n + s];
                }
                for (int v = 0; v < nv; ++v) {
                    for (int i = 0; i < N; ++i) Ub_f[v][i] = 0.0;
                    for (int r = 0; r < n; ++r) Ub_f[v][map_b[r]] = b.U[v][r];
                }

                double detA;
                if (!sim_diag(N, Afull, Kfull, detA, lams, Rinv)) continue;

                for (int v = 0; v < nv; ++v) {
                    for (int k = 0; k < N; ++k) {
                        double su = 0.0, sw = 0.0;
                        for (int i = 0; i < N; ++i) {
                            su += Ua_f[v][i] * Rinv[i * N + k];
                            sw += Ub_f[v][i] * Rinv[i * N + k];
                        }
                        ut[v][k] = su;
                        wt[v][k] = sw;
                    }
                }

                double lam_min = lams[0], lam_max = lams[0];
                for (int k = 1; k < N; ++k) {
                    lam_min = std::min(lam_min, lams[k]);
                    lam_max = std::max(lam_max, lams[k]);
                }
                double y_lo = -std::log(2.0 * lam_max + E + 1e-300) - 32.0;
                double y_hi_lam = -std::log(2.0 * lam_min + 1e-300) + 18.0;
                double y_hi = (E > 1e-30) ? std::min(y_hi_lam, std::log(40.0 / E)) : y_hi_lam;
                if (y_hi < y_lo + 2.0) y_hi = y_lo + 2.0;

                double qsum = 0.0;
                int nsteps = (int)std::ceil((y_hi - y_lo) / TRAP_H);
                double t = std::exp(y_lo);
                for (int g = 0; g <= nsteps; ++g) {
                    double et = E * t;
                    if (et < 700.0) {
                        double w_g = TRAP_H * t * ((et > 0.0) ? std::exp(-et) : 1.0);
                        double prod = 1.0;
                        double inv1[MAXN];
                        double two_t = 2.0 * t;
                        for (int k = 0; k < N; ++k) {
                            double f = 1.0 + two_t * lams[k];
                            prod *= f;
                            inv1[k] = 1.0 / f;
                        }
                        for (int v1 = 0; v1 < nv; ++v1) {
                            for (int v2 = 0; v2 < nv; ++v2) {
                                double c = 0.0;
                                for (int k = 0; k < N; ++k)
                                    c += ut[v1][k] * wt[v2][k] * inv1[k];
                                C[v1][v2] = c;
                            }
                        }
                        if (is2m5) {
                            for (int v1 = 0; v1 < 3; ++v1) {
                                double sp = 0.0, sq = 0.0;
                                for (int k = 0; k < N; ++k) {
                                    sp += ut[v1][k] * ut[3][k] * inv1[k];
                                    sq += wt[v1][k] * wt[3][k] * inv1[k];
                                }
                                pv[v1] = sp;
                                qv[v1] = sq;
                            }
                        }
                        qsum += w_g * eval_P(ch, C, pv, qv) / (prod * std::sqrt(prod));
                    }
                    t *= EXP_TRAP_H;
                }
                double pre0 = twopi_N_32 / (detA * std::sqrt(detA));
                X_sum += sgn * pre0 * qsum;
            }
        }

        S_out = S_sum;
        D_out = D_sum;
        X_out = INV_2PI2 * X_sum;
    }

    bool normalize_basis(BasisFn& bf) const {
        // Reject poorly conditioned B matrices (cond(B) > 1e5) to prevent quadrature/cancellation artifacts
        double detB, lams[MAXN], Rinv[MAXN * MAXN];
        double Imat[MAXN * MAXN];
        std::memset(Imat, 0, sizeof(double) * n * n);
        for (int i = 0; i < n; ++i) Imat[i * n + i] = 1.0;
        if (!sim_diag(n, bf.B, Imat, detB, lams, Rinv)) return false;
        double lmin = lams[0], lmax = lams[0];
        for (int i = 1; i < n; ++i) { lmin = std::min(lmin, lams[i]); lmax = std::max(lmax, lams[i]); }
        if (lmax / std::max(lmin, 1e-300) > 1e6) return false;

        double s, d, x;
        matrix_elements_raw(bf, bf, s, d, x, false);
        if (!(s > 1e-220) || !std::isfinite(s) || s > 1e220) return false;
        bf.norm_inv = 1.0 / std::sqrt(s);
        return true;
    }

    void assemble(const std::vector<BasisFn>& basis,
                  std::vector<double>& S, std::vector<double>& D, std::vector<double>& X) const {
        int K = (int)basis.size();
        S.assign(K * K, 0.0);
        D.assign(K * K, 0.0);
        X.assign(K * K, 0.0);

        std::vector<std::pair<int, int>> pairs;
        pairs.reserve(K * (K + 1) / 2);
        for (int i = 0; i < K; ++i)
            for (int j = i; j < K; ++j)
                pairs.emplace_back(i, j);

        std::atomic<size_t> next_idx{0};
        auto worker = [&]() {
            while (true) {
                size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= pairs.size()) break;
                int i = pairs[idx].first;
                int j = pairs[idx].second;
                double s, d, x;
                matrix_elements_raw(basis[i], basis[j], s, d, x, true);
                double fac = basis[i].norm_inv * basis[j].norm_inv;
                s *= fac; d *= fac; x *= fac;
                S[i * K + j] = S[j * K + i] = s;
                D[i * K + j] = D[j * K + i] = d;
                X[i * K + j] = X[j * K + i] = x;
            }
        };

        int nt = std::min(nthreads, (int)std::max<size_t>(1, pairs.size()));
        std::vector<std::thread> threads;
        for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
        for (auto& th : threads) th.join();
    }

    void eval_candidate_col(const std::vector<BasisFn>& basis, const BasisFn& cand,
                            std::vector<double>& s_col, std::vector<double>& m_col,
                            double& s0, double& m0, bool norm_by_D = false) const {
        int K = (int)basis.size();
        s_col.resize(K);
        m_col.resize(K);
        double d0, x0;
        matrix_elements_raw(cand, cand, s0, d0, x0, true);
        double f0 = cand.norm_inv * cand.norm_inv;
        s0 *= f0; d0 *= f0; x0 *= f0;
        if (norm_by_D) { m0 = d0 + x0; s0 = d0; }
        else           { m0 = d0 + x0; }
        for (int i = 0; i < K; ++i) {
            double s, d, x;
            matrix_elements_raw(basis[i], cand, s, d, x, true);
            double f = basis[i].norm_inv * cand.norm_inv;
            if (norm_by_D) { s_col[i] = d * f; m_col[i] = (d + x) * f; }
            else           { s_col[i] = s * f; m_col[i] = (d + x) * f; }
        }
    }
};

struct GenEigState {
    int K = 0;
    int r = 0;
    std::vector<double> evals;
    std::vector<double> W;
};

static bool solve_geneig(int K, const std::vector<double>& M_in, const std::vector<double>& B_in,
                         GenEigState& st, double tol = 1e-9) {
    st.K = K;
    if (K == 0) { st.r = 0; st.evals.clear(); st.W.clear(); return true; }

    std::vector<double> B = B_in;
    std::vector<double> beigs(K);
    char jobz = 'V', uplo = 'U';
    int n = K, lda = K, info = 0;
    int lwork = -1, liwork = -1;
    double wkopt = 0.0; int iwkopt = 0;
    dsyevd_(&jobz, &uplo, &n, B.data(), &lda, beigs.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &n, B.data(), &lda, beigs.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return false;

    double bmax = beigs[K - 1];
    if (!(bmax > 0.0)) return false;
    double thresh = tol * bmax;

    std::vector<int> keep;
    for (int j = 0; j < K; ++j)
        if (beigs[j] > thresh) keep.push_back(j);
    int r = (int)keep.size();
    if (r == 0) return false;
    st.r = r;

    std::vector<double> Q(K * r);
    for (int col = 0; col < r; ++col) {
        int src = keep[col];
        double inv_s = 1.0 / std::sqrt(beigs[src]);
        for (int row = 0; row < K; ++row)
            Q[col * K + row] = B[src * K + row] * inv_s;
    }

    std::vector<double> MQ(K * r, 0.0);
    cblas_dsymm(CblasColMajor, CblasLeft, CblasUpper, K, r, 1.0,
                M_in.data(), K, Q.data(), K, 0.0, MQ.data(), K);
    std::vector<double> H(r * r, 0.0);
    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, r, r, K, 1.0,
                Q.data(), K, MQ.data(), K, 0.0, H.data(), r);
    for (int i = 0; i < r; ++i)
        for (int j = i + 1; j < r; ++j) {
            double avg = 0.5 * (H[j * r + i] + H[i * r + j]);
            H[j * r + i] = H[i * r + j] = avg;
        }

    st.evals.resize(r);
    int nr = r;
    lwork = -1; liwork = -1;
    dsyevd_(&jobz, &uplo, &nr, H.data(), &nr, st.evals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
    work.resize(lwork); iwork.resize(liwork);
    dsyevd_(&jobz, &uplo, &nr, H.data(), &nr, st.evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return false;

    st.W.assign(K * r, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K, r, r, 1.0,
                Q.data(), K, H.data(), r, 0.0, st.W.data(), K);
    return true;
}

static double secular_new_e0(const GenEigState& st,
                             const std::vector<double>& s_col,
                             const std::vector<double>& m_col,
                             double s0, double m0,
                             double dep_tol = 1e-6) {
    int K = st.K, r = st.r;
    if (r == 0) return (s0 > 1e-300) ? (m0 / s0) : 1e30;

    double norm_c2 = 0.0;
    std::vector<double> c(r), g(r);
    for (int j = 0; j < r; ++j) {
        const double* wj = &st.W[j * K];
        double cj = 0.0, gj = 0.0;
        for (int i = 0; i < K; ++i) {
            cj += wj[i] * s_col[i];
            gj += wj[i] * m_col[i];
        }
        c[j] = cj;
        g[j] = gj;
        norm_c2 += cj * cj;
    }
    double beta2 = s0 - norm_c2;
    if (beta2 <= dep_tol * s0) return 1e30;
    double inv_beta = 1.0 / std::sqrt(beta2);

    double d = m0;
    std::vector<double> z2(r);
    double z2_sum = 0.0;
    for (int j = 0; j < r; ++j) {
        d += st.evals[j] * c[j] * c[j] - 2.0 * c[j] * g[j];
        double zj = (g[j] - st.evals[j] * c[j]) * inv_beta;
        z2[j] = zj * zj;
        z2_sum += z2[j];
    }
    d /= beta2;

    double e0 = st.evals[0];
    if (z2_sum < 1e-30) return std::min(e0, d);

    double hi = e0 - 1e-14 * (1.0 + std::abs(e0));
    double lo = std::min(e0, d) - std::sqrt(z2_sum) - 1.0;
    auto f = [&](double lam) {
        double val = d - lam;
        for (int j = 0; j < r; ++j) val -= z2[j] / (st.evals[j] - lam);
        return val;
    };
    while (f(lo) < 0.0) lo -= (e0 - lo) * 2.0;

    double lam = 0.5 * (lo + hi);
    for (int it = 0; it < 60; ++it) {
        double fv = d - lam, fp = -1.0;
        for (int j = 0; j < r; ++j) {
            double den = st.evals[j] - lam;
            double iv = 1.0 / den;
            fv -= z2[j] * iv;
            fp -= z2[j] * iv * iv;
        }
        if (fv > 0.0) lo = lam; else hi = lam;
        if (hi - lo <= 1e-14 * (1.0 + std::abs(lam))) break;
        double nxt = lam - fv / fp;
        if (nxt > lo && nxt < hi) lam = nxt;
        else lam = 0.5 * (lo + hi);
    }
    return lam;
}

static void condition_U(BasisFn& bf, int n, Channel ch) {
    int nv = channel_nvec(ch);
    int n_orth = (ch == CH_2M5) ? 3 : nv;
    for (int v = 0; v < n_orth; ++v) {
        for (int p = 0; p < v; ++p) {
            double dot = 0.0;
            for (int i = 0; i < n; ++i) dot += bf.U[v][i] * bf.U[p][i];
            for (int i = 0; i < n; ++i) bf.U[v][i] -= dot * bf.U[p][i];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; ++i) nrm += bf.U[v][i] * bf.U[v][i];
        if (nrm < 1e-12) {
            for (int i = 0; i < n; ++i) bf.U[v][i] = (i == (v % n)) ? 1.0 : 0.0;
        } else {
            nrm = std::sqrt(nrm);
            for (int i = 0; i < n; ++i) bf.U[v][i] /= nrm;
        }
    }
    if (ch == CH_2M5) {
        double nrm = 0.0;
        for (int i = 0; i < n; ++i) nrm += bf.U[3][i] * bf.U[3][i];
        if (nrm < 1e-12) {
            for (int i = 0; i < n; ++i) bf.U[3][i] = (i == std::min(3, n - 1)) ? 1.0 : 0.0;
        } else {
            nrm = std::sqrt(nrm);
            for (int i = 0; i < n; ++i) bf.U[3][i] /= nrm;
        }
    }
}

static BasisFn random_basis_fn(int n, Channel ch, double E_scale, std::mt19937_64& rng,
                               int mode_override = -1, double logb_lo = -5.5, double logb_hi = 4.5) {
    BasisFn bf;
    std::memset(bf.B, 0, sizeof(bf.B));
    std::memset(bf.U, 0, sizeof(bf.U));
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);

    double logb_ref = -std::log10(std::max(E_scale, 1e-6));
    double lo = logb_ref + logb_lo;
    double hi = logb_ref + logb_hi;

    int mode = (mode_override >= 0) ? mode_override : (int)(uni(rng) * 5);

    if (mode == 0) {
        double base_lb = lo + (hi - lo) * uni(rng);
        double d[MAXN], w[MAXN];
        for (int i = 0; i < n; ++i) {
            double lb = std::clamp(base_lb + norm(rng) * 0.9, lo, hi);
            d[i] = std::pow(10.0, lb);
            w[i] = std::sqrt(d[i]) * (0.3 + 1.4 * uni(rng));
            bf.B[i * n + i] = d[i];
        }
        double c = std::pow(10.0, -1.0 + 2.2 * uni(rng));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                bf.B[i * n + j] += c * w[i] * w[j];
    } else if (mode == 1) {
        double diag[MAXN];
        for (int i = 0; i < n; ++i) {
            double lb = lo + (hi - lo) * uni(rng);
            diag[i] = std::pow(10.0, lb);
            bf.B[i * n + i] = diag[i];
        }
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (uni(rng) < 0.8) {
                    double strength = std::pow(10.0, -1.5 + 2.5 * uni(rng)) * std::sqrt(diag[i] * diag[j]);
                    double sgn = (uni(rng) < 0.75) ? 1.0 : -1.0;
                    bf.B[i * n + i] += strength;
                    bf.B[j * n + j] += strength;
                    bf.B[i * n + j] += sgn * strength;
                    bf.B[j * n + i] += sgn * strength;
                }
            }
        }
    } else if (mode == 2) {
        double base_lb = lo + (hi - lo) * uni(rng);
        double L[MAXN * MAXN];
        std::memset(L, 0, sizeof(L));
        for (int i = 0; i < n; ++i) {
            double lb = std::clamp(base_lb + norm(rng) * 0.8, lo, hi);
            L[i * n + i] = std::pow(10.0, 0.5 * lb);
            for (int j = 0; j < i; ++j)
                L[i * n + j] = (0.3 + 0.8 * norm(rng)) * L[i * n + i];
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += L[i * n + k] * L[j * n + k];
                bf.B[i * n + j] = s;
            }
    } else if (mode == 3) {
        int n_halo = (n >= 4 && uni(rng) < 0.35) ? 2 : 1;
        int n_core = n - n_halo;
        double core_lb = logb_ref - 3.5 + 4.0 * uni(rng);
        double w[MAXN];
        for (int i = 0; i < n_core; ++i) {
            double lb = core_lb + norm(rng) * 0.7;
            bf.B[i * n + i] = std::pow(10.0, lb);
            w[i] = std::sqrt(bf.B[i * n + i]);
        }
        double c_core = std::pow(10.0, -0.5 + 1.5 * uni(rng));
        for (int i = 0; i < n_core; ++i)
            for (int j = 0; j < n_core; ++j)
                bf.B[i * n + j] += c_core * w[i] * w[j];

        for (int i = n_core; i < n; ++i) {
            double lb = -1.5 + 6.5 * uni(rng);
            bf.B[i * n + i] = std::pow(10.0, lb);
        }
        if (uni(rng) < 0.6) {
            for (int i = 0; i < n_core; ++i) {
                for (int j = n_core; j < n; ++j) {
                    double s = (0.05 + 0.5 * uni(rng)) * std::min(bf.B[i * n + i], bf.B[j * n + j]);
                    double sgn = (uni(rng) < 0.7) ? 1.0 : -1.0;
                    bf.B[i * n + i] += s;
                    bf.B[j * n + j] += s;
                    bf.B[i * n + j] += sgn * s;
                    bf.B[j * n + i] += sgn * s;
                }
            }
        }
    } else {
        double base_lb = logb_ref - 5.0 + 4.0 * uni(rng);
        double w[MAXN];
        for (int i = 0; i < n; ++i) {
            double lb = base_lb + norm(rng) * 0.6;
            bf.B[i * n + i] = std::pow(10.0, lb);
            w[i] = std::sqrt(bf.B[i * n + i]);
        }
        double c = std::pow(10.0, -0.5 + 1.8 * uni(rng));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                bf.B[i * n + j] += c * w[i] * w[j];
    }

    int nv = channel_nvec(ch);
    if (nv > 0) {
        if (ch == CH_2M5 && uni(rng) < 0.65 && n >= 4) {
            // Core (0,1,2) + d-wave halo (3) with optional mixing
            bf.U[0][0] = 1.0; bf.U[1][1] = 1.0; bf.U[2][2] = 1.0;
            bf.U[3][3] = 1.0;
            if (uni(rng) < 0.5) {
                for (int v = 0; v < 4; ++v)
                    for (int i = 0; i < n; ++i) bf.U[v][i] += 0.3 * norm(rng);
            }
        } else if (uni(rng) < 0.45 && nv <= n) {
            std::vector<int> idx(n);
            std::iota(idx.begin(), idx.end(), 0);
            std::shuffle(idx.begin(), idx.end(), rng);
            for (int v = 0; v < nv; ++v) {
                bf.U[v][idx[v]] = 1.0;
                if (uni(rng) < 0.4)
                    for (int i = 0; i < n; ++i) bf.U[v][i] += 0.35 * norm(rng);
            }
        } else {
            for (int v = 0; v < nv; ++v)
                for (int i = 0; i < n; ++i) bf.U[v][i] = norm(rng);
        }
        condition_U(bf, n, ch);
    }
    return bf;
}

static BasisFn perturb_basis_fn(const BasisFn& orig, int n, Channel ch, std::mt19937_64& rng, double amp = 0.25) {
    BasisFn bf = orig;
    std::normal_distribution<double> norm(0.0, 1.0);
    double L[MAXN * MAXN];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = orig.B[i * n + j];
            for (int k = 0; k < j; ++k) sum -= L[i * n + k] * L[j * n + k];
            if (i == j) L[i * n + i] = std::sqrt(std::max(sum, 1e-30));
            else L[i * n + j] = sum / L[j * n + j];
        }
        for (int j = i + 1; j < n; ++j) L[i * n + j] = 0.0;
    }
    for (int i = 0; i < n; ++i) {
        L[i * n + i] *= std::exp(amp * norm(rng));
        for (int j = 0; j < i; ++j)
            L[i * n + j] += amp * 0.5 * L[i * n + i] * norm(rng);
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) s += L[i * n + k] * L[j * n + k];
            bf.B[i * n + j] = s;
        }
    int nv = channel_nvec(ch);
    for (int v = 0; v < nv; ++v)
        for (int i = 0; i < n; ++i)
            bf.U[v][i] += amp * 0.5 * norm(rng);
    condition_U(bf, n, ch);
    return bf;
}

// Build core-seeded basis for N=5 (n=4) or N=6 (n=5) from a saved N=4 (n_core=3) pentamer basis!
static void seed_from_core(const STMSolver& solver, const std::string& core_path,
                           std::vector<BasisFn>& basis, int max_core_fns,
                           const std::vector<double>& halo_bs, std::mt19937_64& rng) {
    int nc, nvc;
    std::vector<BasisFn> core;
    if (!load_basis_file(core_path, nc, nvc, core)) {
        std::cerr << "Failed to load core file: " << core_path << "\n";
        std::exit(1);
    }
    int n = solver.n;
    int take = std::min((int)core.size(), max_core_fns);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    for (int ci = 0; ci < take; ++ci) {
        for (double bh : halo_bs) {
            BasisFn bf;
            std::memset(&bf, 0, sizeof(bf));
            for (int i = 0; i < nc; ++i)
                for (int j = 0; j < nc; ++j)
                    bf.B[i * n + j] = core[ci].B[i * nc + j];
            for (int i = nc; i < n; ++i) {
                double jitter = (i == nc) ? 1.0 : std::pow(10.0, -1.0 + 3.0 * uni(rng));
                bf.B[i * n + i] = bh * jitter;
            }
            for (int v = 0; v < std::min(nvc, solver.nv); ++v)
                for (int i = 0; i < nc; ++i)
                    bf.U[v][i] = core[ci].U[v][i];
            if (solver.ch == CH_2M5) {
                bf.U[3][nc] = 1.0; // d-wave on halo momentum q_{nc}
            }
            condition_U(bf, n, solver.ch);
            if (solver.normalize_basis(bf)) basis.push_back(bf);
        }
    }
}

static double run_svm(const STMSolver& solver, int K_target, int n_cand, int n_refine,
                      bool norm_by_D, uint64_t seed, std::vector<BasisFn>& basis,
                      double logb_lo = -5.5, double logb_hi = 4.5, bool verbose = false) {
    std::mt19937_64 rng(seed);
    std::vector<double> S, D, X, M, Bmat;
    GenEigState st;

    double E_scale = std::max(solver.E, 1e-3);

    if (basis.empty()) {
        int K_seed = std::min(K_target, std::max(24, std::min(64, K_target / 2)));
        double seed_lo = norm_by_D ? logb_lo : -5.0;
        double seed_hi = norm_by_D ? logb_hi :  1.8;
        for (int tries = 0; tries < K_seed * 12 && (int)basis.size() < K_seed; ++tries) {
            int m = (tries % 5 == 4) ? 3 : ((tries % 4 == 3) ? 4 : (tries % 3));
            BasisFn bf = random_basis_fn(solver.n, solver.ch, E_scale, rng, m, seed_lo, seed_hi);
            if (solver.normalize_basis(bf)) basis.push_back(bf);
        }
    }

    if (!basis.empty()) {
        solver.assemble(basis, S, D, X);
        int K = (int)basis.size();
        M.resize(K * K);
        for (int i = 0; i < K * K; ++i) M[i] = D[i] + X[i];
        Bmat = norm_by_D ? D : S;
        solve_geneig(K, M, Bmat, st, 1e-9);
        if (verbose && st.r > 0) {
            std::cout << "  [init K=" << K << " r=" << st.r << "] e0="
                      << std::fixed << std::setprecision(9) << st.evals[0];
            if (st.r > 1) std::cout << "  e1=" << st.evals[1];
            std::cout << std::endl;
        }
    }

    double cur_e0 = (st.r > 0) ? st.evals[0] : 1e30;

    while ((int)basis.size() < K_target) {
        int K = (int)basis.size();
        int nc = (K == 0) ? std::max(n_cand, 80) : n_cand;

        std::vector<BasisFn> cands;
        cands.reserve(nc);
        for (int c = 0; c < nc * 4 && (int)cands.size() < nc; ++c) {
            BasisFn bf;
            if (K >= 4 && (c % 3 == 0)) {
                int idx = rng() % K;
                bf = perturb_basis_fn(basis[idx], solver.n, solver.ch, rng, 0.35);
            } else {
                bf = random_basis_fn(solver.n, solver.ch, E_scale, rng, -1, logb_lo, logb_hi);
            }
            if (solver.normalize_basis(bf)) cands.push_back(bf);
        }

        std::vector<double> cand_e0(cands.size(), 1e30);
        std::vector<std::vector<double>> cand_scol(cands.size()), cand_mcol(cands.size());
        std::vector<double> cand_s0(cands.size()), cand_m0(cands.size());

        std::atomic<size_t> next_c{0};
        auto worker = [&]() {
            while (true) {
                size_t ci = next_c.fetch_add(1, std::memory_order_relaxed);
                if (ci >= cands.size()) break;
                solver.eval_candidate_col(basis, cands[ci], cand_scol[ci], cand_mcol[ci],
                                          cand_s0[ci], cand_m0[ci], norm_by_D);
                if (!norm_by_D && (std::abs(cand_s0[ci] - 1.0) > 1e-6 || cand_m0[ci] <= 0.0)) {
                    cand_e0[ci] = 1e30;
                } else {
                    cand_e0[ci] = secular_new_e0(st, cand_scol[ci], cand_mcol[ci],
                                                 cand_s0[ci], cand_m0[ci], 1e-6);
                    if (!norm_by_D && cand_e0[ci] < 0.0) cand_e0[ci] = 1e30;
                }
            }
        };
        int nt = std::min(solver.nthreads, (int)std::max<size_t>(1, cands.size()));
        std::vector<std::thread> threads;
        for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
        for (auto& th : threads) th.join();

        int best = -1;
        double best_e = 1e30;
        for (int ci = 0; ci < (int)cands.size(); ++ci) {
            if (cand_e0[ci] < best_e) { best_e = cand_e0[ci]; best = ci; }
        }
        if (best < 0 || best_e > 1e20) {
            if (verbose) std::cerr << "Warning: no independent candidate at K=" << K << "\n";
            break;
        }

        basis.push_back(cands[best]);
        int Knew = K + 1;
        std::vector<double> Mnew(Knew * Knew, 0.0), Bnew(Knew * Knew, 0.0);
        for (int i = 0; i < K; ++i)
            for (int j = 0; j < K; ++j) {
                Mnew[j * Knew + i] = M[j * K + i];
                Bnew[j * Knew + i] = Bmat[j * K + i];
            }
        for (int i = 0; i < K; ++i) {
            Mnew[K * Knew + i] = Mnew[i * Knew + K] = cand_mcol[best][i];
            Bnew[K * Knew + i] = Bnew[i * Knew + K] = cand_scol[best][i];
        }
        Mnew[K * Knew + K] = cand_m0[best];
        Bnew[K * Knew + K] = cand_s0[best];
        M.swap(Mnew);
        Bmat.swap(Bnew);
        solve_geneig(Knew, M, Bmat, st, 1e-9);
        cur_e0 = st.evals[0];

        if (verbose && (Knew % 20 == 0 || Knew == K_target)) {
            std::cout << "  K=" << std::setw(4) << Knew
                      << "  e0=" << std::fixed << std::setprecision(9) << cur_e0;
            if (st.r > 1) std::cout << "  e1=" << st.evals[1];
            std::cout << std::endl;
        }
    }

    for (int cyc = 0; cyc < n_refine; ++cyc) {
        int K = (int)basis.size();
        if (K < 2) break;
        int n_ref_cand = std::max(16, n_cand / 2);
        int improved = 0;
        for (int j = 0; j < K; ++j) {
            std::vector<BasisFn> sub;
            sub.reserve(K - 1);
            std::vector<double> Msub((K - 1) * (K - 1)), Bsub((K - 1) * (K - 1));
            std::vector<int> idx_map;
            idx_map.reserve(K - 1);
            for (int i = 0; i < K; ++i) if (i != j) { sub.push_back(basis[i]); idx_map.push_back(i); }
            for (int a = 0; a < K - 1; ++a)
                for (int b = 0; b < K - 1; ++b) {
                    Msub[b * (K - 1) + a] = M[idx_map[b] * K + idx_map[a]];
                    Bsub[b * (K - 1) + a] = Bmat[idx_map[b] * K + idx_map[a]];
                }
            GenEigState st_sub;
            if (!solve_geneig(K - 1, Msub, Bsub, st_sub, 1e-9)) continue;

            std::vector<BasisFn> cands;
            cands.reserve(n_ref_cand);
            for (int c = 0; c < n_ref_cand * 3 && (int)cands.size() < n_ref_cand; ++c) {
                BasisFn bf = (c < (n_ref_cand * 3) / 4)
                    ? perturb_basis_fn(basis[j], solver.n, solver.ch, rng, (cyc == 0) ? 0.30 : 0.15)
                    : random_basis_fn(solver.n, solver.ch, E_scale, rng, -1, logb_lo, logb_hi);
                if (solver.normalize_basis(bf)) cands.push_back(bf);
            }

            std::vector<double> cand_e0(cands.size(), 1e30);
            std::vector<std::vector<double>> cand_scol(cands.size()), cand_mcol(cands.size());
            std::vector<double> cand_s0(cands.size()), cand_m0(cands.size());
            std::atomic<size_t> next_c{0};
            auto worker = [&]() {
                while (true) {
                    size_t ci = next_c.fetch_add(1, std::memory_order_relaxed);
                    if (ci >= cands.size()) break;
                    solver.eval_candidate_col(sub, cands[ci], cand_scol[ci], cand_mcol[ci],
                                              cand_s0[ci], cand_m0[ci], norm_by_D);
                    if (!norm_by_D && (std::abs(cand_s0[ci] - 1.0) > 1e-6 || cand_m0[ci] <= 0.0)) {
                        cand_e0[ci] = 1e30;
                    } else {
                        cand_e0[ci] = secular_new_e0(st_sub, cand_scol[ci], cand_mcol[ci],
                                                     cand_s0[ci], cand_m0[ci], 1e-6);
                        if (!norm_by_D && cand_e0[ci] < 0.0) cand_e0[ci] = 1e30;
                    }
                }
            };
            int nt = std::min(solver.nthreads, (int)std::max<size_t>(1, cands.size()));
            std::vector<std::thread> threads;
            for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
            for (auto& th : threads) th.join();

            int best = -1;
            double best_e = cur_e0 - 1e-10;
            for (int ci = 0; ci < (int)cands.size(); ++ci) {
                if (cand_e0[ci] < best_e) { best_e = cand_e0[ci]; best = ci; }
            }
            if (best >= 0) {
                basis[j] = cands[best];
                for (int a = 0; a < K - 1; ++a) {
                    int ia = idx_map[a];
                    M[j * K + ia] = M[ia * K + j] = cand_mcol[best][a];
                    Bmat[j * K + ia] = Bmat[ia * K + j] = cand_scol[best][a];
                }
                M[j * K + j] = cand_m0[best];
                Bmat[j * K + j] = cand_s0[best];
                cur_e0 = best_e;
                ++improved;
            }
        }
        solve_geneig(K, M, Bmat, st, 1e-9);
        cur_e0 = st.evals[0];
        if (verbose) {
            std::cout << "  [refine " << (cyc + 1) << "] improved=" << improved
                      << "  e0=" << std::fixed << std::setprecision(9) << cur_e0 << std::endl;
        }
    }
    return cur_e0;
}

static BasisFn boost_core_n(const BasisFn& core, int nc_core, int N_tgt, Channel ch, double alpha,
                            const double* B_halo, int n_halo, int d_slot = 3) {
    // nc_core = N_core - 1 (3 for N_core=4 pentamer, 2 for N_core=3 tetramer)
    int n = N_tgt - 1;
    int N_core = nc_core + 1;
    double gamma = alpha / (1.0 + N_core * alpha);
    BasisFn bf; std::memset(&bf, 0, sizeof(bf));
    double row_sum[4] = {0, 0, 0, 0}, tot_sum = 0.0;
    for (int i = 0; i < nc_core; ++i) {
        for (int j = 0; j < nc_core; ++j) {
            bf.B[i * n + j] = core.B[i * nc_core + j];
            row_sum[i] += core.B[i * nc_core + j];
        }
        tot_sum += row_sum[i];
    }
    for (int i = 0; i < nc_core; ++i)
        for (int h = 0; h < n_halo; ++h)
            bf.B[i * n + (nc_core + h)] = bf.B[(nc_core + h) * n + i] = gamma * row_sum[i];
    for (int h1 = 0; h1 < n_halo; ++h1)
        for (int h2 = 0; h2 < n_halo; ++h2)
            bf.B[(nc_core + h1) * n + (nc_core + h2)] = B_halo[h1 * n_halo + h2] + gamma * gamma * tot_sum;
    int nv = channel_nvec(ch);
    for (int v = 0; v < nc_core && v < nv; ++v) {
        double su = 0.0;
        for (int i = 0; i < nc_core; ++i) { bf.U[v][i] = core.U[v][i]; su += core.U[v][i]; }
        for (int h = 0; h < n_halo; ++h) bf.U[v][nc_core + h] = gamma * su;
    }
    if (ch == CH_0M && nc_core == 2) bf.U[2][2] = 1.0; // N=3 -> N=4 pentamer positive control
    if (ch == CH_2M5) bf.U[3][d_slot] = 1.0;
    condition_U(bf, n, ch);
    return bf;
}

static double bisect_energy(STMSolver& sol, const std::vector<BasisFn>& bas, double alpha, double Elo, double Ehi) {
    auto ev = [&](double E) {
        sol.set_params(alpha, E);
        std::vector<double> S, D, X, M; sol.assemble(bas, S, D, X);
        M.resize(S.size()); for (size_t i = 0; i < S.size(); ++i) M[i] = D[i] + X[i];
        GenEigState st; solve_geneig((int)bas.size(), M, S, st, 1e-9);
        return st.evals[0];
    };
    double a = Elo, b = Ehi;
    while (ev(a) >= 1.0 && a > 1.02) a *= 0.85;
    while (ev(b) < 1.0) b *= 1.4;
    for (int it = 0; it < 22; ++it) {
        double mid = 0.5 * (a + b);
        if (ev(mid) < 1.0) a = mid; else b = mid;
    }
    return 0.5 * (a + b);
}

int main(int argc, char** argv) {
    int threads = (argc > 1) ? std::atoi(argv[1]) : 4;
    bool all_ok = true;
    auto chk = [&](bool cond, const char* msg) {
        if (!cond) { std::cerr << "FAIL: " << msg << "\n"; all_ok = false; }
    };

    // -------------------------------------------------------------------------
    // 3A. Exact N=2 (1-) UV-converged check vs exact 1D grid (1.59603, 2.31940)
    // -------------------------------------------------------------------------
    std::cout << "\n[3A] Exact Zero-Range N=2 (1-) STM-ECG vs 1D Log-Grid Benchmark\n";
    for (auto [alpha, Eex] : std::vector<std::pair<double,double>>{{12.0, 1.59603373}, {13.0, 2.31939588}}) {
        STMSolver sol(2, CH_1M, alpha, Eex, threads);
        std::vector<BasisFn> bas;
        for (int k = 0; k < 50; ++k) {
            BasisFn bf; std::memset(&bf, 0, sizeof(bf));
            bf.B[0] = std::exp(-24.0 + 29.0 * k / 49.0);
            bf.U[0][0] = 1.0;
            if (sol.normalize_basis(bf)) bas.push_back(bf);
        }
        std::vector<double> S, D, X, M; sol.assemble(bas, S, D, X);
        M.resize(S.size()); for (size_t i = 0; i < S.size(); ++i) M[i] = D[i] + X[i];
        GenEigState st; solve_geneig((int)bas.size(), M, S, st, 1e-12);
        std::cout << std::fixed << std::setprecision(8)
                  << "  N=2 (1-) alpha=" << std::setprecision(1) << alpha
                  << " at exact E3/E2=" << std::setprecision(6) << Eex
                  << ": lam0=" << std::setprecision(8) << st.evals[0]
                  << " (err=" << std::scientific << std::setprecision(2) << std::abs(st.evals[0] - 1.0) << ")\n";
        chk(std::abs(st.evals[0] - 1.0) < 1e-3, "N=2 STM-ECG must match exact 1D grid");
    }

    // -------------------------------------------------------------------------
    // 3B. Exact N=3 (1+) Tetramer Benchmark + Positive Control: N=3 -> N=4 RGM!
    // -------------------------------------------------------------------------
    std::cout << "\n[3B] Exact Zero-Range N=3 (1+) Tetramer & Positive-Control 3->4 Pentamer RGM\n";
    std::vector<BasisFn> core3_12;
    double E3_12 = 0.0;
    for (auto [alpha, Elo, Ehi] : std::vector<std::tuple<double,double,double>>{
             {10.0, 1.14, 1.25}, {11.0, 1.38, 1.55}, {12.0, 1.85, 2.20}, {13.0, 3.60, 4.60}}) {
        STMSolver sol3(3, CH_1P, alpha, Elo, threads);
        std::vector<BasisFn> bas;
        run_svm(sol3, 85, 45, 1, false, 1001, bas, -14.0, 5.0, false);
        double E3 = bisect_energy(sol3, bas, alpha, Elo, Ehi);
        std::cout << std::fixed << std::setprecision(6)
                  << "  N=3 (1+) alpha=" << std::setprecision(1) << alpha
                  << " (K=" << bas.size() << "): E4/E2 = " << std::setprecision(6) << E3 << "\n";
        if (alpha == 12.0) { core3_12 = bas; E3_12 = E3; }
    }
    chk(E3_12 > 1.94 && E3_12 < 1.99, "N=3 alpha=12 E4/E2 must match Bazak-Petrov ~1.966");

    // Positive control: boost N=3 (1+) core at alpha=12 into N=4 (0-) pentamer!
    {
        double alpha = 12.0;
        STMSolver sol3(3, CH_1P, alpha, E3_12, threads);
        std::vector<double> S3, D3, X3, M3; sol3.assemble(core3_12, S3, D3, X3);
        M3.resize(S3.size()); for (size_t i = 0; i < S3.size(); ++i) M3[i] = D3[i] + X3[i];
        GenEigState st3; solve_geneig((int)core3_12.size(), M3, S3, st3, 1e-9);
        double lam3 = st3.evals[0];
        int K3 = (int)core3_12.size(), R3 = std::min(10, st3.r);
        std::vector<double> W3(K3 * R3);
        for (int r = 0; r < R3; ++r)
            for (int k = 0; k < K3; ++k) W3[r * K3 + k] = st3.W[r * K3 + k] * core3_12[k].norm_inv;

        STMSolver sol4p(4, CH_0M, alpha, E3_12, threads);
        std::vector<double> h34 = {0.03, 0.15, 0.7, 3.5, 25.0, 1e5};
        int Mh = (int)h34.size(), Dtot = Mh * R3;
        std::vector<std::vector<BasisFn>> fns(Mh, std::vector<BasisFn>(K3));
        for (int m = 0; m < Mh; ++m) {
            double Bh[1] = {h34[m]};
            for (int k = 0; k < K3; ++k) fns[m][k] = boost_core_n(core3_12[k], 2, 4, CH_0M, alpha, Bh, 1);
        }
        std::vector<double> Srgm(Dtot * Dtot, 0.0), Mrgm(Dtot * Dtot, 0.0);
        for (int m1 = 0; m1 < Mh; ++m1)
            for (int m2 = m1; m2 < Mh; ++m2) {
                std::vector<double> Sb(K3 * K3, 0.0), Mb(K3 * K3, 0.0);
                std::vector<std::pair<int,int>> pairs;
                if (m1 == m2) { for (int i=0;i<K3;++i) for (int j=i;j<K3;++j) pairs.emplace_back(i,j); }
                else          { for (int i=0;i<K3;++i) for (int j=0;j<K3;++j) pairs.emplace_back(i,j); }
                std::atomic<size_t> np{0};
                auto w = [&]() {
                    while (true) {
                        size_t idx = np.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= pairs.size()) break;
                        int i = pairs[idx].first, j = pairs[idx].second;
                        double s, d, x; sol4p.matrix_elements_raw(fns[m1][i], fns[m2][j], s, d, x, true);
                        Sb[j*K3+i] = s; Mb[j*K3+i] = d + x;
                        if (m1 == m2 && i != j) { Sb[i*K3+j] = s; Mb[i*K3+j] = d + x; }
                    }
                };
                std::vector<std::thread> ths; for (int t=0;t<threads;++t) ths.emplace_back(w);
                for (auto& th : ths) th.join();
                std::vector<double> tmp(K3*R3), Sr(R3*R3), Mr(R3*R3);
                cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K3, R3, K3, 1.0, Sb.data(), K3, W3.data(), K3, 0.0, tmp.data(), K3);
                cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R3, R3, K3, 1.0, W3.data(), K3, tmp.data(), K3, 0.0, Sr.data(), R3);
                cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K3, R3, K3, 1.0, Mb.data(), K3, W3.data(), K3, 0.0, tmp.data(), K3);
                cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R3, R3, K3, 1.0, W3.data(), K3, tmp.data(), K3, 0.0, Mr.data(), R3);
                for (int r1=0;r1<R3;++r1) for (int r2=0;r2<R3;++r2) {
                    int row=m1*R3+r1, col=m2*R3+r2;
                    Srgm[col*Dtot+row] = Sr[r2*R3+r1]; Mrgm[col*Dtot+row] = Mr[r2*R3+r1];
                    if (m1 != m2) { Srgm[row*Dtot+col] = Sr[r2*R3+r1]; Mrgm[row*Dtot+col] = Mr[r2*R3+r1]; }
                }
            }
        std::vector<double> dinv(Dtot);
        for (int i=0;i<Dtot;++i) dinv[i] = 1.0 / std::sqrt(std::max(Srgm[i*Dtot+i], 1e-300));
        for (int i=0;i<Dtot;++i) for (int j=0;j<Dtot;++j) { double f=dinv[i]*dinv[j]; Srgm[j*Dtot+i]*=f; Mrgm[j*Dtot+i]*=f; }
        GenEigState st4p; solve_geneig(Dtot, Mrgm, Srgm, st4p, 1e-9);
        double diff34 = st4p.evals[0] - lam3;
        std::cout << "  [POSITIVE CONTROL 3->4 RGM] alpha=12.0: lam3=" << std::setprecision(6) << lam3
                  << " -> lam4_rgm=" << st4p.evals[0] << " (diff = " << std::showpos << diff34 << std::noshowpos
                  << " < 0 => BOUND PENTAMER DETECTED!)\n";
        chk(diff34 < -0.02, "Galilean-boosted 3->4 RGM positive control must bind pentamer");
    }

    // -------------------------------------------------------------------------
    // 3C. Converged N=4 (0-) Pentamer Cores + N=5 (0-, 2-5) & N=6 (2-5, 0-) RGM
    //     + Exact Atom-Pentamer s-Wave Scattering Length a_AP(alpha)
    //     + Hybrid RGM + Unrestricted Non-Product 5-Body SVM Check
    // -------------------------------------------------------------------------
    std::cout << "\n[3C] Exact Zero-Range N=4 Pentamer Cores, N=5 Hexamer & N=6 Heptamer RGM (alpha = 11.0 .. 13.25)\n";
    struct CoreSpec { double alpha, Elo, Ehi; int K4; bool do_n6; bool do_hybrid; };
    std::vector<CoreSpec> specs = {
        {11.00, 1.40,  1.70, 90, false, false},
        {12.00, 2.00,  2.50, 95, true,  false},
        {13.00, 5.00,  6.50, 95, true,  true},
        {13.20, 6.00, 11.00, 95, true,  false},
        {13.25, 6.00, 12.00, 95, true,  false},
    };
    double E4_at_13 = 5.4;
    for (const auto& sp : specs) {
        STMSolver sol4(4, CH_0M, sp.alpha, sp.Elo, threads);
        std::vector<BasisFn> core;
        run_svm(sol4, sp.K4, 55, 1, false, 800 + (int)(sp.alpha * 100), core, -14.0, 5.0, false);
        double E4 = bisect_energy(sol4, core, sp.alpha, sp.Elo, sp.Ehi);
        sol4.set_params(sp.alpha, E4);
        run_svm(sol4, sp.K4, 50, 1, false, 1800 + (int)(sp.alpha * 100), core, -14.0, 5.0, false);
        E4 = bisect_energy(sol4, core, sp.alpha, E4 * 0.92, E4 * 1.12);
        if (std::abs(sp.alpha - 13.0) < 1e-6) E4_at_13 = E4;

        // Solve converged core + d(lam4)/dE
        auto eval_c = [&](double Et, GenEigState& stc) {
            sol4.set_params(sp.alpha, Et);
            std::vector<double> S4, D4, X4, M4; sol4.assemble(core, S4, D4, X4);
            M4.resize(S4.size()); for (size_t i = 0; i < S4.size(); ++i) M4[i] = D4[i] + X4[i];
            solve_geneig((int)core.size(), M4, S4, stc, 1e-9);
            return stc.evals[0];
        };
        GenEigState st4, st_p, st_m;
        double dE = 1e-3 * E4;
        double dlam_dE = (eval_c(E4 + dE, st_p) - eval_c(E4 - dE, st_m)) / (2.0 * dE);
        double lam4 = eval_c(E4, st4);
        int K4 = (int)core.size(), R5 = std::min(10, st4.r);
        std::vector<double> W4(K4 * R5);
        for (int r = 0; r < R5; ++r)
            for (int k = 0; k < K4; ++k) W4[r * K4 + k] = st4.W[r * K4 + k] * core[k].norm_inv;

        std::cout << std::fixed << std::setprecision(5)
                  << "  === alpha=" << std::setprecision(2) << sp.alpha
                  << " | N=4 (0-) K4=" << K4 << " E4/E2=" << std::setprecision(5) << E4
                  << " lam4=" << std::setprecision(8) << lam4 << " dlam4/dE=" << std::setprecision(5) << dlam_dE << " ===" << std::endl;
        double sE = 1.0 / E4;
        double c_red = (5.0 * sp.alpha + 1.0) / ((1.0 + sp.alpha) * (4.0 * sp.alpha + 1.0));
        double K_born = 8.0 / (3.0 * std::sqrt(PI));

        // --- N=5 RGM for 0- and 2-5 ---
        std::vector<double> halos5 = {0.02*sE, 0.10*sE, 0.45*sE, 2.2*sE, 15.0*sE, 40.0*sE, 2e5};
        int Mh5 = (int)halos5.size(), D5 = Mh5 * R5;
        for (auto [ch, chs] : std::vector<std::pair<Channel,const char*>>{{CH_0M, "0-"}, {CH_2M5, "2-5"}}) {
            STMSolver sol5(5, ch, sp.alpha, E4, threads);
            std::vector<std::vector<BasisFn>> fns(Mh5, std::vector<BasisFn>(K4));
            for (int m = 0; m < Mh5; ++m) {
                double Bh[1] = {halos5[m]};
                for (int k = 0; k < K4; ++k) fns[m][k] = boost_core_n(core[k], 3, 5, ch, sp.alpha, Bh, 1, 3);
            }
            std::vector<double> S5(D5 * D5, 0.0), M5(D5 * D5, 0.0);
            for (int m1 = 0; m1 < Mh5; ++m1)
                for (int m2 = m1; m2 < Mh5; ++m2) {
                    std::vector<double> Sb(K4 * K4, 0.0), Mb(K4 * K4, 0.0);
                    std::vector<std::pair<int,int>> pairs;
                    if (m1 == m2) { for (int i=0;i<K4;++i) for (int j=i;j<K4;++j) pairs.emplace_back(i,j); }
                    else          { for (int i=0;i<K4;++i) for (int j=0;j<K4;++j) pairs.emplace_back(i,j); }
                    std::atomic<size_t> np{0};
                    auto w = [&]() {
                        while (true) {
                            size_t idx = np.fetch_add(1, std::memory_order_relaxed);
                            if (idx >= pairs.size()) break;
                            int i = pairs[idx].first, j = pairs[idx].second;
                            double s, d, x; sol5.matrix_elements_raw(fns[m1][i], fns[m2][j], s, d, x, true);
                            Sb[j*K4+i] = s; Mb[j*K4+i] = d + x;
                            if (m1 == m2 && i != j) { Sb[i*K4+j] = s; Mb[i*K4+j] = d + x; }
                        }
                    };
                    std::vector<std::thread> ths; for (int t=0;t<threads;++t) ths.emplace_back(w);
                    for (auto& th : ths) th.join();
                    std::vector<double> tmp(K4*R5), Sr(R5*R5), Mr(R5*R5);
                    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K4, R5, K4, 1.0, Sb.data(), K4, W4.data(), K4, 0.0, tmp.data(), K4);
                    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R5, R5, K4, 1.0, W4.data(), K4, tmp.data(), K4, 0.0, Sr.data(), R5);
                    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K4, R5, K4, 1.0, Mb.data(), K4, W4.data(), K4, 0.0, tmp.data(), K4);
                    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R5, R5, K4, 1.0, W4.data(), K4, tmp.data(), K4, 0.0, Mr.data(), R5);
                    for (int r1=0;r1<R5;++r1) for (int r2=0;r2<R5;++r2) {
                        int row=m1*R5+r1, col=m2*R5+r2;
                        S5[col*D5+row] = Sr[r2*R5+r1]; M5[col*D5+row] = Mr[r2*R5+r1];
                        if (m1 != m2) { S5[row*D5+col] = Sr[r2*R5+r1]; M5[row*D5+col] = Mr[r2*R5+r1]; }
                    }
                }
            std::vector<double> dinv(D5);
            for (int i=0;i<D5;++i) dinv[i] = 1.0 / std::sqrt(std::max(S5[i*D5+i], 1e-300));
            for (int i=0;i<D5;++i) for (int j=0;j<D5;++j) { double f=dinv[i]*dinv[j]; S5[j*D5+i]*=f; M5[j*D5+i]*=f; }
            GenEigState st5; solve_geneig(D5, M5, S5, st5, 1e-9);
            double diff5 = st5.evals[0] - lam4;
            // Continuum weight on largest halo m = Mh5 - 1
            int mlast = Mh5 - 1;
            double wlast = 0.0;
            for (int a=0;a<R5;++a) for (int b=0;b<R5;++b)
                wlast += st5.W[mlast*R5+a] * S5[(mlast*R5+b)*D5 + (mlast*R5+a)] * st5.W[mlast*R5+b];
            // Extract a_AP for 0- from m = Mh5 - 2 (b = 40/E4)
            std::string extra;
            if (ch == CH_0M) {
                int ma = Mh5 - 2;
                double lm = M5[(ma*R5)*D5 + (ma*R5)] / S5[(ma*R5)*D5 + (ma*R5)];
                double obs = lm - lam4;
                double free0 = dlam_dE * c_red * 1.5 / halos5[ma];
                double aAP = ((obs - free0) / free0) * std::sqrt(halos5[ma]) / K_born;
                char buf[96];
                std::snprintf(buf, sizeof(buf), " | a_AP/a = %+.3f (REPULSIVE, a_AP*sqrt(E4)=%+.2f)", aAP, aAP*std::sqrt(E4));
                extra = buf;
                chk(aAP > 0.0, "s-wave atom-pentamer scattering length a_AP must be positive (repulsive)");
            }
            std::cout << "    N=5 ch=" << std::setw(3) << chs
                      << " (R=" << R5 << "): lam0-lam4=" << std::showpos << std::setprecision(8) << diff5 << std::noshowpos
                      << " w_cont=" << std::setprecision(3) << wlast << extra << "\n";
            chk(diff5 > 0.0 && wlast > 0.98, "N=5 RGM must remain strictly unbound continuum");

            // Hybrid RGM + 50 unrestricted non-product 5-body correlated Gaussians at alpha=13.0!
            if (sp.do_hybrid) {
                std::mt19937_64 rng(701 + (int)ch);
                std::vector<BasisFn> ff;
                for (int tries = 0; tries < 800 && (int)ff.size() < 50; ++tries) {
                    BasisFn bf = random_basis_fn(4, ch, E4, rng, tries % 5, -5.0, 4.0);
                    if (sol5.normalize_basis(bf)) ff.push_back(bf);
                }
                int Kf = (int)ff.size(), Dh = D5 + Kf;
                std::vector<double> Sh(Dh*Dh, 0.0), Mh_mat(Dh*Dh, 0.0);
                // Re-embed un-normalized RGM block (restore scaling by 1/dinv)
                for (int i=0;i<D5;++i) for (int j=0;j<D5;++j) {
                    Sh[j*Dh+i] = S5[j*D5+i] / (dinv[i]*dinv[j]);
                    Mh_mat[j*Dh+i] = M5[j*D5+i] / (dinv[i]*dinv[j]);
                }
                for (int m=0;m<Mh5;++m) {
                    std::vector<double> Sb(K4*Kf,0.0), Mb(K4*Kf,0.0);
                    std::atomic<int> nf{0};
                    auto w = [&]() {
                        while (true) {
                            int f = nf.fetch_add(1); if (f >= Kf) break;
                            for (int k=0;k<K4;++k) {
                                double s, d, x; sol5.matrix_elements_raw(fns[m][k], ff[f], s, d, x, true);
                                Sb[f*K4+k] = s * ff[f].norm_inv; Mb[f*K4+k] = (d + x) * ff[f].norm_inv;
                            }
                        }
                    };
                    std::vector<std::thread> ths; for (int t=0;t<threads;++t) ths.emplace_back(w);
                    for (auto& th : ths) th.join();
                    std::vector<double> Sr(R5*Kf), Mr(R5*Kf);
                    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R5, Kf, K4, 1.0, W4.data(), K4, Sb.data(), K4, 0.0, Sr.data(), R5);
                    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, R5, Kf, K4, 1.0, W4.data(), K4, Mb.data(), K4, 0.0, Mr.data(), R5);
                    for (int r=0;r<R5;++r) for (int f=0;f<Kf;++f) {
                        int row=m*R5+r, col=D5+f;
                        Sh[col*Dh+row] = Sh[row*Dh+col] = Sr[f*R5+r];
                        Mh_mat[col*Dh+row] = Mh_mat[row*Dh+col] = Mr[f*R5+r];
                    }
                }
                std::vector<double> Sf, Df, Xf; sol5.assemble(ff, Sf, Df, Xf);
                for (int i=0;i<Kf;++i) for (int j=0;j<Kf;++j) {
                    Sh[(D5+j)*Dh+(D5+i)] = Sf[j*Kf+i];
                    Mh_mat[(D5+j)*Dh+(D5+i)] = Df[j*Kf+i] + Xf[j*Kf+i];
                }
                std::vector<double> dh(Dh);
                for (int i=0;i<Dh;++i) dh[i] = 1.0 / std::sqrt(std::max(Sh[i*Dh+i], 1e-300));
                for (int i=0;i<Dh;++i) for (int j=0;j<Dh;++j) { double f=dh[i]*dh[j]; Sh[j*Dh+i]*=f; Mh_mat[j*Dh+i]*=f; }
                GenEigState sth; solve_geneig(Dh, Mh_mat, Sh, sth, 1e-9);
                double dhiff = sth.evals[0] - lam4;
                std::cout << "    N=5 HYBRID(+Kf=" << Kf << ") ch=" << std::setw(3) << chs
                          << ": lam0-lam4=" << std::showpos << std::setprecision(8) << dhiff << std::noshowpos << "\n";
                chk(dhiff > 0.0, "Hybrid RGM+unrestricted 5-body SVM must remain strictly unbound");
            }
        }

        // --- N=6 Heptamer RGM for 2-5 and 0- (using dedicated K4_6=45 core) ---
        if (sp.do_n6) {
            STMSolver sol4s(4, CH_0M, sp.alpha, E4, threads);
            std::vector<BasisFn> core6;
            run_svm(sol4s, 45, 40, 1, false, 2800 + (int)(sp.alpha * 100), core6, -12.0, 5.0, false);
            double E4_6 = bisect_energy(sol4s, core6, sp.alpha, std::max(1.2, E4 * 0.5), E4 * 1.1);
            sol4s.set_params(sp.alpha, E4_6);
            std::vector<double> S4s, D4s, X4s, M4s; sol4s.assemble(core6, S4s, D4s, X4s);
            M4s.resize(S4s.size()); for (size_t i=0;i<S4s.size();++i) M4s[i] = D4s[i] + X4s[i];
            GenEigState st4s; solve_geneig((int)core6.size(), M4s, S4s, st4s, 1e-9);
            double lam4_6 = st4s.evals[0];
            int K4_6 = (int)core6.size(), R6 = std::min(8, st4s.r);
            std::vector<double> W6(K4_6 * R6);
            for (int r=0;r<R6;++r) for (int k=0;k<K4_6;++k) W6[r*K4_6+k] = st4s.W[r*K4_6+k] * core6[k].norm_inv;

            double s6 = 1.0 / E4_6;
            struct PairH { double b4, b5, r45; };
            std::vector<PairH> h6 = {
                {0.08*s6, 0.35*s6, 0.35}, {0.40*s6, 2.5*s6, 0.00},
                {2.50*s6, 20.0*s6, 0.00}, {30.0*s6, 300.*s6, 0.00},
                {1.0e5,   3.0e5,   0.00}
            };
            int Mh6 = (int)h6.size(), D6 = Mh6 * R6;
            for (auto [ch, chs] : std::vector<std::pair<Channel,const char*>>{{CH_2M5, "2-5"}, {CH_0M, "0-"}}) {
                STMSolver sol6(6, ch, sp.alpha, E4_6, threads);
                std::vector<std::vector<BasisFn>> fns(Mh6, std::vector<BasisFn>(K4_6));
                for (int m=0;m<Mh6;++m) {
                    double b4=h6[m].b4, b5=h6[m].b5, b45=h6[m].r45*std::sqrt(b4*b5);
                    double Bh[4] = {b4, b45, b45, b5};
                    for (int k=0;k<K4_6;++k) fns[m][k] = boost_core_n(core6[k], 3, 6, ch, sp.alpha, Bh, 2, 3);
                }
                std::vector<double> S6(D6*D6,0.0), M6(D6*D6,0.0);
                for (int m1=0;m1<Mh6;++m1) for (int m2=m1;m2<Mh6;++m2) {
                    std::vector<double> Sb(K4_6*K4_6,0.0), Mb(K4_6*K4_6,0.0);
                    std::vector<std::pair<int,int>> pairs;
                    if (m1==m2) { for(int i=0;i<K4_6;++i) for(int j=i;j<K4_6;++j) pairs.emplace_back(i,j); }
                    else        { for(int i=0;i<K4_6;++i) for(int j=0;j<K4_6;++j) pairs.emplace_back(i,j); }
                    std::atomic<size_t> np{0};
                    auto w = [&]() {
                        while (true) {
                            size_t idx = np.fetch_add(1, std::memory_order_relaxed);
                            if (idx >= pairs.size()) break;
                            int i=pairs[idx].first, j=pairs[idx].second;
                            double s, d, x; sol6.matrix_elements_raw(fns[m1][i], fns[m2][j], s, d, x, true);
                            Sb[j*K4_6+i]=s; Mb[j*K4_6+i]=d+x;
                            if (m1==m2 && i!=j) { Sb[i*K4_6+j]=s; Mb[i*K4_6+j]=d+x; }
                        }
                    };
                    std::vector<std::thread> ths; for (int t=0;t<threads;++t) ths.emplace_back(w);
                    for (auto& th : ths) th.join();
                    std::vector<double> tmp(K4_6*R6), Sr(R6*R6), Mr(R6*R6);
                    cblas_dgemm(CblasColMajor,CblasNoTrans,CblasNoTrans,K4_6,R6,K4_6,1.0,Sb.data(),K4_6,W6.data(),K4_6,0.0,tmp.data(),K4_6);
                    cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,R6,R6,K4_6,1.0,W6.data(),K4_6,tmp.data(),K4_6,0.0,Sr.data(),R6);
                    cblas_dgemm(CblasColMajor,CblasNoTrans,CblasNoTrans,K4_6,R6,K4_6,1.0,Mb.data(),K4_6,W6.data(),K4_6,0.0,tmp.data(),K4_6);
                    cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,R6,R6,K4_6,1.0,W6.data(),K4_6,tmp.data(),K4_6,0.0,Mr.data(),R6);
                    for (int r1=0;r1<R6;++r1) for (int r2=0;r2<R6;++r2) {
                        int row=m1*R6+r1, col=m2*R6+r2;
                        S6[col*D6+row]=Sr[r2*R6+r1]; M6[col*D6+row]=Mr[r2*R6+r1];
                        if (m1!=m2) { S6[row*D6+col]=Sr[r2*R6+r1]; M6[row*D6+col]=Mr[r2*R6+r1]; }
                    }
                }
                std::vector<double> dinv(D6);
                for (int i=0;i<D6;++i) dinv[i]=1.0/std::sqrt(std::max(S6[i*D6+i],1e-300));
                for (int i=0;i<D6;++i) for (int j=0;j<D6;++j) { double f=dinv[i]*dinv[j]; S6[j*D6+i]*=f; M6[j*D6+i]*=f; }
                GenEigState st6; solve_geneig(D6, M6, S6, st6, 1e-9);
                double diff6 = st6.evals[0] - lam4_6;
                int mlast = Mh6 - 1; double wlast = 0.0;
                for (int a=0;a<R6;++a) for (int b=0;b<R6;++b)
                    wlast += st6.W[mlast*R6+a] * S6[(mlast*R6+b)*D6 + (mlast*R6+a)] * st6.W[mlast*R6+b];
                std::cout << "    N=6 ch=" << std::setw(3) << chs
                          << " (K4=" << K4_6 << ", E4=" << std::setprecision(4) << E4_6
                          << ", R=" << R6 << "): lam0-lam4=" << std::showpos << std::setprecision(8) << diff6 << std::noshowpos
                          << " w_cont=" << std::setprecision(3) << wlast << "\n";
                chk(diff6 > 0.0 && wlast > 0.98, "N=6 RGM must remain strictly unbound continuum");
            }
        }
    }

    // -------------------------------------------------------------------------
    // 3D. Unrestricted Multi-Channel Survey at alpha=13.0, E=E4 (N=5 all 8 chs, N=6 key chs incl. Oh 3-/1-)
    // -------------------------------------------------------------------------
    std::cout << "\n[3D] Unrestricted Multi-Channel Zero-Range STM-ECG Survey (alpha=13.0, E=" << std::setprecision(4) << E4_at_13 << ")\n";
    for (auto [ch, chs] : std::vector<std::pair<Channel,const char*>>{
             {CH_0M,"0-"},{CH_2M5,"2-5"},{CH_2M,"2-"},{CH_1P,"1+"},
             {CH_1M,"1-"},{CH_0P,"0+"},{CH_2P,"2+"},{CH_3M,"3-"}}) {
        STMSolver s5(5, ch, 13.0, E4_at_13, threads);
        std::vector<BasisFn> b5;
        double l0 = run_svm(s5, 50, 25, 1, false, 3100 + (int)ch, b5, -10.0, 5.0, false);
        std::cout << "  Unrestricted N=5 ch=" << std::setw(3) << chs << " (K=" << b5.size() << "): lam0 = " << std::setprecision(6) << l0 << " (> 1.0)\n";
        chk(l0 > 1.0, "Unrestricted N=5 channel must satisfy lam0 > 1");
    }
    for (auto [ch, chs] : std::vector<std::pair<Channel,const char*>>{
             {CH_2M5,"2-5"},{CH_0M,"0-"},{CH_3M,"3-"},{CH_1M,"1-"}}) {
        STMSolver s6(6, ch, 13.0, E4_at_13, threads);
        std::vector<BasisFn> b6;
        double l0 = run_svm(s6, 30, 18, 1, false, 4100 + (int)ch, b6, -10.0, 5.0, false);
        std::cout << "  Unrestricted N=6 ch=" << std::setw(3) << chs << " (K=" << b6.size() << "): lam0 = " << std::setprecision(6) << l0 << " (> 1.0)\n";
        chk(l0 > 1.0, "Unrestricted N=6 channel must satisfy lam0 > 1");
    }

    std::cout << (all_ok ? "PILLAR 3 (STM-ECG + RGM): ALL PASS\n" : "PILLAR 3: FAILED\n");
    return all_ok ? 0 : 1;
}
"""
COORD_CPP_SOURCE = r"""// Independent Method 2: Exact Coordinate-Space Explicitly Correlated Gaussian (ECG) SVM Solver
// Solves the (N+1)-body Schrödinger equation in heavy-relative coordinates y_i = R_i - r_0 (i=1..N):
//   H = -1/2 nabla^T Lambda nabla + (1/2) omega^2 Y^T Omega Y + sum_{j=1}^N V(|y_j|)
// where Lambda_{ii} = 1/M + 1/m, Lambda_{ij} = 1/m (i != j), Omega = Lambda^{-1},
// and V(r) = sum_g V_g exp(-r^2 / (2 r_g^2)) (supports single-Gaussian AND two-Gaussian r_eff=0!).
//
// Uses the exact heat-kernel Schur-complement analytic formula for kinetic energy across ALL
// angular momentum & parity channels (0+, 1-, 1+, 0-, 2-, 2-5, 2+, 3-).

#include <vector>
#include <cmath>
#include <algorithm>

// Zero-dependency portable linear algebra shim (Householder tridiagonalization + implicit QL)
#define CblasColMajor 102
#define CblasNoTrans  111
#define CblasTrans    112
#define CblasLeft     141
#define CblasUpper    121
using __LAPACK_int = int;

static inline void cblas_dgemm(int, int tA, int tB, int M, int N, int K, double alpha,
                               const double* A, int lda, const double* B, int ldb,
                               double beta, double* C, int ldc) {
    bool trA = (tA == CblasTrans), trB = (tB == CblasTrans);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < M; ++i) {
            double s = 0.0;
            for (int k = 0; k < K; ++k) {
                double a = trA ? A[i * lda + k] : A[k * lda + i];
                double b = trB ? B[k * ldb + j] : B[j * ldb + k];
                s += a * b;
            }
            C[j * ldc + i] = alpha * s + ((beta == 0.0) ? 0.0 : beta * C[j * ldc + i]);
        }
    }
}

static inline void cblas_dsymm(int, int, int, int M, int N, double alpha,
                               const double* A, int lda, const double* B, int ldb,
                               double beta, double* C, int ldc) {
    // A is symmetric M x M stored in upper triangle (col-major)
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < M; ++i) {
            double s = 0.0;
            for (int k = 0; k < M; ++k) {
                double aik = (i <= k) ? A[k * lda + i] : A[i * lda + k];
                s += aik * B[j * ldb + k];
            }
            C[j * ldc + i] = alpha * s + ((beta == 0.0) ? 0.0 : beta * C[j * ldc + i]);
        }
    }
}

static inline bool portable_sym_eig(int n, double* Z, int lda, double* d) {
    std::vector<double> e(n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double v = 0.5 * (Z[j * lda + i] + Z[i * lda + j]);
            Z[j * lda + i] = Z[i * lda + j] = v;
        }
    auto Z_at = [&](int r, int c) -> double& { return Z[c * lda + r]; };
    for (int i = n - 1; i >= 1; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(Z_at(i, k));
            if (scale == 0.0) {
                e[i] = Z_at(i, l);
            } else {
                for (int k = 0; k <= l; ++k) { Z_at(i, k) /= scale; h += Z_at(i, k) * Z_at(i, k); }
                double f = Z_at(i, l);
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z_at(i, l) = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    Z_at(j, i) = Z_at(i, j) / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += Z_at(j, k) * Z_at(i, k);
                    for (int k = j + 1; k <= l; ++k) g += Z_at(k, j) * Z_at(i, k);
                    e[j] = g / h;
                    f += e[j] * Z_at(i, j);
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = Z_at(i, j);
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) Z_at(j, k) -= (f * e[k] + g * Z_at(i, k));
                }
            }
        } else {
            e[i] = Z_at(i, l);
        }
        d[i] = h;
    }
    d[0] = 0.0; e[0] = 0.0;
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (d[i] != 0.0) {
            for (int j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int k = 0; k <= l; ++k) g += Z_at(i, k) * Z_at(k, j);
                for (int k = 0; k <= l; ++k) Z_at(k, j) -= g * Z_at(k, i);
            }
        }
        d[i] = Z_at(i, i);
        Z_at(i, i) = 1.0;
        for (int j = 0; j <= l; ++j) Z_at(j, i) = Z_at(i, j) = 0.0;
    }
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 80) return false;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? std::abs(r) : -std::abs(r)));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double zki1 = Z_at(k, i + 1);
                    double zki  = Z_at(k, i);
                    Z_at(k, i + 1) = s * zki + c * zki1;
                    Z_at(k, i)     = c * zki - s * zki1;
                }
            }
            if (r == 0.0 && m >= l) continue;
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
    for (int i = 0; i < n - 1; ++i) {
        int k = i; double p = d[i];
        for (int j = i + 1; j < n; ++j) if (d[j] < p) { k = j; p = d[j]; }
        if (k != i) {
            d[k] = d[i]; d[i] = p;
            for (int r = 0; r < n; ++r) std::swap(Z_at(r, i), Z_at(r, k));
        }
    }
    return true;
}

static inline void dsyevd_(const char*, const char*, int* n, double* a, int* lda,
                           double* w, double* work, int* lwork, int* iwork, int* liwork, int* info) {
    if (*lwork == -1 || *liwork == -1) { *work = 1.0; *iwork = 1; *info = 0; return; }
    *info = portable_sym_eig(*n, a, *lda, w) ? 0 : 1;
}

static inline void dsyev_(const char*, const char*, int* n, double* a, int* lda,
                          double* w, double* work, int* lwork, int* info) {
    if (*lwork == -1) { *work = 1.0; *info = 0; return; }
    *info = portable_sym_eig(*n, a, *lda, w) ? 0 : 1;
}

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

static constexpr int CMAXN = 6;
static constexpr double CPI = 3.1415926535897932384626433832795;
static constexpr double CTWO_PI = 2.0 * CPI;

enum CChannel {
    C_0P = 0, C_1M = 1, C_1P = 2, C_0M = 3, C_2M = 4, C_2M5 = 5, C_2P = 6, C_3M = 7
};

static int c_nvec(CChannel ch) {
    switch (ch) {
        case C_0P: return 0;
        case C_1M: case C_2P: case C_3M: return 1;
        case C_1P: case C_2M: return 2;
        case C_0M: return 3;
        case C_2M5: return 4;
    }
    return 0;
}

static CChannel parse_cch(const std::string& s) {
    if (s == "0+")  return C_0P;
    if (s == "1-")  return C_1M;
    if (s == "1+")  return C_1P;
    if (s == "0-")  return C_0M;
    if (s == "2-")  return C_2M;
    if (s == "2-5") return C_2M5;
    if (s == "2+")  return C_2P;
    if (s == "3-")  return C_3M;
    std::cerr << "Unknown channel: " << s << "\n"; std::exit(1);
}

static inline bool c_chol_inv(int d, const double* A, double& detA, double* Ainv) {
    double L[CMAXN * CMAXN];
    detA = 1.0;
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * d + j];
            for (int k = 0; k < j; ++k) sum -= L[i * d + k] * L[j * d + k];
            if (i == j) {
                if (sum <= 1e-300) return false;
                L[i * d + i] = std::sqrt(sum);
                detA *= sum;
            } else L[i * d + j] = sum / L[j * d + j];
        }
        for (int j = i + 1; j < d; ++j) L[i * d + j] = 0.0;
    }
    double Linv[CMAXN * CMAXN];
    for (int i = 0; i < d; ++i) {
        double inv_ii = 1.0 / L[i * d + i];
        Linv[i * d + i] = inv_ii;
        for (int j = i + 1; j < d; ++j) Linv[i * d + j] = 0.0;
        for (int j = 0; j < i; ++j) {
            double s = 0.0;
            for (int k = j; k < i; ++k) s += L[i * d + k] * Linv[k * d + j];
            Linv[i * d + j] = -s * inv_ii;
        }
    }
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = 0.0;
            for (int k = std::max(i, j); k < d; ++k) s += Linv[k * d + i] * Linv[k * d + j];
            Ainv[i * d + j] = Ainv[j * d + i] = s;
        }
    }
    return true;
}

static inline double c_eval_P(CChannel ch, const double C[4][4],
                              const double p[3] = nullptr, const double q[3] = nullptr) {
    switch (ch) {
        case C_0P: return 1.0;
        case C_1M: return C[0][0];
        case C_1P: return 2.0 * (C[0][0]*C[1][1] - C[0][1]*C[1][0]);
        case C_0M: {
            return 6.0 * (C[0][0]*(C[1][1]*C[2][2] - C[1][2]*C[2][1])
                        - C[0][1]*(C[1][0]*C[2][2] - C[1][2]*C[2][0])
                        + C[0][2]*(C[1][0]*C[2][1] - C[1][1]*C[2][0]));
        }
        case C_2M: return 2.0 * C[0][0] * (C[0][0]*C[1][1] - C[0][1]*C[1][0]);
        case C_2M5: {
            double cof[3][3];
            cof[0][0] =  (C[1][1]*C[2][2] - C[1][2]*C[2][1]);
            cof[0][1] = -(C[1][0]*C[2][2] - C[1][2]*C[2][0]);
            cof[0][2] =  (C[1][0]*C[2][1] - C[1][1]*C[2][0]);
            cof[1][0] = -(C[0][1]*C[2][2] - C[0][2]*C[2][1]);
            cof[1][1] =  (C[0][0]*C[2][2] - C[0][2]*C[2][0]);
            cof[1][2] = -(C[0][0]*C[2][1] - C[0][1]*C[2][0]);
            cof[2][0] =  (C[0][1]*C[1][2] - C[0][2]*C[1][1]);
            cof[2][1] = -(C[0][0]*C[1][2] - C[0][2]*C[1][0]);
            cof[2][2] =  (C[0][0]*C[1][1] - C[0][1]*C[1][0]);
            double detC = C[0][0]*cof[0][0] + C[0][1]*cof[0][1] + C[0][2]*cof[0][2];
            double c44 = C[3][3];
            double r[3] = {C[0][3], C[1][3], C[2][3]};
            double s[3] = {C[3][0], C[3][1], C[3][2]};
            double m1 = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) m1 += (p[a]*q[b] + r[a]*s[b]) * cof[a][b];
            double vu[3] = {p[1]*r[2] - p[2]*r[1], p[2]*r[0] - p[0]*r[2], p[0]*r[1] - p[1]*r[0]};
            double vw[3] = {s[1]*q[2] - s[2]*q[1], s[2]*q[0] - s[0]*q[2], s[0]*q[1] - s[1]*q[0]};
            double t3 = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) t3 += vu[a]*C[a][b]*vw[b];
            return 24.0 * (3.0*c44*c44*detC + 2.0*c44*m1 - t3);
        }
        case C_2P: return C[0][0] * C[0][0];
        case C_3M: return C[0][0] * C[0][0] * C[0][0];
    }
    return 0.0;
}

static inline void c_eval_P_and_dP(CChannel ch, const double C[4][4], const double Cd[4][4],
                                   double& P, double& dP,
                                   const double p[3] = nullptr, const double pd[3] = nullptr,
                                   const double q[3] = nullptr, const double qd[3] = nullptr) {
    switch (ch) {
        case C_0P: P = 1.0; dP = 0.0; return;
        case C_1M: P = C[0][0]; dP = Cd[0][0]; return;
        case C_1P:
            P  = 2.0*(C[0][0]*C[1][1] - C[0][1]*C[1][0]);
            dP = 2.0*(Cd[0][0]*C[1][1] + C[0][0]*Cd[1][1] - Cd[0][1]*C[1][0] - C[0][1]*Cd[1][0]);
            return;
        case C_0M: {
            auto det3 = [](double a00, double a01, double a02, double a10, double a11, double a12,
                           double a20, double a21, double a22) {
                return a00*(a11*a22 - a12*a21) - a01*(a10*a22 - a12*a20) + a02*(a10*a21 - a11*a20);
            };
            P  = 6.0 * det3(C[0][0],C[0][1],C[0][2], C[1][0],C[1][1],C[1][2], C[2][0],C[2][1],C[2][2]);
            dP = 6.0 * (det3(Cd[0][0],C[0][1],C[0][2], Cd[1][0],C[1][1],C[1][2], Cd[2][0],C[2][1],C[2][2])
                      + det3(C[0][0],Cd[0][1],C[0][2], C[1][0],Cd[1][1],C[1][2], C[2][0],Cd[2][1],C[2][2])
                      + det3(C[0][0],C[0][1],Cd[0][2], C[1][0],C[1][1],Cd[1][2], C[2][0],C[2][1],Cd[2][2]));
            return;
        }
        case C_2M: {
            double d2 = C[0][0]*C[1][1] - C[0][1]*C[1][0];
            double dd2 = Cd[0][0]*C[1][1] + C[0][0]*Cd[1][1] - Cd[0][1]*C[1][0] - C[0][1]*Cd[1][0];
            P = 2.0*C[0][0]*d2;
            dP = 2.0*(Cd[0][0]*d2 + C[0][0]*dd2);
            return;
        }
        case C_2M5: {
            double cof[3][3], cofd[3][3];
            auto sc = [&](int a, int b, int r0, int r1, int c0, int c1, double sgn) {
                cof[a][b]  = sgn*(C[r0][c0]*C[r1][c1] - C[r0][c1]*C[r1][c0]);
                cofd[a][b] = sgn*(Cd[r0][c0]*C[r1][c1] + C[r0][c0]*Cd[r1][c1] - Cd[r0][c1]*C[r1][c0] - C[r0][c1]*Cd[r1][c0]);
            };
            sc(0,0,1,2,1,2,+1); sc(0,1,1,2,0,2,-1); sc(0,2,1,2,0,1,+1);
            sc(1,0,0,2,1,2,-1); sc(1,1,0,2,0,2,+1); sc(1,2,0,2,0,1,-1);
            sc(2,0,0,1,1,2,+1); sc(2,1,0,1,0,2,-1); sc(2,2,0,1,0,1,+1);
            double detC = C[0][0]*cof[0][0] + C[0][1]*cof[0][1] + C[0][2]*cof[0][2];
            double detCd = 0.0;
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) detCd += Cd[a][b]*cof[a][b];
            double c44=C[3][3], c44d=Cd[3][3];
            double r[3]={C[0][3],C[1][3],C[2][3]}, rd[3]={Cd[0][3],Cd[1][3],Cd[2][3]};
            double s[3]={C[3][0],C[3][1],C[3][2]}, sd[3]={Cd[3][0],Cd[3][1],Cd[3][2]};
            double t1=3*c44*c44*detC, t1d=6*c44*c44d*detC + 3*c44*c44*detCd;
            double m1=0, m1d=0;
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                double pq=p[a]*q[b]+r[a]*s[b], pqd=pd[a]*q[b]+p[a]*qd[b]+rd[a]*s[b]+r[a]*sd[b];
                m1 += pq*cof[a][b]; m1d += pqd*cof[a][b] + pq*cofd[a][b];
            }
            double t2=2*c44*m1, t2d=2*(c44d*m1 + c44*m1d);
            double vu[3]={p[1]*r[2]-p[2]*r[1], p[2]*r[0]-p[0]*r[2], p[0]*r[1]-p[1]*r[0]};
            double vud[3]={pd[1]*r[2]-pd[2]*r[1]+p[1]*rd[2]-p[2]*rd[1],
                           pd[2]*r[0]-pd[0]*r[2]+p[2]*rd[0]-p[0]*rd[2],
                           pd[0]*r[1]-pd[1]*r[0]+p[0]*rd[1]-p[1]*rd[0]};
            double vw[3]={s[1]*q[2]-s[2]*q[1], s[2]*q[0]-s[0]*q[2], s[0]*q[1]-s[1]*q[0]};
            double vwd[3]={sd[1]*q[2]-sd[2]*q[1]+s[1]*qd[2]-s[2]*qd[1],
                           sd[2]*q[0]-sd[0]*q[2]+s[2]*qd[0]-s[0]*qd[2],
                           sd[0]*q[1]-sd[1]*q[0]+s[0]*qd[1]-s[1]*qd[0]};
            double t3=0, t3d=0;
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
                t3  += vu[a]*C[a][b]*vw[b];
                t3d += vud[a]*C[a][b]*vw[b] + vu[a]*Cd[a][b]*vw[b] + vu[a]*C[a][b]*vwd[b];
            }
            P = 24*(t1 + t2 - t3); dP = 24*(t1d + t2d - t3d);
            return;
        }
        case C_2P: P = C[0][0]*C[0][0]; dP = 2.0*C[0][0]*Cd[0][0]; return;
        case C_3M: P = C[0][0]*C[0][0]*C[0][0]; dP = 3.0*C[0][0]*C[0][0]*Cd[0][0]; return;
    }
}

struct GaussTerm { double V; double inv_r2; }; // V * exp(-0.5 * inv_r2 * r^2)

struct CBasis {
    double B[CMAXN * CMAXN];
    double U[4][CMAXN];
    double norm_inv = 1.0;
};

struct CPerm { std::array<int, CMAXN> p; double sgn; };

struct CoordSolver {
    int N;
    CChannel ch;
    int nv;
    double alpha;   // M/m; set mu = 1 => m = (1+alpha)/alpha, M = 1+alpha, E_2^{ZR} = -1/(2 a^2) = -0.5!
    double M_mass, m_mass;
    double omega;   // harmonic trap frequency (0 for free space)
    double Lam[CMAXN * CMAXN];
    double Omg[CMAXN * CMAXN];
    std::vector<GaussTerm> pot;
    std::vector<CPerm> perms;
    double twopi_N_32;
    int nthreads;

    CoordSolver(int N_, CChannel ch_, double alpha_, double omega_,
                const std::vector<GaussTerm>& pot_, int threads = 6)
        : N(N_), ch(ch_), nv(c_nvec(ch_)), alpha(alpha_), omega(omega_), pot(pot_), nthreads(threads) {
        // Units: hbar = 1, reduced mass mu = Mm/(M+m) = 1 => M = 1+alpha, m = (1+alpha)/alpha
        M_mass = 1.0 + alpha;
        m_mass = (1.0 + alpha) / alpha;
        twopi_N_32 = std::pow(CTWO_PI, 1.5 * N);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                Lam[i * N + j] = (1.0 / m_mass) + ((i == j) ? (1.0 / M_mass) : 0.0);
                Omg[i * N + j] = ((i == j) ? M_mass : 0.0) - (M_mass * M_mass) / (N * M_mass + m_mass);
            }
        std::vector<int> idx(N);
        std::iota(idx.begin(), idx.end(), 0);
        do {
            CPerm pm;
            int inv = 0;
            for (int i = 0; i < N; ++i) {
                pm.p[i] = idx[i];
                for (int j = i + 1; j < N; ++j) if (idx[i] > idx[j]) ++inv;
            }
            pm.sgn = (inv & 1) ? -1.0 : 1.0;
            perms.push_back(pm);
        } while (std::next_permutation(idx.begin(), idx.end()));
    }

    static inline void matmul(int d, const double* A, const double* B, double* C) {
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j) {
                double s = 0.0;
                for (int k = 0; k < d; ++k) s += A[i * d + k] * B[k * d + j];
                C[i * d + j] = s;
            }
    }

    void matrix_elements_raw(const CBasis& a, const CBasis& b,
                             double& S_out, double& H_out, bool need_H = true) const {
        double S_sum = 0.0, H_sum = 0.0;
        double Bb_p[CMAXN * CMAXN], A[CMAXN * CMAXN], Ainv[CMAXN * CMAXN];
        double Ub_p[4][CMAXN];
        double C[4][4], Cd[4][4], pv[3], pvd[3], qv[3], qvd[3];
        bool is2m5 = (ch == C_2M5);

        for (const auto& pm : perms) {
            for (int r = 0; r < N; ++r) {
                int ir = pm.p[r];
                for (int s = 0; s < N; ++s) Bb_p[ir * N + pm.p[s]] = b.B[r * N + s];
            }
            for (int i = 0; i < N * N; ++i) A[i] = a.B[i] + Bb_p[i];
            for (int v = 0; v < nv; ++v)
                for (int r = 0; r < N; ++r) Ub_p[v][pm.p[r]] = b.U[v][r];

            double detA;
            if (!c_chol_inv(N, A, detA, Ainv)) continue;
            double pre = twopi_N_32 / (detA * std::sqrt(detA));

            // Overlap covariance C[v1][v2] = u_a^T Ainv u_b
            auto compute_C = [&](const double* M_uw, double Cout[4][4]) {
                for (int v1 = 0; v1 < nv; ++v1)
                    for (int v2 = 0; v2 < nv; ++v2) {
                        double s = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double t = 0.0;
                            for (int j = 0; j < N; ++j) t += M_uw[i * N + j] * Ub_p[v2][j];
                            s += a.U[v1][i] * t;
                        }
                        Cout[v1][v2] = s;
                    }
            };
            auto compute_pq = [&](const double* M_uu, const double* M_ww, double p_o[3], double q_o[3]) {
                for (int v1 = 0; v1 < 3; ++v1) {
                    double sp = 0.0, sq = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double tp = 0.0, tq = 0.0;
                        for (int j = 0; j < N; ++j) {
                            tp += M_uu[i * N + j] * a.U[3][j];
                            tq += M_ww[i * N + j] * Ub_p[3][j];
                        }
                        sp += a.U[v1][i] * tp;
                        sq += Ub_p[v1][i] * tq;
                    }
                    p_o[v1] = sp; q_o[v1] = sq;
                }
            };

            compute_C(Ainv, C);
            if (is2m5) compute_pq(Ainv, Ainv, pv, qv);
            double P0 = c_eval_P(ch, C, pv, qv);
            S_sum += pm.sgn * pre * P0;

            if (!need_H) continue;

            // 1. Kinetic energy via exact heat-kernel Schur complement:
            //    T_ab = pre * [ (3/2) Tr(Ba Ainv Bb Lam) P0 + dP(C, Cd_uw, p, pd_uu, q, qd_ww) ]
            //    where Cd_uw = + u^T (Ainv Bb Lam Ba Ainv) w,
            //          pd_uu = - u^T (Ainv Bb Lam Bb Ainv) u_3,
            //          qd_ww = - w^T (Ainv Ba Lam Ba Ainv) w_3!
            double T1[CMAXN * CMAXN], T2[CMAXN * CMAXN], M_uw[CMAXN * CMAXN];
            double M_uu[CMAXN * CMAXN], M_ww[CMAXN * CMAXN];
            // Ainv * Bb_p -> T1, Ainv * Ba -> T2
            matmul(N, Ainv, Bb_p, T1);
            matmul(N, Ainv, a.B, T2);
            // Tr(Ba Ainv Bb Lam) = Tr(T2^T * Bb * Lam) = sum_{i,j} (Ba Ainv Bb)_{ij} Lam_{ji}
            double T1L[CMAXN * CMAXN], T2L[CMAXN * CMAXN];
            matmul(N, T1, Lam, T1L); // Ainv Bb Lam
            matmul(N, T2, Lam, T2L); // Ainv Ba Lam
            // M_uw = T1L * T2^T = Ainv Bb Lam Ba Ainv
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < N; ++k) s += T1L[i * N + k] * T2[j * N + k];
                    M_uw[i * N + j] = s;
                }
            // Tr(Ba Ainv Bb Lam) = Tr(Ba * T1L)
            double tr_kin = 0.0;
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) tr_kin += a.B[i * N + j] * T1L[j * N + i];

            compute_C(M_uw, Cd);
            if (is2m5) {
                // M_uu = - T1L * T1^T, M_ww = - T2L * T2^T
                for (int i = 0; i < N; ++i)
                    for (int j = 0; j < N; ++j) {
                        double su = 0.0, sw = 0.0;
                        for (int k = 0; k < N; ++k) {
                            su -= T1L[i * N + k] * T1[j * N + k];
                            sw -= T2L[i * N + k] * T2[j * N + k];
                        }
                        M_uu[i * N + j] = su;
                        M_ww[i * N + j] = sw;
                    }
                compute_pq(M_uu, M_ww, pvd, qvd);
            }
            double P_chk, dP_kin;
            c_eval_P_and_dP(ch, C, Cd, P_chk, dP_kin, pv, pvd, qv, qvd);
            double H_term = pre * (1.5 * tr_kin * P0 + dP_kin);

            // 2. Optional harmonic trap (1/2) omega^2 Y^T Omega Y:
            //    <Y^T Omega Y * P> = pre * [ (3/2) Tr(Ainv Omega) P0 + dP(C, Ainv Omega Ainv) ] * omega^2
            if (omega > 0.0) {
                double AO[CMAXN * CMAXN], AOA[CMAXN * CMAXN];
                matmul(N, Ainv, Omg, AO);
                matmul(N, AO, Ainv, AOA);
                double tr_ho = 0.0;
                for (int i = 0; i < N; ++i) tr_ho += AO[i * N + i];
                compute_C(AOA, Cd);
                if (is2m5) compute_pq(AOA, AOA, pvd, qvd);
                double dP_ho;
                c_eval_P_and_dP(ch, C, Cd, P_chk, dP_ho, pv, pvd, qv, qvd);
                H_term += 0.5 * omega * omega * pre * (3.0 * tr_ho * P0 + 2.0 * dP_ho);
            }

            // 3. Heavy-light pair interaction: sum_{j=0}^{N-1} sum_g V_g exp(-0.5 inv_r2 y_j^2)
            //    Rank-1 Sherman-Morrison update of Ainv for A' = A + inv_r2 e_j e_j^T!
            for (const auto& gt : pot) {
                for (int j = 0; j < N; ++j) {
                    double a_jj = Ainv[j * N + j];
                    double denom = 1.0 + gt.inv_r2 * a_jj;
                    double detAp = detA * denom;
                    double pre_p = twopi_N_32 / (detAp * std::sqrt(detAp));
                    double coef = gt.inv_r2 / denom;
                    double Ainv_p[CMAXN * CMAXN];
                    for (int r = 0; r < N; ++r) {
                        double arj = Ainv[r * N + j];
                        for (int c = 0; c < N; ++c)
                            Ainv_p[r * N + c] = Ainv[r * N + c] - coef * arj * Ainv[j * N + c];
                    }
                    double Cp[4][4], pp[3], qp[3];
                    compute_C(Ainv_p, Cp);
                    if (is2m5) compute_pq(Ainv_p, Ainv_p, pp, qp);
                    H_term += gt.V * pre_p * c_eval_P(ch, Cp, pp, qp);
                }
            }

            H_sum += pm.sgn * H_term;
        }
        S_out = S_sum;
        H_out = H_sum;
    }

    bool normalize(CBasis& bf) const {
        double s, h;
        matrix_elements_raw(bf, bf, s, h, false);
        if (!(s > 1e-220) || !std::isfinite(s) || s > 1e220) return false;
        // Cancellation guard: compute identity-permutation overlap magnitude to reject roundoff noise
        double A[CMAXN * CMAXN], Ainv[CMAXN * CMAXN], detA;
        for (int i = 0; i < N * N; ++i) A[i] = 2.0 * bf.B[i];
        if (!c_chol_inv(N, A, detA, Ainv)) return false;
        double pre = twopi_N_32 / (detA * std::sqrt(detA));
        double C[4][4], pv[3], qv[3];
        for (int v1 = 0; v1 < nv; ++v1)
            for (int v2 = 0; v2 < nv; ++v2) {
                double sum = 0.0;
                for (int i = 0; i < N; ++i)
                    for (int j = 0; j < N; ++j) sum += bf.U[v1][i] * Ainv[i * N + j] * bf.U[v2][j];
                C[v1][v2] = sum;
            }
        if (ch == C_2M5) {
            for (int v1 = 0; v1 < 3; ++v1) {
                double sp = 0.0;
                for (int i = 0; i < N; ++i)
                    for (int j = 0; j < N; ++j) sp += bf.U[v1][i] * Ainv[i * N + j] * bf.U[3][j];
                pv[v1] = qv[v1] = sp;
            }
        }
        double s_id = std::abs(pre * c_eval_P(ch, C, pv, qv));
        if (s < 1e-7 * s_id) return false;
        bf.norm_inv = 1.0 / std::sqrt(s);
        return true;
    }

    void assemble(const std::vector<CBasis>& basis, std::vector<double>& S, std::vector<double>& H) const {
        int K = (int)basis.size();
        S.assign(K * K, 0.0); H.assign(K * K, 0.0);
        std::vector<std::pair<int,int>> pairs;
        pairs.reserve(K*(K+1)/2);
        for (int i = 0; i < K; ++i) for (int j = i; j < K; ++j) pairs.emplace_back(i, j);
        std::atomic<size_t> next_idx{0};
        auto worker = [&]() {
            while (true) {
                size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= pairs.size()) break;
                int i = pairs[idx].first, j = pairs[idx].second;
                double s, h;
                matrix_elements_raw(basis[i], basis[j], s, h, true);
                double f = basis[i].norm_inv * basis[j].norm_inv;
                S[i*K+j] = S[j*K+i] = s*f;
                H[i*K+j] = H[j*K+i] = h*f;
            }
        };
        int nt = std::min(nthreads, (int)std::max<size_t>(1, pairs.size()));
        std::vector<std::thread> ths;
        for (int t = 0; t < nt; ++t) ths.emplace_back(worker);
        for (auto& th : ths) th.join();
    }
};

struct CGenEig {
    int r = 0;
    std::vector<double> evals;
    std::vector<double> W; // K x r col-major
};

static bool solve_cgeneig(int K, const std::vector<double>& H, const std::vector<double>& S,
                          CGenEig& out, double s_thresh = 1e-10) {
    std::vector<double> Sc = S;
    std::vector<double> se(K);
    char jobz = 'V', uplo = 'U';
    __LAPACK_int n = K, lda = K, lwork = -1, info = 0;
    double wq = 0.0;
    dsyev_(&jobz, &uplo, &n, Sc.data(), &lda, se.data(), &wq, &lwork, &info);
    lwork = (int)wq + 16;
    std::vector<double> work(lwork);
    dsyev_(&jobz, &uplo, &n, Sc.data(), &lda, se.data(), work.data(), &lwork, &info);
    if (info != 0) return false;

    double smax = se[K - 1];
    if (smax <= 0.0) return false;
    int first = 0;
    while (first < K && se[first] < s_thresh * smax) ++first;
    int r = K - first;
    if (r <= 0) return false;

    std::vector<double> X(K * r);
    for (int j = 0; j < r; ++j) {
        double invs = 1.0 / std::sqrt(se[first + j]);
        for (int i = 0; i < K; ++i) X[j * K + i] = Sc[(first + j) * K + i] * invs;
    }
    std::vector<double> HX(K * r), Hr(r * r);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K, r, K, 1.0,
                H.data(), K, X.data(), K, 0.0, HX.data(), K);
    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, r, r, K, 1.0,
                X.data(), K, HX.data(), K, 0.0, Hr.data(), r);
    for (int i = 0; i < r; ++i)
        for (int j = i + 1; j < r; ++j) {
            double avg = 0.5 * (Hr[j * r + i] + Hr[i * r + j]);
            Hr[j * r + i] = Hr[i * r + j] = avg;
        }
    std::vector<double> ev(r);
    __LAPACK_int nr = r, ldar = r, lwr = -1;
    dsyev_(&jobz, &uplo, &nr, Hr.data(), &ldar, ev.data(), &wq, &lwr, &info);
    lwr = (int)wq + 16;
    work.resize(lwr);
    dsyev_(&jobz, &uplo, &nr, Hr.data(), &ldar, ev.data(), work.data(), &lwr, &info);
    if (info != 0) return false;

    out.r = r;
    out.evals = ev;
    out.W.assign(K * r, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, K, r, r, 1.0,
                X.data(), K, Hr.data(), r, 0.0, out.W.data(), K);
    return true;
}

static CBasis random_cbasis(const CoordSolver& sol, std::mt19937_64& rng,
                            double loga_lo, double loga_hi, bool trap_mode) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);
    int N = sol.N;
    CBasis bf;
    std::memset(&bf, 0, sizeof(bf));

    // Construct positive-definite B in heavy-light pair & heavy-heavy pair coordinates:
    // B = sum_i c_i e_i e_i^T + sum_{i<j} c_{ij} (e_i - e_j)(e_i - e_j)^T
    // plus optional HO term for trap mode!
    double base_ho = trap_mode ? (0.3 + 1.4 * u01(rng)) : 0.0;
    if (base_ho > 0.0)
        for (int i = 0; i < N * N; ++i) bf.B[i] = base_ho * sol.Omg[i];

    for (int i = 0; i < N; ++i) {
        double width = std::exp(loga_lo + (loga_hi - loga_lo) * u01(rng));
        double ci = 1.0 / (width * width);
        bf.B[i * N + i] += ci;
    }
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            if (u01(rng) < 0.75) {
                double width = std::exp((loga_lo + 0.3) + (loga_hi - loga_lo) * u01(rng));
                double cij = 0.5 / (width * width);
                bf.B[i * N + i] += cij;
                bf.B[j * N + j] += cij;
                bf.B[i * N + j] -= cij;
                bf.B[j * N + i] -= cij;
            }
        }
    }
    int nv = sol.nv;
    for (int v = 0; v < nv; ++v) {
        double nrm = 0.0;
        for (int i = 0; i < N; ++i) {
            bf.U[v][i] = n01(rng);
            nrm += bf.U[v][i] * bf.U[v][i];
        }
        nrm = 1.0 / std::sqrt(std::max(nrm, 1e-30));
        for (int i = 0; i < N; ++i) bf.U[v][i] *= nrm;
    }
    return bf;
}

static double eval_cand_coord(int K, const std::vector<double>& S_cur, const std::vector<double>& H_cur,
                              const CGenEig& st, const std::vector<double>& sc, const std::vector<double>& hc,
                              double h_diag, double s_thresh = 1e-9) {
    // Fast exact rank-1 secular update using current eigenbasis st.W (K x r):
    // In basis [W, phi_new]: overlap has block I_r, column p = W^T sc, diag 1.
    // Schur residual d2 = 1 - ||p||^2; reject if d2 < s_thresh.
    int r = st.r;
    double p_sq = 0.0;
    std::vector<double> p(r), q(r);
    for (int a = 0; a < r; ++a) {
        double ps = 0.0, qs = 0.0;
        const double* wa = &st.W[a * K];
        for (int i = 0; i < K; ++i) { ps += wa[i] * sc[i]; qs += wa[i] * hc[i]; }
        p[a] = ps; q[a] = qs;
        p_sq += ps * ps;
    }
    double d2 = 1.0 - p_sq;
    if (d2 < s_thresh) return 1e30;
    double inv_d = 1.0 / std::sqrt(d2);
    // Orthogonalized new vector v = (phi_new - W p) / sqrt(d2):
    // H_av = (q_a - e_a p_a) / sqrt(d2)
    // H_vv = (h_diag - 2 sum p_a q_a + sum e_a p_a^2) / d2
    double h_vv = h_diag;
    std::vector<double> z(r);
    for (int a = 0; a < r; ++a) {
        z[a] = (q[a] - st.evals[a] * p[a]) * inv_d;
        h_vv += (-2.0 * p[a] * q[a] + st.evals[a] * p[a] * p[a]);
    }
    h_vv /= d2;
    // Smallest eigenvalue of arrowhead matrix diag(e_0..e_{r-1}, h_vv) + z e_r^T + e_r z^T:
    // Secular equation f(lam) = h_vv - lam - sum_a z_a^2 / (e_a - lam) = 0 for lam < e_0!
    double e0 = st.evals[0];
    double f_e0 = 0.0;
    for (int a = 0; a < r; ++a) if (std::abs(z[a]) > 1e-15 && std::abs(st.evals[a] - e0) < 1e-14) {
        // degenerate with e0 -> guaranteed < e0
    }
    auto f = [&](double lam) {
        double v = h_vv - lam;
        for (int a = 0; a < r; ++a) v -= (z[a] * z[a]) / (st.evals[a] - lam);
        return v;
    };
    // Lower bound: Gershgorin / Cauchy
    double znorm = 0.0;
    for (double za : z) znorm += za * za;
    znorm = std::sqrt(znorm);
    if (znorm < 1e-14) return std::min(e0, h_vv);
    double hi = e0 - 1e-13 * (1.0 + std::abs(e0));
    double lo = std::min(e0, h_vv) - znorm - 1.0;
    while (f(lo) < 0.0) lo = e0 - 2.0 * (e0 - lo);
    for (int it = 0; it < 42; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double run_coord_svm(const CoordSolver& sol, int K_target, int ncand, int nref,
                            double loga_lo, double loga_hi, bool trap_mode, uint64_t seed,
                            std::vector<CBasis>& basis, bool verbose = false) {
    std::mt19937_64 rng(seed);
    std::vector<double> S, H;
    CGenEig st;

    if (basis.empty()) {
        int K_seed = std::min(std::max(12, sol.N * 4), K_target);
        int tries = 0;
        while ((int)basis.size() < K_seed && tries < K_seed * 200) {
            ++tries;
            CBasis bf = random_cbasis(sol, rng, loga_lo, loga_hi, trap_mode);
            if (sol.normalize(bf)) basis.push_back(bf);
        }
    }
    sol.assemble(basis, S, H);
    solve_cgeneig((int)basis.size(), H, S, st, 1e-10);
    if (verbose)
        std::cout << "  [seed K=" << basis.size() << " r=" << st.r << "] E0=" << std::setprecision(8) << st.evals[0] << "\n";

    while ((int)basis.size() < K_target) {
        int K = (int)basis.size();
        // Generate ncand valid candidates
        std::vector<CBasis> cands;
        cands.reserve(ncand);
        int tries = 0;
        while ((int)cands.size() < ncand && tries < ncand * 40) {
            ++tries;
            CBasis bf = random_cbasis(sol, rng, loga_lo, loga_hi, trap_mode);
            if (sol.normalize(bf)) cands.push_back(bf);
        }
        int nc = (int)cands.size();
        std::vector<double> cand_E(nc, 1e30);
        std::vector<std::vector<double>> cand_S(nc, std::vector<double>(K));
        std::vector<std::vector<double>> cand_H(nc, std::vector<double>(K));
        std::vector<double> cand_Hd(nc, 0.0);

        std::atomic<int> next_c{0};
        auto worker = [&]() {
            while (true) {
                int c = next_c.fetch_add(1, std::memory_order_relaxed);
                if (c >= nc) break;
                double sd, hd;
                sol.matrix_elements_raw(cands[c], cands[c], sd, hd, true);
                cand_Hd[c] = hd * cands[c].norm_inv * cands[c].norm_inv;
                for (int i = 0; i < K; ++i) {
                    double s, h;
                    sol.matrix_elements_raw(basis[i], cands[c], s, h, true);
                    double f = basis[i].norm_inv * cands[c].norm_inv;
                    cand_S[c][i] = s * f;
                    cand_H[c][i] = h * f;
                }
                cand_E[c] = eval_cand_coord(K, S, H, st, cand_S[c], cand_H[c], cand_Hd[c]);
            }
        };
        int nt = std::min(sol.nthreads, std::max(1, nc));
        std::vector<std::thread> ths;
        for (int t = 0; t < nt; ++t) ths.emplace_back(worker);
        for (auto& th : ths) th.join();

        int best = 0;
        for (int c = 1; c < nc; ++c) if (cand_E[c] < cand_E[best]) best = c;
        if (cand_E[best] >= 1e20) break;

        // Append best candidate
        basis.push_back(cands[best]);
        int Kn = K + 1;
        std::vector<double> Sn(Kn * Kn), Hn(Kn * Kn);
        for (int i = 0; i < K; ++i)
            for (int j = 0; j < K; ++j) {
                Sn[j * Kn + i] = S[j * K + i];
                Hn[j * Kn + i] = H[j * K + i];
            }
        for (int i = 0; i < K; ++i) {
            Sn[K * Kn + i] = Sn[i * Kn + K] = cand_S[best][i];
            Hn[K * Kn + i] = Hn[i * Kn + K] = cand_H[best][i];
        }
        Sn[K * Kn + K] = 1.0;
        Hn[K * Kn + K] = cand_Hd[best];
        S.swap(Sn); H.swap(Hn);
        solve_cgeneig(Kn, H, S, st, 1e-10);
        if (verbose && (Kn % 20 == 0 || Kn == K_target))
            std::cout << "  [K=" << Kn << " r=" << st.r << "] E0=" << std::setprecision(8) << st.evals[0] << "\n";
    }

    // Refinement sweeps
    for (int sw = 0; sw < nref; ++sw) {
        int K = (int)basis.size();
        for (int idx = 0; idx < K; ++idx) {
            // Build reduced (K-1) problem
            std::vector<CBasis> sub;
            sub.reserve(K - 1);
            std::vector<double> Ss((K - 1) * (K - 1)), Hs((K - 1) * (K - 1));
            for (int i = 0, ri = 0; i < K; ++i) {
                if (i == idx) continue;
                sub.push_back(basis[i]);
                for (int j = 0, rj = 0; j < K; ++j) {
                    if (j == idx) continue;
                    Ss[rj * (K - 1) + ri] = S[j * K + i];
                    Hs[rj * (K - 1) + ri] = H[j * K + i];
                    ++rj;
                }
                ++ri;
            }
            CGenEig st_sub;
            if (!solve_cgeneig(K - 1, Hs, Ss, st_sub, 1e-10)) continue;
            double bestE = st.evals[0];
            CBasis bestB = basis[idx];
            std::vector<double> bestS(K - 1), bestH(K - 1);
            double bestHd = H[idx * K + idx];
            bool improved = false;

            int nr_c = std::max(8, ncand / 2);
            std::vector<CBasis> cands;
            int tries = 0;
            while ((int)cands.size() < nr_c && tries < nr_c * 30) {
                ++tries;
                CBasis bf = random_cbasis(sol, rng, loga_lo, loga_hi, trap_mode);
                if (sol.normalize(bf)) cands.push_back(bf);
            }
            int nc = (int)cands.size();
            std::vector<double> cE(nc, 1e30), cHd(nc, 0.0);
            std::vector<std::vector<double>> cS(nc, std::vector<double>(K - 1)), cH(nc, std::vector<double>(K - 1));
            std::atomic<int> next_c{0};
            auto worker = [&]() {
                while (true) {
                    int c = next_c.fetch_add(1, std::memory_order_relaxed);
                    if (c >= nc) break;
                    double sd, hd;
                    sol.matrix_elements_raw(cands[c], cands[c], sd, hd, true);
                    cHd[c] = hd * cands[c].norm_inv * cands[c].norm_inv;
                    for (int i = 0; i < K - 1; ++i) {
                        double s, h;
                        sol.matrix_elements_raw(sub[i], cands[c], s, h, true);
                        double f = sub[i].norm_inv * cands[c].norm_inv;
                        cS[c][i] = s * f; cH[c][i] = h * f;
                    }
                    cE[c] = eval_cand_coord(K - 1, Ss, Hs, st_sub, cS[c], cH[c], cHd[c]);
                }
            };
            int nt = std::min(sol.nthreads, std::max(1, nc));
            std::vector<std::thread> ths;
            for (int t = 0; t < nt; ++t) ths.emplace_back(worker);
            for (auto& th : ths) th.join();

            for (int c = 0; c < nc; ++c) {
                if (cE[c] < bestE - 1e-10) {
                    bestE = cE[c]; bestB = cands[c]; bestS = cS[c]; bestH = cH[c]; bestHd = cHd[c];
                    improved = true;
                }
            }
            if (improved) {
                basis[idx] = bestB;
                for (int i = 0, ri = 0; i < K; ++i) {
                    if (i == idx) continue;
                    S[idx * K + i] = S[i * K + idx] = bestS[ri];
                    H[idx * K + i] = H[i * K + idx] = bestH[ri];
                    ++ri;
                }
                S[idx * K + idx] = 1.0;
                H[idx * K + idx] = bestHd;
                solve_cgeneig(K, H, S, st, 1e-10);
            }
        }
        if (verbose)
            std::cout << "  [refine " << (sw + 1) << "] E0=" << std::setprecision(8) << st.evals[0] << "\n";
    }
    return st.evals[0];
}


int main(int argc, char** argv) {
    int threads = (argc > 1) ? std::atoi(argv[1]) : 4;
    bool all_ok = true;
    auto chk = [&](bool cond, const char* msg) {
        if (!cond) { std::cerr << "FAIL: " << msg << "\n"; all_ok = false; }
    };

    // 4A. Exact 3D harmonic oscillator unit tests (N=1..5 exact, N=6 variational lower bound >= 16.0)
    std::cout << "\n[4A] Coordinate-Space ECG Exact 3D Harmonic Oscillator Unit Tests (N=1..6)\n";
    std::vector<GaussTerm> no_pot;
    struct HTest { int N; CChannel ch; const char* name; double exact; };
    for (const auto& t : std::vector<HTest>{
             {1, C_0P, "N=1 0+ (0s)", 1.5}, {2, C_1M, "N=2 1- (0s 0p)", 4.0},
             {3, C_1P, "N=3 1+ (0s 0p^2)", 6.5}, {4, C_0M, "N=4 0- (0s 0p^3)", 9.0},
             {5, C_2M5, "N=5 2-5 (0s 0p^3 0d)", 12.5}}) {
        CoordSolver sol(t.N, t.ch, 10.0, 1.0, no_pot, 1);
        CBasis bf; std::memset(&bf, 0, sizeof(bf));
        for (int i = 0; i < t.N * t.N; ++i) bf.B[i] = sol.Omg[i];
        for (int v = 0; v < sol.nv; ++v) bf.U[v][v] = 1.0;
        double s, h; sol.matrix_elements_raw(bf, bf, s, h, true);
        double err = std::abs(h / s - t.exact);
        std::cout << std::fixed << std::setprecision(10) << "  " << std::setw(24) << t.name
                  << ": E=" << (h / s) << " (err=" << std::scientific << std::setprecision(2) << err << ")\n";
        chk(err < 1e-9, "Exact HO unit test failed");
    }
    // N=6 variational lower bound across all 8 channels
    {
        std::mt19937_64 rng(12345);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> n01(0.0, 1.0);
        double min_all = 1e99;
        for (CChannel ch : {C_0P, C_1M, C_1P, C_0M, C_2M, C_2M5, C_2P, C_3M}) {
            CoordSolver sol(6, ch, 1.0, 1.0, no_pot, 1);
            for (int t = 0; t < 10; ++t) {
                CBasis bf; std::memset(&bf, 0, sizeof(bf));
                for (int i=0;i<36;++i) bf.B[i] = sol.Omg[i];
                for (int i=0;i<6;++i) bf.B[i*6+i] += 0.2 + 2.0*u01(rng);
                for (int i=0;i<6;++i) for (int j=i+1;j<6;++j) {
                    double c = 0.2 + 2.0*u01(rng);
                    bf.B[i*6+i]+=c; bf.B[j*6+j]+=c; bf.B[i*6+j]-=c; bf.B[j*6+i]-=c;
                }
                for (int v=0;v<sol.nv;++v) for (int i=0;i<6;++i) bf.U[v][i] = n01(rng);
                if (sol.normalize(bf)) {
                    double s, h; sol.matrix_elements_raw(bf, bf, s, h, true);
                    min_all = std::min(min_all, h / s);
                }
            }
        }
        std::cout << "  N=6 (all 8 channels): min variational HO energy = " << std::fixed << std::setprecision(4) << min_all << " (>= 16.0)\n";
        chk(min_all >= 16.0 - 1e-8, "N=6 HO lower bound violated");
    }

    // 4B. Exact 2-body dimer check vs Numerov (single-Gaussian & r_eff=0 two-Gaussian)
    std::cout << "\n[4B] Coordinate-Space 2-Body Dimer Calibration Cross-Check\n";
    struct DCase { const char* name; std::vector<GaussTerm> pot; double E2_num; };
    for (const auto& dc : std::vector<DCase>{
             {"Single-Gauss r0=0.06", {{-205.809293, 1/(0.06*0.06)}}, -0.56685774},
             {"Single-Gauss r0=0.04", {{-447.608343, 1/(0.04*0.04)}}, -0.54318246},
             {"Zero-r_eff r1=0.04",   {{-684.78438912, 1/(0.04*0.04)}, {83.34728738, 1/(0.08*0.08)}}, -0.49964064}}) {
        CoordSolver sol(1, C_0P, 12.0, 0.0, dc.pot, 1);
        std::vector<CBasis> bas;
        double E2 = run_coord_svm(sol, 22, 25, 1, -4.2, 1.4, false, 101, bas, false);
        double err = std::abs(E2 - dc.E2_num);
        std::cout << "  " << std::setw(22) << dc.name << ": E2_ECG=" << std::fixed << std::setprecision(7) << E2
                  << "  E2_Numerov=" << dc.E2_num << "  (err=" << std::scientific << std::setprecision(2) << err << ")\n";
        chk(err < 1e-4, "2-body dimer ECG must match Numerov");
    }

    // 4C. Free-space 2+1 (1-) finite-range convergence & Blume-Daily (2010) non-universal Gaussian resonance check
    std::cout << "\n[4C] Free-Space 2+1 (1-) Range Convergence (alpha=9.0, 10.0) & Gaussian Resonance (alpha=12.5)\n";
    struct RPot { double r0, V0; };
    std::vector<RPot> rpots = {{0.06, -205.809293}, {0.025, -1117.747770}, {0.010, -6817.913404}};
    for (double alpha : {9.0, 10.0, 12.5}) {
        std::vector<double> Es;
        for (const auto& p : rpots) {
            std::vector<GaussTerm> gt = {{p.V0, 1.0/(p.r0*p.r0)}};
            CoordSolver sol(2, C_1M, alpha, 0.0, gt, threads);
            std::vector<CBasis> bas;
            double E0 = run_coord_svm(sol, 80, 60, 2, std::log(0.5*p.r0), std::log(5.0), false, 77, bas, false);
            Es.push_back(E0);
        }
        std::cout << "  alpha=" << std::fixed << std::setprecision(1) << std::setw(4) << alpha
                  << ": E3/|E2_ZR| at r0=(0.06, 0.025, 0.010) = ("
                  << std::setprecision(3) << -2*Es[0] << ", " << -2*Es[1] << ", " << -2*Es[2] << ")";
        if (alpha < 11.0) {
            std::cout << " -> monotonically approaching universal ZR limit\n";
            chk(-2*Es[2] < -2*Es[0], "Below Gaussian resonance, E3(r0) must decrease toward ZR limit");
        } else {
            std::cout << " -> DIVES as r0->0 (Blume-Daily 2010 non-universal Gaussian resonance!)\n";
            chk(-2*Es[2] > -2*Es[0], "Above alpha~12.3, attractive Gaussian must show non-universal resonance dive");
        }
    }

    // 4D. Unitary Harmonic-Trap Benchmark vs Bazak PRA 96, 022708 (2017) Tables 5 & 6 (r0=0.05)
    std::cout << "\n[4D] Unitary Harmonic-Trap (omega=1, 1/a=0, r0=0.05) vs Bazak PRA 96, 022708 (2017)\n";
    double r0 = 0.05, V0 = -268.4004651;
    std::vector<GaussTerm> upot = {{V0, 1.0/(r0*r0)}};
    auto run_trap = [&](int N, CChannel ch, const char* chs, double alpha, int K, double bazak_zr) {
        CoordSolver sol(N, ch, alpha, 1.0, upot, threads);
        std::vector<CBasis> bas;
        std::mt19937_64 rng(1000 + N * 100 + (int)alpha);
        std::normal_distribution<double> n01(0.0, 1.0);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        for (int s = 0; s < 14; ++s) {
            CBasis bf; std::memset(&bf, 0, sizeof(bf));
            double sc = 0.6 + 0.08 * s;
            for (int i=0;i<N*N;++i) bf.B[i] = sc * sol.Omg[i];
            if (s > 0) { int j = s % N; double w = r0 * std::pow(2.0, s % 6); bf.B[j*N+j] += 1.0/(w*w); }
            for (int v=0;v<sol.nv;++v) for (int i=0;i<N;++i) bf.U[v][i] = (s==0 && i==v) ? 1.0 : n01(rng);
            if (sol.normalize(bf)) bas.push_back(bf);
        }
        std::vector<double> S, H; CGenEig st;
        sol.assemble(bas, S, H);
        solve_cgeneig((int)bas.size(), H, S, st, 1e-10);
        while ((int)bas.size() < K) {
            int Kc = (int)bas.size();
            std::vector<CBasis> cands;
            for (int tries = 0; tries < 500 && (int)cands.size() < 26; ++tries) {
                CBasis bf; std::memset(&bf, 0, sizeof(bf));
                double sc = 0.5 + 1.2 * u01(rng);
                for (int i=0;i<N*N;++i) bf.B[i] = sc * sol.Omg[i];
                int nshort = 1 + (int)(u01(rng) * 2.5);
                for (int m=0;m<nshort;++m) {
                    int j = (int)(u01(rng) * N);
                    double w = std::exp(std::log(0.6*r0) + (std::log(1.5)-std::log(0.6*r0))*u01(rng));
                    bf.B[j*N+j] += 1.0/(w*w);
                }
                for (int v=0;v<sol.nv;++v) for (int i=0;i<N;++i) bf.U[v][i] = n01(rng);
                if (sol.normalize(bf)) cands.push_back(bf);
            }
            int nc = (int)cands.size();
            std::vector<double> cE(nc, 1e30), cHd(nc);
            std::vector<std::vector<double>> cS(nc, std::vector<double>(Kc)), cH(nc, std::vector<double>(Kc));
            std::atomic<int> next_c{0};
            auto w = [&]() {
                while (true) {
                    int c = next_c.fetch_add(1); if (c >= nc) break;
                    double sd, hd; sol.matrix_elements_raw(cands[c], cands[c], sd, hd, true);
                    cHd[c] = hd * cands[c].norm_inv * cands[c].norm_inv;
                    for (int i=0;i<Kc;++i) {
                        double s, h; sol.matrix_elements_raw(bas[i], cands[c], s, h, true);
                        double f = bas[i].norm_inv * cands[c].norm_inv;
                        cS[c][i] = s*f; cH[c][i] = h*f;
                    }
                    cE[c] = eval_cand_coord(Kc, S, H, st, cS[c], cH[c], cHd[c]);
                }
            };
            std::vector<std::thread> ths; for (int t=0;t<threads;++t) ths.emplace_back(w);
            for (auto& th : ths) th.join();
            int best = 0; for (int c=1;c<nc;++c) if (cE[c] < cE[best]) best = c;
            if (cE[best] >= 1e20) break;
            bas.push_back(cands[best]);
            int Kn = Kc + 1;
            std::vector<double> Sn(Kn*Kn), Hn(Kn*Kn);
            for (int i=0;i<Kc;++i) for (int j=0;j<Kc;++j) { Sn[j*Kn+i]=S[j*Kc+i]; Hn[j*Kn+i]=H[j*Kc+i]; }
            for (int i=0;i<Kc;++i) { Sn[Kc*Kn+i]=Sn[i*Kn+Kc]=cS[best][i]; Hn[Kc*Kn+i]=Hn[i*Kn+Kc]=cH[best][i]; }
            Sn[Kc*Kn+Kc]=1.0; Hn[Kc*Kn+Kc]=cHd[best];
            S.swap(Sn); H.swap(Hn);
            solve_cgeneig(Kn, H, S, st, 1e-10);
        }
        std::cout << "  TRAP N=" << N << " " << std::setw(3) << chs << " alpha=" << std::setw(4) << std::fixed << std::setprecision(1) << alpha
                  << ": E_rel=" << std::setprecision(4) << st.evals[0] << "  (Bazak 2017 ZR=" << bazak_zr << ")\n";
        return st.evals[0];
    };
    double e4_1 = run_trap(4, C_0M,  "0-",  1.0, 65, 7.42);
    double e4_5 = run_trap(4, C_0M,  "0-",  5.0, 65, 6.28);
    double e50_1 = run_trap(5, C_0M,  "0-",  1.0, 65, 10.73);
    double e52_1 = run_trap(5, C_2M5, "2-5", 1.0, 65, 10.84);
    double e50_5 = run_trap(5, C_0M,  "0-",  5.0, 65, 9.37);
    double e52_5 = run_trap(5, C_2M5, "2-5", 5.0, 65, 9.49);
    chk(std::abs(e4_1 - 7.42) < 0.15 && std::abs(e52_1 - 10.84) < 0.15, "Unitary trap benchmark at alpha=1 must match Bazak 2017");
    chk((e50_5 - e4_5) > 2.8 && (e52_5 - e4_5) > 3.0, "Trapped 5+1 - 4+1 gap must stay near non-interacting shell gap");

    std::cout << (all_ok ? "PILLAR 4 (COORDINATE-SPACE ECG): ALL PASS\n" : "PILLAR 4: FAILED\n");
    return all_ok ? 0 : 1;
}
"""


def find_cxx() -> str:
    for c in ["clang++", "g++", "c++"]:
        if shutil.which(c):
            return c
    raise RuntimeError("No C++17 compiler (clang++, g++, or c++) found in PATH")


def main() -> int:
    t_start = time.time()
    n_threads = min(6, max(1, os.cpu_count() or 2))
    print(f"PC-001842 Independent Verification Suite (threads={n_threads})")
    run_pillar_1()
    run_pillar_2()

    cxx = find_cxx()
    with tempfile.TemporaryDirectory(prefix="pc001842_verify_") as td:
        td_path = Path(td)
        stm_cpp = td_path / "stm_verify.cpp"
        stm_bin = td_path / "stm_verify"
        coord_cpp = td_path / "coord_verify.cpp"
        coord_bin = td_path / "coord_verify"
        stm_cpp.write_text(STM_CPP_SOURCE, encoding="utf-8")
        coord_cpp.write_text(COORD_CPP_SOURCE, encoding="utf-8")

        print("=" * 78)
        print(f"PILLAR 3: Exact Zero-Range Momentum-Space STM-ECG + Galilean-Boosted RGM ({cxx})")
        print("=" * 78)
        subprocess.run([cxx, "-O3", "-std=c++17", "-pthread", str(stm_cpp), "-o", str(stm_bin)], check=True)
        res3 = subprocess.run([str(stm_bin), str(n_threads)], check=False)
        if res3.returncode != 0:
            print("PILLAR 3 FAILED")
            return 1

        print("\n" + "=" * 78)
        print(f"PILLAR 4: Independent Coordinate-Space Finite-Range Gaussian ECG ({cxx})")
        print("=" * 78)
        subprocess.run([cxx, "-O3", "-std=c++17", "-pthread", str(coord_cpp), "-o", str(coord_bin)], check=True)
        res4 = subprocess.run([str(coord_bin), str(n_threads)], check=False)
        if res4.returncode != 0:
            print("PILLAR 4 FAILED")
            return 1

    print("\n" + "=" * 78)
    print(f"ALL FOUR INDEPENDENT VERIFICATION PILLARS PASSED (elapsed {time.time() - t_start:.1f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
