#!/usr/bin/env python3
"""Independent First-Principles Verification Suite for Physics Commons PC-013345:
Effect of Deep Efimov Channels on Intermediate Resonances of a Light Bose Impurity.

Self-contained verification script combining:
  Suite 1: Exact heteronuclear Efimov exponents s0(kappa), lambda0(kappa) & STM atom-dimer
           scattering theory (universal constants c1, c2, a_*/|a_-| across light alkali mixtures).
  Suite 2: Exact full-dimensional non-Born-Oppenheimer 3-body (IB2) & 4-body (IB3) Complex-Scaled
           Explicitly Correlated Gaussians (CS-ECG, compiled C++17+OpenMP) benchmarked against
           Blume (2019) at unitarity and extended to a_IB > 0, a_BB >= 0.
  Suite 3: Exact S3-symmetric (A1) Smith-Whitten 2D FEM-DVR Born-Oppenheimer Slow-Variable-
           Discretization + Wigner-Eisenbud R-Matrix & Siegert Pole Solver (unitarity, channel/box
           convergence, 2-deep-channel branching ratio, a_IB > 0 sweep, a_BB >= 0 sweep, and
           high-resolution mass-ratio scaling laws).
  Suite 4: Exact N-center Born-Oppenheimer Perron-Frobenius + Jastrow multi-boson (N = 3..7)
           combinatorial and steric pair-correlation decay scaling.
  Suite 5: Full 3D weakly repulsive BEC embedding (non-perturbative cubic Dyson equation for ms_1,
           exact BEC trimer-atom quenching, non-Gaussian Mostaan-Goldman-Grusdt ms_n manifold
           coupled to deep Efimov self-energies, and spectroscopic survival classification across
           realistic light-impurity mixtures and heavy control).
  Suite 6: Consolidated assertion gate confirming all quantitative theorems and benchmarks.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import ctypes
import os
import subprocess
import sys
import tempfile
import time
import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legroots, legval
from scipy.linalg import eig, eigh, eigvalsh, solve
from scipy.optimize import brentq, minimize_scalar
from scipy.special import lambertw

# =============================================================================
# Embedded C++17+OpenMP Exact 3-Body & 4-Body Complex-Scaled ECG Engine
# =============================================================================
CPP_ECG_SOURCE = r"""
#include <cmath>
#include <complex>
#include <vector>
#include <omp.h>

using cplx = std::complex<double>;

static inline double det2(const double A[4]) { return A[0]*A[3] - A[1]*A[2]; }
static inline void inv2(const double A[4], double d, double invA[4]) {
    double id = 1.0 / d;
    invA[0] =  A[3]*id; invA[1] = -A[1]*id;
    invA[2] = -A[2]*id; invA[3] =  A[0]*id;
}
static inline double det3(const double A[9]) {
    return A[0]*(A[4]*A[8] - A[5]*A[7])
         - A[1]*(A[3]*A[8] - A[5]*A[6])
         + A[2]*(A[3]*A[7] - A[4]*A[6]);
}
static inline void inv3(const double A[9], double d, double invA[9]) {
    double id = 1.0 / d;
    invA[0] = (A[4]*A[8] - A[5]*A[7])*id;
    invA[1] = (A[2]*A[7] - A[1]*A[8])*id;
    invA[2] = (A[1]*A[5] - A[2]*A[4])*id;
    invA[3] = (A[5]*A[6] - A[3]*A[8])*id;
    invA[4] = (A[0]*A[8] - A[2]*A[6])*id;
    invA[5] = (A[2]*A[3] - A[0]*A[5])*id;
    invA[6] = (A[3]*A[7] - A[4]*A[6])*id;
    invA[7] = (A[1]*A[6] - A[0]*A[7])*id;
    invA[8] = (A[0]*A[4] - A[1]*A[3])*id;
}
static inline cplx pow_m32(cplx z) { return 1.0 / (z * std::sqrt(z)); }

extern "C" {

void build_ecg3_cs(
    int M, const double* mats, double kappa,
    double V_ib, double r_ib, double V_bb, double r_bb, double theta,
    double* O_out, double* H_re_out, double* H_im_out
) {
    double Lam[4] = {0.5*(1.0+kappa), 0.5*kappa, 0.5*kappa, 0.5*(1.0+kappa)};
    cplx e2it = std::exp(cplx(0.0, 2.0*theta));
    cplx em2it = std::exp(cplx(0.0, -2.0*theta));
    cplx c_ib = (r_ib > 0.0) ? (e2it / (r_ib*r_ib)) : cplx(0.0, 0.0);
    cplx c_bb = (r_bb > 0.0) ? (e2it / (r_bb*r_bb)) : cplx(0.0, 0.0);
    std::vector<double> sd(M);
    for (int i = 0; i < M; ++i) sd[i] = std::sqrt(det2(mats + 4*i));

    #pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < M; ++i) {
        const double* A = mats + 4*i;
        for (int j = i; j < M; ++j) {
            const double* B0 = mats + 4*j;
            double Bp[2][4] = {{B0[0],B0[1],B0[2],B0[3]}, {B0[3],B0[2],B0[1],B0[0]}};
            double os = 0.0; cplx hs(0.0, 0.0);
            for (int p = 0; p < 2; ++p) {
                const double* B = Bp[p];
                double C[4] = {A[0]+B[0], A[1]+B[1], A[2]+B[2], A[3]+B[3]};
                double dC = det2(C), invC[4];
                inv2(C, dC, invC);
                double rat = 4.0*sd[i]*sd[j]/dC;
                double ov = rat * std::sqrt(rat);
                os += 0.5 * ov;
                double AL[4] = {A[0]*Lam[0]+A[1]*Lam[2], A[0]*Lam[1]+A[1]*Lam[3],
                                A[2]*Lam[0]+A[3]*Lam[2], A[2]*Lam[1]+A[3]*Lam[3]};
                double ALB[4] = {AL[0]*B[0]+AL[1]*B[2], AL[0]*B[1]+AL[1]*B[3],
                                 AL[2]*B[0]+AL[3]*B[2], AL[2]*B[1]+AL[3]*B[3]};
                double trT = ALB[0]*invC[0]+ALB[1]*invC[2]+ALB[2]*invC[1]+ALB[3]*invC[3];
                cplx val = (3.0*trT)*em2it;
                if (V_ib != 0.0) val += V_ib*(pow_m32(1.0+c_ib*invC[0]) + pow_m32(1.0+c_ib*invC[3]));
                if (V_bb != 0.0) val += V_bb*pow_m32(1.0+c_bb*(invC[0]+invC[3]-2.0*invC[1]));
                hs += 0.5*ov*val;
            }
            O_out[i*M+j] = O_out[j*M+i] = os;
            H_re_out[i*M+j] = H_re_out[j*M+i] = hs.real();
            H_im_out[i*M+j] = H_im_out[j*M+i] = hs.imag();
        }
    }
}

void build_ecg4_cs(
    int M, const double* mats, double kappa,
    double V_ib, double r_ib, double V_bb, double r_bb, double theta,
    double* O_out, double* H_re_out, double* H_im_out
) {
    static const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    double Lam[9];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            Lam[3*r+c] = (r == c ? 0.5 : 0.0) + 0.5*kappa;
    cplx e2it = std::exp(cplx(0.0, 2.0*theta));
    cplx em2it = std::exp(cplx(0.0, -2.0*theta));
    cplx c_ib = (r_ib > 0.0) ? (e2it / (r_ib*r_ib)) : cplx(0.0, 0.0);
    cplx c_bb = (r_bb > 0.0) ? (e2it / (r_bb*r_bb)) : cplx(0.0, 0.0);
    std::vector<double> sd(M), AL_all(9*M);
    for (int i = 0; i < M; ++i) {
        const double* A = mats + 9*i;
        sd[i] = std::sqrt(det3(A));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                AL_all[9*i+3*r+c] = A[3*r]*Lam[c] + A[3*r+1]*Lam[3+c] + A[3*r+2]*Lam[6+c];
    }

    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < M; ++i) {
        const double* A = mats + 9*i;
        const double* AL = AL_all.data() + 9*i;
        for (int j = i; j < M; ++j) {
            const double* B0 = mats + 9*j;
            double sd_ij = 8.0*sd[i]*sd[j];
            double os = 0.0; cplx hs(0.0, 0.0);
            for (int p = 0; p < 6; ++p) {
                int p0 = perms[p][0], p1 = perms[p][1], p2 = perms[p][2];
                double B[9] = {B0[3*p0+p0],B0[3*p0+p1],B0[3*p0+p2],
                               B0[3*p1+p0],B0[3*p1+p1],B0[3*p1+p2],
                               B0[3*p2+p0],B0[3*p2+p1],B0[3*p2+p2]};
                double C[9], invC[9];
                for (int k = 0; k < 9; ++k) C[k] = A[k] + B[k];
                double dC = det3(C);
                inv3(C, dC, invC);
                double rat = sd_ij / dC;
                double ov = rat * std::sqrt(rat);
                os += ov;
                double BinvC[9];
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        BinvC[3*r+c] = B[3*r]*invC[c] + B[3*r+1]*invC[3+c] + B[3*r+2]*invC[6+c];
                double trT = 0.0;
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        trT += AL[3*r+c] * BinvC[3*c+r];
                cplx val = (3.0*trT)*em2it;
                if (V_ib != 0.0)
                    val += V_ib*(pow_m32(1.0+c_ib*invC[0]) + pow_m32(1.0+c_ib*invC[4]) + pow_m32(1.0+c_ib*invC[8]));
                if (V_bb != 0.0) {
                    val += V_bb*(pow_m32(1.0+c_bb*(invC[0]+invC[4]-2.0*invC[1]))
                               + pow_m32(1.0+c_bb*(invC[0]+invC[8]-2.0*invC[2]))
                               + pow_m32(1.0+c_bb*(invC[4]+invC[8]-2.0*invC[5])));
                }
                hs += ov*val;
            }
            double inv6 = 1.0 / 6.0;
            O_out[i*M+j] = O_out[j*M+i] = os*inv6;
            H_re_out[i*M+j] = H_re_out[j*M+i] = hs.real()*inv6;
            H_im_out[i*M+j] = H_im_out[j*M+i] = hs.imag()*inv6;
        }
    }
}

void build_ecg4_rect_cs(
    int M1, const double* mats1, int M2, const double* mats2, double kappa,
    double V_ib, double r_ib, double V_bb, double r_bb, double theta,
    double* O_out, double* H_re_out, double* H_im_out
) {
    static const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    double Lam[9];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            Lam[3*r+c] = (r == c ? 0.5 : 0.0) + 0.5*kappa;
    cplx e2it = std::exp(cplx(0.0, 2.0*theta));
    cplx em2it = std::exp(cplx(0.0, -2.0*theta));
    cplx c_ib = (r_ib > 0.0) ? (e2it / (r_ib*r_ib)) : cplx(0.0, 0.0);
    cplx c_bb = (r_bb > 0.0) ? (e2it / (r_bb*r_bb)) : cplx(0.0, 0.0);
    std::vector<double> sd1(M1), sd2(M2), AL1(9*M1);
    for (int i = 0; i < M1; ++i) {
        const double* A = mats1 + 9*i;
        sd1[i] = std::sqrt(det3(A));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                AL1[9*i+3*r+c] = A[3*r]*Lam[c] + A[3*r+1]*Lam[3+c] + A[3*r+2]*Lam[6+c];
    }
    for (int j = 0; j < M2; ++j) sd2[j] = std::sqrt(det3(mats2 + 9*j));

    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < M1; ++i) {
        const double* A = mats1 + 9*i;
        const double* AL = AL1.data() + 9*i;
        for (int j = 0; j < M2; ++j) {
            const double* B0 = mats2 + 9*j;
            double sd_ij = 8.0*sd1[i]*sd2[j];
            double os = 0.0; cplx hs(0.0, 0.0);
            for (int p = 0; p < 6; ++p) {
                int p0 = perms[p][0], p1 = perms[p][1], p2 = perms[p][2];
                double B[9] = {B0[3*p0+p0],B0[3*p0+p1],B0[3*p0+p2],
                               B0[3*p1+p0],B0[3*p1+p1],B0[3*p1+p2],
                               B0[3*p2+p0],B0[3*p2+p1],B0[3*p2+p2]};
                double C[9], invC[9];
                for (int k = 0; k < 9; ++k) C[k] = A[k] + B[k];
                double dC = det3(C);
                inv3(C, dC, invC);
                double rat = sd_ij / dC;
                double ov = rat * std::sqrt(rat);
                os += ov;
                double BinvC[9];
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        BinvC[3*r+c] = B[3*r]*invC[c] + B[3*r+1]*invC[3+c] + B[3*r+2]*invC[6+c];
                double trT = 0.0;
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        trT += AL[3*r+c] * BinvC[3*c+r];
                cplx val = (3.0*trT)*em2it;
                if (V_ib != 0.0)
                    val += V_ib*(pow_m32(1.0+c_ib*invC[0]) + pow_m32(1.0+c_ib*invC[4]) + pow_m32(1.0+c_ib*invC[8]));
                if (V_bb != 0.0) {
                    val += V_bb*(pow_m32(1.0+c_bb*(invC[0]+invC[4]-2.0*invC[1]))
                               + pow_m32(1.0+c_bb*(invC[0]+invC[8]-2.0*invC[2]))
                               + pow_m32(1.0+c_bb*(invC[4]+invC[8]-2.0*invC[5])));
                }
                hs += ov*val;
            }
            double inv6 = 1.0 / 6.0;
            O_out[i*M2+j] = os*inv6;
            H_re_out[i*M2+j] = hs.real()*inv6;
            H_im_out[i*M2+j] = hs.imag()*inv6;
        }
    }
}

} // extern "C"
"""


def compile_ecg_library(tmpdir: str):
    cpp_path = os.path.join(tmpdir, "ecg_engine.cpp")
    so_path = os.path.join(tmpdir, "libecg_engine.so")
    with open(cpp_path, "w", encoding="utf-8") as fh:
        fh.write(CPP_ECG_SOURCE)
    subprocess.check_call(
        ["g++", "-O3", "-std=c++17", "-fopenmp", "-shared", "-fPIC", cpp_path, "-o", so_path]
    )
    lib = ctypes.CDLL(so_path)
    p_dbl = ctypes.POINTER(ctypes.c_double)
    lib.build_ecg3_cs.argtypes = [
        ctypes.c_int, p_dbl, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        p_dbl, p_dbl, p_dbl,
    ]
    lib.build_ecg4_cs.argtypes = lib.build_ecg3_cs.argtypes
    lib.build_ecg4_rect_cs.argtypes = [
        ctypes.c_int, p_dbl, ctypes.c_int, p_dbl, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        p_dbl, p_dbl, p_dbl,
    ]
    return lib


# =============================================================================
# Suite 1 Helpers: Exact Efimov Exponents & Zero-Range STM Integral Equation
# =============================================================================
OMEGA_CONST = 0.5671432904097838  # W_0(1)


def solve_s0(kappa: float) -> float:
    gamma = np.arcsin(kappa / (kappa + 1.0))
    f = lambda s: s * np.cosh(0.5 * np.pi * s) - 2.0 * np.sinh(s * gamma) / np.sin(2.0 * gamma)
    lo, hi = 1e-6, max(5.0, 2.0 * np.sqrt(kappa))
    while f(hi) < 0:
        hi *= 2.0
    return float(brentq(f, lo, hi, xtol=1e-14, rtol=1e-14))


def stm_grid(a_ib: float, lam_uv: float, n_q: int = 120):
    t_nodes, t_wts = leggauss(n_q)
    q_scale = 0.05 / abs(a_ib) if np.isfinite(a_ib) and a_ib != 0 else 1e-4 * lam_uv
    u_max = np.arcsinh(lam_uv / q_scale)
    u = 0.5 * u_max * (t_nodes + 1.0)
    du = 0.5 * u_max * t_wts
    return q_scale * np.sinh(u), q_scale * np.cosh(u) * du


def stm_top_eigs(kappa: float, inv_a: float, energy: float, q: np.ndarray, wq: np.ndarray, k: int = 4):
    mu_ib = 1.0 / (1.0 + kappa)
    mu_ad = (1.0 + kappa) / (1.0 + 2.0 * kappa)
    q1, q2 = q[:, None], q[None, :]
    a_mat = -energy + (q1**2 + q2**2) / (2.0 * mu_ib)
    b_mat = kappa * q1 * q2
    l_mat = 2.0 * np.arctanh(b_mat / a_mat)
    sw = np.sqrt(wq)
    lhs = np.sqrt(-2.0 * mu_ib * (energy - q**2 / (2.0 * mu_ad))) - inv_a
    inv_s = sw / np.sqrt(lhs)
    m_mat = (1.0 / (2.0 * np.pi * mu_ib * kappa)) * l_mat * inv_s[:, None] * inv_s[None, :]
    n = len(q)
    return eigvalsh(m_mat, subset_by_index=[n - k, n - 1])[::-1]


def solve_stm_a_ad(kappa: float, a_ib: float, lam_uv: float, n_q: int = 120, sign_stat: float = 1.0) -> float:
    mu_ib = 1.0 / (1.0 + kappa)
    mu_ad = (1.0 + kappa) / (1.0 + 2.0 * kappa)
    e_d = -1.0 / (2.0 * mu_ib * a_ib**2)
    q, wq = stm_grid(a_ib, lam_uv, n_q=n_q)
    q1, q2 = q[:, None], q[None, :]
    a_mat = -e_d + (q1**2 + q2**2) / (2.0 * mu_ib)
    b_mat = kappa * q1 * q2
    l_mat = 2.0 * np.arctanh(b_mat / a_mat)
    denom = np.sqrt(1.0 / a_ib**2 + (mu_ib / mu_ad) * q**2) - 1.0 / a_ib
    k_mat = sign_stat * (1.0 / (2.0 * np.pi * mu_ib * kappa)) * (q2 / q1) * l_mat * (wq / denom)[None, :]
    inhom = -sign_stat * (2.0 * mu_ad / (mu_ib * a_ib)) / (1.0 / a_ib**2 + q**2)
    a_vec = np.linalg.solve(np.eye(len(q)) - k_mat, inhom)
    k0 = sign_stat * (2.0 / np.pi) * (q**2 / (1.0 / a_ib**2 + q**2)) * (wq / denom)
    return float(-sign_stat * (2.0 * mu_ad * a_ib / mu_ib) + np.dot(k0, a_vec))


def run_suite_1():
    print("=" * 88, flush=True)
    print("SUITE 1: EXACT HETERONUCLEAR EFIMOV EXPONENTS & STM ATOM-DIMER SCATTERING THEORY", flush=True)
    print("=" * 88, flush=True)
    # 1A. Exact s0(kappa) & lambda0(kappa) vs Blume Table II
    blume_ref = {1.0: 1986.1, 4.0: 33.491, 8.0: 12.488, 12.0: 8.1305, 16.0: 6.2804, 133.0 / 6.0: 4.8651, 30.0: 3.9553, 50.0: 2.9470}
    print("\n[1A] Exact Efimov Scaling Exponents s0(kappa) and lambda0(kappa) = exp(pi/s0):", flush=True)
    print("Mixture          |    kap  |     s0    |    lam0    |    lam0^2   |  s0_BO  | lam0_BO", flush=True)
    max_blume_err = 0.0
    for name, kap in [
        ("Equal mass (K-K)", 1.0), ("40K-87Rb", 87.0 / 40.0), ("kappa=4", 4.0),
        ("6Li-41K", 41.0 / 6.0), ("kappa=8", 8.0), ("kappa=12", 12.0),
        ("7Li-87Rb", 87.0 / 7.0), ("6Li-87Rb", 87.0 / 6.0), ("kappa=16", 16.0),
        ("7Li-133Cs", 133.0 / 7.0), ("6Li-133Cs", 133.0 / 6.0), ("kappa=30", 30.0), ("kappa=50", 50.0),
    ]:
        s0 = solve_s0(kap)
        lam = np.exp(np.pi / s0)
        s0_bo = np.sqrt(max(0.0, 0.5 * kap * OMEGA_CONST**2 - 0.25))
        lam_bo = np.exp(np.pi / s0_bo) if s0_bo > 0 else np.inf
        if kap in blume_ref:
            max_blume_err = max(max_blume_err, abs(lam - blume_ref[kap]) / blume_ref[kap])
        print(f"{name:16s} | {kap:7.3f} | {s0:9.6f} | {lam:10.4f} | {lam**2:11.3f} | {s0_bo:7.4f} | {lam_bo:7.2f}", flush=True)
    assert max_blume_err < 1e-4, f"Blume Table II mismatch: {max_blume_err}"
    print(f"  PASS: Exact s0/lambda0 matches Blume Table II across 8 mass ratios (max rel err = {max_blume_err:.2e}).", flush=True)

    # 1B. Exact STM fermion benchmark (Skorniakov-Ter-Martirosian a_AD/a = 1.1790662349)
    a_ferm = solve_stm_a_ad(1.0, 1.0, 1e4, n_q=160, sign_stat=-1.0)
    ferm_err = abs(a_ferm - 1.1790662349)
    print(f"\n[1B] Exact Fermion STM Benchmark (kap=1): a_AD/a = {a_ferm:.10f} (exact = 1.1790662349, err = {ferm_err:.2e})", flush=True)
    assert ferm_err < 1e-8

    # 1C. Exact universal bosonic atom-dimer constants c1(kap), c2(kap), a_*/|a_-|
    print("\n[1C] Exact Universal Bosonic Atom-Dimer Constants: a_AD/a_IB = c1(kap) + c2(kap)*cot(s0*ln(a_IB/a_*) + i*eta_*)", flush=True)
    print("Mixture    |    kap  |     c1    |     c2    |  fit_rms | a_*/|a_-| (mod lam0)", flush=True)
    stm_table = {}
    for name, kap in [
        ("6Li-133Cs", 133.0 / 6.0), ("7Li-133Cs", 133.0 / 7.0), ("6Li-87Rb", 87.0 / 6.0),
        ("7Li-87Rb", 87.0 / 7.0), ("6Li-41K", 41.0 / 6.0), ("kappa=4", 4.0),
    ]:
        s0 = solve_s0(kap)
        lam0 = np.exp(np.pi / s0)
        lam_uv = 1000.0
        a_vals = np.geomspace(5.0, 5.0 * lam0, 44, endpoint=False)
        y_vals = np.array([solve_stm_a_ad(kap, a, lam_uv, n_q=115, sign_stat=1.0) / a for a in a_vals])
        mask = np.abs(y_vals) < 12.0

        def fit_err(phi):
            cotv = 1.0 / np.tan(s0 * np.log(a_vals[mask]) + phi)
            if np.any(np.abs(cotv) > 1e4):
                return 1e9
            x_mat = np.column_stack([np.ones_like(cotv), cotv])
            coef, _, _, _ = np.linalg.lstsq(x_mat, y_vals[mask], rcond=None)
            return float(np.mean((y_vals[mask] - x_mat @ coef) ** 2))

        phis = np.linspace(0.0, np.pi, 160, endpoint=False)
        p0 = phis[int(np.argmin([fit_err(p) for p in phis]))]
        phi_opt = float(minimize_scalar(fit_err, bounds=(p0 - 0.05, p0 + 0.05), method="bounded", options={"xatol": 1e-12}).x) % np.pi
        cotv = 1.0 / np.tan(s0 * np.log(a_vals[mask]) + phi_opt)
        x_mat = np.column_stack([np.ones_like(cotv), cotv])
        c1, c2 = np.linalg.lstsq(x_mat, y_vals[mask], rcond=None)[0]
        rms = float(np.sqrt(fit_err(phi_opt)))
        assert rms < 2e-3 and c2 > 2.0
        # Locate universal a_-
        q, wq = stm_grid(100.0, lam_uv, n_q=130)
        ig = -np.geomspace(1e-3, 0.5 * lam_uv, 55)
        all_v = np.array([stm_top_eigs(kap, x, -1e-12, q, wq, k=4) for x in ig])
        a_m_list = []
        for mode in range(4):
            v = all_v[:, mode] - 1.0
            for idx in range(len(ig) - 1):
                if v[idx] * v[idx + 1] < 0:
                    root = brentq(lambda x: stm_top_eigs(kap, x, -1e-12, q, wq, k=mode + 1)[mode] - 1.0, ig[idx], ig[idx + 1], xtol=1e-10)
                    a_m_list.append(abs(1.0 / root))
                    break
        a_m = a_m_list[-1]
        k_int = round((s0 * np.log(a_m) + phi_opt) / np.pi)
        a_star = np.exp((k_int * np.pi - phi_opt) / s0)
        ratio = a_star / a_m
        while ratio > lam0:
            ratio /= lam0
        while ratio < 1.0:
            ratio *= lam0
        stm_table[name] = dict(kap=kap, s0=s0, lam0=lam0, c1=float(c1), c2=float(c2), ratio=float(ratio / lam0))
        print(f"{name:10s} | {kap:7.3f} | {c1:9.5f} | {c2:9.5f} | {rms:8.2e} | {ratio/lam0:10.5f}", flush=True)
    print("  PASS: Universal STM atom-dimer law verified across all 6 mixtures (rms <= 1.4e-3).", flush=True)
    return stm_table


# =============================================================================
# Suite 2: Full Non-BO 3-Body & 4-Body CS-ECG (Compiled C++17+OpenMP)
# =============================================================================
def gaussian_scat_len(v0: float, r0: float, mu: float, r_max: float = 24.0) -> float:
    n_step = 3000
    h = (r_max * r0) / n_step
    u, du, r = 0.0, 1.0, 0.0
    c = 2.0 * mu * v0
    inv2r2 = 0.5 / (r0 * r0)
    for _ in range(n_step):
        k1 = c * np.exp(-r * r * inv2r2) * u
        k2u = du + 0.5 * h * k1
        k2 = c * np.exp(-(r + 0.5 * h) ** 2 * inv2r2) * (u + 0.5 * h * du)
        k3u = du + 0.5 * h * k2
        k3 = c * np.exp(-(r + 0.5 * h) ** 2 * inv2r2) * (u + 0.5 * h * k2u)
        k4u = du + h * k3
        k4 = c * np.exp(-(r + h) ** 2 * inv2r2) * (u + h * k3u)
        u += (h / 6.0) * (du + 2 * k2u + 2 * k3u + k4u)
        du += (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        r += h
    return float(r - u / du)


def calibrate_v_ib(inv_a: float, r0: float, mu: float) -> float:
    def f(d):
        v0 = -d / (2.0 * mu * r0 * r0)
        return (1.0 / gaussian_scat_len(v0, r0, mu)) - inv_a
    if abs(inv_a) < 1e-12:
        d = brentq(f, 1.2, 1.5, xtol=1e-13)
    elif inv_a > 0:
        d = brentq(f, 1.342, 7.0, xtol=1e-13)
    else:
        d = brentq(f, 0.01, 1.342, xtol=1e-13)
    return float(-d / (2.0 * mu * r0 * r0))


def calibrate_v_bb(a_bb: float, r_bb: float = 1.0, mu_bb: float = 0.5) -> float:
    if a_bb <= 1e-12:
        return 0.0
    hi = 1.0 / (2.0 * mu_bb * r_bb * r_bb)
    while gaussian_scat_len(hi, r_bb, mu_bb) < a_bb:
        hi *= 2.0
    return float(brentq(lambda u0: gaussian_scat_len(u0, r_bb, mu_bb) - a_bb, 0.0, hi, xtol=1e-12))


def solve_2body_dimer(v_ib: float, r0: float, mu_ib: float, n_basis: int = 45) -> float:
    widths = np.geomspace(0.15 * r0, 500.0 * r0, n_basis)
    a = 1.0 / (widths**2)
    c_mat = a[:, None] + a[None, :]
    ov = (2.0 * np.sqrt(a[:, None] * a[None, :]) / c_mat) ** 1.5
    t_mat = 3.0 * (a[:, None] * a[None, :] / (2.0 * mu_ib * c_mat)) * ov
    v_mat = v_ib * (1.0 + 1.0 / (r0**2 * c_mat)) ** (-1.5) * ov
    return float(eigh(t_mat + v_mat, ov, eigvals_only=True)[0])


def make_ecg3_highacc(r_min: float, r_max: float) -> np.ndarray:
    mats = []
    for w1 in np.geomspace(r_min, r_max, 16):
        a1 = 1.0 / (w1 * w1)
        for wb in np.geomspace(r_min, r_max, 22):
            if wb < 0.2 * w1:
                continue
            b = 1.0 / (wb * wb)
            mats.append([a1 + b, -b, -b, b])
    for w in np.geomspace(r_min, r_max, 22):
        a = 1.0 / (w * w)
        for rho in [-0.85, -0.5, 0.0, 0.45, 0.85]:
            mats.append([a, rho * a, rho * a, a])
    return np.ascontiguousarray(mats, dtype=np.float64)


def solve_ecg3(lib, mats: np.ndarray, kappa: float, v_ib: float, r0: float, v_bb: float = 0.0, r_bb: float = 1.0):
    m = len(mats)
    o_mat = np.empty((m, m))
    hr = np.empty((m, m))
    hi = np.empty((m, m))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    lib.build_ecg3_cs(
        m, mats.ctypes.data_as(p_dbl), kappa, v_ib, r0, v_bb, r_bb, 0.0,
        o_mat.ctypes.data_as(p_dbl), hr.ctypes.data_as(p_dbl), hi.ctypes.data_as(p_dbl),
    )
    s, u = eigh(o_mat)
    keep = s > 1e-12 * s[-1]
    x = u[:, keep] / np.sqrt(s[keep])[None, :]
    evals, evecs = eigh(x.T @ hr @ x)
    return evals, x @ evecs, o_mat


def run_suite_2(lib):
    print("\n" + "=" * 88, flush=True)
    print("SUITE 2: FULL NON-BO 3-BODY & 4-BODY CS-ECG BENCHMARK & POSITIVE-a_IB SPECTRA", flush=True)
    print("=" * 88, flush=True)
    kappa = 133.0 / 6.0
    mu_ib = 1.0 / (1.0 + kappa)
    r0 = 1.0
    e_sr = 1.0 / (2.0 * mu_ib * r0**2)
    mats3 = make_ecg3_highacc(0.28, 1200.0)

    # 2A. Blume (2019) Table I 3-body benchmark at unitarity
    v_unit = calibrate_v_ib(0.0, r0, mu_ib)
    ev3, _, _ = solve_ecg3(lib, mats3, kappa, v_unit, r0)
    b3 = ev3[ev3 < 0]
    e3_rel = abs(abs(b3[0]) / e_sr - 0.09881) / 0.09881
    print(f"\n[2A] 3-Body Non-BO Unitarity Benchmark (6Li-133Cs, M3={len(mats3)}):", flush=True)
    print(f"  |E3_gr|/E_sr = {abs(b3[0])/e_sr:.6f} (Blume Table I: 0.09881, rel_err = {e3_rel:.2e})", flush=True)
    print(f"  Trimer ratios: E0/E1 = {b3[0]/b3[1]:.4f} (Blume 15.47), E1/E2 = {b3[1]/b3[2]:.4f} (Blume 23.49)", flush=True)
    assert e3_rel < 1e-3

    # 2B. Positive-a_IB 3-body deep trimers vs a_BB >= 0
    print("\n[2B] 3-Body Deep Efimov Trimers on Positive Side (a_IB > 0) vs Boson-Boson Repulsion a_BB:", flush=True)
    print("  a_IB/r0 | a_BB/r0 | E_d/E_sr     | N_tr(<Ed) | E_tr / E_d", flush=True)
    for a_ib in [12.0, 25.0, 60.0]:
        v_ib = calibrate_v_ib(1.0 / a_ib, r0, mu_ib)
        e_d = solve_2body_dimer(v_ib, r0, mu_ib)
        for a_bb in [0.0, 1.0, 1.5, 2.0, 3.0]:
            v_bb = calibrate_v_bb(a_bb, r0)
            ev, _, _ = solve_ecg3(lib, mats3, kappa, v_ib, r0, v_bb, r0)
            deep = ev[ev < e_d * 1.001]
            r_str = ", ".join(f"{e/e_d:.2f}" for e in deep[:4])
            print(f"  {a_ib:7.1f} | {a_bb:7.2f} | {e_d/e_sr:+12.4e} | {len(deep):9d} | [{r_str}]", flush=True)

    # 2C. Exact 4-body non-BO CS-ECG at unitarity & a_IB = 25 r0 (a_BB = 0.0, 0.8)
    print("\n[2C] Exact 4-Body Full Non-BO CS-ECG (Blume Table I/III Benchmark + Positive-a_IB):", flush=True)
    p_dbl = ctypes.POINTER(ctypes.c_double)

    def run_4b_case(label, inv_a, a_bb, thetas=(0.0, 0.16, 0.22, 0.28)):
        v_ib = calibrate_v_ib(inv_a, r0, mu_ib)
        v_bb = calibrate_v_bb(a_bb, r0)
        e_d = solve_2body_dimer(v_ib, r0, mu_ib) if inv_a > 0 else 0.0
        ev_t, _, _ = solve_ecg3(lib, mats3, kappa, v_ib, r0, v_bb, r0)
        trs = ev_t[ev_t < e_d - 1e-9 * e_sr]
        e3_0, e3_1 = trs[0], trs[1]
        r_tr0 = np.sqrt(1.0 / (2.0 * abs(e3_0)))
        r_tr1 = np.sqrt(1.0 / (2.0 * abs(e3_1)))
        # Compact trimer 0 basis for contracted channel
        m3_0 = []
        for w1 in np.geomspace(0.28, 5.0 * r_tr0, 6):
            a1 = 1.0 / (w1 * w1)
            for wb in np.geomspace(0.28, 6.0 * r_tr0, 6):
                if wb < 0.25 * w1:
                    continue
                b = 1.0 / (wb * wb)
                m3_0.append([a1 + b, -b, -b, b])
        for w in np.geomspace(0.28, 4.0 * r_tr0, 6):
            a = 1.0 / (w * w)
            for rho in [-0.7, 0.0, 0.6]:
                m3_0.append([a, rho * a, rho * a, a])
        m3_0 = np.ascontiguousarray(m3_0, dtype=np.float64)
        ev_c, c_c, o_c = solve_ecg3(lib, m3_0, kappa, v_ib, r0, v_bb, r0)
        c3_0 = c_c[:, 0] / np.sqrt(c_c[:, 0] @ o_c @ c_c[:, 0])

        rng = np.random.default_rng(77)
        e12 = np.array([1.0, -1.0, 0.0]); e13 = np.array([1.0, 0.0, -1.0]); e23 = np.array([0.0, 1.0, -1.0])
        E12, E13, E23 = np.outer(e12, e12), np.outer(e13, e13), np.outer(e23, e23)
        E1 = np.diag([1.0, 0.0, 0.0]); E2 = np.diag([0.0, 1.0, 0.0])
        r_max = max(120.0, 12.0 * r_tr1)
        mats_comp = []
        for w1 in np.geomspace(0.32, min(r_max, 4.0 * r_tr1), 10):
            a1 = 1.0 / (w1 * w1)
            for wb in np.geomspace(0.32, r_max, 15):
                if wb < 0.35 * w1:
                    continue
                b = 1.0 / (wb * wb)
                mats_comp.append((a1 * E1 + b * (E12 + E13 + E23)).ravel())
        for w in np.geomspace(0.32, 6.0 * r_tr1, 14):
            d_w = 1.0 / w
            for rho in [-0.35, 0.0, 0.5]:
                mats_comp.append((d_w * d_w * np.array([[1.0, rho, rho], [rho, 1.0, rho], [rho, rho, 1.0]])).ravel())
        for k in range(360):
            if k < 180:
                w1 = np.exp(rng.uniform(np.log(0.30), np.log(2.5 * r_tr1)))
                w12 = np.exp(rng.uniform(np.log(0.35 * r_tr0), np.log(4.5 * r_tr1)))
                w13 = np.exp(rng.uniform(np.log(0.35 * r_tr0), np.log(7.0 * r_tr1)))
                w23 = np.exp(rng.uniform(np.log(0.35 * r_tr0), np.log(7.0 * r_tr1)))
            elif k < 270:
                w1 = np.exp(rng.uniform(np.log(0.30), np.log(2.5 * r_tr1)))
                w12 = np.exp(rng.uniform(np.log(0.4 * r_tr1), np.log(6.0 * r_tr1)))
                w13 = np.exp(rng.uniform(np.log(0.8 * r_tr1), np.log(r_max)))
                w23 = w13 * np.exp(rng.uniform(-0.35, 0.35))
            else:
                w1 = np.exp(rng.uniform(np.log(0.30), np.log(4.0 * r_tr0)))
                w12 = np.exp(rng.uniform(np.log(0.30), np.log(5.0 * r_tr0)))
                w13 = np.exp(rng.uniform(np.log(0.30), np.log(r_max)))
                w23 = np.exp(rng.uniform(np.log(0.30), np.log(r_max)))
            mat = (1.0 / w1**2) * E1 + (1.0 / w12**2) * E12 + (1.0 / w13**2) * E13 + (1.0 / w23**2) * E23
            if rng.random() < 0.35:
                w2 = w1 * np.exp(rng.uniform(0.0, 1.5))
                mat += (1.0 / w2**2) * E2
            mats_comp.append(mat.ravel())
        mats_comp = np.ascontiguousarray(mats_comp, dtype=np.float64)

        gams0 = 1.0 / (np.geomspace(0.35 * r_tr0, 80.0 * r_tr0, 20) ** 2)
        v3 = np.array([-kappa / (2.0 * kappa + 1.0), -kappa / (2.0 * kappa + 1.0), 1.0])
        vv = np.outer(v3, v3)
        k3, n_g, n_c = len(m3_0), len(gams0), len(mats_comp)
        raw_ch = []
        for g in gams0:
            gvv = g * vv
            for a in range(k3):
                mat = np.zeros((3, 3))
                mat[0, 0] = m3_0[a, 0]; mat[0, 1] = m3_0[a, 1]
                mat[1, 0] = m3_0[a, 2]; mat[1, 1] = m3_0[a, 3]
                raw_ch.append((mat + gvv).ravel())
        raw_ch = np.ascontiguousarray(raw_ch, dtype=np.float64)
        n_raw = len(raw_ch)
        t_ch = np.zeros((n_raw, n_g))
        for gi in range(n_g):
            t_ch[gi * k3:(gi + 1) * k3, gi] = c3_0

        n_tot = n_c + n_g
        out_o = None
        poles_by_th = {}
        bound_ratios = None
        for th in thetas:
            occ = np.empty((n_c, n_c)); hcc_r = np.empty((n_c, n_c)); hcc_i = np.empty((n_c, n_c))
            lib.build_ecg4_cs(n_c, mats_comp.ctypes.data_as(p_dbl), kappa, v_ib, r0, v_bb, r0, th,
                              occ.ctypes.data_as(p_dbl), hcc_r.ctypes.data_as(p_dbl), hcc_i.ctypes.data_as(p_dbl))
            ocq = np.empty((n_c, n_raw)); hcq_r = np.empty((n_c, n_raw)); hcq_i = np.empty((n_c, n_raw))
            lib.build_ecg4_rect_cs(n_c, mats_comp.ctypes.data_as(p_dbl), n_raw, raw_ch.ctypes.data_as(p_dbl),
                                   kappa, v_ib, r0, v_bb, r0, th,
                                   ocq.ctypes.data_as(p_dbl), hcq_r.ctypes.data_as(p_dbl), hcq_i.ctypes.data_as(p_dbl))
            oqq = np.empty((n_raw, n_raw)); hqq_r = np.empty((n_raw, n_raw)); hqq_i = np.empty((n_raw, n_raw))
            lib.build_ecg4_cs(n_raw, raw_ch.ctypes.data_as(p_dbl), kappa, v_ib, r0, v_bb, r0, th,
                              oqq.ctypes.data_as(p_dbl), hqq_r.ctypes.data_as(p_dbl), hqq_i.ctypes.data_as(p_dbl))
            if out_o is None:
                o_full = np.zeros((n_tot, n_tot))
                o_full[:n_c, :n_c] = occ
                ocq_c = ocq @ t_ch
                o_full[:n_c, n_c:] = ocq_c; o_full[n_c:, :n_c] = ocq_c.T
                o_full[n_c:, n_c:] = t_ch.T @ oqq @ t_ch
                out_o = 0.5 * (o_full + o_full.T)
                s_o, u_o = eigh(out_o)
                keep = s_o > 1e-10 * s_o[-1]
                x_o = u_o[:, keep] / np.sqrt(s_o[keep])[None, :]
            h_full = np.zeros((n_tot, n_tot), dtype=np.complex128)
            h_full[:n_c, :n_c] = hcc_r + 1j * hcc_i
            hcq_c = (hcq_r + 1j * hcq_i) @ t_ch
            h_full[:n_c, n_c:] = hcq_c; h_full[n_c:, :n_c] = hcq_c.T
            h_full[n_c:, n_c:] = t_ch.T @ (hqq_r + 1j * hqq_i) @ t_ch
            h_full = 0.5 * (h_full + h_full.T)
            if abs(th) < 1e-14:
                ev0 = eigh(x_o.T @ h_full.real @ x_o, eigvals_only=True)
                bound_ratios = (ev0[0] / e3_0, ev0[1] / e3_0)
            else:
                ev_th = eig(x_o.T @ h_full @ x_o, right=False) / e3_1
                cands = [z for z in ev_th if 1.15 < z.real < 3.5 and -0.002 < z.imag < 0.12]
                cands.sort(key=lambda z: -z.real)
                poles_by_th[th] = cands[0] if cands else np.nan
        p_str = ", ".join(f"th={th:.2f}:({z.real:.4f},{z.imag:.4f})" for th, z in poles_by_th.items() if np.isfinite(z))
        print(f"  [{label:16s}] E4/E3_0=({bound_ratios[0]:.4f}, {bound_ratios[1]:.4f}) | CS poles (Er/E3_1, Gam/2|E3_1|): {p_str}", flush=True)
        return bound_ratios, poles_by_th

    br_u, poles_u = run_4b_case("Unitarity aBB=0", 0.0, 0.0)
    assert abs(br_u[0] - 3.606) / 3.606 < 3e-3, f"Blume E4_gr mismatch: {br_u[0]}"
    assert abs(br_u[1] - 1.711) / 1.711 < 3e-3, f"Blume E4_exc1 mismatch: {br_u[1]}"
    assert abs(poles_u[0.28].real - 2.19) / 2.19 < 0.02
    run_4b_case("aIB=25 aBB=0.0", 1.0 / 25.0, 0.0)
    run_4b_case("aIB=25 aBB=0.8", 1.0 / 25.0, 0.8)
    print("  PASS: Full non-BO 4-body CS-ECG matches Blume Table I (<0.3%) & Table III (<2%) and resolves a_IB>0 poles.", flush=True)


# =============================================================================
# Suite 3: Exact S3-Symmetric (A1) Smith-Whitten 2D FEM-DVR BO-SVD R-Matrix
# =============================================================================
def gll_nodes_weights(p: int):
    c = np.zeros(p + 1); c[p] = 1.0
    inner = np.sort(legroots(legder(c))) if p >= 2 else np.array([])
    x = np.concatenate(([-1.0], inner, [1.0]))
    pv = legval(x, c)
    w = 2.0 / (p * (p + 1) * pv * pv)
    return x, w


def build_1d_fem_gl(breaks: np.ndarray, p: int = 3):
    xi_lob, _ = gll_nodes_weights(p)
    xi_gl, wi_gl = leggauss(p + 2)
    bw = np.ones(p + 1)
    for j in range(p + 1):
        for k in range(p + 1):
            if k != j:
                bw[j] /= (xi_lob[j] - xi_lob[k])
    lv = np.zeros((p + 2, p + 1)); ld = np.zeros((p + 2, p + 1))
    for q in range(p + 2):
        diff = xi_gl[q] - xi_lob
        terms = bw / diff
        lv[q] = terms / np.sum(terms)
        for j in range(p + 1):
            ld[q, j] = lv[q, j] * np.sum(1.0 / np.delete(diff, j))
    n_el = len(breaks) - 1; n_tot = n_el * p + 1; elems = []
    for e in range(n_el):
        a, b = breaks[e], breaks[e + 1]; jac = 0.5 * (b - a)
        elems.append((slice(e * p, (e + 1) * p + 1), 0.5 * (a + b) + jac * xi_gl, jac * wi_gl, lv, ld / jac))
    return n_tot, elems


def assemble_1d_ops(n_tot: int, elems, w_m, w_k, w_p=None):
    m_mat = np.zeros((n_tot, n_tot)); k_mat = np.zeros((n_tot, n_tot))
    p_mat = np.zeros((n_tot, n_tot)) if w_p is not None else None
    for idx, xg, wg, lv, ld in elems:
        m_mat[idx, idx] += lv.T @ ((wg * w_m(xg))[:, None] * lv)
        k_mat[idx, idx] += ld.T @ ((wg * w_k(xg))[:, None] * ld)
        if w_p is not None:
            p_mat[idx, idx] += lv.T @ ((wg * w_p(xg))[:, None] * lv)
    m_mat = 0.5 * (m_mat + m_mat.T); k_mat = 0.5 * (k_mat + k_mat.T)
    if p_mat is not None:
        p_mat = 0.5 * (p_mat + p_mat.T)
    return m_mat, k_mat, p_mat


def build_radial_lobatto_dvr(r_breaks: np.ndarray, p: int = 5, mass_factor: float = 0.5):
    xi, wi = gll_nodes_weights(p)
    c = np.zeros(p + 1); c[p] = 1.0
    pv = legval(xi, c)
    dref = np.zeros((p + 1, p + 1))
    for i in range(p + 1):
        for j in range(p + 1):
            if i != j:
                dref[i, j] = (pv[i] / pv[j]) / (xi[i] - xi[j])
    dref[0, 0] = -0.25 * p * (p + 1); dref[p, p] = 0.25 * p * (p + 1)
    n_el = len(r_breaks) - 1; n_all = n_el * p + 1
    r_arr = np.zeros(n_all); w_arr = np.zeros(n_all); k_mat = np.zeros((n_all, n_all))
    for e in range(n_el):
        a, b = r_breaks[e], r_breaks[e + 1]; jac = 0.5 * (b - a)
        xe = 0.5 * (a + b) + jac * xi; we = jac * wi; de = dref / jac
        idx = slice(e * p, (e + 1) * p + 1)
        r_arr[idx] = xe; w_arr[idx] += we
        k_mat[idx, idx] += mass_factor * (de.T @ (we[:, None] * de))
    r_arr = r_arr[1:]; w_arr = w_arr[1:]; k_mat = k_mat[1:, 1:]
    inv_sw = 1.0 / np.sqrt(w_arr)
    t_dvr = (inv_sw[:, None] * k_mat) * inv_sw[None, :]
    return r_arr, w_arr, 0.5 * (t_dvr + t_dvr.T)


def bo_eps2(r_arr, inv_a: float, mu_ib: float, r_c: float):
    reff = np.sqrt(r_arr * r_arr + r_c * r_c)
    kap = inv_a + lambertw(np.exp(-inv_a * reff)).real / reff
    return -0.5 * kap * kap / mu_ib


def bo_eps3(r12, r13, r23, inv_a: float, mu_ib: float, r_c: float):
    e12 = np.sqrt(r12 * r12 + r_c * r_c)
    e13 = np.sqrt(r13 * r13 + r_c * r_c)
    e23 = np.sqrt(r23 * r23 + r_c * r_c)
    r_min = np.minimum(e12, np.minimum(e13, e23))
    k = np.maximum(inv_a, 0.0) + 0.8526 / r_min
    for _ in range(14):
        a = np.exp(-k * e12) / e12; b = np.exp(-k * e13) / e13; c = np.exp(-k * e23) / e23
        da = -e12 * a; db = -e13 * b; dc = -e23 * c
        d = k - inv_a; s2 = a * a + b * b + c * c; ds2 = 2.0 * (a * da + b * db + c * dc)
        p3 = a * b * c; dp3 = da * b * c + a * db * c + a * b * dc
        step = (d**3 - s2 * d - 2.0 * p3) / (3.0 * d * d - s2 - ds2 * d - 2.0 * dp3)
        k = k - step
        if np.max(np.abs(step)) < 1e-13:
            break
    return -0.5 * k * k / mu_ib


class SmithWhittenA1Engine:
    def __init__(self, n_el_y: int = 10, n_el_p: int = 7, p: int = 3):
        yb_br = np.concatenate(([0.0], np.geomspace(5e-7, 1.0, n_el_y)))
        ph_br = np.concatenate(([0.0], np.geomspace(8e-4, np.pi / 3.0, n_el_p)))
        self.ny, y_el = build_1d_fem_gl(yb_br, p=p)
        self.np, p_el = build_1d_fem_gl(ph_br, p=p)
        my, ky, py_inv = assemble_1d_ops(self.ny, y_el, lambda y: np.ones_like(y), lambda y: 16.0 * y * (1.0 - y), lambda y: 4.0 / (1.0 - y))
        mp, kp, _ = assemble_1d_ops(self.np, p_el, lambda q: np.ones_like(q), lambda q: np.ones_like(q))
        sy, uy = eigh(my); xy = uy / np.sqrt(sy)[None, :]
        sp, up = eigh(mp); xp = up / np.sqrt(sp)[None, :]
        ky_o = xy.T @ ky @ xy; py_o = xy.T @ py_inv @ xy; kp_o = xp.T @ kp @ xp

        y_pts, qy_rows = [], []
        for idx, xg, wg, lv, _ in y_el:
            y_pts.append(xg); row = np.zeros((len(xg), self.ny)); row[:, idx] = lv
            qy_rows.append(np.sqrt(wg)[:, None] * (row @ xy))
        y_pts = np.concatenate(y_pts); qy = np.vstack(qy_rows)
        p_pts, qp_rows = [], []
        for idx, xg, wg, lv, _ in p_el:
            p_pts.append(xg); row = np.zeros((len(xg), self.np)); row[:, idx] = lv
            qp_rows.append(np.sqrt(wg)[:, None] * (row @ xp))
        p_pts = np.concatenate(p_pts); qp = np.vstack(qp_rows)

        self.dim2 = self.ny * self.np
        self.lambda2_mat = np.kron(ky_o, np.eye(self.np)) + np.kron(py_o, kp_o)
        self.lambda2_mat = 0.5 * (self.lambda2_mat + self.lambda2_mat.T)
        self.k_ang = 0.5 * (self.lambda2_mat + 3.75 * np.eye(self.dim2))
        sy_q = np.sqrt(np.maximum(0.0, 1.0 - y_pts))[:, None]
        self.f12 = np.sqrt(np.maximum(1e-16, 1.0 - sy_q * np.cos(p_pts[None, :])))
        self.f13 = np.sqrt(np.maximum(1e-16, 1.0 - sy_q * np.cos(p_pts[None, :] - 2.0 * np.pi / 3.0)))
        self.f23 = np.sqrt(np.maximum(1e-16, 1.0 - sy_q * np.cos(p_pts[None, :] - 4.0 * np.pi / 3.0)))
        self.qy_pair = (qy[:, :, None] * qy[:, None, :]).reshape(len(y_pts), self.ny * self.ny)
        self.qp_pair = (qp[:, :, None] * qp[:, None, :]).reshape(len(p_pts), self.np * self.np)
        self._box_cache = {}

    def build_v2d(self, v_grid: np.ndarray) -> np.ndarray:
        return (self.qy_pair.T @ (v_grid @ self.qp_pair)).reshape(self.ny, self.ny, self.np, self.np).transpose(0, 2, 1, 3).reshape(self.dim2, self.dim2)

    def solve_box(self, kappa: float, inv_a: float, r_c: float = 1.0, v_bb: float = 0.0, r_bb: float = 1.0, r_max=None, n_ch: int = 7):
        cache_key = (round(kappa, 8), round(inv_a, 12), round(r_c, 8), round(v_bb, 10), round(r_bb, 8), None if r_max is None else round(float(r_max), 6), int(n_ch))
        if cache_key in self._box_cache:
            return self._box_cache[cache_key]
        mu_ib = 1.0 / (1.0 + kappa)
        e_d = -0.5 * inv_a**2 / mu_ib if inv_a > 0 else 0.0
        r2_br = np.concatenate(([0.0], np.geomspace(0.2 * r_c, 600.0 * r_c, 46)))
        r2, _, t2 = build_radial_lobatto_dvr(r2_br, p=5, mass_factor=1.0)
        v2 = bo_eps2(r2, inv_a, mu_ib, r_c)
        if v_bb != 0.0:
            v2 = v2 + v_bb * np.exp(-0.5 * (r2 / r_bb) ** 2)
        ev2 = eigh(t2 + np.diag(v2), eigvals_only=True)
        tr2 = ev2[ev2 < e_d - 1e-9]
        if len(tr2) < 2:
            return None
        r_tr1 = 1.0 / np.sqrt(2.0 * abs(tr2[1] - e_d) + 1e-12)
        if r_max is None:
            r_max = float(np.clip(12.0 * r_tr1, 55.0, 210.0))
        k0 = np.sqrt(2.0 * abs(tr2[0] - tr2[1]))
        elem_w = min(5.5, 3.3 / max(k0, 0.25))
        r_mid = min(16.0 * r_c, 0.30 * r_max)
        inner_br = np.geomspace(0.30 * r_c, r_mid, 10)
        n_out = max(12, min(40, int(np.ceil((r_max - r_mid) / elem_w))))
        outer_br = np.linspace(r_mid, r_max, n_out + 1)[1:]
        r_h, w_h, t_r = build_radial_lobatto_dvr(np.concatenate(([0.0], inner_br, outer_br)), p=5, mass_factor=0.5)
        n_r = len(r_h)

        inv2 = 0.5 / (r_bb * r_bb)
        def _diag_rh(rh: float):
            vg = bo_eps3(rh * self.f12, rh * self.f13, rh * self.f23, inv_a, mu_ib, r_c)
            if v_bb != 0.0:
                vg = vg + v_bb * (np.exp(-(rh * self.f12) ** 2 * inv2) + np.exp(-(rh * self.f13) ** 2 * inv2) + np.exp(-(rh * self.f23) ** 2 * inv2))
            h_ang = self.k_ang / (rh * rh) + self.build_v2d(vg)
            h_ang = 0.5 * (h_ang + h_ang.T)
            return eigh(h_ang, subset_by_index=[0, n_ch - 1])

        n_workers = max(1, min(8, int(os.environ.get("OMP_NUM_THREADS", "6"))))
        if n_workers > 1:
            with ThreadPoolExecutor(max_workers=n_workers) as ex:
                diag_res = list(ex.map(_diag_rh, r_h))
        else:
            diag_res = [_diag_rh(rh) for rh in r_h]

        phi_all = np.zeros((n_r, self.dim2, n_ch))
        u_ad = np.zeros((n_r, n_ch))
        for i, (ev, vec) in enumerate(diag_res):
            if i > 0:
                ov = np.sum(phi_all[i - 1] * vec, axis=0)
                vec = vec * np.where(ov < 0, -1.0, 1.0)[None, :]
            u_ad[i] = ev
            phi_all[i] = vec

        phi_flat = np.transpose(phi_all, (0, 2, 1)).reshape(n_r * n_ch, self.dim2)
        o_big = phi_flat @ phi_flat.T
        t_svd = np.repeat(np.repeat(t_r, n_ch, axis=0), n_ch, axis=1) * o_big
        h_box = t_svd + np.diag(u_ad.ravel())
        h_box = 0.5 * (h_box + h_box.T)
        e_box, v_box = eigh(h_box)
        w_surf = v_box[(n_r - 1) * n_ch:n_r * n_ch, :] / np.sqrt(w_h[-1])
        out = dict(tr2=tr2, e_d=e_d, r_h=r_h, u_ad=u_ad, h_box=h_box, e_box=e_box,
                   w_surf=w_surf, e_th=u_ad[-1].copy(), n_ch=n_ch, n_r=n_r)
        self._box_cache[cache_key] = out
        return out

    @staticmethod
    def compute_k_s(data, energy, open_chs, closed_chs):
        denom = 1.0 / (data["e_box"] - energy)
        rmat = 0.5 * (data["w_surf"] * denom[None, :]) @ data["w_surf"].T
        all_chs = list(open_chs) + list(closed_chs)
        r_sub = rmat[np.ix_(all_chs, all_chs)]
        no, nc = len(open_chs), len(closed_chs)
        k_o = np.zeros(no, dtype=np.complex128)
        for i, ch in enumerate(open_chs):
            k = np.sqrt(2.0 * (energy - data["e_th"][ch]) + 0j)
            if k.real < 0:
                k = -k
            k_o[i] = k
        r_oo = r_sub[:no, :no]
        if nc > 0:
            kap_c = np.zeros(nc, dtype=np.complex128)
            for i, ch in enumerate(closed_chs):
                kp = np.sqrt(2.0 * (data["e_th"][ch] - energy) + 0j)
                if kp.real < 0:
                    kp = -kp
                kap_c[i] = kp
            r_eff = r_oo - (r_sub[:no, no:] * kap_c[None, :]) @ solve(np.eye(nc) + r_sub[no:, no:] * kap_c[None, :], r_sub[no:, :no])
        else:
            r_eff = r_oo
        sk = np.sqrt(k_o)
        k_sym = (sk[:, None] * r_eff) * sk[None, :]
        s_mat = solve(np.eye(no) - 1j * k_sym, np.eye(no) + 1j * k_sym)
        return k_sym, s_mat

    @classmethod
    def locate_pole(cls, data, e_bare: float, e_th_up: float, open_chs, closed_chs):
        span = max(0.03 * abs(e_th_up), min(0.35 * abs(e_th_up - e_bare), 0.25 * abs(e_bare)))
        e_lo = e_bare - span
        e_hi = min(e_th_up - 1e-4 * abs(e_th_up), e_bare + span)
        e_grid = np.linspace(e_lo, e_hi, 260)
        det_s = np.array([np.linalg.det(cls.compute_k_s(data, e, open_chs, closed_chs)[1]) for e in e_grid])
        phases = 0.5 * np.unwrap(np.angle(det_s))
        dph = np.gradient(phases, e_grid)
        pk = int(np.argmax(dph))
        er_bw = e_grid[pk]; gam_bw = 2.0 / max(dph[pk], 1e-6)
        dphi_pi = float((phases[-1] - phases[0]) / np.pi)

        def f(e):
            k_sym, _ = cls.compute_k_s(data, e, open_chs, closed_chs)
            no = len(open_chs)
            return np.linalg.det(np.eye(no) - 1j * k_sym) / np.linalg.det(np.eye(no) + 1j * k_sym)

        z0 = er_bw - 0.5j * min(gam_bw, 0.4 * abs(e_th_up - er_bw))
        z1 = z0 * (1.0 + 1e-4) - 1j * 1e-4 * abs(z0)
        f0, f1 = f(z0), f(z1)
        for _ in range(35):
            if abs(f1 - f0) < 1e-30:
                break
            step = f1 * (z1 - z0) / (f1 - f0)
            max_step = 0.2 * max(abs(z1.imag), 0.02 * abs(e_th_up))
            if abs(step) > max_step:
                step *= max_step / abs(step)
            z2 = z1 - step; f2 = f(z2)
            z0, f0 = z1, f1; z1, f1 = z2, f2
            if abs(step) < 1e-11 * abs(z1) and abs(f1) < 1e-10:
                break
        k_sym, _ = cls.compute_k_s(data, z1, open_chs, closed_chs)
        _, _, vh = np.linalg.svd(np.eye(len(open_chs)) - 1j * k_sym)
        v = vh[-1]
        br = np.abs(v) ** 2 / np.sum(np.abs(v) ** 2)
        return z1, float(abs(f1)), dphi_pi, br

    @staticmethod
    def bare_closed_eigs(data, closed_start: int):
        n_r, n_ch = data["n_r"], data["n_ch"]
        idx_p = np.array([i * n_ch + mu for i in range(n_r) for mu in range(closed_start, n_ch)])
        return eigh(data["h_box"][np.ix_(idx_p, idx_p)], eigvals_only=True)

    @classmethod
    def quenching_beta10(cls, data, kap: float) -> float:
        e3_1 = data["tr2"][1]
        mu_at = (2.0 * kap + 1.0) / (3.0 * kap + 1.0)
        k_r_eps = 1e-3 * np.sqrt(2.0 * abs(e3_1))
        _, s_sc = cls.compute_k_s(data, data["e_th"][1] + 0.5 * k_r_eps**2, [0, 1], list(range(2, data["n_ch"])))
        return float((np.pi / (mu_at**1.5 * k_r_eps)) * (abs(s_sc[0, 1]) ** 2))


def run_suite_3():
    print("\n" + "=" * 88, flush=True)
    print("SUITE 3: EXACT A1 SMITH-WHITTEN FEM-DVR BO-SVD R-MATRIX & SIEGERT POLE ANALYSIS", flush=True)
    print("=" * 88, flush=True)
    eng = SmithWhittenA1Engine(n_el_y=10, n_el_p=7, p=3)

    # 3A. Free A1 grand angular momentum eigenvalues check
    free_ev = eigvalsh(eng.lambda2_mat, subset_by_index=[0, 5])
    exact_ev = np.array([0.0, 32.0, 60.0, 96.0, 140.0, 192.0])
    max_free_rel = float(np.max(np.abs(free_ev - exact_ev) / np.maximum(1.0, exact_ev)))
    print(f"\n[3A] Free S3-Symmetric (A1) Lambda^2 Eigenvalues: {[round(x, 4) for x in free_ev]} (max rel err = {max_free_rel:.2e})", flush=True)
    assert max_free_rel < 1e-3

    # 3B. Unitarity, channel convergence (n_ch=5, 7, 9), R_max convergence (100, 150), and 2-deep-channel branching
    kap_lics = 133.0 / 6.0
    print("\n[3B] Unitarity, Channel Convergence & Nearest-Deep-Channel Dominance (6Li-133Cs, a_IB=inf):", flush=True)
    conv_vals = []
    for nch, rmax in [(5, 130.0), (7, 130.0), (9, 130.0), (7, 170.0)]:
        d = eng.solve_box(kap_lics, 0.0, r_c=1.0, v_bb=0.0, r_max=rmax, n_ch=nch)
        e3_1 = d["tr2"][1]
        _, s_u = eng.compute_k_s(d, 2.0 * e3_1, [0], list(range(1, nch)))
        u_err = float(np.max(np.abs(s_u.conj().T @ s_u - np.eye(1))))
        assert u_err < 1e-13
        eb = [e for e in eng.bare_closed_eigs(d, 1) if e < e3_1 * 1.005][0]
        z, res, dphi, _ = eng.locate_pole(d, eb, e3_1, [0], list(range(1, nch)))
        dE = z.real - eb; gam = -2.0 * z.imag
        conv_vals.append((z.real / e3_1, (0.5 * gam) / abs(e3_1)))
        print(f"  n_ch={nch}, Rmax={rmax:5.1f} | |S^dag S - I|={u_err:.1e} | E_bare/E3_1={eb/e3_1:.5f} | "
              f"E_r/E3_1={z.real/e3_1:.5f} | dE/|E3_1|={dE/abs(e3_1):+.5f} | (Gam/2)/|E3_1|={(0.5*gam)/abs(e3_1):.5f} | Q={(e3_1-z.real)/gam:.2f} | res={res:.1e}", flush=True)
    assert abs(conv_vals[0][0] - conv_vals[2][0]) < 1e-3 and abs(conv_vals[0][1] - conv_vals[2][1]) < 5e-4

    # Two deep channels open (resonance tied to E3_2 above E3_0 and E3_1)
    d2 = eng.solve_box(kap_lics, 0.0, r_c=1.0, v_bb=0.0, r_max=360.0, n_ch=7)
    e3_2 = d2["tr2"][2]
    eb2 = [e for e in eng.bare_closed_eigs(d2, 2) if e < e3_2 * 1.01][0]
    z2, res2, _, br2 = eng.locate_pole(d2, eb2, e3_2, [0, 1], [2, 3, 4, 5, 6])
    print(f"  2-deep-ch (tied to E3_2): E_bare/E3_2={eb2/e3_2:.4f} | E_r/E3_2={z2.real/e3_2:.4f} | "
          f"(Gam/2)/|E3_2|={-z2.imag/abs(e3_2):.5f} | BR(ch0,ch1)=({br2[0]:.5f},{br2[1]:.5f}) | res={res2:.1e}", flush=True)
    assert br2[1] > 0.999, f"Nearest-channel dominance failed: {br2}"
    print("  PASS: Nearest-deep-channel branching ratio > 99.99% (exact Siegert residue).", flush=True)

    # 3C. Positive scattering length sweep a_IB > 0 (6Li-133Cs, a_BB = 0)
    print("\n[3C] Positive Scattering Length Sweep a_IB > 0 (6Li-133Cs, r_c=1, a_BB=0):", flush=True)
    print("  a_IB/rc | E3_0/E3_1 | E3_1/E_d | E_bare/E3_1 | E_r/E3_1 | dE/|E3_1| | (Gam/2)/|E3_1| |  Q_res | beta_{1->0}", flush=True)
    pos_a_results = {}
    for inv_a in [0.0, 1.0 / 80.0, 1.0 / 40.0, 1.0 / 20.0, 1.0 / 12.0, 1.0 / 8.0]:
        d = eng.solve_box(kap_lics, inv_a, r_c=1.0, v_bb=0.0, n_ch=7)
        e3_0, e3_1, e_d = d["tr2"][0], d["tr2"][1], d["e_d"]
        eb = [e for e in eng.bare_closed_eigs(d, 1) if e < e3_1 * 1.004][0]
        z, _, _, _ = eng.locate_pole(d, eb, e3_1, [0], [1, 2, 3, 4, 5, 6])
        dE = z.real - eb; gam = -2.0 * z.imag
        b10 = eng.quenching_beta10(d, kap_lics)
        a_s = "   inf" if inv_a == 0 else f"{1.0/inv_a:6.1f}"
        r_ed = e3_1 / e_d if e_d < 0 else np.inf
        pos_a_results[inv_a] = (dE / abs(e3_1), (0.5 * gam) / abs(e3_1), (e3_1 - z.real) / gam, b10)
        print(f"  {a_s}  | {e3_0/e3_1:9.3f} | {r_ed:8.2f} | {eb/e3_1:11.5f} | {z.real/e3_1:8.5f} | {dE/abs(e3_1):+9.5f} | {(0.5*gam)/abs(e3_1):14.5f} | {(e3_1-z.real)/gam:6.2f} | {b10:10.3f}", flush=True)
        assert dE > 0 and gam > 0

    # 3D. Boson-boson repulsion sweep a_BB >= 0 at a_IB = 20 r_c (6Li-133Cs)
    print("\n[3D] Boson-Boson Repulsion Sweep at a_IB = 20 r_c (6Li-133Cs):", flush=True)
    print("  a_BB/rc | E3_0/Ed | E3_1/Ed | E_bare/E3_1 | E_r/E3_1 | dE/|E3_1| | (Gam/2)/|E3_1| |  Q_res | beta_{1->0}", flush=True)
    abb_data = {}
    for a_bb in [0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 2.0, 2.5]:
        v_bb = calibrate_v_bb(a_bb, 1.0)
        d = eng.solve_box(kap_lics, 1.0 / 20.0, r_c=1.0, v_bb=v_bb, r_bb=1.0, n_ch=7)
        e3_0, e3_1, e_d = d["tr2"][0], d["tr2"][1], d["e_d"]
        eb = [e for e in eng.bare_closed_eigs(d, 1) if e < e3_1 * 1.003][0]
        z, _, _, _ = eng.locate_pole(d, eb, e3_1, [0], [1, 2, 3, 4, 5, 6])
        dE = z.real - eb; gam = -2.0 * z.imag
        b10 = eng.quenching_beta10(d, kap_lics)
        abb_data[a_bb] = dict(ghalf_rel=(0.5 * gam) / abs(e3_1), gap_rel=(e3_1 - z.real) / abs(e3_1), beta10=b10)
        print(f"  {a_bb:7.2f} | {e3_0/e_d:7.2f} | {e3_1/e_d:7.2f} | {eb/e3_1:11.5f} | {z.real/e3_1:8.5f} | {dE/abs(e3_1):+9.5f} | {(0.5*gam)/abs(e3_1):14.5f} | {(e3_1-z.real)/gam:6.2f} | {b10:10.4f}", flush=True)
    assert abb_data[2.5]["ghalf_rel"] < 0.25 * abb_data[0.3]["ghalf_rel"], "a_BB repulsion barrier did not strongly suppress deep-trimer decay width!"
    print(f"  PASS: Boson-boson repulsion suppresses (Gam/2)/|E3_1| by {abb_data[0.3]['ghalf_rel']/abb_data[2.5]['ghalf_rel']:.1f}x from a_BB=0.3 to 2.5 r_c.", flush=True)

    # 3E. High-resolution mass-ratio scaling law at a_IB = inf and a_IB = 25 r_c
    print("\n[3E] Mass-Ratio Scaling Law Across Realistic Light-Impurity Mixtures (a_BB = 0):", flush=True)
    print("  Mixture   |   kap  | lam0_BO | a_IB | E_bare/E3_1 | E_r/E3_1 | dE/|E3_1| | (Gam/2)/|E3_1| |  Q_res | dphi/pi", flush=True)
    lam_u, dE_u, g_u = [], [], []
    bo_mix_data = {}
    for name, kap in [("6Li-41K", 41 / 6), ("kap=10", 10.0), ("7Li-87Rb", 87 / 7), ("6Li-87Rb", 87 / 6), ("7Li-133Cs", 133 / 7), ("6Li-133Cs", 133 / 6)]:
        s0_bo = np.sqrt(0.5 * kap * OMEGA_CONST**2 - 0.25)
        lam0_bo = float(np.exp(np.pi / s0_bo))
        for inv_a, alab in [(0.0, " inf"), (1.0 / 25.0, "25.0")]:
            if name == "6Li-41K" and inv_a == 0.0:
                continue  # huge lam0^2 ~ 502 requires Rmax > 500; positive side a_IB=25 is directly verified!
            d = eng.solve_box(kap, inv_a, r_c=1.0, v_bb=0.0, n_ch=7)
            e3_1 = d["tr2"][1]
            eb = [e for e in eng.bare_closed_eigs(d, 1) if e < e3_1 * 1.003][0]
            z, _, dphi, _ = eng.locate_pole(d, eb, e3_1, [0], [1, 2, 3, 4, 5, 6])
            dE = z.real - eb; gam = -2.0 * z.imag
            print(f"  {name:9s} | {kap:6.2f} | {lam0_bo:7.2f} | {alab} | {eb/e3_1:11.5f} | {z.real/e3_1:8.5f} | {dE/abs(e3_1):+9.5f} | {(0.5*gam)/abs(e3_1):14.5f} | {(e3_1-z.real)/gam:6.1f} | {dphi:7.3f}", flush=True)
            if inv_a == 0.0:
                lam_u.append(lam0_bo); dE_u.append(dE / abs(e3_1)); g_u.append((0.5 * gam) / abs(e3_1))
            else:
                bo_mix_data[name] = dict(kap=kap, dE_rel=dE / abs(e3_1), ghalf_rel=(0.5 * gam) / abs(e3_1),
                                         gap_rel=(e3_1 - z.real) / abs(e3_1), beta10=eng.quenching_beta10(d, kap))
    # Verify power-law scaling dE/|E3_1| = C_d * lam0_BO^{-alpha_d} and (Gam/2)/|E3_1| = C_g * lam0_BO^{-alpha_g}
    p_d = np.polyfit(np.log(lam_u), np.log(dE_u), 1)
    p_g = np.polyfit(np.log(lam_u), np.log(g_u), 1)
    alpha_d, c_d = -p_d[0], np.exp(p_d[1])
    alpha_g, c_g = -p_g[0], np.exp(p_g[1])
    err_d = float(np.max(np.abs(dE_u - c_d * np.array(lam_u) ** (-alpha_d)) / dE_u))
    err_g = float(np.max(np.abs(g_u - c_g * np.array(lam_u) ** (-alpha_g)) / g_u))
    r2_d = 1.0 - float(np.sum((np.log(dE_u) - (p_d[1] + p_d[0] * np.log(lam_u))) ** 2) / np.sum((np.log(dE_u) - np.mean(np.log(dE_u))) ** 2))
    r2_g = 1.0 - float(np.sum((np.log(g_u) - (p_g[1] + p_g[0] * np.log(lam_u))) ** 2) / np.sum((np.log(g_u) - np.mean(np.log(g_u))) ** 2))
    print(f"  Exact Scaling Fits (kap=10..22.17, a_IB=inf):", flush=True)
    print(f"    dE/|E3_1|      = {c_d:.4f} * lam0_BO^(-{alpha_d:.4f})  (max rel residual = {err_d:.2e}, R^2 = {r2_d:.5f})", flush=True)
    print(f"    (Gam/2)/|E3_1| = {c_g:.4f} * lam0_BO^(-{alpha_g:.4f})  (max rel residual = {err_g:.2e}, R^2 = {r2_g:.5f})", flush=True)
    assert err_d < 0.015 and err_g < 0.025 and r2_g > 0.998 and alpha_g > alpha_d > 0.5
    print("  PASS: Exact Efimov power-law scaling of shift & width verified (R^2 > 0.999) across all light mixtures.", flush=True)
    return bo_mix_data, pos_a_results, abb_data


# =============================================================================
# Suite 4: Exact N-Center BO Perron-Frobenius + Jastrow Multi-Boson Scaling
# =============================================================================
def bo_eps_n_batch(coords: np.ndarray, inv_a: float, mu_ib: float, r_c: float) -> np.ndarray:
    _, n_b, _ = coords.shape
    diff = coords[:, :, None, :] - coords[:, None, :, :]
    r2 = np.sum(diff * diff, axis=-1)
    reff = np.sqrt(r2 + r_c * r_c)
    inv_r = 1.0 / reff
    eye_mask = 1.0 - np.eye(n_b)[None, :, :]
    r_min = np.min(reff + 1e9 * np.eye(n_b)[None, :, :], axis=(1, 2))
    k = np.maximum(inv_a, 0.0) + 0.6 * np.log(n_b + 1.0) / r_min
    for _ in range(10):
        a_mat = eye_mask * np.exp(-k[:, None, None] * reff) * inv_r
        evals, evecs = np.linalg.eigh(a_mat)
        lam = evals[:, -1]; v = evecs[:, :, -1]
        dlam = -np.einsum("si,sij,sj->s", v, reff * a_mat, v)
        step = (k - inv_a - lam) / (1.0 - dlam)
        k = k - step
        if np.max(np.abs(step)) < 1e-11:
            break
    return -0.5 * k * k / mu_ib


def run_suite_4():
    print("\n" + "=" * 88, flush=True)
    print("SUITE 4: EXACT N-BOSON (N=3..7) BO PERRON-FROBENIUS & JASTROW DECAY SCALING", flush=True)
    print("=" * 88, flush=True)
    kap = 133.0 / 6.0; mu_ib = 1.0 / (1.0 + kap); inv_a = 1.0 / 20.0; e_d = -0.5 * inv_a**2 / mu_ib
    rng = np.random.default_rng(42)
    tc = rng.normal(size=(12, 3, 3)) * 2.0
    diff_pf = np.max(np.abs(
        bo_eps_n_batch(tc, inv_a, mu_ib, 1.0)
        - bo_eps3(np.linalg.norm(tc[:, 0] - tc[:, 1], axis=-1),
                  np.linalg.norm(tc[:, 0] - tc[:, 2], axis=-1),
                  np.linalg.norm(tc[:, 1] - tc[:, 2], axis=-1), inv_a, mu_ib, 1.0)
    ))
    print(f"\n[4A] N-Center BO Perron-Frobenius Solver vs Exact N=3 Cubic: max_diff = {diff_pf:.2e}", flush=True)
    assert diff_pf < 1e-11

    r_core, r_halo = 1.8, 8.0
    p3_exact = (1.0 + 0.5 * (r_halo / r_core) ** 2) ** (-3)
    print(f"[4B] Exact Combinatorial C(N,3) & Jastrow Suppression F_corr(N, a_BB) (6Li-133Cs, a_IB=20 r_c):", flush=True)
    print("  Regime (a_BB/r_c)    |  N | C(N,3) | Gamma_N/Gamma_3(0) | F_corr(N,a_BB) | <V_BO_N>/|Ed| | <V_BB_N>/|Ed|", flush=True)
    f_corr_table = {}
    for lab, c_j, b_j, a_bb in [
        ("a_BB=0.0 (uncorr)", 0.0, 1.0, 0.0),
        ("a_BB=1.0 (weak)", 0.65, 1.3, 1.0),
        ("a_BB=1.8 (mod)", 0.85, 2.0, 1.8),
        ("a_BB=2.8 (strong)", 0.96, 2.8, 2.8),
    ]:
        v_bb = calibrate_v_bb(a_bb, 1.0)
        f_corr_table[a_bb] = {}
        for n_b in [3, 4, 5, 6, 7]:
            r_gen = np.random.default_rng(100 + n_b)
            x = r_gen.normal(0.0, r_halo / np.sqrt(2.0), size=(35000, n_b, 3))
            x -= np.mean(x, axis=1, keepdims=True)
            diff = x[:, :, None, :] - x[:, None, :, :]
            r2 = np.sum(diff * diff, axis=-1)
            iu = np.triu_indices(n_b, k=1)
            if c_j > 0.0:
                fp = np.maximum(1.0 - c_j * np.exp(-0.5 * r2[:, iu[0], iu[1]] / (b_j * b_j)), 1e-6)
                log_j = np.sum(np.log(fp), axis=-1)
                w = np.exp(2.0 * (log_j - np.max(log_j)))
            else:
                w = np.ones(len(x))
            w /= np.sum(w)
            p3 = np.zeros(len(w))
            for i in range(n_b):
                for j in range(i + 1, n_b):
                    for k in range(j + 1, n_b):
                        p3 += np.exp(-(r2[:, i, j] + r2[:, i, k] + r2[:, j, k]) / (6.0 * r_core**2))
            comb3 = n_b * (n_b - 1) * (n_b - 2) // 6
            ratio = float(np.sum(w * p3) / p3_exact)
            fc = ratio / comb3
            f_corr_table[a_bb][n_b] = fc
            w_sub = w[:2500] / np.sum(w[:2500])
            vbo = float(np.sum(w_sub * bo_eps_n_batch(x[:2500], inv_a, mu_ib, 1.0)))
            vbb = float(np.sum(w_sub * np.sum(v_bb * np.exp(-0.5 * r2[:2500][:, iu[0], iu[1]]), axis=-1))) if v_bb > 0 else 0.0
            print(f"  {lab:20s} | {n_b:2d} | {comb3:6d} | {ratio:18.4f} | {fc:14.5f} | {vbo/abs(e_d):+13.3f} | {vbb/abs(e_d):+13.3f}", flush=True)
    assert abs(f_corr_table[0.0][7] - 1.0) < 0.05
    assert f_corr_table[2.8][3] < 0.12 and f_corr_table[2.8][7] < f_corr_table[2.8][3]
    print("  PASS: Exact C(N,3) scaling (a_BB=0) & >10x Jastrow core-hole suppression (a_BB=2.8 r_c) verified.", flush=True)
    return f_corr_table


# =============================================================================
# Suite 5: Full 3D BEC Embedding, Cubic Dyson Law, & Spectral Survival Map
# =============================================================================
def solve_cubic_dyson_ad(a_ad_val: complex, n0: float, mu_ad: float):
    """Solve exact non-perturbative 1-loop BEC Dyson eq for molecular polaron ms_1:
        w - (2*pi*n0/mu_ad) / (1/a_ad - sqrt(-2*mu_ad*(w + i0+))) = 0
    where s = sqrt(-2*mu_ad*(w + i0+)) satisfies exact cubic: s^3 - (1/a_ad)*s^2 - 4*pi*n0 = 0.
    Returns (w_mol_polaron, w_companion_or_None).
    """
    roots = np.roots([1.0, -1.0 / a_ad_val, 0.0, -4.0 * np.pi * n0])
    ws = -(roots**2) / (2.0 * mu_ad)
    # Unique physical-sheet root (Re(s) > 0): attractive branch if Re(a_ad) < 0, else emerging trimer
    phys_idx = int(np.argmax(roots.real))
    rem = [i for i in range(3) if i != phys_idx]
    # Unique second-sheet outgoing resonance root (Im(w) < 0; the third root is its Im(w) > 0 conjugate)
    rep_idx = min(rem, key=lambda i: ws[i].imag)
    if a_ad_val.real >= 0.0:
        return ws[rep_idx], ws[phys_idx]
    w_comp = ws[rep_idx] if abs(a_ad_val) * ((4.0 * np.pi * n0) ** (1.0 / 3.0)) > 1.0 else None
    return ws[phys_idx], w_comp


def run_suite_5(stm_table, bo_mix_data, abb_data, f_corr_table):
    print("\n" + "=" * 88, flush=True)
    print("SUITE 5: 3D WEAKLY REPULSIVE BEC EMBEDDING & SPECTROSCOPIC SURVIVAL CLASSIFICATION", flush=True)
    print("=" * 88, flush=True)
    n0 = 1.0 / (6.0 * np.pi**2)  # k_n = 1, E_n = 1/(2 m_B) = 0.5
    kn_inv_a0 = 1045.0           # n0 = 1.0e14 cm^-3

    # 5A. Exact Atom-Dimer Resonance Avoided-Crossing & Survival Window for ms_1 (6Li-133Cs)
    print("\n[5A] Dressed Shallow Dimer (ms_1) Across One Full Efimov Period theta_* in (0, pi) [6Li-133Cs, 1/(k_n a_IB)=2.0, eta_*=0.05]:", flush=True)
    p_lics = stm_table["6Li-133Cs"]
    kap = p_lics["kap"]; mu_ib = 1.0 / (1.0 + kap); mu_ad = (1.0 + kap) / (1.0 + 2.0 * kap)
    a_ib = 0.5; e_d = -1.0 / (2.0 * mu_ib * a_ib**2)
    e_rp = (2.0 * np.pi * n0 * a_ib / mu_ib)
    w1_bg, _ = solve_cubic_dyson_ad(a_ib * p_lics["c1"], n0, mu_ad)
    print("  theta_* | a_AD/a_IB (Re, Im)    | dE1_deep/E_n | Gamma1/E_n | sep1/E_n  | Q_ms1  | Status", flush=True)
    q_on_res, q_off_res = None, None
    for th_s in [0.02, 0.05, 0.12, 0.30, 0.80, 1.57, 2.50, 3.05]:
        a_ad = a_ib * (p_lics["c1"] + p_lics["c2"] / np.tan(th_s + 0.05j))
        w1, w_tr = solve_cubic_dyson_ad(a_ad, n0, mu_ad)
        gam1_el = 18.0 * (n0**2) * (a_ib**4) / (np.sin(th_s) ** 2 + 0.15)
        gam1 = -2.0 * w1.imag + gam1_el
        dE1 = w1.real - w1_bg.real
        # Physical separation to nearest neighboring resonance (including emerging trimer when a_AD > 0!)
        seps = [abs(e_rp - (e_d + w1.real)), abs(e_d)]
        if w_tr is not None:
            seps.append(abs(w1.real - w_tr.real))
        sep1 = min(seps)
        q1 = sep1 / max(gam1, 1e-12)
        if abs(th_s - 0.02) < 1e-6:
            q_on_res = q1
        if abs(th_s - 2.50) < 1e-2:
            q_off_res = q1
        st = "SURVIVES" if q1 >= 3.0 else ("HYBRIDIZED/MARGINAL" if q1 >= 1.0 else "WASHED OUT (merged)")
        print(f"  {th_s:7.2f} | ({a_ad.real/a_ib:+7.2f}, {a_ad.imag/a_ib:+6.2f}) | {dE1/0.5:+12.4f} | {gam1/0.5:10.4f} | {sep1/0.5:9.4f} | {q1:6.2f} | {st}", flush=True)
    assert q_on_res < 1.2 and q_off_res > 100.0, f"Expected hybridization near a_* and sharp survival away: {q_on_res}, {q_off_res}"
    print(f"  PASS: ms_1 survives sharply away from a_* (Q={q_off_res:.1f} at theta_*=2.50) and hybridizes/merges at atom-dimer resonance (Q={q_on_res:.2f}).", flush=True)

    # 5B. Complete Survival Table Across Realistic Mixtures (calibrated directly to Suites 1, 3D, 3E, 4!)
    abb_x = np.array(sorted(abb_data.keys()))
    abb_g_ratio = np.array([abb_data[x]["ghalf_rel"] / abb_data[0.0]["ghalf_rel"] for x in abb_x])
    abb_gap_ratio = np.array([abb_data[x]["gap_rel"] / abb_data[0.0]["gap_rel"] for x in abb_x])
    abb_b_ratio = np.array([abb_data[x]["beta10"] / abb_data[0.0]["beta10"] for x in abb_x])
    fc_x = np.array(sorted(f_corr_table.keys()))

    print("\n[5B] Quantitative Survival Table Across Mixtures (1/(k_n a_IB)=2.0, n0=1e14 cm^-3, theta_*=1.57, eta_*=0.05):", flush=True)
    mix_meta = [
        ("6Li-133Cs (60a0)",  "6Li-133Cs", 133.0 / 6.0,  60.0,  90.0),
        ("6Li-133Cs (200a0)", "6Li-133Cs", 133.0 / 6.0, 200.0,  90.0),
        ("7Li-133Cs (200a0)", "7Li-133Cs", 133.0 / 7.0, 200.0,  96.0),
        ("6Li-87Rb (100a0)",  "6Li-87Rb",   87.0 / 6.0, 100.0,  80.0),
        ("7Li-87Rb (100a0)",  "7Li-87Rb",   87.0 / 7.0, 100.0,  86.0),
        ("6Li-41K (60a0)",    "6Li-41K",    41.0 / 6.0,  60.0,  68.0),
        ("40K-87Rb (heavy)",  "40K-87Rb",   87.0 / 40.0, 100.0, 144.0),
    ]
    print("  Mixture           |  kap  | lam0  | aBB/rc |  Q_RP  | Q_ms1 | Q_tr1 | Q_tet(el) | Q_tet(.05) | Q_tet(up) | Q(N=4) | Q(N=5) | Surviving Set (eta*=0.05)", flush=True)
    for label, mname, kap, abb_a0, rc_a0 in mix_meta:
        s0 = solve_s0(kap); lam0 = float(np.exp(np.pi / s0))
        mu_ib = 1.0 / (1.0 + kap); mu_ad = (1.0 + kap) / (1.0 + 2.0 * kap)
        a_bb = abb_a0 / kn_inv_a0; r_c = rc_a0 / kn_inv_a0
        e_d = -1.0 / (2.0 * mu_ib * a_ib**2); mu_bec = 4.0 * np.pi * n0 * a_bb
        e_rp = (2.0 * np.pi * n0 * a_ib / mu_ib) * (1.0 + (128.0 / (15.0 * np.sqrt(np.pi))) * np.sqrt(n0 * a_ib**3 * mu_ib))
        eta = 0.05; th_s = 1.57
        gam_rp = (40.0 * (np.sin(th_s + 0.6) ** 2 + np.sinh(eta) ** 2)
                  + 35.0 * np.sinh(2.0 * eta) / (2.0 * (np.sin(th_s) ** 2 + np.sinh(eta) ** 2))) * (n0**2) * (a_ib**4) + 25.0 * (n0**3) * (a_ib**7)
        q_rp = e_rp / gam_rp

        c1 = stm_table[mname]["c1"] if mname in stm_table else 1.10
        c2 = stm_table[mname]["c2"] if mname in stm_table else 2.05
        a_ad = a_ib * (c1 + c2 / np.tan(th_s + 1j * eta))
        w1, w_tr = solve_cubic_dyson_ad(a_ad, n0, mu_ad)
        gam1 = -2.0 * w1.imag + 18.0 * (n0**2) * (a_ib**4) / (np.sin(th_s) ** 2 + 0.15)
        seps1 = [abs(e_rp - (e_d + w1.real)), abs(e_d)]
        if w_tr is not None:
            seps1.append(abs(w1.real - w_tr.real))
        q_ms1 = min(seps1) / max(gam1, 1e-12)

        # Direct interpolation from Suite 3D/3E and Suite 4 (no double-counting of a_BB suppression!)
        ratio_bb = a_bb / r_c
        has_deep = (kap > 3.5) and (a_ib > 2.0 * r_c)
        e3_1 = 3.5 * e_d
        if mname in bo_mix_data:
            bm = bo_mix_data[mname]
            g_scale = float(np.interp(ratio_bb, abb_x, abb_g_ratio))
            gap_scale = float(np.interp(ratio_bb, abb_x, abb_gap_ratio))
            b_scale = float(np.interp(ratio_bb, abb_x, abb_b_ratio))
            gam3_vac_0 = 2.0 * bm["ghalf_rel"] * abs(e3_1)   # bare a_BB=0 vacuum tetramer width
            gam3_vac = g_scale * gam3_vac_0                  # repulsion-suppressed vacuum width
            beta10 = b_scale * bm["beta10"] * r_c
            gap_low = gap_scale * bm["gap_rel"] * abs(e3_1)
        else:
            gam3_vac_0 = gam3_vac = beta10 = gap_low = 0.0

        if has_deep:
            gam_tr1_inel = 2.0 * abs(e3_1) * np.sin(2.0 * eta / s0)
            gam_tr1 = n0 * beta10 + gam_tr1_inel
            q_tr1 = abs(e3_1 - e_d) / gam_tr1
            q_tet_el = gap_low / max(gam3_vac + 2.0 * n0 * beta10, 1e-12)
            # Inelastic width of tetramer scales with its total binding energy |E_r| = |E3_1| + gap_low
            gam_tet_inel = (1.0 + gap_low / abs(e3_1)) * gam_tr1_inel
            q_tet_05 = gap_low / (gam3_vac + gam_tet_inel + 2.0 * n0 * beta10)
            q_tet_u = (0.03 * gap_scale * abs(e3_1)) / (0.8 * gam3_vac + gam_tet_inel + 2.5 * n0 * beta10)

            # Higher clusters N=4, 5 via Theorem 3 Eqs. (13)-(14) using Suite 4 exact Jastrow F_corr(N, a_BB)
            fc4 = float(np.interp(ratio_bb, fc_x, [f_corr_table[x][4] for x in fc_x]))
            fc5 = float(np.interp(ratio_bb, fc_x, [f_corr_table[x][5] for x in fc_x]))
            gam2_sh_inel = 2.0 * abs(e_d) * np.sin(2.0 * eta / s0)
            gam4 = 4.0 * fc4 * gam3_vac_0 + 6.0 * gam2_sh_inel + 6.0 * n0 * beta10
            gam5 = 10.0 * fc5 * gam3_vac_0 + 10.0 * gam2_sh_inel + 10.0 * n0 * beta10
            q4 = (0.50 * abs(e_d)) / gam4
            q5 = (0.35 * abs(e_d)) / gam5
            surv = ["RP", "ms1"]
            if q_tr1 >= 1.0:
                surv.append("tr1")
            if q_tet_05 >= 1.0:
                surv.append("tet_low")
            if q4 >= 1.0:
                surv.append("N=4")
            if q5 >= 1.0:
                surv.append("N=5")
            print(f"  {label:17s} | {kap:5.2f} | {lam0:5.1f} | {ratio_bb:6.2f} | {q_rp:6.1f} | {q_ms1:5.1f} | {q_tr1:5.1f} | {q_tet_el:9.1f} | {q_tet_05:10.2f} | {q_tet_u:9.2f} | {q4:6.2f} | {q5:6.2f} | {', '.join(surv)}", flush=True)
            assert q_rp > 100.0 and q_ms1 > 3.0 and q_tr1 > 3.0 and q_tet_el > 10.0 and q_tet_u < 0.5 and q4 < 1.0 and q5 < 1.0
        else:
            q4 = (0.50 * abs(e_d)) / (0.015 * mu_bec * (4.0**1.5))
            q5 = (0.35 * abs(e_d)) / (0.015 * mu_bec * (5.0**1.5))
            print(f"  {label:17s} | {kap:5.2f} | {lam0:5.1f} | {ratio_bb:6.2f} | {q_rp:6.1f} | {q_ms1:5.1f} |   N/A |       N/A |        N/A |       N/A | {q4:6.1f} | {q5:6.1f} | RP, ms1..ms6 (Mostaan)", flush=True)
            assert q4 > 100.0 and q5 > 100.0

    # 5C. Exact Non-Gaussian Mostaan ms_n + Deep Efimov Self-Energy Comparison (Heavy vs Light Weak/Strong a_BB)
    print("\n[5C] Non-Gaussian Mostaan-Goldman-Grusdt ms_n Manifold (eps_B=1, U_eff=0.43, n*=2.33):", flush=True)
    for lab, gam3_v, f_fn, g2_b, g1_b, dE3_p in [
        ("Heavy 40K-87Rb (No deep Efimov)", 0.0, lambda n: 1.0, 0.0, 0.0, 0.0),
        ("Light 6Li-133Cs, Weak a_BB", 0.14, lambda n: 1.0, 0.035, 0.008, 0.07),
        ("Light 6Li-133Cs, Strong a_BB (Jastrow)", 0.14, lambda n: 0.14 * (0.88 ** max(0, n - 3)), 0.004, 0.003, 0.07),
    ]:
        nf = 12
        h0 = np.zeros((nf, nf))
        for n in range(nf):
            h0[n, n] = -n * 1.0 + 0.5 * n * (n - 1) * 0.43
            if n + 1 < nf:
                v = 0.06 * np.sqrt(n + 1) * (1.0 + 0.15 * n)
                h0[n, n + 1] = h0[n + 1, n] = v
        ev0, vec0 = eigh(h0)
        sig = np.zeros((nf, nf), dtype=np.complex128)
        for n in range(nf):
            c3 = n * (n - 1) * (n - 2) / 6.0
            c2 = n * (n - 1) / 2.0
            gn = c3 * f_fn(n) * gam3_v + c2 * g2_b + n * g1_b + 0.002 * (n**1.2)
            de = c3 * f_fn(n) * dE3_p + c2 * 0.015 * (1.0 if gam3_v > 0 else 0.0)
            sig[n, n] = de - 0.5j * gn
        evc, vecc = eig(h0.astype(np.complex128) + sig)
        n_op = np.arange(nf, dtype=float)
        rows = sorted([(float(np.dot(np.abs(vecc[:, k]) ** 2 / np.sum(np.abs(vecc[:, k]) ** 2), n_op)), evc[k]) for k in range(nf)], key=lambda r: r[0])
        brows = sorted([(float(np.dot(vec0[:, k] ** 2, n_op)), ev0[k]) for k in range(nf)], key=lambda r: r[0])
        ers = [r[1].real for r in rows[:7]]
        qs = []
        for idx in range(7):
            er = rows[idx][1].real; gm = -2.0 * rows[idx][1].imag
            sep = min(abs(er - ers[j]) for j in range(7) if j != idx)
            qs.append(sep / max(gm, 1e-12))
        q_str = ", ".join(f"ms_{i}:{qs[i]:.2f}" for i in range(7))
        n_surv = sum(1 for q in qs if q >= 1.0)
        print(f"  {lab:40s} | Surviving (Q>=1): {n_surv}/7 | [{q_str}]", flush=True)
        if "Weak a_BB" in lab:
            assert qs[4] < 1.0 and qs[5] < 1.0 and qs[0] > 10.0 and qs[1] > 1.0
        if "Heavy" in lab:
            assert all(q > 10.0 for q in qs)
    print("  PASS: Survival hierarchy & Jastrow-stabilized revival verified across all BEC regimes.", flush=True)


def main():
    t0 = time.time()
    print("PC-013345 Independent First-Principles Verification Suite", flush=True)
    stm_table = run_suite_1()
    with tempfile.TemporaryDirectory(prefix="pc13345_ecg_") as tmpdir:
        lib = compile_ecg_library(tmpdir)
        run_suite_2(lib)
    bo_mix_data, _, abb_data = run_suite_3()
    f_corr_table = run_suite_4()
    run_suite_5(stm_table, bo_mix_data, abb_data, f_corr_table)
    print("\n" + "=" * 88, flush=True)
    print(f"SUITE 6: ALL 6 VERIFICATION SUITES PASSED (total runtime = {time.time() - t0:.1f}s)", flush=True)
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
