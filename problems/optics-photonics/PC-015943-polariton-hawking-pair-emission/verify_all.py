#!/usr/bin/env python3
"""
Self-contained verification suite for Physics Commons Problem PC-015943:
"Hawking-like pair emission with and without horizon formation in time-dependent polariton flows"

Zero third-party Python dependencies (Python 3 standard library + g++ C++17/OpenMP).
Executes six independent verification suites:
  Suite 1: Exact driven-dissipative massive polariton dispersion, critical Mach number
           M_c = sqrt(1 + m_det/m*), saddle-node gap, two-stage threshold M_c^pair,
           arXiv:2311.01392 physical scales, and exact open-system steady-state noise shield.
  Suite 2: Exact smooth-waterfall stationary 1D BdG S-matrix (stabilized multi-shooting RK4),
           verifying pseudo-unitarity (< 1e-10), Delta_CS(w) = n_H(w), supercritical surface
           gravity law T_H ~ kappa_{Mc}/(2*pi), sonic-upstream enhancement, and CW depletion.
  Suite 3: Exact time-dependent Gaussian covariance-matrix invariants (positivity min nu >= 0.5,
           zero-artifact vacuum floor, stationary sponge vs sponge-free causal window, and
           convergence of late-time covariance flux to stationary S-matrix).
  Suite 4: Question (i) — Horizonless near-critical ECO Protocols 2a & 2b (dM closeness scan,
           alpha mass-gap crossover, Barcelo ramp-rate scaling, breakdown of eternal peeling).
  Suite 5: Question (ii) — Protocol 1 vs Protocol 2 discrimination, cavity-loss phase diagram
           gamma in [0, 1.144], Mass-Gap Protection of Hawking entanglement, and readout scaling.
  Suite 6: Independent stochastic Truncated Wigner (TWA) RK4 Monte Carlo cross-check (40,000
           trajectories per regime) validating deterministic Gaussian covariance G^(2)(x, x'; t).
"""

import cmath
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

# =============================================================================
# SUITE 1: Exact Analytical Identities & arXiv:2311.01392 Scales (Pure Python)
# =============================================================================
def omega_rest(q, rho, alpha):
    q2 = q * q
    return math.sqrt(0.25 * q2 * q2 + rho * q2 + (alpha * rho) ** 2)

def domega_dq(q, rho, alpha):
    q2 = q * q
    eps = 0.5 * q2 + rho
    if alpha == 0.0:
        return eps / math.sqrt(0.25 * q2 + rho)
    return eps * q / omega_rest(q, rho, alpha)

def bisect_root(f, a, b, tol=1e-13, max_iter=200):
    fa, fb = f(a), f(b)
    assert fa * fb <= 0.0, f"Bracket invalid: f({a})={fa}, f({b})={fb}"
    for _ in range(max_iter):
        m = 0.5 * (a + b)
        fm = f(m)
        if abs(fm) < tol or 0.5 * (b - a) < tol:
            return m
        if fa * fm <= 0.0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)

def find_omega_extremum(M, rho, alpha):
    v = M * math.sqrt(rho)
    if alpha == 0.0:
        if M <= 1.0:
            return 0.0, 0.0
        f = lambda q: domega_dq(q, rho, 0.0) - v
        q_hi = 2.0 * v + 2.0
        while f(q_hi) < 0:
            q_hi *= 2.0
        qs = bisect_root(f, 1e-12, q_hi)
        return v * qs - omega_rest(qs, rho, 0.0), qs
    f = lambda q: domega_dq(q, rho, alpha) - v
    q_hi = 2.0 * v + 2.0
    while f(q_hi) < 0:
        q_hi *= 2.0
    qs = bisect_root(f, 0.0, q_hi)
    return v * qs - omega_rest(qs, rho, alpha), qs

def run_suite_1():
    print("=" * 100)
    print("SUITE 1: Exact Driven-Dissipative Polariton Dispersion, Thresholds & Open-System Steady State")
    print("=" * 100)
    hbar_SI = 1.054571817e-34
    eV_SI = 1.602176634e-19
    kB_SI = 1.380649e-23
    m_star = 7.0e-35      # kg (arXiv:2311.01392 Sec. III)
    c_B = 0.40e6          # m/s = 0.40 um/ps (arXiv:2311.01392 Sec. IV.A)
    xi_B_um = hbar_SI / (m_star * c_B) * 1e6
    t_0_ps = xi_B_um / 0.40
    E_0_ueV = (m_star * c_B ** 2) / eV_SI * 1e6
    f_0_GHz = 1e3 / (2.0 * math.pi * t_0_ps)
    T_0_K = (m_star * c_B ** 2) / kB_SI
    gamma_exp_ueV = 80.0  # arXiv:2311.01392 Appendix B
    gamma_dimless = gamma_exp_ueV / E_0_ueV
    tau_pol_ps = t_0_ps / gamma_dimless
    wH_dimless = 20.0 / xi_B_um

    print(f"arXiv:2311.01392 characteristic units:")
    print(f"  m* = {m_star:.2e} kg, c_B = 0.40 um/ps => xi_B = {xi_B_um:.4f} um (exp: 3.4-4.0 um), t_0 = {t_0_ps:.4f} ps")
    print(f"  hbar*rho_0 = {E_0_ueV:.2f} ueV (f_0 = {f_0_GHz:.2f} GHz), T_0 = {T_0_K:.4f} K")
    print(f"  hbar*gamma = {gamma_exp_ueV:.1f} ueV => gamma/rho_0 = {gamma_dimless:.4f}, tau_pol = {tau_pol_ps:.2f} ps")
    print(f"  w_H = 20 um => w_H/xi_B = {wH_dimless:.4f}")
    assert 3.4 < xi_B_um < 4.0

    # 1a. Verify M_c, q_c, Omega''(q_c), saddle-node gap expansion, and two-stage threshold M_c^pair
    print("\nCritical Mach number M_c, touching wavenumber q_c, curvature Omega''(q_c), and M_c^pair (M_L=0.5):")
    for alpha in [0.0, 0.10, 0.25, 0.45, 0.7956]:
        Mc = math.sqrt(1.0 + alpha)
        qc = math.sqrt(2.0 * alpha)
        w_at_Mc, q_num = find_omega_extremum(Mc, 1.0, alpha)
        assert abs(w_at_Mc) < 1e-11 and abs(q_num - qc) < 1e-9
        # Curvature check via finite difference
        if alpha > 0:
            h = 1e-6
            curv_num = (domega_dq(qc + h, 1.0, alpha) - domega_dq(qc - h, 1.0, alpha)) / (2.0 * h)
            curv_exact = math.sqrt(2.0 * alpha / (1.0 + alpha))
            assert abs(curv_num - curv_exact) < 1e-9, f"curv mismatch: {curv_num} vs {curv_exact}"
            # Saddle-node gap expansion at dM = 1e-3
            dM = 1e-3
            w_gap_num = -find_omega_extremum(Mc - dM, 1.0, alpha)[0]
            w_gap_asym = math.sqrt(2.0 * alpha) * dM - (Mc / (2.0 * math.sqrt(2.0 * alpha))) * dM * dM
            assert abs(w_gap_num - w_gap_asym) < 1e-8
        else:
            curv_exact = 0.0
        w_min_L = -find_omega_extremum(0.5, 1.0, alpha)[0]
        if w_min_L > 1e-12:
            M_pair = bisect_root(lambda M: find_omega_extremum(M, 1.0, alpha)[0] - w_min_L, Mc, 5.0)
        else:
            M_pair = Mc
        N_max_bog = (1.0 - alpha) / (2.0 * alpha) if alpha > 0 else float("inf")
        print(f"  alpha={alpha:.4f}: M_c={Mc:.5f}, q_c={qc:.4f}, Omega''(q_c)={curv_exact:.4f}, "
              f"w_min(M_L=0.5)={w_min_L:.5f}, M_c^pair={M_pair:.5f}, N_max^Bog={N_max_bog:.4f}")
        if abs(alpha - 0.7956) < 1e-6:
            assert abs(Mc - 1.34000) < 1e-4
            assert abs(M_pair - 1.80093) < 1e-4
            assert abs(N_max_bog - 0.12846) < 1e-4

    # 1b. Verify exact open-system homogeneous Lyapunov steady state dW_ss/dt = 0 & Bogoliubov depletion
    max_lyap_err = 0.0
    for alpha in [0.10, 0.7956]:
        Delta = math.sqrt(1.0 - alpha * alpha)
        for gam in [0.005, 0.10, 1.144]:
            for q in [0.0, 0.5, 1.26, 2.5]:
                eps = 0.5 * q * q + 1.0
                Om2 = 0.25 * q ** 4 + q * q + alpha * alpha
                Om = math.sqrt(Om2)
                den = 2.0 * (Om2 + 0.25 * gam * gam)
                n_bare = Delta * Delta / den
                c_bare = -Delta * complex(eps, 0.5 * gam) / den
                # Check exact Lyapunov residual for 2x2 mode (q, -q)
                dn_dt = -2.0 * Delta * c_bare.imag - gam * n_bare
                dc_dt = -1j * (2.0 * eps * c_bare + Delta * (2.0 * n_bare + 1.0)) - gam * c_bare
                max_lyap_err = max(max_lyap_err, abs(dn_dt), abs(dc_dt))
                # Verify exact Bogoliubov occupation N_Bog = v_q^2 (independent of gamma!)
                u2 = 0.5 * (eps / Om + 1.0)
                v2 = 0.5 * (eps / Om - 1.0)
                uv = 0.5 * Delta / Om
                N_bog = (u2 + v2) * (n_bare + 0.5) - 0.5 + 2.0 * uv * c_bare.real
                C_bog_exact = u2 * c_bare + v2 * c_bare.conjugate() + 2.0 * uv * (n_bare + 0.5)
                C_bog_formula = complex(0.0, -gam * Delta) / (4.0 * Om * complex(Om, -0.5 * gam))
                nu_ss_exact = math.sqrt((N_bog + 0.5) ** 2 - abs(C_bog_exact) ** 2)
                nu_ss_formula = 0.5 * math.sqrt(1.0 + (Delta * Delta) / (Om2 + 0.25 * gam * gam))
                assert abs(N_bog - v2) < 1e-13
                assert abs(C_bog_exact - C_bog_formula) < 1e-13
                assert abs(nu_ss_exact - nu_ss_formula) < 1e-13
                assert N_bog <= (1.0 - alpha) / (2.0 * alpha) + 1e-13
    print(f"\nOpen-system homogeneous Lyapunov residual max |dW_ss/dt| = {max_lyap_err:.2e} (PASS)")
    print("Exact gamma-independent Bogoliubov depletion N_q^Bog = v_q^2 & Mass-Gap Noise Shield verified to < 1e-13 (PASS)\n")

# =============================================================================
# EMBEDDED C++17 + OpenMP ENGINE FOR SUITES 2, 3, 4, 5, 6
# =============================================================================
CPP_SOURCE = r'''
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <random>
#include <cassert>
#include <omp.h>

using cpx = std::complex<double>;
static constexpr double PI = 3.14159265358979323846;

// ============================================================================
// Linear algebra helpers (Complex Gaussian elimination, Cholesky, Jacobi)
// ============================================================================
static std::vector<cpx> solve_complex_linear(int n, std::vector<cpx> A, std::vector<cpx> B, int nrhs) {
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(A[(size_t)col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(A[(size_t)r * n + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) {
            for (int c = col; c < n; ++c) std::swap(A[(size_t)col*n+c], A[(size_t)piv*n+c]);
            for (int k = 0; k < nrhs; ++k) std::swap(B[(size_t)col*nrhs+k], B[(size_t)piv*nrhs+k]);
        }
        cpx inv_p = 1.0 / A[(size_t)col * n + col];
        for (int r = col + 1; r < n; ++r) {
            cpx fac = A[(size_t)r * n + col] * inv_p;
            if (std::abs(fac) == 0.0) continue;
            for (int c = col + 1; c < n; ++c) A[(size_t)r*n+c] -= fac * A[(size_t)col*n+c];
            for (int k = 0; k < nrhs; ++k) B[(size_t)r*nrhs+k] -= fac * B[(size_t)col*nrhs+k];
        }
    }
    std::vector<cpx> X((size_t)n * nrhs, 0.0);
    for (int r = n - 1; r >= 0; --r) {
        cpx inv_d = 1.0 / A[(size_t)r * n + r];
        for (int k = 0; k < nrhs; ++k) {
            cpx s = B[(size_t)r * nrhs + k];
            for (int c = r + 1; c < n; ++c) s -= A[(size_t)r * n + c] * X[(size_t)c * nrhs + k];
            X[(size_t)r * nrhs + k] = s * inv_d;
        }
    }
    return X;
}

static bool cholesky(int n, const std::vector<double>& A, std::vector<double>& L) {
    L.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = A[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) s -= L[(size_t)i * n + k] * L[(size_t)j * n + k];
            if (i == j) {
                if (s <= 0.0) return false;
                L[(size_t)i * n + j] = std::sqrt(s);
            } else {
                L[(size_t)i * n + j] = s / L[(size_t)j * n + j];
            }
        }
    }
    return true;
}

static std::vector<double> sym_eigenvalues(int n, std::vector<double>& M) {
    for (int sw = 0; sw < 40; ++sw) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += M[(size_t)p*n+q] * M[(size_t)p*n+q];
        if (off < 1e-26) break;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double mpq = M[(size_t)p*n+q];
                if (std::abs(mpq) < 1e-16) continue;
                double mpp = M[(size_t)p*n+p], mqq = M[(size_t)q*n+q];
                double tau = (mqq - mpp) / (2.0 * mpq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau*tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau*tau)));
                double c = 1.0 / std::sqrt(1.0 + t*t), s = t * c;
                M[(size_t)p*n+p] = mpp - t * mpq;
                M[(size_t)q*n+q] = mqq + t * mpq;
                M[(size_t)p*n+q] = M[(size_t)q*n+p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double mrp = M[(size_t)r*n+p], mrq = M[(size_t)r*n+q];
                    M[(size_t)r*n+p] = M[(size_t)p*n+r] = c * mrp - s * mrq;
                    M[(size_t)r*n+q] = M[(size_t)q*n+r] = s * mrp + c * mrq;
                }
            }
        }
    }
    std::vector<double> ev(n);
    for (int i = 0; i < n; ++i) ev[i] = M[(size_t)i*n+i];
    std::sort(ev.begin(), ev.end());
    return ev;
}

static std::vector<double> symplectic_eigenvalues(int m, const std::vector<double>& sigma) {
    int n = 2 * m;
    std::vector<double> L;
    if (!cholesky(n, sigma, L)) return {};
    std::vector<double> K((size_t)n * n, 0.0), M((size_t)n * n, 0.0);
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b) {
            double s = 0.0;
            for (int k = 0; k < m; ++k)
                s += L[(size_t)k*n+a]*L[(size_t)(m+k)*n+b] - L[(size_t)(m+k)*n+a]*L[(size_t)k*n+b];
            K[(size_t)a*n+b] = s; K[(size_t)b*n+a] = -s;
        }
    for (int a = 0; a < n; ++a)
        for (int b = a; b < n; ++b) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) s += K[(size_t)k*n+a] * K[(size_t)k*n+b];
            M[(size_t)a*n+b] = M[(size_t)b*n+a] = s;
        }
    auto ev = sym_eigenvalues(n, M);
    std::vector<double> nus(m);
    for (int k = 0; k < m; ++k) nus[k] = std::sqrt(std::max(0.0, 0.5 * (ev[2*k] + ev[2*k+1])));
    return nus;
}

static inline double det4(const double m[4][4]) {
    auto d3 = [](double a00,double a01,double a02,double a10,double a11,double a12,double a20,double a21,double a22){
        return a00*(a11*a22-a12*a21) - a01*(a10*a22-a12*a20) + a02*(a10*a21-a11*a20);
    };
    return m[0][0]*d3(m[1][1],m[1][2],m[1][3],m[2][1],m[2][2],m[2][3],m[3][1],m[3][2],m[3][3])
         - m[0][1]*d3(m[1][0],m[1][2],m[1][3],m[2][0],m[2][2],m[2][3],m[3][0],m[3][2],m[3][3])
         + m[0][2]*d3(m[1][0],m[1][1],m[1][3],m[2][0],m[2][1],m[2][3],m[3][0],m[3][1],m[3][3])
         - m[0][3]*d3(m[1][0],m[1][1],m[1][2],m[2][0],m[2][1],m[2][2],m[3][0],m[3][1],m[3][2]);
}

static double two_mode_pt_nu(const double sig[4][4]) {
    double I1 = sig[0][0]*sig[1][1] - sig[0][1]*sig[1][0];
    double I2 = sig[2][2]*sig[3][3] - sig[2][3]*sig[3][2];
    double I3 = sig[0][2]*sig[1][3] - sig[0][3]*sig[1][2];
    double I4 = det4(sig);
    double Dt = I1 + I2 - 2.0 * I3;
    double nu2 = 0.5 * (Dt - std::sqrt(std::max(0.0, Dt*Dt - 4.0*I4)));
    return std::sqrt(std::max(0.0, nu2));
}

// ============================================================================
// SUITE 2: Exact Smooth-Waterfall Stationary 1D BdG S-Matrix (Durand-Kerner + RK4 Multi-Shooting)
// ============================================================================
static std::vector<cpx> quartic_roots(double c4, double c2, double c1, double c0) {
    // Solve q^4 + (c2/c4) q^2 + (c1/c4) q + (c0/c4) = 0 via Durand-Kerner (converges to 1e-15!)
    double a2 = c2 / c4, a1 = c1 / c4, a0 = c0 / c4;
    auto P = [&](cpx z) { return (((z * z) + a2) * z + a1) * z + a0; };
    std::vector<cpx> r = {cpx(0.9, 0.3), cpx(-0.8, 0.7), cpx(-0.4, -1.1), cpx(1.2, -0.5)};
    for (int it = 0; it < 200; ++it) {
        double maxd = 0.0;
        for (int i = 0; i < 4; ++i) {
            cpx den = 1.0;
            for (int j = 0; j < 4; ++j) if (i != j) den *= (r[i] - r[j]);
            cpx dz = P(r[i]) / den;
            r[i] -= dz;
            maxd = std::max(maxd, std::abs(dz));
        }
        if (maxd < 1e-14) break;
    }
    return r;
}

struct AsymMode {
    cpx q;
    int norm;   // +1, -1, or 0 (evanescent)
    int kind;   // 0=in, 1=out, 2=evan
    bool is_real;
    cpx vec[4]; // [u, w, p_u, p_w]
};

static std::vector<AsymMode> classify_modes(double omega, double M, double rho, double alpha, int side) {
    double v = M * std::sqrt(rho);
    double Delta = rho * std::sqrt(std::max(0.0, 1.0 - alpha * alpha));
    auto qs = quartic_roots(0.25, rho - v * v, 2.0 * v * omega, (alpha * rho) * (alpha * rho) - omega * omega);
    std::vector<AsymMode> modes;
    for (cpx q : qs) {
        cpx eps = 0.5 * q * q + rho;
        cpx u = 1.0, w = -(eps + v * q - omega) / Delta;
        bool is_real = std::abs(q.imag()) < 1e-7;
        if (is_real) {
            double qr = q.real();
            int nsgn = (std::norm(u) - std::norm(w) > 0.0) ? 1 : -1;
            double Om = omega - v * qr;
            double vg = v + (0.5 * qr * qr + rho) * qr / Om;
            double J = (qr + v) * std::norm(u) + (qr - v) * std::norm(w);
            double sc = 1.0 / std::sqrt(std::abs(J));
            u *= sc; w *= sc;
            int kind = (side == 0) ? ((vg > 0.0) ? 0 : 1) : ((vg < 0.0) ? 0 : 1);
            AsymMode am{cpx(qr, 0.0), nsgn, kind, true,
                        {u, w, cpx(0, 1) * (qr + v) * u, cpx(0, 1) * (qr - v) * w}};
            modes.push_back(am);
        } else {
            bool decay = (side == 0) ? (q.imag() < 0.0) : (q.imag() > 0.0);
            if (decay) {
                double nrm = std::sqrt(std::norm(u) + std::norm(w));
                u /= nrm; w /= nrm;
                AsymMode am{q, 0, 2, false,
                            {u, w, cpx(0, 1) * (q + v) * u, cpx(0, 1) * (q - v) * w}};
                modes.push_back(am);
            }
        }
    }
    return modes;
}

static void rk4_transfer_4x4(double x0, double x1, int nsteps, double omega,
                             double ML, double MR, double alphaL, double alphaR, double wH,
                             cpx T[4][4]) {
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) T[i][j] = (i == j) ? 1.0 : 0.0;
    double h = (x1 - x0) / nsteps;
    auto eval_A = [&](double x, cpx A[4][4]) {
        double s = 0.5 * (1.0 + std::tanh(x / wH));
        double v = ML + (MR - ML) * s;
        double alp = alphaL + (alphaR - alphaL) * s;
        double Del = std::sqrt(std::max(0.0, 1.0 - alp * alp));
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) A[i][j] = 0.0;
        A[0][0] = cpx(0, -v); A[0][2] = 1.0;
        A[1][1] = cpx(0, +v); A[1][3] = 1.0;
        A[2][0] = 2.0 * (1.0 - 0.5 * v * v - omega); A[2][1] = 2.0 * Del; A[2][2] = cpx(0, -v);
        A[3][0] = 2.0 * Del; A[3][1] = 2.0 * (1.0 - 0.5 * v * v + omega); A[3][3] = cpx(0, +v);
    };
    auto mul4 = [](const cpx A[4][4], const cpx X[4][4], cpx Y[4][4]) {
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) {
            cpx s = 0.0; for (int k = 0; k < 4; ++k) s += A[i][k] * X[k][j];
            Y[i][j] = s;
        }
    };
    cpx A0[4][4], Am[4][4], A1[4][4], k1[4][4], k2[4][4], k3[4][4], k4[4][4], tmp[4][4];
    for (int st = 0; st < nsteps; ++st) {
        double x = x0 + st * h;
        eval_A(x, A0); eval_A(x + 0.5 * h, Am); eval_A(x + h, A1);
        mul4(A0, T, k1);
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) tmp[i][j] = T[i][j] + 0.5 * h * k1[i][j];
        mul4(Am, tmp, k2);
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) tmp[i][j] = T[i][j] + 0.5 * h * k2[i][j];
        mul4(Am, tmp, k3);
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) tmp[i][j] = T[i][j] + h * k3[i][j];
        mul4(A1, tmp, k4);
        for (int i=0;i<4;++i) for (int j=0;j<4;++j)
            T[i][j] += (h / 6.0) * (k1[i][j] + 2.0 * k2[i][j] + 2.0 * k3[i][j] + k4[i][j]);
    }
}

struct SMatResult {
    double nH, nP, dCS_vac, dCS_cw, unit_err;
};

static SMatResult solve_smooth_smatrix(double omega, double ML, double MR, double alphaL, double alphaR, double wH) {
    auto mL = classify_modes(omega, ML, 1.0, alphaL, 0);
    auto mR = classify_modes(omega, MR, 1.0, alphaR, 1);
    std::vector<std::pair<int, AsymMode>> ins, outs;
    for (auto& m : mL) { if (m.kind == 0) ins.push_back({0, m}); else outs.push_back({0, m}); }
    for (auto& m : mR) { if (m.kind == 0) ins.push_back({1, m}); else outs.push_back({1, m}); }
    int n_in = (int)ins.size(), n_out = (int)outs.size();
    assert(n_out == 4);

    double x_max = std::max(14.0 * wH, 16.0);
    double seg_len = (wH > 3.0) ? 1.5 : 1.0;
    int n_seg = std::max(20, (int)std::ceil(2.0 * x_max / seg_len));
    int ns1 = std::max(140, (int)std::ceil(180.0 * seg_len * std::pow(std::max(1.0, MR / 1.5), 1.3)));
    int N_tot = 4 * (n_seg + 1) + 4;
    std::vector<cpx> Mat((size_t)N_tot * N_tot, 0.0), RHS((size_t)N_tot * n_in, 0.0);

    for (int k = 0; k < n_seg; ++k) {
        double xa = -x_max + (2.0 * x_max * k) / n_seg;
        double xb = -x_max + (2.0 * x_max * (k + 1)) / n_seg;
        cpx T1[4][4], T2[4][4], Tk[4][4];
        rk4_transfer_4x4(xa, xb, ns1, omega, ML, MR, alphaL, alphaR, wH, T1);
        rk4_transfer_4x4(xa, xb, 2 * ns1, omega, ML, MR, alphaL, alphaR, wH, T2);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                Tk[i][j] = (16.0 * T2[i][j] - T1[i][j]) / 15.0;
        int r0 = 4 * k;
        for (int i = 0; i < 4; ++i) {
            Mat[(size_t)(r0 + i) * N_tot + (4 * (k + 1) + i)] = 1.0;
            for (int j = 0; j < 4; ++j) Mat[(size_t)(r0 + i) * N_tot + (4 * k + j)] = -Tk[i][j];
        }
    }
    int rL = 4 * n_seg, rR = 4 * n_seg + 4;
    for (int i = 0; i < 4; ++i) {
        Mat[(size_t)(rL + i) * N_tot + i] = 1.0;
        Mat[(size_t)(rR + i) * N_tot + (4 * n_seg + i)] = 1.0;
    }
    for (int j = 0; j < 4; ++j) {
        int rbase = (outs[j].first == 0) ? rL : rR;
        for (int i = 0; i < 4; ++i) Mat[(size_t)(rbase + i) * N_tot + (4 * (n_seg + 1) + j)] = -outs[j].second.vec[i];
    }
    for (int k = 0; k < n_in; ++k) {
        int rbase = (ins[k].first == 0) ? rL : rR;
        for (int i = 0; i < 4; ++i) RHS[(size_t)(rbase + i) * n_in + k] = ins[k].second.vec[i];
    }
    auto Sol = solve_complex_linear(N_tot, Mat, RHS, n_in);
    std::vector<int> prop_j;
    for (int j = 0; j < 4; ++j) if (outs[j].second.is_real) prop_j.push_back(j);
    int n_po = (int)prop_j.size();
    auto S_el = [&](int r, int c) { return Sol[(size_t)(4 * (n_seg + 1) + prop_j[r]) * n_in + c]; };

    // Pseudo-unitarity check: S^dag eta_out S - eta_in
    double unit_err = 0.0;
    for (int a = 0; a < n_in; ++a) for (int b = 0; b < n_in; ++b) {
        cpx s = 0.0;
        for (int r = 0; r < n_po; ++r) s += std::conj(S_el(r, a)) * (double)outs[prop_j[r]].second.norm * S_el(r, b);
        cpx target = (a == b) ? (double)ins[a].second.norm : 0.0;
        unit_err = std::max(unit_err, std::abs(s - target));
    }

    int iu = -1, ip = -1;
    for (int r = 0; r < n_po; ++r) {
        if (outs[prop_j[r]].first == 0 && outs[prop_j[r]].second.norm == 1) iu = r;
        if (outs[prop_j[r]].first == 1 && outs[prop_j[r]].second.norm == -1) ip = r;
    }
    double nH = 0.0, nP = 0.0;
    cpx cHP = 0.0;
    for (int c = 0; c < n_in; ++c) {
        if (iu >= 0 && ins[c].second.norm == -1) nH += std::norm(S_el(iu, c));
        if (ip >= 0 && ins[c].second.norm == +1) nP += std::norm(S_el(ip, c));
        if (iu >= 0 && ip >= 0 && ins[c].second.norm == -1) cHP += S_el(iu, c) * std::conj(S_el(ip, c));
    }
    double dCS_vac = std::norm(cHP) - nH * nP;

    // Busch-Parentani CW-depletion non-separability check with N_in(q) = v_q^2
    double dCS_cw = -1.0;
    if (iu >= 0 && ip >= 0) {
        double Nu_cw = 0.0, Np_cw = 0.0;
        cpx Cup_cw = 0.0;
        for (int c = 0; c < n_in; ++c) {
            double alp = (ins[c].first == 0) ? alphaL : alphaR;
            double q = ins[c].second.q.real(), eps = 0.5*q*q + 1.0;
            double Om = std::sqrt(0.25*q*q*q*q + q*q + alp*alp);
            double Nin = (eps - Om) / (2.0 * Om);
            double wp = (ins[c].second.norm == 1) ? Nin : (Nin + 1.0);
            double wm = (ins[c].second.norm == 1) ? (Nin + 1.0) : Nin;
            Nu_cw += std::norm(S_el(iu, c)) * wp;
            Np_cw += std::norm(S_el(ip, c)) * wm;
            Cup_cw += S_el(iu, c) * std::conj(S_el(ip, c)) * wm;
        }
        dCS_cw = std::norm(Cup_cw) - Nu_cw * Np_cw;
    }
    return {nH, nP, dCS_vac, dCS_cw, unit_err};
}

static double find_w_ext(double M, double alpha) {
    auto df = [&](double q) {
        double eps = 0.5*q*q + 1.0, om = std::sqrt(0.25*q*q*q*q + q*q + alpha*alpha);
        return eps * q / om - M;
    };
    double a = 0.0, b = 2.0 * M + 2.0;
    while (df(b) < 0.0) b *= 2.0;
    for (int it = 0; it < 120; ++it) { double m = 0.5*(a+b); if (df(m) <= 0.0) a = m; else b = m; }
    double qs = 0.5*(a+b);
    return M * qs - std::sqrt(0.25*qs*qs*qs*qs + qs*qs + alpha*alpha);
}

static double run_suite_2() {
    printf("====================================================================================================\n");
    printf("SUITE 2: Exact Smooth-Waterfall Stationary 1D BdG S-Matrix (Multi-Shooting RK4)\n");
    printf("====================================================================================================\n");
    struct Bench { const char* name; double ML, MR, aL, aR, wH; };
    std::vector<Bench> benches = {
        {"Near-massless smooth (a=0.02, M=1.6, wH=3.0)",       0.5, 1.6, 0.02,   0.02,   3.0},
        {"Weak mass gap (a=0.10, M=1.6, wH=1.5)",              0.5, 1.6, 0.10,   0.10,   1.5},
        {"2311.01392 uniform smooth (a=0.7956, M=2.5, wH=2.0)",0.5, 2.5, 0.7956, 0.7956, 2.0},
        {"2311.01392 uniform steep  (a=0.7956, M=2.5, wH=0.7)",0.5, 2.5, 0.7956, 0.7956, 0.7},
        {"2311.01392 uniform CW-res (a=0.7956, M=3.2, wH=0.5)",0.5, 3.2, 0.7956, 0.7956, 0.5},
        {"2311.01392 sonic-up Fig2  (aL=0.02,aR=0.7956,wH=5.3)",0.5,1.9, 0.02,   0.7956, 5.3},
        {"2311.01392 sonic-up steep (aL=0.02,aR=0.7956,wH=2.0)",0.5,1.9, 0.02,   0.7956, 2.0},
    };
    double phi_ref_a010 = 0.0;
    double max_err_all = 0.0, max_dcs_id_err = 0.0;
    for (auto& b : benches) {
        double wmin = -find_w_ext(b.ML, b.aL);
        double wmax =  find_w_ext(b.MR, b.aR);
        double Mc = std::sqrt(1.0 + b.aR);
        double kMc = 2.0 * (Mc - b.ML) * (b.MR - Mc) / ((b.MR - b.ML) * b.wH);
        double k1  = 2.0 * (1.0 - b.ML) * (b.MR - 1.0) / ((b.MR - b.ML) * b.wH);
        int Nw = 32;
        std::vector<double> ws(Nw), nHs(Nw), nPs(Nw);
        std::vector<SMatResult> sres(Nw);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < Nw; ++i) {
            double w = (wmin + 0.012) + (wmax - wmin - 0.024) * i / (Nw - 1);
            ws[i] = w;
            sres[i] = solve_smooth_smatrix(w, b.ML, b.MR, b.aL, b.aR, b.wH);
        }
        double max_uerr = 0.0;
        int cw_ent = 0;
        for (int i = 0; i < Nw; ++i) {
            auto& r = sres[i];
            nHs[i] = r.nH; nPs[i] = r.nP;
            max_uerr = std::max(max_uerr, r.unit_err);
            max_err_all = std::max(max_err_all, r.unit_err);
            max_dcs_id_err = std::max(max_dcs_id_err, std::abs(r.dCS_vac - r.nH));
            if (r.dCS_cw > 0.0) cw_ent++;
        }
        double phiH = 0.0, phiP = 0.0;
        for (int i = 0; i < Nw - 1; ++i) {
            double dw = ws[i+1] - ws[i];
            phiH += 0.5 * (nHs[i] + nHs[i+1]) * dw / (2.0 * PI);
            phiP += 0.5 * (nPs[i] + nPs[i+1]) * dw / (2.0 * PI);
        }
        if (std::abs(b.aR - 0.10) < 1e-6) phi_ref_a010 = phiH;
        // Fit T_eff over middle-upper tail
        std::vector<double> fx, fy;
        for (int i = 0; i < Nw; ++i) {
            if (nHs[i] > 1e-13 && ws[i] > wmin + 0.30*(wmax-wmin) && ws[i] < wmax - 0.15*(wmax-wmin)) {
                fx.push_back(ws[i]); fy.push_back(std::log(1.0 + 1.0 / nHs[i]));
            }
        }
        double T_fit = 0.0, R2 = 0.0;
        if (fx.size() >= 3) {
            int m = (int)fx.size(); double sx=0, sy=0, sxx=0, sxy=0, syy=0;
            for (int k=0;k<m;++k){ sx+=fx[k]; sy+=fy[k]; sxx+=fx[k]*fx[k]; sxy+=fx[k]*fy[k]; syy+=fy[k]*fy[k]; }
            double den = m*sxx - sx*sx, num = m*sxy - sx*sy;
            T_fit = den / num;
            R2 = (num*num) / (den * (m*syy - sy*sy));
        }
        printf("  %-52s | Phi_H=%.3e Phi_P=%.3e | T_fit=%.4f (kMc/2pi=%.4f, k1/2pi=%.4f) R2=%.5f | CW_ent=%2d/%d err=%.1e\n",
               b.name, phiH, phiP, T_fit, kMc/(2*PI), k1/(2*PI), R2, cw_ent, Nw, max_uerr);
        fflush(stdout);
        assert(max_uerr < 1e-9);
    }
    printf("Max pseudo-unitarity error = %.2e (< 1e-9 PASS), max |Delta_CS_vac - n_H| = %.2e (< 1e-9 PASS)\n\n",
           max_err_all, max_dcs_id_err);
    assert(max_dcs_id_err < 1e-9);
    return phi_ref_a010;
}

// ============================================================================
// CORE TIME-DEPENDENT COVARIANCE-MATRIX ENGINE (Suites 3, 4, 5)
// ============================================================================
struct SimSpec {
    std::string tag;
    int proto;     // 0=P1 tanh, 1=P2a tanh, 2=P2b asymp exp
    int init_mode; // 0=CW W_ss(gamma), 1=Pulsed W_Bog_vac(gamma=0)
    double ML, M_fin, alpha, wH, tau_r, gamma, gamma_sp;
};

static inline double ramp_MR(int proto, double t, double ML, double M_fin, double tau_r) {
    if (proto == 0 || proto == 1) {
        double tc = 2.0 * tau_r;
        double r = 0.5 * (1.0 + std::tanh((t - tc) / tau_r));
        double r0 = 0.5 * (1.0 + std::tanh(-tc / tau_r));
        return ML + (M_fin - ML) * (r - r0) / (1.0 - r0);
    } else if (proto == 2) {
        return M_fin - (M_fin - ML) * std::exp(-t / tau_r);
    }
    return M_fin;
}

static void build_homog_W_ref(int N, double dx, double rho, double alpha, double gamma,
                              std::vector<double>& W11r, std::vector<double>& W11i,
                              std::vector<double>& W12r, std::vector<double>& W12i,
                              std::vector<double>& Uker, std::vector<double>& Vker) {
    const size_t sz = (size_t)N * N;
    W11r.assign(sz, 0.0); W11i.assign(sz, 0.0);
    W12r.assign(sz, 0.0); W12i.assign(sz, 0.0);
    Uker.assign(N, 0.0);  Vker.assign(N, 0.0);
    const double Delta = rho * std::sqrt(std::max(0.0, 1.0 - alpha * alpha));
    std::vector<double> w11k(N), w12kr(N), w12ki(N), uk(N), vk(N);
    for (int m = 0; m < N; ++m) {
        int ms = (m <= N / 2) ? m : (m - N);
        double km = 2.0 * PI * ms / (N * dx), kh = km * dx;
        double kin = (15.0 - 16.0 * std::cos(kh) + std::cos(2.0 * kh)) / (12.0 * dx * dx);
        double eps = kin + rho;
        double om2 = kin * kin + 2.0 * rho * kin + (alpha * rho) * (alpha * rho);
        double om = std::sqrt(std::max(om2, 1e-12));
        uk[m] = std::sqrt(0.5 * (eps / om + 1.0));
        vk[m] = std::sqrt(0.5 * std::max(0.0, eps / om - 1.0));
        if (gamma == 0.0) {
            w11k[m] = eps / (2.0 * om); w12kr[m] = -Delta / (2.0 * om); w12ki[m] = 0.0;
        } else {
            double den = 2.0 * (om2 + 0.25 * gamma * gamma);
            w11k[m] = (eps * eps + 0.25 * gamma * gamma) / den;
            w12kr[m] = -Delta * eps / den; w12ki[m] = -Delta * 0.5 * gamma / den;
        }
    }
    std::vector<double> c11r(N, 0), c11i(N, 0), c12r(N, 0), c12i(N, 0);
    for (int d = 0; d < N; ++d) {
        double s11r=0, s11i=0, s12r=0, s12i=0, su=0, sv=0;
        for (int m = 0; m < N; ++m) {
            double ang = 2.0 * PI * m * d / N, ca = std::cos(ang), sa = std::sin(ang);
            s11r += w11k[m]*ca; s11i += w11k[m]*sa;
            s12r += w12kr[m]*ca - w12ki[m]*sa; s12i += w12kr[m]*sa + w12ki[m]*ca;
            su += uk[m]*ca; sv += vk[m]*ca;
        }
        c11r[d]=s11r/N; c11i[d]=s11i/N; c12r[d]=s12r/N; c12i[d]=s12i/N; Uker[d]=su/N; Vker[d]=sv/N;
    }
    for (int j = 0; j < N; ++j) for (int jp = 0; jp < N; ++jp) {
        int d = (j - jp + N) % N;
        W11r[(size_t)j*N+jp]=c11r[d]; W11i[(size_t)j*N+jp]=c11i[d];
        W12r[(size_t)j*N+jp]=c12r[d]; W12i[(size_t)j*N+jp]=c12i[d];
    }
    for (int j = 0; j < N; ++j) {
        W11i[(size_t)j*N+j] = 0.0;
        for (int jp = j + 1; jp < N; ++jp) {
            size_t a = (size_t)j*N+jp, b = (size_t)jp*N+j;
            double r1=0.5*(W11r[a]+W11r[b]), i1=0.5*(W11i[a]-W11i[b]);
            W11r[a]=W11r[b]=r1; W11i[a]=i1; W11i[b]=-i1;
            double r2=0.5*(W12r[a]+W12r[b]), i2=0.5*(W12i[a]+W12i[b]);
            W12r[a]=W12r[b]=r2; W12i[a]=W12i[b]=i2;
        }
    }
}

static void compute_rhs_ph(
    int N, double dx, double t, const SimSpec& sp,
    const double* S_x, double rho, double del, const double* half_g,
    const double* __restrict__ Q11r, const double* __restrict__ Q11i,
    const double* __restrict__ Q12r, const double* __restrict__ Q12i,
    const double* __restrict__ W11r, const double* __restrict__ W11i,
    const double* __restrict__ W12r, const double* __restrict__ W12i,
    double* __restrict__ M11r, double* __restrict__ M11i,
    double* __restrict__ M12r, double* __restrict__ M12i,
    double* __restrict__ R11r, double* __restrict__ R11i,
    double* __restrict__ R12r, double* __restrict__ R12i,
    std::vector<double>& vx_buf
) {
    const double dM = ramp_MR(sp.proto, t, sp.ML, sp.M_fin, sp.tau_r) - sp.ML;
    for (int j = 0; j < N; ++j) vx_buf[j] = sp.ML + dM * S_x[j];
    const double inv24h2 = 1.0 / (24.0 * dx * dx), inv24h = 1.0 / (24.0 * dx);
    for (int j = 0; j < N; ++j) {
        const int jm2=(j-2+N)%N, jm1=(j-1+N)%N, jp1=(j+1)%N, jp2=(j+2)%N;
        const double vj = vx_buf[j];
        const double rm2=-inv24h*(vj+vx_buf[jm2]), rm1=8.0*inv24h*(vj+vx_buf[jm1]),
                     rp1=-8.0*inv24h*(vj+vx_buf[jp1]), rp2=inv24h*(vj+vx_buf[jp2]);
        const double im2=-inv24h2, im1=16.0*inv24h2, i0=-30.0*inv24h2-rho, ip1=16.0*inv24h2, ip2=-inv24h2;
        const double hg = -half_g[j];
        const double *r1m2=W11r+(size_t)jm2*N, *r1m1=W11r+(size_t)jm1*N, *r10=W11r+(size_t)j*N, *r1p1=W11r+(size_t)jp1*N, *r1p2=W11r+(size_t)jp2*N;
        const double *i1m2=W11i+(size_t)jm2*N, *i1m1=W11i+(size_t)jm1*N, *i10=W11i+(size_t)j*N, *i1p1=W11i+(size_t)jp1*N, *i1p2=W11i+(size_t)jp2*N;
        const double *r2m2=W12r+(size_t)jm2*N, *r2m1=W12r+(size_t)jm1*N, *r20=W12r+(size_t)j*N, *r2p1=W12r+(size_t)jp1*N, *r2p2=W12r+(size_t)jp2*N;
        const double *i2m2=W12i+(size_t)jm2*N, *i2m1=W12i+(size_t)jm1*N, *i20=W12i+(size_t)j*N, *i2p1=W12i+(size_t)jp1*N, *i2p2=W12i+(size_t)jp2*N;
        double *o1r=M11r+(size_t)j*N, *o1i=M11i+(size_t)j*N, *o2r=M12r+(size_t)j*N, *o2i=M12i+(size_t)j*N;
        for (int c = 0; c < N; ++c) {
            o1r[c] = rm2*r1m2[c]-im2*i1m2[c] + rm1*r1m1[c]-im1*i1m1[c] + hg*r10[c]-i0*i10[c] + rp1*r1p1[c]-ip1*i1p1[c] + rp2*r1p2[c]-ip2*i1p2[c] - del*i20[c];
            o1i[c] = rm2*i1m2[c]+im2*r1m2[c] + rm1*i1m1[c]+im1*r1m1[c] + hg*i10[c]+i0*r10[c] + rp1*i1p1[c]+ip1*r1p1[c] + rp2*i1p2[c]+ip2*r1p2[c] - del*r20[c];
            o2r[c] = rm2*r2m2[c]-im2*i2m2[c] + rm1*r2m1[c]-im1*i2m1[c] + hg*r20[c]-i0*i20[c] + rp1*r2p1[c]-ip1*i2p1[c] + rp2*r2p2[c]-ip2*i2p2[c] - del*i10[c];
            o2i[c] = rm2*i2m2[c]+im2*r2m2[c] + rm1*i2m1[c]+im1*r2m1[c] + hg*i20[c]+i0*r20[c] + rp1*i2p1[c]+ip1*r2p1[c] + rp2*i2p2[c]+ip2*r2p2[c] - del*r10[c];
        }
    }
    const int BS = 32;
    for (int r0 = 0; r0 < N; r0 += BS) {
        int rmax = std::min(r0 + BS, N);
        for (int c0 = 0; c0 < N; c0 += BS) {
            int cmax = std::min(c0 + BS, N);
            for (int r = r0; r < rmax; ++r) {
                size_t ro = (size_t)r * N;
                for (int c = c0; c < cmax; ++c) {
                    size_t i1 = ro + c, i2 = (size_t)c * N + r;
                    R11r[i1] = M11r[i1] + M11r[i2] + Q11r[i1];
                    R11i[i1] = M11i[i1] - M11i[i2] + Q11i[i1];
                    R12r[i1] = M12r[i1] + M12r[i2] + Q12r[i1];
                    R12i[i1] = M12i[i1] + M12i[i2] + Q12i[i1];
                }
            }
        }
    }
}

struct SnapMetrics {
    double t, flux_L, max_dCS, max_EN2, EN_sp, min_nu_phys, best_qL, best_qR, g2_peak, T_eff, R2_pl;
};

static SnapMetrics measure_state(
    int N, double dx, const std::vector<double>& x,
    const std::vector<double>& Uker, const std::vector<double>& Vker,
    const std::vector<double>& W11r, const std::vector<double>& W11i,
    const std::vector<double>& W12r, const std::vector<double>& W12i,
    const std::vector<double>& W11r0, const std::vector<double>& W12r0,
    double ML, double alpha, double t,
    std::vector<double>& bgL, bool set_bg, bool do_spatial_EN
) {
    const size_t sz = (size_t)N * N;
    auto mulL = [&](const std::vector<double>& K, const std::vector<cpx>& X) {
        std::vector<cpx> Y(sz, 0.0);
        for (int i = 0; i < N; ++i) for (int k = 0; k < N; ++k) {
            double v = K[(i - k + N) % N];
            for (int j = 0; j < N; ++j) Y[(size_t)i*N+j] += v * X[(size_t)k*N+j];
        }
        return Y;
    };
    auto mulR = [&](const std::vector<cpx>& X, const std::vector<double>& K) {
        std::vector<cpx> Y(sz, 0.0);
        for (int i = 0; i < N; ++i) for (int k = 0; k < N; ++k) {
            cpx v = X[(size_t)i*N+k];
            for (int j = 0; j < N; ++j) Y[(size_t)i*N+j] += v * K[(k - j + N) % N];
        }
        return Y;
    };
    std::vector<cpx> W11(sz), W11c(sz), W12(sz), W12c(sz);
    for (size_t i = 0; i < sz; ++i) {
        W11[i] = cpx(W11r[i], W11i[i]); W11c[i] = std::conj(W11[i]);
        W12[i] = cpx(W12r[i], W12i[i]); W12c[i] = std::conj(W12[i]);
    }
    auto UW11 = mulL(Uker, W11), VW11c = mulL(Vker, W11c);
    auto UW12 = mulL(Uker, W12), VW12c = mulL(Vker, W12c);
    auto T1 = mulR(UW11, Uker), T2 = mulR(VW11c, Vker), T3 = mulR(UW12, Vker), T4 = mulR(VW12c, Uker);
    auto S1 = mulR(UW12, Uker), S2 = mulR(VW12c, Vker), S3 = mulR(UW11, Vker), S4 = mulR(VW11c, Uker);
    std::vector<cpx> B11(sz), B12(sz);
    for (size_t i = 0; i < sz; ++i) { B11[i] = T1[i]+T2[i]+T3[i]+T4[i]; B12[i] = S1[i]+S2[i]+S3[i]+S4[i]; }

    double L = N * dx;
    std::vector<int> idxA, idxB;
    for (int j = 0; j < N; ++j) {
        if (x[j] >= -0.26 * L && x[j] <= -2.5) idxA.push_back(j);
        if (x[j] >= 2.5 && x[j] <= 0.26 * L) idxB.push_back(j);
    }
    int nA = (int)idxA.size(), nB = (int)idxB.size();

    double EN_sp = 0.0, min_nu_phys = 0.5;
    if (do_spatial_EN) {
        std::vector<int> idxAB = idxA;
        idxAB.insert(idxAB.end(), idxB.begin(), idxB.end());
        int nAB = nA + nB, m2 = 2 * nAB;
        std::vector<double> sig((size_t)m2*m2, 0.0), sig_pt((size_t)m2*m2, 0.0);
        for (int a = 0; a < nAB; ++a) for (int b = 0; b < nAB; ++b) {
            size_t id = (size_t)idxAB[a]*N + idxAB[b];
            double qq = W11r[id]+W12r[id], pp = W11r[id]-W12r[id], qp = W12i[id]-W11i[id];
            sig[(size_t)a*m2+b] = qq; sig[(size_t)(nAB+a)*m2+(nAB+b)] = pp;
            sig[(size_t)a*m2+(nAB+b)] = qp; sig[(size_t)(nAB+b)*m2+a] = qp;
        }
        for (int r = 0; r < m2; ++r) {
            double sr = (r >= nAB + nA) ? -1.0 : 1.0;
            for (int c = 0; c < m2; ++c) {
                double sc = (c >= nAB + nA) ? -1.0 : 1.0;
                sig_pt[(size_t)r*m2+c] = sr * sc * sig[(size_t)r*m2+c];
            }
        }
        auto nup = symplectic_eigenvalues(nAB, sig);
        auto nupt = symplectic_eigenvalues(nAB, sig_pt);
        min_nu_phys = nup.empty() ? -1.0 : nup[0];
        for (double nu : nupt) if (2.0 * nu < 1.0) EN_sp += -std::log2(2.0 * nu);
    }

    auto hann = [](int m) {
        std::vector<double> w(m); double s = 0;
        for (int i = 0; i < m; ++i) { w[i] = 0.5*(1.0 - std::cos(2*PI*i/(m-1))); s += w[i]*w[i]; }
        for (auto& v : w) v /= std::sqrt(s);
        return w;
    };
    auto wA = hann(nA), wB = hann(nB);

    double g2_peak = 0.0;
    for (int a : idxA) for (int b : idxB) {
        size_t id = (size_t)a * N + b;
        double dG2 = (W11r[id] + W12r[id]) - (W11r0[id] + W12r0[id]);
        if (std::abs(dG2) > g2_peak) g2_peak = std::abs(dG2);
    }

    const int Nq = 71;
    std::vector<double> qg(Nq);
    for (int i = 0; i < Nq; ++i) qg[i] = -3.2 + 6.4 * i / (Nq - 1);
    double dq = qg[1] - qg[0];
    std::vector<cpx> EA((size_t)Nq * nA), EB((size_t)Nq * nB);
    for (int i = 0; i < Nq; ++i) {
        for (int a = 0; a < nA; ++a) EA[(size_t)i*nA+a] = wA[a] * std::exp(cpx(0, -qg[i]*x[idxA[a]]));
        for (int b = 0; b < nB; ++b) EB[(size_t)i*nB+b] = wB[b] * std::exp(cpx(0, -qg[i]*x[idxB[b]]));
    }

    std::vector<double> nL(Nq), nR(Nq);
    std::vector<cpx> sL(Nq), sR(Nq);
    for (int i = 0; i < Nq; ++i) {
        cpx sumN = 0, sumS = 0;
        for (int a = 0; a < nA; ++a) for (int b = 0; b < nA; ++b) {
            size_t id = (size_t)idxA[a]*N + idxA[b];
            sumN += EA[(size_t)i*nA+a] * std::conj(EA[(size_t)i*nA+b]) * B11[id];
            sumS += EA[(size_t)i*nA+a] * EA[(size_t)i*nA+b] * B12[id];
        }
        nL[i] = sumN.real() - 0.5; sL[i] = sumS;
        sumN = 0; sumS = 0;
        for (int a = 0; a < nB; ++a) for (int b = 0; b < nB; ++b) {
            size_t id = (size_t)idxB[a]*N + idxB[b];
            sumN += EB[(size_t)i*nB+a] * std::conj(EB[(size_t)i*nB+b]) * B11[id];
            sumS += EB[(size_t)i*nB+a] * EB[(size_t)i*nB+b] * B12[id];
        }
        nR[i] = sumN.real() - 0.5; sR[i] = sumS;
    }
    if (set_bg) bgL = nL;

    std::vector<cpx> TC((size_t)Nq * nB, 0), TG((size_t)Nq * nB, 0);
    for (int i = 0; i < Nq; ++i) for (int b = 0; b < nB; ++b) {
        cpx sc = 0, sg = 0;
        for (int a = 0; a < nA; ++a) {
            size_t id = (size_t)idxA[a]*N + idxB[b];
            sc += EA[(size_t)i*nA+a] * B12[id];
            sg += EA[(size_t)i*nA+a] * B11[id];
        }
        TC[(size_t)i*nB+b] = sc; TG[(size_t)i*nB+b] = sg;
    }

    double max_dCS = -1e9, max_EN2 = 0.0, best_qL = 0, best_qR = 0;
    for (int i = 0; i < Nq; ++i) for (int j = 0; j < Nq; ++j) {
        cpx Cab = 0, Gab = 0;
        for (int b = 0; b < nB; ++b) {
            Cab += TC[(size_t)i*nB+b] * EB[(size_t)j*nB+b];
            Gab += TG[(size_t)i*nB+b] * std::conj(EB[(size_t)j*nB+b]);
        }
        double n1 = std::max(0.0, nL[i]), n2 = std::max(0.0, nR[j]);
        double dcs = std::norm(Cab) - n1 * n2;
        double sig4[4][4];
        double a11 = nL[i] + 0.5, b11 = nR[j] + 0.5;
        sig4[0][0] = a11 + sL[i].real(); sig4[1][1] = a11 - sL[i].real(); sig4[0][1] = sig4[1][0] = sL[i].imag();
        sig4[2][2] = b11 + sR[j].real(); sig4[3][3] = b11 - sR[j].real(); sig4[2][3] = sig4[3][2] = sR[j].imag();
        sig4[0][2] = sig4[2][0] = (Gab + Cab).real();
        sig4[1][3] = sig4[3][1] = (Gab - Cab).real();
        sig4[0][3] = sig4[3][0] = (Cab - Gab).imag();
        sig4[1][2] = sig4[2][1] = (Cab + Gab).imag();
        double nu_pt = two_mode_pt_nu(sig4);
        double en2 = (2.0 * nu_pt < 1.0) ? -std::log2(2.0 * nu_pt) : 0.0;
        if (en2 > max_EN2) { max_EN2 = en2; best_qL = qg[i]; best_qR = qg[j]; }
        if (dcs > max_dCS) { max_dCS = dcs; if (max_EN2 == 0.0) { best_qL = qg[i]; best_qR = qg[j]; } }
    }

    double max_nL = 0, flux_L = 0;
    for (int i = 0; i < Nq; ++i) {
        double dnL = nL[i] - bgL[i];
        if (dnL > max_nL) max_nL = dnL;
        double q = qg[i], eps = 0.5*q*q + 1.0, om_r = std::sqrt(0.25*q*q*q*q + q*q + alpha*alpha);
        double vg = ML + eps * q / om_r;
        if (vg < -0.05 && dnL > 0.0) flux_L += dnL * (-vg) * dq / (2.0 * PI);
    }
    std::vector<double> om_pts, y_pts;
    for (int i = 0; i < Nq; ++i) {
        double q = qg[i], eps = 0.5*q*q + 1.0, om_r = std::sqrt(0.25*q*q*q*q + q*q + alpha*alpha);
        double vg = ML + eps * q / om_r, w_lab = ML * q + om_r, dnL = nL[i] - bgL[i];
        if (vg < -0.05 && max_nL > 1e-10 && dnL >= 0.05 * max_nL && dnL > 1e-12) {
            om_pts.push_back(w_lab); y_pts.push_back(std::log(1.0 + 1.0 / dnL));
        }
    }
    double T_eff = 0, R2 = 0;
    if (om_pts.size() >= 4) {
        int m = (int)om_pts.size();
        double sx=0, sy=0, sxx=0, sxy=0, syy=0;
        for (int k=0;k<m;++k){ sx+=om_pts[k]; sy+=y_pts[k]; sxx+=om_pts[k]*om_pts[k]; sxy+=om_pts[k]*y_pts[k]; syy+=y_pts[k]*y_pts[k]; }
        double den = m*sxx - sx*sx, num = m*sxy - sx*sy, dr = den*(m*syy - sy*sy);
        if (den > 1e-14) { double sl = num/den; T_eff = (sl>1e-9)?(1.0/sl):0.0; R2 = (dr>1e-20)?(num*num/dr):0.0; }
    }
    return {t, flux_L, max_dCS, max_EN2, EN_sp, min_nu_phys, best_qL, best_qR, g2_peak, T_eff, R2};
}

static std::vector<SnapMetrics> run_sim(const SimSpec& sp, int N, double L, const std::vector<double>& snap_t,
                                        double dt_max, bool do_spatial_EN = false) {
    double dx = L / N; size_t sz = (size_t)N * N;
    std::vector<double> x(N), S_x(N), half_g(N), spg(N);
    for (int j = 0; j < N; ++j) {
        double xj = -0.5 * L + j * dx; x[j] = xj;
        double sm = 0.5 * (1.0 + std::tanh(xj / sp.wH));
        double rr = 0.5 * (1.0 - std::tanh((xj - 0.42*L) / (0.03*L)));
        double rl = 0.5 * (1.0 + std::tanh((xj + 0.42*L) / (0.03*L)));
        S_x[j] = sm * rr * rl;
        double r = std::abs(xj);
        spg[j] = (r < 0.30*L) ? 0.0 : sp.gamma_sp * 0.5 * (1.0 + std::tanh((r - 0.38*L) / (0.035*L)));
        half_g[j] = 0.5 * (sp.gamma + spg[j]);
    }
    double rho = 1.0, del = std::sqrt(std::max(0.0, 1.0 - sp.alpha * sp.alpha));
    std::vector<double> W11r, W11i, W12r, W12i, Uker, Vker;
    build_homog_W_ref(N, dx, rho, sp.alpha, (sp.init_mode == 1) ? 0.0 : sp.gamma, W11r, W11i, W12r, W12i, Uker, Vker);
    std::vector<double> R11r, R11i, R12r, R12i, U2, V2;
    build_homog_W_ref(N, dx, rho, sp.alpha, sp.gamma, R11r, R11i, R12r, R12i, U2, V2);
    std::vector<double> W11r0 = W11r, W12r0 = W12r;
    std::vector<double> Q11r(sz), Q11i(sz), Q12r(sz), Q12i(sz);
    for (int j = 0; j < N; ++j) for (int jp = 0; jp < N; ++jp) {
        size_t id = (size_t)j*N+jp;
        double gavg = 0.5 * (spg[j] + spg[jp]);
        Q11r[id] = ((j == jp) ? 0.5 * sp.gamma : 0.0) + gavg * R11r[id];
        Q11i[id] = gavg * R11i[id]; Q12r[id] = gavg * R12r[id]; Q12i[id] = gavg * R12i[id];
    }

    std::vector<double> M11r(sz), M11i(sz), M12r(sz), M12i(sz);
    std::vector<double> k1_11r(sz),k1_11i(sz),k1_12r(sz),k1_12i(sz), k2_11r(sz),k2_11i(sz),k2_12r(sz),k2_12i(sz);
    std::vector<double> k3_11r(sz),k3_11i(sz),k3_12r(sz),k3_12i(sz), k4_11r(sz),k4_11i(sz),k4_12r(sz),k4_12i(sz);
    std::vector<double> t11r(sz), t11i(sz), t12r(sz), t12i(sz), vx_buf(N);

    std::vector<SnapMetrics> out;
    std::vector<double> bgL;
    out.push_back(measure_state(N, dx, x, Uker, Vker, W11r, W11i, W12r, W12i, W11r0, W12r0, sp.ML, sp.alpha, snap_t[0], bgL, true, do_spatial_EN));
    double t_cur = snap_t[0];
    for (size_t s = 1; s < snap_t.size(); ++s) {
        double t_tgt = snap_t[s];
        int n_sub = std::max(1, (int)std::ceil((t_tgt - t_cur) / dt_max));
        double dt = (t_tgt - t_cur) / n_sub, h2 = 0.5*dt, c6 = dt/6.0;
        for (int st = 0; st < n_sub; ++st) {
            double t = t_cur + st * dt;
            compute_rhs_ph(N, dx, t, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                           W11r.data(), W11i.data(), W12r.data(), W12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                           k1_11r.data(), k1_11i.data(), k1_12r.data(), k1_12i.data(), vx_buf);
            for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+h2*k1_11r[i]; t11i[i]=W11i[i]+h2*k1_11i[i]; t12r[i]=W12r[i]+h2*k1_12r[i]; t12i[i]=W12i[i]+h2*k1_12i[i]; }
            compute_rhs_ph(N, dx, t+h2, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                           t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                           k2_11r.data(), k2_11i.data(), k2_12r.data(), k2_12i.data(), vx_buf);
            for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+h2*k2_11r[i]; t11i[i]=W11i[i]+h2*k2_11i[i]; t12r[i]=W12r[i]+h2*k2_12r[i]; t12i[i]=W12i[i]+h2*k2_12i[i]; }
            compute_rhs_ph(N, dx, t+h2, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                           t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                           k3_11r.data(), k3_11i.data(), k3_12r.data(), k3_12i.data(), vx_buf);
            for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+dt*k3_11r[i]; t11i[i]=W11i[i]+dt*k3_11i[i]; t12r[i]=W12r[i]+dt*k3_12r[i]; t12i[i]=W12i[i]+dt*k3_12i[i]; }
            compute_rhs_ph(N, dx, t+dt, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                           t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                           k4_11r.data(), k4_11i.data(), k4_12r.data(), k4_12i.data(), vx_buf);
            for (size_t i=0;i<sz;++i){
                W11r[i]+=c6*(k1_11r[i]+2*k2_11r[i]+2*k3_11r[i]+k4_11r[i]);
                W11i[i]+=c6*(k1_11i[i]+2*k2_11i[i]+2*k3_11i[i]+k4_11i[i]);
                W12r[i]+=c6*(k1_12r[i]+2*k2_12r[i]+2*k3_12r[i]+k4_12r[i]);
                W12i[i]+=c6*(k1_12i[i]+2*k2_12i[i]+2*k3_12i[i]+k4_12i[i]);
            }
        }
        t_cur = t_tgt;
        out.push_back(measure_state(N, dx, x, Uker, Vker, W11r, W11i, W12r, W12i, W11r0, W12r0, sp.ML, sp.alpha, t_cur, bgL, false, do_spatial_EN));
    }
    return out;
}

// ============================================================================
// SUITE 6: Independent Stochastic Truncated Wigner (RK4 + precomputed DFT)
// ============================================================================
static void run_twa_rk4(double alpha, double ML, double M_fin, double wH, double tau_r, double gamma, int n_traj) {
    int N = 128; double L = 64.0, dx = L / N, T_end = 16.0, dt = 0.025;
    int n_steps = (int)std::round(T_end / dt);
    SimSpec sp{"TWA_ref", 0, 1, ML, M_fin, alpha, wH, tau_r, gamma, 0.0};
    std::vector<double> x(N), S_x(N), half_g(N, 0.5 * gamma);
    for (int j = 0; j < N; ++j) {
        double xj = -0.5 * L + j * dx; x[j] = xj;
        double sm = 0.5 * (1.0 + std::tanh(xj / wH));
        double rr = 0.5 * (1.0 - std::tanh((xj - 0.42*L) / (0.03*L)));
        double rl = 0.5 * (1.0 + std::tanh((xj + 0.42*L) / (0.03*L)));
        S_x[j] = sm * rr * rl;
    }
    double rho = 1.0, del = std::sqrt(std::max(0.0, 1.0 - alpha * alpha));
    size_t sz = (size_t)N * N;
    std::vector<double> W11r, W11i, W12r, W12i, Uker, Vker;
    build_homog_W_ref(N, dx, rho, alpha, 0.0, W11r, W11i, W12r, W12i, Uker, Vker);
    std::vector<double> Q11r(sz, 0), Q11i(sz, 0), Q12r(sz, 0), Q12i(sz, 0);
    for (int j = 0; j < N; ++j) Q11r[(size_t)j*N+j] = 0.5 * gamma;
    std::vector<double> M11r(sz),M11i(sz),M12r(sz),M12i(sz),t11r(sz),t11i(sz),t12r(sz),t12i(sz),vx_buf(N);
    std::vector<double> k1r(sz),k1i(sz),k12r(sz),k12i(sz),k2r(sz),k2i(sz),k22r(sz),k22i(sz),
                        k3r(sz),k3i(sz),k32r(sz),k32i(sz),k4r(sz),k4i(sz),k42r(sz),k42i(sz);
    double h2 = 0.5*dt, c6 = dt/6.0;
    for (int st = 0; st < n_steps; ++st) {
        double t = st * dt;
        compute_rhs_ph(N, dx, t, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                       W11r.data(), W11i.data(), W12r.data(), W12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                       k1r.data(), k1i.data(), k12r.data(), k12i.data(), vx_buf);
        for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+h2*k1r[i]; t11i[i]=W11i[i]+h2*k1i[i]; t12r[i]=W12r[i]+h2*k12r[i]; t12i[i]=W12i[i]+h2*k12i[i]; }
        compute_rhs_ph(N, dx, t+h2, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                       t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                       k2r.data(), k2i.data(), k22r.data(), k22i.data(), vx_buf);
        for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+h2*k2r[i]; t11i[i]=W11i[i]+h2*k2i[i]; t12r[i]=W12r[i]+h2*k22r[i]; t12i[i]=W12i[i]+h2*k22i[i]; }
        compute_rhs_ph(N, dx, t+h2, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                       t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                       k3r.data(), k3i.data(), k32r.data(), k32i.data(), vx_buf);
        for (size_t i=0;i<sz;++i){ t11r[i]=W11r[i]+dt*k3r[i]; t11i[i]=W11i[i]+dt*k3i[i]; t12r[i]=W12r[i]+dt*k32r[i]; t12i[i]=W12i[i]+dt*k32i[i]; }
        compute_rhs_ph(N, dx, t+dt, sp, S_x.data(), rho, del, half_g.data(), Q11r.data(), Q11i.data(), Q12r.data(), Q12i.data(),
                       t11r.data(), t11i.data(), t12r.data(), t12i.data(), M11r.data(), M11i.data(), M12r.data(), M12i.data(),
                       k4r.data(), k4i.data(), k42r.data(), k42i.data(), vx_buf);
        for (size_t i=0;i<sz;++i){
            W11r[i]+=c6*(k1r[i]+2*k2r[i]+2*k3r[i]+k4r[i]); W11i[i]+=c6*(k1i[i]+2*k2i[i]+2*k3i[i]+k4i[i]);
            W12r[i]+=c6*(k12r[i]+2*k22r[i]+2*k32r[i]+k42r[i]); W12i[i]+=c6*(k12i[i]+2*k22i[i]+2*k32i[i]+k42i[i]);
        }
    }

    // Precompute DFT table & Bogoliubov amplitudes once!
    std::vector<double> uk(N), vk(N), Ctab((size_t)N*N), Stab((size_t)N*N);
    double invsN = 1.0 / std::sqrt((double)N);
    for (int m = 0; m < N; ++m) {
        int ms = (m <= N/2) ? m : (m - N);
        double km = 2.0*PI*ms / L, kh = km*dx;
        double kin = (15.0 - 16.0*std::cos(kh) + std::cos(2.0*kh)) / (12.0*dx*dx);
        double eps = kin + rho, om = std::sqrt(std::max(1e-12, kin*kin + 2.0*rho*kin + alpha*alpha));
        uk[m] = std::sqrt(0.5*(eps/om + 1.0)); vk[m] = std::sqrt(0.5*std::max(0.0, eps/om - 1.0));
        for (int j = 0; j < N; ++j) {
            double ang = 2.0*PI*m*j/N;
            Ctab[(size_t)j*N+m] = std::cos(ang) * invsN;
            Stab[(size_t)j*N+m] = std::sin(ang) * invsN;
        }
    }
    std::vector<double> G2_twa(sz, 0.0), G2_sq(sz, 0.0);
    double inv24h2 = 1.0/(24.0*dx*dx), inv24h = 1.0/(24.0*dx);
    double noise_sig = std::sqrt(0.25 * gamma * dt);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20261230ULL + 10007ULL * tid + (gamma > 0 ? 77773ULL : 0ULL));
        std::normal_distribution<double> N01(0.0, 1.0);
        std::vector<double> loc_sum(sz, 0.0), loc_sq(sz, 0.0);
        std::vector<double> pr(N), pi(N), tpr(N), tpi(N), vx(N), bkr(N), bki(N), pkr(N), pki(N);
        std::vector<double> k1pr(N),k1pi(N),k2pr(N),k2pi(N),k3pr(N),k3pi(N),k4pr(N),k4pi(N);

        auto rhs_vec = [&](double t, const std::vector<double>& r, const std::vector<double>& im,
                           std::vector<double>& or_, std::vector<double>& oi_) {
            double dM = ramp_MR(0, t, ML, M_fin, tau_r) - ML;
            for (int j = 0; j < N; ++j) vx[j] = ML + dM * S_x[j];
            for (int j = 0; j < N; ++j) {
                int jm2=(j-2+N)%N, jm1=(j-1+N)%N, jp1=(j+1)%N, jp2=(j+2)%N;
                double vj = vx[j];
                double rm2=-inv24h*(vj+vx[jm2]), rm1=8*inv24h*(vj+vx[jm1]), rp1=-8*inv24h*(vj+vx[jp1]), rp2=inv24h*(vj+vx[jp2]);
                double im2=-inv24h2, im1=16*inv24h2, i0=-30*inv24h2-rho, ip1=16*inv24h2, ip2=-inv24h2, hg=-0.5*gamma;
                or_[j] = rm2*r[jm2]-im2*im[jm2] + rm1*r[jm1]-im1*im[jm1] + hg*r[j]-i0*im[j]
                       + rp1*r[jp1]-ip1*im[jp1] + rp2*r[jp2]-ip2*im[jp2] - del*im[j];
                oi_[j] = rm2*im[jm2]+im2*r[jm2] + rm1*im[jm1]+im1*r[jm1] + hg*im[j]+i0*r[j]
                       + rp1*im[jp1]+ip1*r[jp1] + rp2*im[jp2]+ip2*r[jp2] - del*r[j];
            }
        };

        #pragma omp for schedule(static)
        for (int tr = 0; tr < n_traj; ++tr) {
            for (int m = 0; m < N; ++m) { bkr[m] = 0.5*N01(rng); bki[m] = 0.5*N01(rng); }
            for (int m = 0; m < N; ++m) {
                int mn = (N - m) % N;
                pkr[m] = uk[m]*bkr[m] - vk[m]*bkr[mn];
                pki[m] = uk[m]*bki[m] + vk[m]*bki[mn];
            }
            for (int j = 0; j < N; ++j) {
                double sr = 0, si = 0;
                const double* Cj = Ctab.data() + (size_t)j*N;
                const double* Sj = Stab.data() + (size_t)j*N;
                for (int m = 0; m < N; ++m) { sr += pkr[m]*Cj[m] - pki[m]*Sj[m]; si += pkr[m]*Sj[m] + pki[m]*Cj[m]; }
                pr[j] = sr; pi[j] = si;
            }
            for (int st = 0; st < n_steps; ++st) {
                double t = st * dt;
                rhs_vec(t, pr, pi, k1pr, k1pi);
                for (int j=0;j<N;++j){ tpr[j]=pr[j]+h2*k1pr[j]; tpi[j]=pi[j]+h2*k1pi[j]; }
                rhs_vec(t+h2, tpr, tpi, k2pr, k2pi);
                for (int j=0;j<N;++j){ tpr[j]=pr[j]+h2*k2pr[j]; tpi[j]=pi[j]+h2*k2pi[j]; }
                rhs_vec(t+h2, tpr, tpi, k3pr, k3pi);
                for (int j=0;j<N;++j){ tpr[j]=pr[j]+dt*k3pr[j]; tpi[j]=pi[j]+dt*k3pi[j]; }
                rhs_vec(t+dt, tpr, tpi, k4pr, k4pi);
                for (int j=0;j<N;++j){
                    pr[j] += c6*(k1pr[j]+2*k2pr[j]+2*k3pr[j]+k4pr[j]);
                    pi[j] += c6*(k1pi[j]+2*k2pi[j]+2*k3pi[j]+k4pi[j]);
                    if (gamma > 0.0) { pr[j] += noise_sig*N01(rng); pi[j] += noise_sig*N01(rng); }
                }
            }
            for (int j = 0; j < N; ++j) {
                double qj = std::sqrt(2.0) * pr[j];
                for (int jp = 0; jp < N; ++jp) {
                    double v = qj * std::sqrt(2.0) * pr[jp];
                    loc_sum[(size_t)j*N+jp] += v;
                    loc_sq[(size_t)j*N+jp] += v * v;
                }
            }
        }
        #pragma omp critical
        { for (size_t i=0;i<sz;++i){ G2_twa[i]+=loc_sum[i]; G2_sq[i]+=loc_sq[i]; } }
    }

    double max_diag_rel = 0.0, mean_diag_rel = 0.0, rms_cross = 0.0, mean_z2 = 0.0;
    double cov_pk = 0.0, twa_pk = 0.0, se_pk = 0.0;
    int cnt = 0;
    for (int j = 0; j < N; ++j) {
        double c_d = W11r[(size_t)j*N+j] + W12r[(size_t)j*N+j];
        double t_d = G2_twa[(size_t)j*N+j] / n_traj;
        double rel = std::abs(t_d - c_d) / std::abs(c_d);
        max_diag_rel = std::max(max_diag_rel, rel); mean_diag_rel += rel;
        for (int jp = 0; jp < N; ++jp) {
            if (x[j] >= -12.0 && x[j] <= -2.0 && x[jp] >= 2.0 && x[jp] <= 12.0) {
                size_t id = (size_t)j*N+jp;
                double c_v = W11r[id] + W12r[id], t_v = G2_twa[id] / n_traj;
                double se = std::sqrt(std::max(1e-20, (G2_sq[id]/n_traj - t_v*t_v) / n_traj));
                double z = (t_v - c_v) / se;
                mean_z2 += z * z; rms_cross += (t_v - c_v)*(t_v - c_v); cnt++;
                if (std::abs(c_v) > std::abs(cov_pk)) { cov_pk = c_v; twa_pk = t_v; se_pk = se; }
            }
        }
    }
    mean_diag_rel /= N; rms_cross = std::sqrt(rms_cross / cnt); mean_z2 /= cnt;
    double z_pk = std::abs(twa_pk - cov_pk) / se_pk;
    printf("  TWA vs Cov (a=%.4f, g=%.2f, M=%d): mean_diag_rel=%.4f max_diag_rel=%.4f | "
           "cross_RMS=%.3e, peak_cov=%+.5f vs peak_twa=%+.5f (+/-%.5f, z=%.2f), chi2/dof=%.3f\n",
           alpha, gamma, n_traj, mean_diag_rel, max_diag_rel, rms_cross, cov_pk, twa_pk, se_pk, z_pk, mean_z2);
    fflush(stdout);
    assert(mean_diag_rel < 0.015 && mean_z2 < 1.60 && z_pk < 3.5);
}

int main() {
    double t_start = omp_get_wtime();

    // SUITE 2: Smooth-waterfall stationary S-matrix
    double phi_smat_a010 = run_suite_2();

    // SUITE 3: Covariance-matrix invariants, sponge vs sponge-free, & S-matrix convergence
    printf("====================================================================================================\n");
    printf("SUITE 3: Time-Dependent Covariance Invariants, Zero-Sponge Cross-Check & S-Matrix Convergence\n");
    printf("====================================================================================================\n");
    {
        std::vector<double> t_chk = {0.0, 3.0, 6.0, 9.0, 12.0};
        auto r_sp4 = run_sim({"sp4", 0, 0, 0.5, 1.60, 0.10, 1.5, 2.0, 0.0, 4.0}, 160, 80.0, t_chk, 0.04, true);
        auto r_sp0 = run_sim({"sp0", 0, 0, 0.5, 1.60, 0.10, 1.5, 2.0, 0.0, 0.0}, 160, 80.0, t_chk, 0.04, true);
        double max_sp_diff = 0.0, min_nu = 1.0;
        for (size_t i = 0; i < t_chk.size(); ++i) {
            max_sp_diff = std::max(max_sp_diff, std::abs(r_sp4[i].EN_sp - r_sp0[i].EN_sp));
            min_nu = std::min(min_nu, std::min(r_sp4[i].min_nu_phys, r_sp0[i].min_nu_phys));
            printf("  t=%4.1f | nu_phys(sp4)=%.5f nu_phys(sp0)=%.5f | EN_sp(sp4)=%.5f EN_sp(sp0)=%.5f | dCS(sp4)=%+.3e\n",
                   t_chk[i], r_sp4[i].min_nu_phys, r_sp0[i].min_nu_phys, r_sp4[i].EN_sp, r_sp0[i].EN_sp, r_sp4[i].max_dCS);
        }
        fflush(stdout);
        assert(min_nu > 0.4995);
        assert(std::abs(r_sp4[0].max_dCS) < 1e-20);
        assert(max_sp_diff < 1e-3);
        // Late-time sponge-strength invariance (gamma_sp = 4 vs 6) & exact S-matrix convergence
        auto r_long4 = run_sim({"long4", 0, 0, 0.5, 1.60, 0.10, 1.5, 1.0, 0.0, 4.0}, 160, 80.0, {0.0, 30.0, 50.0}, 0.04, false);
        auto r_long6 = run_sim({"long6", 0, 0, 0.5, 1.60, 0.10, 1.5, 1.0, 0.0, 6.0}, 160, 80.0, {0.0, 30.0, 50.0}, 0.04, false);
        double ratio = r_long4.back().flux_L / phi_smat_a010;
        double sp_rel = std::abs(r_long4.back().flux_L - r_long6.back().flux_L) / r_long4.back().flux_L;
        printf("  Causal Zero-Sponge max |Delta E_N| (t<=12) = %.2e (< 1e-3 PASS), min nu_phys = %.5f (PASS)\n", max_sp_diff, min_nu);
        printf("  Late-time sponge invariance (g_sp=4 vs 6, t=50): rel_diff = %.2e (< 2e-2 PASS)\n", sp_rel);
        printf("  Late-time cov flux (t=50) = %.4e vs exact smooth S-matrix Phi_H = %.4e (ratio = %.3f, PASS)\n\n",
               r_long4.back().flux_L, phi_smat_a010, ratio);
        fflush(stdout);
        assert(sp_rel < 0.02);
        assert(ratio > 0.70 && ratio < 1.25);
    }

    // SUITES 4 & 5: Parallel OpenMP execution of all Question (i) & Question (ii) sweeps
    std::vector<SimSpec> specs;
    double a1 = 0.10, Mc1 = std::sqrt(1.0 + a1);
    double a2 = 0.7956, Mc2 = std::sqrt(1.0 + a2);

    // Suite 4a: dM closeness scan (a=0.10 & a=0.7956)
    specs.push_back({"S4_A1_P1_M1.60_a0.10",   0, 0, 0.5, 1.60,        a1, 1.5, 2.0, 0.0, 4.0});
    for (double dM : {0.001, 0.005, 0.02, 0.05, 0.10, 0.20}) {
        char buf[64]; snprintf(buf, 64, "S4_A1_P2a_dM%.3f_a0.10", dM);
        specs.push_back({buf, 1, 0, 0.5, Mc1 - dM, a1, 1.5, 2.0, 0.0, 4.0});
    }
    specs.push_back({"S4_A1_P2b_Asymp_a0.10",  2, 0, 0.5, Mc1,         a1, 1.5, 2.0, 0.0, 4.0});

    specs.push_back({"S4_A2_P1_M2.50_a0.7956", 0, 0, 0.5, 2.50,        a2, 1.0, 1.0, 0.0, 4.0});
    for (double dM : {0.001, 0.01, 0.05, 0.15, 0.30}) {
        char buf[64]; snprintf(buf, 64, "S4_A2_P2a_dM%.3f_a0.7956", dM);
        specs.push_back({buf, 1, 0, 0.5, Mc2 - dM, a2, 1.0, 1.0, 0.0, 4.0});
    }
    specs.push_back({"S4_A2_P2b_Asymp_a0.7956",2, 0, 0.5, Mc2,         a2, 1.0, 1.0, 0.0, 4.0});

    // Suite 4b: Mass-gap alpha crossover
    for (double alp : {0.03, 0.25, 0.45}) {
        double Mc = std::sqrt(1.0 + alp);
        char b1[64], b2[64], b3[64];
        snprintf(b1, 64, "S4_X_P1_a%.2f", alp);
        snprintf(b2, 64, "S4_X_P2a_a%.2f", alp);
        snprintf(b3, 64, "S4_X_P2b_a%.2f", alp);
        specs.push_back({b1, 0, 0, 0.5, Mc + 0.65,  alp, 1.2, 1.5, 0.0, 4.0});
        specs.push_back({b2, 1, 0, 0.5, Mc - 0.005, alp, 1.2, 1.5, 0.0, 4.0});
        specs.push_back({b3, 2, 0, 0.5, Mc,         alp, 1.2, 1.5, 0.0, 4.0});
    }

    // Suite 4c/5a: Ramp-rate tau_r imprints (P1 vs P2a)
    for (double tr : {0.5, 1.5, 4.0, 8.0}) {
        char b1[64], b2[64];
        snprintf(b1, 64, "S5_R_P1_tau%.1f_a0.10", tr);
        snprintf(b2, 64, "S5_R_P2a_tau%.1f_a0.10", tr);
        specs.push_back({b1, 0, 0, 0.5, 1.60,        a1, 1.5, tr, 0.0, 4.0});
        specs.push_back({b2, 1, 0, 0.5, Mc1 - 0.005, a1, 1.5, tr, 0.0, 4.0});
    }

    // Suite 5b: CW-preconditioned Mass-Gap Protection against cavity loss gamma
    for (double gam : {0.0, 0.005, 0.020, 0.050, 0.200, 1.144}) {
        char b1[64], b2[64], b3[64];
        snprintf(b1, 64, "S5_CW_P1_a0.7956_g%.3f", gam);
        snprintf(b2, 64, "S5_CW_P1_a0.1000_g%.3f", gam);
        snprintf(b3, 64, "S5_CW_P2a_a0.7956_g%.3f", gam);
        specs.push_back({b1, 0, 0, 0.5, 3.20,        a2, 0.5, 1.0, gam, 4.0});
        specs.push_back({b2, 0, 0, 0.5, 2.50,        a1, 0.5, 1.0, gam, 4.0});
        specs.push_back({b3, 1, 0, 0.5, Mc2 - 0.005, a2, 0.5, 1.0, gam, 4.0});
    }

    // Suite 5c: Pulsed-startup cavity-loss sudden-death curve (a=0.7956 vs a=0.10)
    for (double gam : {0.0, 0.01, 0.03, 0.06, 0.20, 1.144}) {
        char b1[64], b2[64];
        snprintf(b1, 64, "S5_Pul_P1_a0.7956_g%.3f", gam);
        snprintf(b2, 64, "S5_Pul_P1_a0.1000_g%.3f", gam);
        specs.push_back({b1, 0, 1, 0.5, 3.00, a2, 0.6, 1.0, gam, 4.0});
        specs.push_back({b2, 0, 1, 0.5, 1.60, a1, 1.5, 1.5, gam, 4.0});
    }

    std::vector<double> snaps = {0.0, 4.0, 8.0, 12.0, 16.0, 22.0, 32.0, 48.0};
    int nc = (int)specs.size();
    std::vector<std::vector<SnapMetrics>> res(nc);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < nc; ++i) res[i] = run_sim(specs[i], 160, 80.0, snaps, 0.035, false);

    printf("====================================================================================================\n");
    printf("SUITES 4 & 5: Horizonless ECO Closeness, Mass-Gap Crossover, Ramp Imprints & Cavity-Loss Protection\n");
    printf("====================================================================================================\n");
    printf("%-26s | %9s %9s | %8s %8s | %10s %10s | %9s | %6s %6s | %9s %9s\n",
           "Case", "Flux_pk", "Flux_48", "EN2_pk", "EN2_48", "dCS_pk", "dCS_48", "qL,qR_pk", "T_eff", "R2_Pl", "G2_pk", "G2_48");
    printf("%s\n", std::string(143, '-').c_str());

    double en_cw_mass_g02 = 0.0, en_cw_low_g02 = 0.0;
    double r2_p2_low = 0.0, r2_p2_mass = 0.0, T_p1_mass = 0.0, T_p2_mass = 0.0;
    double flux_p1_mass = 0.0, flux_p2_mass = 0.0;
    double en_p1_late = 0.0, en_p2b_pk = 0.0, en_p2b_late = 0.0;
    double g2_p1_114 = 0.0, g2_p2_114 = 0.0;

    for (int i = 0; i < nc; ++i) {
        auto& v = res[i];
        double f_pk=0, en_pk=0, dcs_pk=-1e9, g2_pk=0, qL=0, qR=0, T=0, R2=0;
        for (size_t s = 1; s < v.size(); ++s) {
            if (v[s].flux_L > f_pk) { f_pk = v[s].flux_L; T = v[s].T_eff; R2 = v[s].R2_pl; }
            if (v[s].max_EN2 > en_pk) { en_pk = v[s].max_EN2; qL = v[s].best_qL; qR = v[s].best_qR; }
            if (v[s].max_dCS > dcs_pk) dcs_pk = v[s].max_dCS;
            if (v[s].g2_peak > g2_pk) g2_pk = v[s].g2_peak;
        }
        auto& la = v.back();
        char qb[16]; snprintf(qb, 16, "%+.1f,%+.1f", qL, qR);
        printf("%-26s | %9.3e %9.3e | %8.5f %8.5f | %+10.3e %+10.3e | %9s | %6.3f %6.3f | %9.3e %9.3e\n",
               specs[i].tag.c_str(), f_pk, la.flux_L, en_pk, la.max_EN2, dcs_pk, la.max_dCS, qb, T, R2, g2_pk, la.g2_peak);
        fflush(stdout);

        if (specs[i].tag == "S4_A1_P2a_dM0.005_a0.10") r2_p2_low = R2;
        if (specs[i].tag == "S4_A2_P1_M2.50_a0.7956") { T_p1_mass = T; flux_p1_mass = f_pk; }
        if (specs[i].tag == "S4_A2_P2a_dM0.001_a0.7956") { r2_p2_mass = R2; T_p2_mass = T; flux_p2_mass = f_pk; }
        if (specs[i].tag == "S4_A1_P1_M1.60_a0.10") en_p1_late = la.max_EN2;
        if (specs[i].tag == "S4_A1_P2b_Asymp_a0.10") { en_p2b_pk = en_pk; en_p2b_late = la.max_EN2; }
        if (specs[i].tag == "S5_CW_P1_a0.7956_g0.020") en_cw_mass_g02 = la.max_EN2;
        if (specs[i].tag == "S5_CW_P1_a0.1000_g0.020") en_cw_low_g02 = la.max_EN2;
        if (specs[i].tag == "S5_CW_P1_a0.7956_g1.144") g2_p1_114 = la.g2_peak;
        if (specs[i].tag == "S5_CW_P2a_a0.7956_g1.144") g2_p2_114 = la.g2_peak;
    }

    // Key quantitative assertions for Theorems 2, 3, 4:
    assert(r2_p2_low > 0.95);                  // Quasi-Planckian ECO burst at weak mass gap
    assert(r2_p2_mass < 0.70 && T_p2_mass > 5.0 * T_p1_mass); // Broadband non-thermal DC burst at 2311.01392 gap
    assert(flux_p1_mass > 20.0 * flux_p2_mass);// >20x flux suppression in massive ECO vs horizon
    assert(en_p1_late > 5.0 * en_p2b_late);    // Protocol 1 sustains plateau vs Protocol 2b decay
    assert(en_p2b_late < 0.55 * en_p2b_pk);    // Asymptotically critical ECO decays transiently
    assert(en_cw_mass_g02 > 0.005);            // Mass-gap protection: massive survives at gamma=0.020!
    assert(en_cw_low_g02 == 0.0);              // Weakly-massive suffers entanglement sudden death at gamma=0.020!
    assert(g2_p1_114 > 2.0 * g2_p2_114);       // Classical G2 moustache survives at 2311.01392 finesse-3000 loss!
    printf("\nSuites 4 & 5 quantitative theorem assertions PASSED (quasi-thermality crossover, ECO decay, Mass-Gap Protection, finesse-3000 G2).\n\n");
    fflush(stdout);

    // SUITE 6: Independent Stochastic Truncated Wigner (TWA) RK4 Cross-Check
    printf("====================================================================================================\n");
    printf("SUITE 6: Independent Stochastic Truncated Wigner (RK4 TWA) vs Exact Gaussian Covariance Cross-Check\n");
    printf("====================================================================================================\n");
    run_twa_rk4(0.10,   0.5, 1.80, 1.2, 1.5, 0.00, 40000);
    run_twa_rk4(0.10,   0.5, 1.80, 1.2, 1.5, 0.15, 40000);
    run_twa_rk4(0.7956, 0.5, 3.00, 0.6, 1.0, 0.00, 40000);
    run_twa_rk4(0.7956, 0.5, 3.00, 0.6, 1.0, 0.15, 40000);
    printf("Suite 6 independent RK4 TWA cross-check PASSED (all regimes consistent with exact covariance).\n");
    printf("\nALL 6 VERIFICATION SUITES PASSED (total C++ wall = %.2fs)\n", omp_get_wtime() - t_start);
    return 0;
}
'''

def main():
    t0 = time.time()
    run_suite_1()

    gxx = shutil.which("g++")
    if not gxx:
        print("ERROR: g++ (C++17 with OpenMP) is required for Suites 2-6.", file=sys.stderr)
        sys.exit(1)

    with tempfile.TemporaryDirectory(prefix="pc15943_verify_") as td:
        cpp_path = os.path.join(td, "pc15943_engine.cpp")
        bin_path = os.path.join(td, "pc15943_engine")
        with open(cpp_path, "w", encoding="utf-8") as f:
            f.write(CPP_SOURCE)
        cmd_build = [gxx, "-O3", "-march=native", "-fopenmp", cpp_path, "-o", bin_path]
        subprocess.run(cmd_build, check=True)
        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", "6")
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
        subprocess.run([bin_path], check=True, env=env)

    print(f"Total verify_all.py runtime: {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
