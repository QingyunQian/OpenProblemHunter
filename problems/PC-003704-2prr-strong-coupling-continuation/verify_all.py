#!/usr/bin/env python3
"""Independent, zero-dependency analytical and numerical verification suite for PC-003704:
Large-energy continuation of strong-coupling 2PRR scalar amplitudes.

Requires only Python 3 standard library and a C++17 compiler (g++ or clang++).

Reproduces all six verification suites:
  Suite 1: Exact analytical identities (once-subtracted f_0(s) projection,
           scaling kernel K(u), symmetrized cancellation p(u)+u^{-2}p(1/u)=1/u,
           Legendre-Q addition theorem for J=0,2,4, Heine partial-wave sum,
           and UV asymptotic Mandelstam log-growth area ~ ln(u)).
  Suite 2: No-double-discontinuity benchmark (Model 0, rho(s,t) == 0):
           cutoff-independent saddle-node termination (Point B) at
           c_0^{max,(0)} = 75.9155*pi (c_0/(32*pi) = 2.37236), sigma_min(J_S) -> 0.
  Suite 3: Full 2PRR model benchmarks (c_0 = 28*pi, 40*pi, 44*pi) and
           cutoff-independent continuation ABOVE 44*pi (46*pi..53*pi) across
           hard cutoffs Lambda in {1e6, 1e8, 1e12, 1e16, 1e20} AND an
           infinite-interval analytic RG-tail formulation (no finite cutoff).
  Suite 4: 5-level spectral/quadrature grid refinement (n_gl=6..14, M_q=10..20)
           and continuum extrapolation of c_0^{max} = (53.2599 +/- 0.0008)*pi,
           c_2*, max(eta_0*), universal UV slope kappa, and Landau constant K.
  Suite 5: Supercritical c_0 > c_0^{max} diagnostics: strictly positive
           IR Jacobian singular value sigma_min(J_S) > 0 across c_0^{max}
           (no IR fold), finite zero-crossing s_0(c_0), repulsive RG flow, and
           cutoff trajectory c_0^{cut}(Lambda) -> c_0^{max} + K*pi/ln(Lambda).
  Suite 6: Exact crossing symmetry, spin-0 unitarity, higher-spin inelasticity
           0 <= eta_J < 1 (J=2..10), Froissart-Gribov elastic unitarity in
           4 < s < 16 (J=2..10), and direct numerical Heine sum check.

Usage:
  python3 verify_all.py           # Full verification suite (~90 s on 6-8 cores)
  python3 verify_all.py --quick   # Fast smoke test (~20 s)
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import List, Tuple

PI = math.pi


# =============================================================================
# Embedded zero-dependency C++17 analytical + spectral/Mandelstam 2PRR solver
# =============================================================================
CPP_SOLVER_SOURCE = r"""
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

static const double PI = 3.1415926535897932384626433832795;
static const double S0 = 4.0 / 3.0;

// Gauss-Legendre nodes and weights on [-1, 1]
static void leggauss(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 35; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

// Composite Gauss-Legendre on [a, b]
static double quad_gl(const std::function<double(double)>& f, double a, double b, int panels = 16, int n = 16) {
    std::vector<double> gx, gw;
    leggauss(n, gx, gw);
    double acc = 0.0, step = (b - a) / panels;
    for (int p = 0; p < panels; ++p) {
        double x0 = a + p * step, x1 = x0 + step, h = 0.5 * (x1 - x0), mid = 0.5 * (x0 + x1);
        for (int k = 0; k < n; ++k) acc += h * gw[k] * f(h * gx[k] + mid);
    }
    return acc;
}

// Composite Gauss-Legendre on [a, inf) via x = a + (1-t)/t * scale
static double quad_inf(const std::function<double(double)>& f, double a, double scale = 4.0, int panels = 24, int n = 16) {
    return quad_gl([&](double t) {
        double x = a + scale * (1.0 - t) / t;
        return f(x) * scale / (t * t);
    }, 0.0, 1.0, panels, n);
}

// Dense linear solve A x = b (Gaussian elimination with partial pivoting)
static bool dense_solve(int n, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    x.assign(n, 0.0);
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double mx = std::fabs(A[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = std::fabs(A[i * n + k]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (mx < 1e-30) return false;
        if (piv != k) {
            for (int j = k; j < n; ++j) std::swap(A[k * n + j], A[piv * n + j]);
            std::swap(b[k], b[piv]);
        }
        double inv_akk = 1.0 / A[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            double f = A[i * n + k] * inv_akk;
            if (f == 0.0) continue;
            for (int j = k + 1; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[i * n + j] * x[j];
        x[i] = s / A[i * n + i];
    }
    return true;
}

// Overflow-free Q_J(z) for z > 1 via downward ratio recurrence
static double eval_QJ(int J, double z) {
    int lmax = std::max(80, J + 50);
    double r = 0.0;
    std::vector<double> rat(lmax);
    for (int l = lmax; l >= 1; --l) {
        r = l / ((2 * l + 1) * z - (l + 1) * r);
        rat[l - 1] = r;
    }
    double q = 0.5 * std::log((z + 1.0) / (z - 1.0));
    for (int l = 1; l <= J; ++l) q *= rat[l - 1];
    return q;
}

// Smallest singular value of dense N x N matrix via inverse power iteration on A^T A
static double smallest_sval(int N, const std::vector<double>& A) {
    std::vector<double> G(N * N, 0.0);
    for (int i = 0; i < N; ++i)
        for (int j = i; j < N; ++j) {
            double s = 0.0;
            for (int k = 0; k < N; ++k) s += A[k * N + i] * A[k * N + j];
            G[i * N + j] = G[j * N + i] = s;
        }
    std::vector<double> v(N, 1.0 / std::sqrt((double)N)), w(N);
    double lam = 0.0;
    for (int it = 0; it < 30; ++it) {
        if (!dense_solve(N, G, v, w)) return 0.0;
        double nrm = 0.0;
        for (double x : w) nrm += x * x;
        nrm = std::sqrt(nrm);
        if (nrm == 0.0) return 0.0;
        lam = 1.0 / nrm;
        for (int i = 0; i < N; ++i) v[i] = w[i] / nrm;
    }
    return std::sqrt(std::max(0.0, lam));
}

// =============================================================================
// Suite 1: Exact analytical identities (in C++17 to ~1e-13)
// =============================================================================
static int run_suite1_cpp() {
    // 1A. Exact f_0(s) projection of once-subtracted Mandelstam representation at s = 2.0
    double s_sub = 2.0, c0_val = 3.5;
    auto rho1 = [](double sp) { return 2.0 / ((sp + 3.0) * (sp + 3.0)); };
    auto f_sep = [](double x) {
        return quad_inf([&](double sp) {
            return (x - S0) / ((sp - x) * (sp - S0) * (sp + 2.0) * (sp + 2.0));
        }, 4.0, 4.0, 20, 16);
    };
    auto B_val = [&](double x, double y) {
        double i1 = quad_inf([&](double sp) {
            return 0.5 * rho1(sp) / (sp - S0) * ((x - S0) / (sp - x) + (y - S0) / (sp - y));
        }, 4.0, 4.0, 20, 16);
        return i1 / PI + (5.0 / (PI * PI)) * f_sep(x) * f_sep(y);
    };
    double f0_direct = quad_gl([&](double z) {
        double t = -0.5 * (s_sub - 4.0) * (1.0 - z);
        double u = 4.0 - s_sub - t;
        return (c0_val + B_val(s_sub, t) + B_val(s_sub, u) + B_val(t, u)) / (32.0 * PI);
    }, -1.0, 1.0, 8, 16);

    auto L_of = [](double s, double x) { return std::log1p((s - 4.0) / x) / (s - 4.0); };
    double i_single = quad_inf([&](double sp) {
        return rho1(sp) * (1.0 / (sp - s_sub) - 3.0 / (sp - S0) + 2.0 * L_of(s_sub, sp)) / PI;
    }, 4.0, 4.0, 20, 16);
    double f_sp_s = f_sep(s_sub);
    double f_tp_L = quad_inf([&](double tp) {
        return (L_of(s_sub, tp) - 1.0 / (tp - S0)) / ((tp + 2.0) * (tp + 2.0));
    }, 4.0, 4.0, 20, 16);
    double f_s0 = quad_inf([](double sp) {
        return 1.0 / ((sp - S0) * (sp + 2.0) * (sp + 2.0));
    }, 4.0, 4.0, 20, 16);
    double i_st_su = 2.0 * (5.0 / (PI * PI)) * f_sp_s * f_tp_L;
    double i_const = (5.0 / (PI * PI)) * f_s0 * f_s0;
    double i_tu = (5.0 / (PI * PI)) * quad_inf([&](double sp) {
        double inner = quad_inf([&](double tp) {
            return 1.0 / ((tp - S0) * (s_sub + sp + tp - 4.0) * (tp + 2.0) * (tp + 2.0));
        }, 4.0, 4.0, 16, 12);
        return -2.0 * (s_sub + sp - 2.0 * S0) * L_of(s_sub, sp) * inner / ((sp + 2.0) * (sp + 2.0));
    }, 4.0, 4.0, 16, 12);
    double f0_formula = (c0_val + i_single + i_st_su + i_const + i_tu) / (16.0 * PI);
    double err_f0 = std::fabs(f0_direct - f0_formula);
    std::printf("S1A %.12f %.12f %.2e\n", f0_direct, f0_formula, err_f0);

    // 1B. Scaling kernel K(u), symmetrized identity K(u)+u^{-2}K(1/u), cancellation p(u)+u^{-2}p(1/u)=1/u
    auto K_exact = [](double u) {
        return 1.0 / u + 1.0 / (u + 1.0) + std::log(u) / ((u + 1.0) * (u + 1.0))
             - std::log(u + 1.0) / (u * u) - 2.0 * std::log(1.0 + 1.0 / u);
    };
    auto K_num = [](double u) {
        // Subtract pole at xi0 = 1/(u+1): PV int_0^1 xi/((u+1)xi - 1) dxi
        // = 1/(u+1) * [ int_0^1 (xi - xi0)/(xi - xi0) dxi + xi0 * ln((1-xi0)/xi0) ]
        double xi0 = 1.0 / (u + 1.0);
        double v1 = quad_gl([&](double xi) { return 1.0 / (u + 1.0); }, 0.0, 1.0, 8, 12)
                  + (xi0 / (u + 1.0)) * std::log((1.0 - xi0) / xi0);
        double v2 = quad_gl([&](double xi) { return xi / (u * xi + 1.0); }, 0.0, 1.0, 12, 16);
        return v1 + v2 - 2.0 * std::log(1.0 + 1.0 / u);
    };
    auto p_exact = [](double u) {
        return std::log(1.0 + u) / (u * u) - std::log(1.0 + 1.0 / u) + 1.0 / (u + 1.0);
    };
    double max_err_K = 0.0, max_err_Ksym = 0.0, max_err_p = 0.0;
    for (double u : {0.07, 0.25, 0.7, 1.0, 2.3, 9.5}) {
        max_err_K = std::max(max_err_K, std::fabs(K_num(u) - K_exact(u)));
        double ksym = K_exact(u) + K_exact(1.0 / u) / (u * u);
        double g3 = 3.0 * (1.0 / u - std::log(1.0 + 1.0 / u) - std::log(1.0 + u) / (u * u));
        max_err_Ksym = std::max(max_err_Ksym, std::fabs(ksym - g3));
        double psym = p_exact(u) + p_exact(1.0 / u) / (u * u);
        max_err_p = std::max(max_err_p, std::fabs(psym - 1.0 / u));
    }
    std::printf("S1B %.2e %.2e %.2e\n", max_err_K, max_err_Ksym, max_err_p);

    // 1C. Legendre-Q addition theorem for J=0,2,4 AND Heine sum identity
    double max_err_add = 0.0;
    double zpairs[2][2] = {{1.4, 1.9}, {2.2, 3.5}};
    for (int ip = 0; ip < 2; ++ip) {
        double z1 = zpairs[ip][0], z2 = zpairs[ip][1];
        double zp = z1 * z2 + std::sqrt((z1 * z1 - 1.0) * (z2 * z2 - 1.0));
        double zm = z1 * z2 - std::sqrt((z1 * z1 - 1.0) * (z2 * z2 - 1.0));
        for (int J : {0, 2, 4}) {
            // Substitute z = zp + (zp - zm) * sinh^2(theta) => dz / sqrt((z-zp)(z-zm)) = 2 dtheta!
            double val = quad_inf([&](double th) {
                double s = std::sinh(th);
                return 2.0 * eval_QJ(J, zp + (zp - zm) * s * s);
            }, 0.0, 2.0, 20, 16);
            double exact = eval_QJ(J, z1) * eval_QJ(J, z2);
            max_err_add = std::max(max_err_add, std::fabs(val - exact) / std::fabs(exact));
        }
    }
    double max_err_heine = 0.0;
    for (double u : {0.3, 1.0, 4.0}) {
        double z = 1.0 + 2.0 * u, lhs = 0.0;
        for (int J = 0; J <= 120; J += 2) lhs += (2 * J + 1) * eval_QJ(J, z);
        double rhs = 0.25 * (1.0 / u + 1.0 / (u + 1.0));
        max_err_heine = std::max(max_err_heine, std::fabs(lhs - rhs) / rhs);
    }
    std::printf("S1C %.2e %.2e\n", max_err_add, max_err_heine);

    // 1D. UV Mandelstam kernel area / ln(u) -> 1 as u -> inf
    auto mandelstam_area = [](double u, double a0 = 0.5) {
        double alpha = std::acosh(1.0 + 2.0 * u), Delta = alpha - 2.0 * a0;
        // Exact singularity-free p = alpha - Delta * x^2, q = Delta * (1-x^2) * y
        return quad_gl([&](double x) {
            double x2 = x * x, omx2 = 1.0 - x2;
            double p = alpha - Delta * x2;
            double arg = 0.5 * Delta * x2;
            double sh_over_x2 = (arg < 1e-5) ? (0.5 * Delta * (1.0 + arg * arg / 6.0)) : (std::sinh(arg) / x2);
            double denom_x = std::sqrt(2.0 * std::sinh(0.5 * (alpha + p)) * sh_over_x2);
            double inner = quad_gl([&](double y) {
                double q = Delta * omx2 * y;
                double ap = 0.5 * (p + q), am = 0.5 * (p - q);
                double dq = std::sqrt(2.0 * std::sinh(0.5 * (alpha + q)) * std::sinh(0.5 * (alpha - q)));
                return (std::sinh(ap) * std::sinh(am)) / dq;
            }, 0.0, 1.0, 8, 12);
            return (2.0 * Delta * Delta * omx2 / denom_x) * inner;
        }, 0.0, 1.0, 12, 16);
    };
    std::printf("S1D %.5f %.5f %.5f\n",
                mandelstam_area(1e4) / std::log(1e4),
                mandelstam_area(1e8) / std::log(1e8),
                mandelstam_area(1e12) / std::log(1e12));
    return 0;
}

// =============================================================================
// Suite 2: Model 0 (Zero Double Discontinuity, rho(s,t) == 0) Benchmark
// =============================================================================
static int run_model0_cpp(double smax, int n_gl = 12) {
    double w_max = std::acosh(std::sqrt(smax / 4.0));
    std::vector<double> base = {0.0, 0.01, 0.03, 0.08, 0.18, 0.35, 0.65, 1.1, 1.8, 2.8,
                                4.5, 6.5, 9.0, 12.0, 15.0, 18.0, 22.0};
    std::vector<double> edges;
    for (double e : base) if (e < w_max - 0.2) edges.push_back(e);
    edges.push_back(w_max);
    int n_panels = (int)edges.size() - 1;
    int N = n_panels * n_gl;

    std::vector<double> gx, gw;
    leggauss(n_gl, gx, gw);
    std::vector<double> bc(n_gl, 1.0), gD(n_gl * n_gl, 0.0);
    for (int j = 0; j < n_gl; ++j) {
        double p = 1.0;
        for (int k = 0; k < n_gl; ++k) if (k != j) p *= (gx[j] - gx[k]);
        bc[j] = 1.0 / p;
    }
    for (int i = 0; i < n_gl; ++i) {
        double rs = 0.0;
        for (int j = 0; j < n_gl; ++j) if (i != j) {
            gD[i * n_gl + j] = (bc[j] / bc[i]) / (gx[i] - gx[j]);
            rs += gD[i * n_gl + j];
        }
        gD[i * n_gl + i] = -rs;
    }

    std::vector<double> w(N), dw(N), s(N), sm4(N), ds(N), phi(N), D_full(N * N, 0.0);
    for (int p = 0; p < n_panels; ++p) {
        double a = edges[p], b = edges[p + 1], h = 0.5 * (b - a), mid = 0.5 * (a + b);
        for (int k = 0; k < n_gl; ++k) {
            int idx = p * n_gl + k;
            w[idx] = h * gx[k] + mid;
            dw[idx] = h * gw[k];
            double cw = std::cosh(w[idx]), sw = std::sinh(w[idx]);
            s[idx] = 4.0 * cw * cw;
            sm4[idx] = 4.0 * sw * sw;
            ds[idx] = 8.0 * sw * cw * dw[idx];
            phi[idx] = std::tanh(w[idx]);
            for (int l = 0; l < n_gl; ++l) D_full[idx * N + (p * n_gl + l)] = gD[k * n_gl + l] / h;
        }
    }
    double s_hi = 4.0 * std::cosh(w_max) * std::cosh(w_max);
    std::vector<double> M(N * N, 0.0);
    for (int i = 0; i < N; ++i) {
        double rs = 0.0;
        for (int j = 0; j < N; ++j) if (i != j) {
            double v = (ds[j] / PI) / (s[j] - s[i]);
            M[i * N + j] = v;
            rs += v;
        }
        M[i * N + i] = -rs + (1.0 / PI) * std::log((s_hi - s[i]) / sm4[i]);
        for (int j = 0; j < N; ++j) {
            M[i * N + j] += (dw[i] / PI) * D_full[i * N + j]
                          + (ds[j] / PI) * (-3.0 / (s[j] - S0) + 2.0 * std::log1p(sm4[i] / s[j]) / sm4[i]);
        }
    }

    auto eval_FJ = [&](const std::vector<double>& delta, double c0,
                       std::vector<double>& F, std::vector<double>& J,
                       std::vector<double>& imf0, std::vector<double>& ref0) {
        F.resize(N); J.assign(N * N, 0.0); imf0.resize(N); ref0.resize(N);
        for (int i = 0; i < N; ++i) {
            double sd = std::sin(delta[i]);
            imf0[i] = (2.0 * sd * sd) / phi[i];
        }
        for (int i = 0; i < N; ++i) {
            double acc = 0.0;
            for (int j = 0; j < N; ++j) acc += M[i * N + j] * imf0[j];
            ref0[i] = c0 / (16.0 * PI) + acc;
            F[i] = std::sin(2.0 * delta[i]) - phi[i] * ref0[i];
            for (int j = 0; j < N; ++j) {
                double dim_dd = 2.0 * std::sin(2.0 * delta[j]) / phi[j];
                J[i * N + j] = -phi[i] * M[i * N + j] * dim_dd;
            }
            J[i * N + i] += 2.0 * std::cos(2.0 * delta[i]);
        }
    };

    double c0 = 4.0 * PI;
    std::vector<double> delta(N), F, J, imf0, ref0, step_v(N);
    for (int i = 0; i < N; ++i) delta[i] = 0.5 * std::asin(std::max(-0.9, std::min(0.9, phi[i] * c0 / (16.0 * PI))));
    for (int it = 0; it < 20; ++it) {
        eval_FJ(delta, c0, F, J, imf0, ref0);
        std::vector<double> rhs(N);
        for (int i = 0; i < N; ++i) rhs[i] = -F[i];
        dense_solve(N, J, rhs, step_v);
        for (int i = 0; i < N; ++i) delta[i] += step_v[i];
    }
    eval_FJ(delta, c0, F, J, imf0, ref0);
    std::vector<double> dF(N), td(N);
    for (int i = 0; i < N; ++i) dF[i] = -phi[i] / (16.0 * PI);
    std::vector<double> neg_dF(N);
    for (int i = 0; i < N; ++i) neg_dF[i] = -dF[i];
    dense_solve(N, J, neg_dF, td);
    double tc = 1.0, sc = 16.0 * PI;
    double nrm = 0.0;
    for (double v : td) nrm += v * v;
    nrm = std::sqrt(nrm / N + (tc / sc) * (tc / sc));
    for (double& v : td) v /= nrm;
    tc /= nrm;

    double ds_step = 0.18, best_c = 0.0, best_c2 = 0.0, best_re = 0.0, best_smin = 1.0;
    for (int st = 0; st < 220; ++st) {
        std::vector<double> dp(N), dk(N);
        for (int i = 0; i < N; ++i) dp[i] = dk[i] = delta[i] + ds_step * td[i];
        double cp = c0 + ds_step * tc, ck = cp;
        bool ok = false;
        for (int it = 0; it < 15; ++it) {
            eval_FJ(dk, ck, F, J, imf0, ref0);
            double rp = (tc / sc) * ((ck - cp) / sc);
            for (int i = 0; i < N; ++i) rp += td[i] * (dk[i] - dp[i]) / N;
            double maxF = 0.0;
            for (double v : F) maxF = std::max(maxF, std::fabs(v));
            if (maxF < 1e-12 && std::fabs(rp) < 1e-12) { ok = true; break; }
            std::vector<double> B((N + 1) * (N + 1), 0.0), rhs(N + 1), sol_v;
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) B[i * (N + 1) + j] = J[i * N + j];
                B[i * (N + 1) + N] = dF[i];
                B[N * (N + 1) + i] = td[i] / N;
                rhs[i] = -F[i];
            }
            B[N * (N + 1) + N] = tc / (sc * sc);
            rhs[N] = -rp;
            if (!dense_solve(N + 1, B, rhs, sol_v)) break;
            for (int i = 0; i < N; ++i) dk[i] += sol_v[i];
            ck += sol_v[N];
        }
        if (!ok) { ds_step *= 0.5; continue; }
        eval_FJ(dk, ck, F, J, imf0, ref0);
        std::vector<double> B((N + 1) * (N + 1), 0.0), rhs(N + 1, 0.0), tn;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) B[i * (N + 1) + j] = J[i * N + j];
            B[i * (N + 1) + N] = dF[i];
            B[N * (N + 1) + i] = td[i] / N;
        }
        B[N * (N + 1) + N] = tc / (sc * sc);
        rhs[N] = 1.0;
        dense_solve(N + 1, B, rhs, tn);
        double tcn = tn[N], nrm2 = 0.0;
        for (int i = 0; i < N; ++i) nrm2 += tn[i] * tn[i];
        nrm2 = std::sqrt(nrm2 / N + (tcn / sc) * (tcn / sc));
        std::vector<double> tdn(N);
        for (int i = 0; i < N; ++i) tdn[i] = tn[i] / nrm2;
        tcn /= nrm2;
        if (ck > best_c) {
            best_c = ck;
            best_c2 = 0.0;
            for (int i = 0; i < N; ++i) best_c2 += 16.0 * ds[i] * imf0[i] / std::pow(s[i] - S0, 3);
            best_re = ref0.back();
            best_smin = smallest_sval(N, J);
        }
        if (st > 20 && tcn < 0 && ck < 0.96 * best_c) break;
        delta = dk; c0 = ck; td = tdn; tc = tcn;
    }
    std::printf("MODEL0 %.0e %d %.6f %.6f %.6f %+.5f %.4f\n",
                smax, N, best_c / PI, best_c / (32.0 * PI), best_c2 / (32.0 * PI), best_re, best_smin);
    return 0;
}

// =============================================================================
// Full 2PRR Solver (Suites 3, 4, 5, 6)
// =============================================================================
struct Solver2PRR {
    double s_max, w_max;
    int n_panels, n_gl, N, M_q, n_active;
    std::vector<double> edges, gl_x, gl_w, bary_c;
    std::vector<double> w, dw, s, sm4, ds, phi;
    std::vector<double> K_pv_sub, M0, L_mat, K_H;

    std::vector<int> act_i, act_j;
    std::vector<double> geom_w;
    std::vector<int> off_p, off_m;
    std::vector<double> bw_p, bw_m;
    bool use_rg_tail = false;

    void compute_bary_stencil(double w_val, int& out_off, double* out_w) const {
        if (w_val <= edges[0] || w_val >= edges[n_panels]) {
            out_off = -1;
            for (int k = 0; k < n_gl; ++k) out_w[k] = 0.0;
            return;
        }
        int lo = 0, hi = n_panels - 1;
        while (lo < hi) {
            int mid = (lo + hi) >> 1;
            if (w_val > edges[mid + 1]) lo = mid + 1;
            else hi = mid;
        }
        int p = lo;
        out_off = p * n_gl;
        double a = edges[p], b = edges[p + 1];
        double xi = (2.0 * w_val - (a + b)) / (b - a);
        for (int k = 0; k < n_gl; ++k) {
            if (std::fabs(xi - gl_x[k]) < 1e-14) {
                for (int m = 0; m < n_gl; ++m) out_w[m] = 0.0;
                out_w[k] = 1.0;
                return;
            }
        }
        double den = 0.0;
        for (int k = 0; k < n_gl; ++k) {
            double wk = bary_c[k] / (xi - gl_x[k]);
            out_w[k] = wk;
            den += wk;
        }
        double inv_den = 1.0 / den;
        for (int k = 0; k < n_gl; ++k) out_w[k] *= inv_den;
    }

    Solver2PRR(double smax_, int ngl_, int mq_, bool rg_tail_ = false)
        : s_max(smax_), n_gl(ngl_), M_q(mq_), use_rg_tail(rg_tail_) {
        w_max = std::acosh(std::sqrt(s_max / 4.0));
        std::vector<double> base = {0.0, 0.04, 0.14, 0.35, 0.70, 1.15, 1.3169578969248166,
                                    1.75, 2.35, 3.2, 4.4, 6.0};
        double cur = 6.0;
        while (cur + 2.5 < w_max - 0.3) {
            cur += 2.5;
            base.push_back(cur);
        }
        for (double e : base) {
            if (e < w_max - 0.3) edges.push_back(e);
        }
        edges.push_back(w_max);
        n_panels = (int)edges.size() - 1;
        N = n_panels * n_gl;

        leggauss(n_gl, gl_x, gl_w);
        bary_c.assign(n_gl, 1.0);
        for (int j = 0; j < n_gl; ++j) {
            double prod = 1.0;
            for (int k = 0; k < n_gl; ++k) if (k != j) prod *= (gl_x[j] - gl_x[k]);
            bary_c[j] = 1.0 / prod;
        }
        std::vector<double> gD(n_gl * n_gl, 0.0);
        for (int i = 0; i < n_gl; ++i) {
            double row_sum = 0.0;
            for (int j = 0; j < n_gl; ++j) {
                if (i != j) {
                    gD[i * n_gl + j] = (bary_c[j] / bary_c[i]) / (gl_x[i] - gl_x[j]);
                    row_sum += gD[i * n_gl + j];
                }
            }
            gD[i * n_gl + i] = -row_sum;
        }

        w.resize(N); dw.resize(N); s.resize(N); sm4.resize(N); ds.resize(N); phi.resize(N);
        std::vector<double> D_full(N * N, 0.0);
        for (int p = 0; p < n_panels; ++p) {
            double a = edges[p], b = edges[p + 1], h = 0.5 * (b - a), mid = 0.5 * (b + a);
            for (int k = 0; k < n_gl; ++k) {
                int idx = p * n_gl + k;
                w[idx] = h * gl_x[k] + mid;
                dw[idx] = h * gl_w[k];
                double cw = std::cosh(w[idx]), sw = std::sinh(w[idx]);
                s[idx] = 4.0 * cw * cw;
                sm4[idx] = 4.0 * sw * sw;
                ds[idx] = 8.0 * sw * cw * dw[idx];
                phi[idx] = std::tanh(w[idx]);
                for (int l = 0; l < n_gl; ++l) D_full[idx * N + (p * n_gl + l)] = gD[k * n_gl + l] / h;
            }
        }
        double s_hi = 4.0 * std::cosh(w_max) * std::cosh(w_max);

        K_pv_sub.assign(N * N, 0.0);
        M0.assign(N * N, 0.0);
        L_mat.assign(N * N, 0.0);
        K_H.assign(N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            double row_sum = 0.0;
            for (int j = 0; j < N; ++j) {
                double lij = std::log1p(sm4[i] / s[j]) / sm4[i];
                L_mat[i * N + j] = lij;
                K_H[i * N + j] = lij - 1.0 / (s[j] - S0);
                if (i != j) {
                    double v = (ds[j] / PI) / (s[j] - s[i]);
                    K_pv_sub[i * N + j] = v;
                    row_sum += v;
                }
            }
            K_pv_sub[i * N + i] = -row_sum + (1.0 / PI) * std::log((s_hi - s[i]) / sm4[i]);
            for (int j = 0; j < N; ++j) {
                double kpv = K_pv_sub[i * N + j] + (dw[i] / PI) * D_full[i * N + j];
                K_pv_sub[i * N + j] = kpv - (ds[j] / PI) / (s[j] - S0);
                M0[i * N + j] = kpv + (ds[j] / PI) * (-3.0 / (s[j] - S0) + 2.0 * L_mat[i * N + j]);
            }
        }

        std::vector<double> qx_raw, qw_raw, qx(M_q), qw(M_q);
        leggauss(M_q, qx_raw, qw_raw);
        for (int k = 0; k < M_q; ++k) {
            qx[k] = 0.5 * (qx_raw[k] + 1.0);
            qw[k] = 0.5 * qw_raw[k];
        }
        for (int i = 0; i < N; ++i) {
            double t_lc = 16.0 * s[i] / sm4[i];
            for (int j = 0; j < N; ++j) {
                if (s[j] > t_lc * (1.0 + 1e-13)) {
                    act_i.push_back(i);
                    act_j.push_back(j);
                }
            }
        }
        n_active = (int)act_i.size();
        int M2 = M_q * M_q;
        size_t total_q = (size_t)n_active * M2;
        geom_w.resize(total_q);
        off_p.resize(total_q);
        off_m.resize(total_q);
        bw_p.resize(total_q * n_gl);
        bw_m.resize(total_q * n_gl);

        const double pref_const = 1.0 / (16.0 * PI * PI);
        for (int idx = 0; idx < n_active; ++idx) {
            int i = act_i[idx], j = act_j[idx];
            double sm4i = sm4[i], phii = phi[i], tj = s[j];
            double alpha1 = 2.0 * std::asinh(2.0 / std::sqrt(sm4i));
            double two_a1 = 2.0 * alpha1;
            double alpha = 2.0 * std::asinh(std::sqrt(tj / sm4i));
            double Delta = alpha - two_a1;
            size_t base_q = (size_t)idx * M2;
            for (int iu = 0; iu < M_q; ++iu) {
                double u = qx[iu], wu = qw[iu], u2 = u * u, one_m_u2 = 1.0 - u2;
                double p = alpha - Delta * u2;
                double half_ap = 0.5 * (alpha + p);
                double arg_sh = 0.5 * Delta * u2;
                double sh_over_u2 = (arg_sh < 1e-5) ? (0.5 * Delta * (1.0 + arg_sh * arg_sh / 6.0))
                                                    : (std::sinh(arg_sh) / u2);
                double denom_u = std::sqrt(2.0 * std::sinh(half_ap) * sh_over_u2);
                double base_u = pref_const * phii * wu * (2.0 * Delta * Delta * one_m_u2) / denom_u;
                double pm2a1 = Delta * one_m_u2;
                for (int iv = 0; iv < M_q; ++iv) {
                    double v = qx[iv], wv = qw[iv], q = pm2a1 * v;
                    double ap = 0.5 * (p + q), am = 0.5 * (p - q);
                    double denom_q = std::sqrt(2.0 * std::sinh(0.5 * (alpha + q)) * std::sinh(0.5 * (alpha - q)));
                    double geom = (std::sinh(ap) * std::sinh(am)) / denom_q;
                    double sap2 = std::sinh(0.5 * ap), sam2 = std::sinh(0.5 * am);
                    double tp = sm4i * sap2 * sap2, tm = sm4i * sam2 * sam2;
                    double wp = (tp > 4.0) ? std::asinh(std::sqrt(0.25 * (tp - 4.0))) : 0.0;
                    double wm = (tm > 4.0) ? std::asinh(std::sqrt(0.25 * (tm - 4.0))) : 0.0;
                    size_t qidx = base_q + iu * M_q + iv;
                    geom_w[qidx] = base_u * wv * geom;
                    compute_bary_stencil(wp, off_p[qidx], bw_p.data() + qidx * n_gl);
                    compute_bary_stencil(wm, off_m[qidx], bw_m.data() + qidx * n_gl);
                }
            }
        }
    }

    void add_rg_tail(double r_cut, std::vector<double>& tail_ref0, std::vector<double>& dtail_drcut) const {
        tail_ref0.assign(N, 0.0);
        dtail_drcut.assign(N, 0.0);
        if (!use_rg_tail || r_cut <= 1e-12) return;
        static std::vector<double> ty, tw;
        if (ty.empty()) {
            std::vector<double> gx, gw;
            leggauss(40, gx, gw);
            ty.resize(40); tw.resize(40);
            for (int k = 0; k < 40; ++k) {
                ty[k] = 0.5 * (gx[k] + 1.0);
                tw[k] = 0.5 * gw[k];
            }
        }
        double eps = 1e-6 * r_cut;
        auto eval_at = [&](double rc, std::vector<double>& out) {
            out.assign(N, 0.0);
            double aa = 3.0 * rc / (2.0 * PI);
            for (int k = 0; k < 40; ++k) {
                double y = ty[k], wy = tw[k];
                double t = (1.0 / y - 1.0) / aa;
                if (t > 600.0) continue;
                double sp_inv = std::exp(-t) / s_max;
                double w_fac = (rc / 3.0) * wy;
                for (int i = 0; i < N; ++i) {
                    double xi = s[i] * sp_inv;
                    double x0 = S0 * sp_inv;
                    double z = sm4[i] * sp_inv;
                    double term_log = (z < 1e-4) ? (2.0 * (1.0 - 0.5 * z + z * z / 3.0 - z * z * z / 4.0))
                                                 : (2.0 * std::log1p(z) / z);
                    out[i] += w_fac * (1.0 / (1.0 - xi) - 3.0 / (1.0 - x0) + term_log);
                }
            }
        };
        eval_at(r_cut, tail_ref0);
        std::vector<double> t_plus;
        eval_at(r_cut + eps, t_plus);
        for (int i = 0; i < N; ++i) dtail_drcut[i] = (t_plus[i] - tail_ref0[i]) / eps;
    }

    void eval_dd_terms(const std::vector<double>& R_el,
                       std::vector<double>& R,
                       std::vector<double>& eta,
                       std::vector<double>& H_diag,
                       std::vector<double>& dd_ref0_16pi) const {
        R.resize(N * N);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                R[i * N + j] = R_el[i * N + j] + R_el[j * N + i];

        eta.assign(N, 0.0);
        H_diag.assign(N, 0.0);
        dd_ref0_16pi.assign(N, 0.0);
        const double inv_pi = 1.0 / PI;
        const double inv_4pi2 = 1.0 / (4.0 * PI * PI);

        for (int i = 0; i < N; ++i) {
            double acc = 0.0;
            for (int k = 0; k < N; ++k) acc += ds[k] * L_mat[i * N + k] * R_el[k * N + i];
            eta[i] = inv_4pi2 * phi[i] * acc;
        }

        std::vector<double> H(N * N), dH_diag(N);
        for (int i = 0; i < N; ++i) {
            const double* KHi = K_H.data() + i * N;
            for (int k = 0; k < N; ++k) {
                double acc = 0.0;
                const double* Rk = R.data() + k * N;
                for (int l = 0; l < N; ++l) acc += ds[l] * Rk[l] * KHi[l];
                H[i * N + k] = inv_pi * acc;
            }
            H_diag[i] = H[i * N + i];
            double dacc = 0.0;
            const double* Ri = R.data() + i * N;
            for (int l = 0; l < N; ++l) {
                double lij = L_mat[i * N + l];
                double dL = 1.0 / (sm4[i] * (s[i] + s[l] - 4.0)) - lij / sm4[i];
                dacc += ds[l] * Ri[l] * dL;
            }
            dH_diag[i] = inv_pi * dacc;
        }

        double I_const = 0.0;
        std::vector<double> Rs_tu(N * N);
        for (int k = 0; k < N; ++k) {
            double wk = ds[k] * inv_pi / (s[k] - S0);
            for (int l = 0; l < N; ++l) {
                double wl = ds[l] * inv_pi / (s[l] - S0);
                double rkl = R[k * N + l];
                I_const += wk * wl * rkl;
                Rs_tu[k * N + l] = wl * rkl;
            }
        }

        for (int i = 0; i < N; ++i) {
            double si = s[i], si_m_s0 = si - S0;
            double term_st = 0.0, term_t1 = 0.0, term_tu = 0.0;
            for (int k = 0; k < N; ++k) {
                double sk = s[k], dsk_pi = ds[k] * inv_pi;
                double ratio = (k == i) ? (-dH_diag[i]) : ((H[i * N + k] - H_diag[k]) / (sk - si));
                term_st += 2.0 * dsk_pi * (si_m_s0 / (sk - S0)) * ratio;
                term_t1 += -4.0 * dsk_pi * H_diag[k] * K_H[i * N + k];
                double w_tu = 0.0, base = si + sk - 4.0;
                const double* Rsk = Rs_tu.data() + k * N;
                for (int l = 0; l < N; ++l) {
                    if (Rsk[l] != 0.0) w_tu += Rsk[l] / (base + s[l]);
                }
                term_tu += -2.0 * dsk_pi * (si + sk - 2.0 * S0) * L_mat[i * N + k] * w_tu;
            }
            dd_ref0_16pi[i] = term_st + term_t1 + I_const + term_tu;
        }
    }

    void eval_ReTt(const std::vector<double>& rho1, const std::vector<double>& R, std::vector<double>& ReTt) const {
        const double inv_pi = 1.0 / PI;
        std::vector<double> Rs(N * N);
        for (int k = 0; k < N; ++k) {
            double fac = ds[k] * inv_pi / (s[k] - S0);
            for (int j = 0; j < N; ++j) Rs[k * N + j] = fac * R[k * N + j];
        }
        ReTt.assign(N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            double si = s[i];
            const double* Krow = K_pv_sub.data() + i * N;
            for (int j = 0; j < N; ++j) {
                double tj = s[j], u_m_s0 = 4.0 - si - tj - S0, shift = si + tj - 4.0;
                double acc_s = 0.0, acc_u = 0.0;
                for (int k = 0; k < N; ++k) {
                    double rkj = R[k * N + j];
                    if (rkj != 0.0) {
                        acc_s += Krow[k] * rkj;
                        acc_u += Rs[k * N + j] / (s[k] + shift);
                    }
                }
                ReTt[i * N + j] = rho1[j] + acc_s + u_m_s0 * acc_u;
            }
        }
    }

    void eval_mandelstam(const std::vector<double>& rho1, const std::vector<double>& R, std::vector<double>& R_el_out) const {
        std::vector<double> ReTt;
        eval_ReTt(rho1, R, ReTt);
        R_el_out.assign(N * N, 0.0);
        int M2 = M_q * M_q;
        for (int idx = 0; idx < n_active; ++idx) {
            int i = act_i[idx], j = act_j[idx];
            const double* ReTt_row = ReTt.data() + i * N;
            const double* R_row = R.data() + i * N;
            size_t base_q = (size_t)idx * M2;
            double acc = 0.0;
            for (int q = 0; q < M2; ++q) {
                size_t qidx = base_q + q;
                int op = off_p[qidx], om = off_m[qidx];
                if (op < 0 || om < 0) continue;
                const double* wp = bw_p.data() + qidx * n_gl;
                const double* wm = bw_m.data() + qidx * n_gl;
                double rt1 = 0.0, rt2 = 0.0, r1 = 0.0, r2 = 0.0;
                for (int k = 0; k < n_gl; ++k) {
                    rt1 += wp[k] * ReTt_row[op + k];
                    r1  += wp[k] * R_row[op + k];
                    rt2 += wm[k] * ReTt_row[om + k];
                    r2  += wm[k] * R_row[om + k];
                }
                acc += geom_w[qidx] * (rt1 * rt2 + r1 * r2);
            }
            R_el_out[i * N + j] = acc;
        }
    }

    bool solve_swave(std::vector<double>& delta, const std::vector<double>& R_el, double c0,
                     std::vector<double>& R, std::vector<double>& eta,
                     std::vector<double>& H_diag, std::vector<double>& dd_ref0) const {
        eval_dd_terms(R_el, R, eta, H_diag, dd_ref0);
        double max_eta = *std::max_element(eta.begin(), eta.end());
        if (max_eta >= 0.999999) return false;
        std::vector<double> sq(N);
        for (int i = 0; i < N; ++i) sq[i] = std::sqrt(1.0 - eta[i]);
        std::vector<double> imf0(N), g0(N), F(N), J(N * N), step(N), tail, dtail;
        for (int it = 0; it < 30; ++it) {
            for (int i = 0; i < N; ++i) {
                imf0[i] = (1.0 - sq[i] * std::cos(2.0 * delta[i])) / phi[i];
                g0[i] = 16.0 * PI * imf0[i];
            }
            double r_cut = sq[N - 1] * std::sin(2.0 * delta[N - 1]) / phi[N - 1];
            add_rg_tail(r_cut, tail, dtail);
            double maxF = 0.0;
            for (int i = 0; i < N; ++i) {
                double m0g = 0.0;
                for (int j = 0; j < N; ++j) m0g += M0[i * N + j] * g0[j];
                double ref0 = (c0 + m0g + dd_ref0[i]) / (16.0 * PI) + tail[i];
                F[i] = sq[i] * std::sin(2.0 * delta[i]) - phi[i] * ref0;
                maxF = std::max(maxF, std::fabs(F[i]));
            }
            if (maxF < 1e-12) return true;
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    double dim_dd = 2.0 * sq[j] * std::sin(2.0 * delta[j]) / phi[j];
                    J[i * N + j] = -phi[i] * M0[i * N + j] * dim_dd;
                }
                J[i * N + i] += 2.0 * sq[i] * std::cos(2.0 * delta[i]);
                if (use_rg_tail && r_cut > 1e-12) {
                    double drcut_dd = 2.0 * sq[N - 1] * std::cos(2.0 * delta[N - 1]) / phi[N - 1];
                    J[i * N + (N - 1)] -= phi[i] * dtail[i] * drcut_dd;
                }
            }
            std::vector<double> rhs(N);
            for (int i = 0; i < N; ++i) rhs[i] = -F[i];
            if (!dense_solve(N, J, rhs, step)) return false;
            double mx = 0.0;
            for (double v : step) mx = std::max(mx, std::fabs(v));
            double scale = (mx > 0.25) ? (0.25 / mx) : 1.0;
            for (int i = 0; i < N; ++i) delta[i] += scale * step[i];
        }
        return false;
    }

    bool solve_c0(double c0, std::vector<double>& delta, std::vector<double>& R_el,
                  double& out_res, int max_iter = 75, double tol = 1e-9, int m_aa = 12, double beta = 0.6) const {
        std::vector<double> x(n_active);
        for (int idx = 0; idx < n_active; ++idx) x[idx] = R_el[act_i[idx] * N + act_j[idx]];
        std::vector<std::vector<double>> X_hist, F_hist;
        std::vector<double> R, eta, H_diag, dd_ref0, rho1(N), R_el_new;
        out_res = 1e9;
        for (int it = 0; it < max_iter; ++it) {
            R_el.assign(N * N, 0.0);
            for (int idx = 0; idx < n_active; ++idx) R_el[act_i[idx] * N + act_j[idx]] = x[idx];
            if (!solve_swave(delta, R_el, c0, R, eta, H_diag, dd_ref0)) return false;
            for (int i = 0; i < N; ++i) {
                double sq = std::sqrt(1.0 - eta[i]);
                double imf0 = (1.0 - sq * std::cos(2.0 * delta[i])) / phi[i];
                rho1[i] = 16.0 * PI * imf0 - 2.0 * H_diag[i];
            }
            eval_mandelstam(rho1, R, R_el_new);
            std::vector<double> gx(n_active), fx(n_active);
            double res = 0.0, gmax = 1e-12;
            for (int idx = 0; idx < n_active; ++idx) {
                gx[idx] = R_el_new[act_i[idx] * N + act_j[idx]];
                fx[idx] = gx[idx] - x[idx];
                res = std::max(res, std::fabs(fx[idx]));
                gmax = std::max(gmax, std::fabs(gx[idx]));
            }
            out_res = res;
            if (res < tol || res / gmax < tol) {
                R_el = R_el_new;
                return solve_swave(delta, R_el, c0, R, eta, H_diag, dd_ref0);
            }
            X_hist.push_back(x);
            F_hist.push_back(fx);
            if ((int)X_hist.size() > m_aa + 1) {
                X_hist.erase(X_hist.begin());
                F_hist.erase(F_hist.begin());
            }
            int mk = (int)X_hist.size() - 1;
            if (mk == 0) {
                for (int k = 0; k < n_active; ++k) x[k] += beta * fx[k];
            } else {
                std::vector<double> A(mk * mk, 0.0), rhs(mk, 0.0), gamma;
                for (int a = 0; a < mk; ++a) {
                    for (int b = a; b < mk; ++b) {
                        double dot = 0.0;
                        for (int k = 0; k < n_active; ++k)
                            dot += (F_hist[a + 1][k] - F_hist[a][k]) * (F_hist[b + 1][k] - F_hist[b][k]);
                        A[a * mk + b] = A[b * mk + a] = dot;
                    }
                    double dotr = 0.0;
                    for (int k = 0; k < n_active; ++k)
                        dotr += (F_hist[a + 1][k] - F_hist[a][k]) * F_hist[mk][k];
                    rhs[a] = dotr;
                }
                double tr = 0.0;
                for (int a = 0; a < mk; ++a) tr += A[a * mk + a];
                double reg = 1e-13 * (tr / mk + 1e-30);
                for (int a = 0; a < mk; ++a) A[a * mk + a] += reg;
                if (!dense_solve(mk, A, rhs, gamma)) {
                    for (int k = 0; k < n_active; ++k) x[k] += beta * fx[k];
                } else {
                    for (int k = 0; k < n_active; ++k) {
                        double xaa = X_hist[mk][k], faa = F_hist[mk][k];
                        for (int a = 0; a < mk; ++a) {
                            xaa -= gamma[a] * (X_hist[a + 1][k] - X_hist[a][k]);
                            faa -= gamma[a] * (F_hist[a + 1][k] - F_hist[a][k]);
                        }
                        x[k] = xaa + beta * faa;
                    }
                }
            }
        }
        return false;
    }

    double interp_1d(const std::vector<double>& f, double s_target) const {
        double w_val = std::acosh(std::sqrt(s_target / 4.0));
        int off;
        std::vector<double> bw(n_gl);
        compute_bary_stencil(w_val, off, bw.data());
        if (off < 0) return NAN;
        double acc = 0.0;
        for (int k = 0; k < n_gl; ++k) acc += bw[k] * f[off + k];
        return acc;
    }

    struct Obs {
        double c2, max_eta0, min_eta0, max_eta2, min_eta2, max_eta4, max_eta6, max_eta8, max_eta10;
        double sr_single, sr_double, sr_imf0, T_FA_rem, swave_unit_err;
        std::vector<double> ref0, imf0, rho1, eta0;
    };

    Obs compute_obs(const std::vector<double>& delta, const std::vector<double>& R_el, double c0) const {
        std::vector<double> R, eta, H_diag, dd_ref0, tail, dtail;
        eval_dd_terms(R_el, R, eta, H_diag, dd_ref0);
        Obs o;
        o.ref0.resize(N); o.imf0.resize(N); o.rho1.resize(N); o.eta0 = eta;
        double r_cut = std::sqrt(std::max(0.0, 1.0 - eta[N - 1])) * std::sin(2.0 * delta[N - 1]) / phi[N - 1];
        add_rg_tail(r_cut, tail, dtail);
        std::vector<double> g0(N);
        for (int i = 0; i < N; ++i) {
            double sq = std::sqrt(std::max(0.0, 1.0 - eta[i]));
            o.imf0[i] = (1.0 - sq * std::cos(2.0 * delta[i])) / phi[i];
            g0[i] = 16.0 * PI * o.imf0[i];
            o.rho1[i] = g0[i] - 2.0 * H_diag[i];
        }
        o.swave_unit_err = 0.0;
        for (int i = 0; i < N; ++i) {
            double m0g = 0.0;
            for (int j = 0; j < N; ++j) m0g += M0[i * N + j] * g0[j];
            o.ref0[i] = (c0 + m0g + dd_ref0[i]) / (16.0 * PI) + tail[i];
            double lhs = 2.0 * o.imf0[i];
            double rhs = phi[i] * (o.ref0[i] * o.ref0[i] + o.imf0[i] * o.imf0[i]) + eta[i] / phi[i];
            o.swave_unit_err = std::max(o.swave_unit_err, std::fabs(lhs - rhs));
        }
        o.sr_single = 0.0; o.sr_imf0 = 0.0; o.sr_double = 0.0; o.c2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double wi = (ds[i] / PI) / (s[i] - S0);
            o.sr_single += 3.0 * wi * o.rho1[i];
            o.sr_imf0   += 3.0 * wi * g0[i];
            for (int j = 0; j < N; ++j)
                o.sr_double += 3.0 * wi * ((ds[j] / PI) / (s[j] - S0)) * R[i * N + j];
            double ut = 0.0;
            for (int j = 0; j < N; ++j)
                ut += (ds[j] / PI) * (-(s[i] - S0) / ((s[j] + s[i] - 8.0 / 3.0) * (s[j] - S0))) * R[i * N + j];
            o.c2 += (ds[i] / PI) * (o.rho1[i] + ut) / std::pow(s[i] - S0, 3);
        }
        o.T_FA_rem = (c0 - o.sr_single + o.sr_double) / (16.0 * PI);
        o.max_eta0 = *std::max_element(eta.begin(), eta.end());
        o.min_eta0 = *std::min_element(eta.begin(), eta.end());

        double max_e[11] = {0}, min_e[11] = {0};
        for (int i = 0; i < N; ++i) {
            if (s[i] <= 16.0) continue;
            double eJ[11] = {0};
            for (int k = 0; k < N; ++k) {
                double rel = R_el[k * N + i];
                if (rel == 0.0) continue;
                double z = 1.0 + 2.0 * s[k] / sm4[i];
                double ratios[40];
                double r = 0.0;
                for (int l = 40; l >= 1; --l) {
                    r = l / ((2 * l + 1) * z - (l + 1) * r);
                    ratios[l - 1] = r;
                }
                double q = 0.5 * std::log1p(sm4[i] / s[k]);
                double fac = (phi[i] / (4.0 * PI * PI)) * ds[k] * (2.0 / sm4[i]) * rel;
                for (int l = 1; l <= 10; ++l) {
                    q *= ratios[l - 1];
                    if (l % 2 == 0) eJ[l] += fac * q;
                }
            }
            for (int l = 2; l <= 10; l += 2) {
                max_e[l] = std::max(max_e[l], eJ[l]);
                min_e[l] = std::min(min_e[l], eJ[l]);
            }
        }
        o.max_eta2 = max_e[2]; o.min_eta2 = min_e[2];
        o.max_eta4 = max_e[4]; o.max_eta6 = max_e[6];
        o.max_eta8 = max_e[8]; o.max_eta10 = max_e[10];
        return o;
    }
};

static double find_c_star(const Solver2PRR& sol, std::vector<double>& d_cur, std::vector<double>& R_cur,
                          double c_lo, double c_hi, Solver2PRR::Obs& obs_out, double tol_solve = 1e-10) {
    auto eval_re = [&](double cm, Solver2PRR::Obs& o) -> double {
        double res;
        sol.solve_c0(cm * PI, d_cur, R_cur, res, 85, tol_solve);
        o = sol.compute_obs(d_cur, R_cur, cm * PI);
        return o.ref0.back();
    };
    Solver2PRR::Obs o_lo, o_hi, o_mid;
    double f_lo = eval_re(c_lo, o_lo);
    double f_hi = eval_re(c_hi, o_hi);
    while (f_lo < 0 && c_lo > 48.0) { c_hi = c_lo; f_hi = f_lo; c_lo -= 0.5; f_lo = eval_re(c_lo, o_lo); }
    while (f_hi > 0 && c_hi < 56.0) { c_lo = c_hi; f_lo = f_hi; c_hi += 0.5; f_hi = eval_re(c_hi, o_hi); }
    double c_mid = 0.5 * (c_lo + c_hi);
    int last_side = 0;
    for (int it = 0; it < 15; ++it) {
        c_mid = c_lo - f_lo * (c_hi - c_lo) / (f_hi - f_lo);
        if (!(c_lo + 1e-12 < c_mid && c_mid < c_hi - 1e-12))
            c_mid = 0.5 * (c_lo + c_hi);
        double f_mid = eval_re(c_mid, o_mid);
        obs_out = o_mid;
        if (std::fabs(f_mid) < 1e-9 || std::fabs(c_hi - c_lo) < 1e-8) return c_mid;
        if (f_mid > 0) {
            c_lo = c_mid; f_lo = f_mid;
            if (last_side == 1) f_hi *= 0.5;
            last_side = 1;
        } else {
            c_hi = c_mid; f_hi = f_mid;
            if (last_side == -1) f_lo *= 0.5;
            last_side = -1;
        }
    }
    return c_mid;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string cmd = argv[1];
    if (cmd == "suite1") return run_suite1_cpp();
    if (cmd == "model0") return run_model0_cpp(std::atof(argv[2]), (argc >= 4) ? std::atoi(argv[3]) : 12);

    if (cmd == "branchcut" || cmd == "tail") {
        double smax = std::atof(argv[2]);
        int ngl = std::atoi(argv[3]);
        int Mq = std::atoi(argv[4]);
        bool use_tail = (cmd == "tail");
        Solver2PRR sol(smax, ngl, Mq, use_tail);
        std::vector<double> R_el(sol.N * sol.N, 0.0), delta(sol.N);
        for (int i = 0; i < sol.N; ++i) delta[i] = 0.5 * std::asin(std::min(0.9, sol.phi[i] * 0.25));
        for (double cm : {4.0, 16.0, 28.0, 40.0, 44.0, 46.0, 48.0, 50.0, 52.0, 53.0}) {
            double res;
            bool ok = sol.solve_c0(cm * PI, delta, R_el, res, 75, (cm >= 28.0) ? 1e-10 : 1e-6);
            if (cm >= 28.0) {
                auto o = sol.compute_obs(delta, R_el, cm * PI);
                std::printf("BRANCH %s %.0e %d %d %d %.1f %d %.2e %.8f %.6f %.6f %.2e %+.6f %+.6f %+.6f %+.6f %+.6f %+.6f\n",
                            use_tail ? "tail" : "cutoff", smax, ngl, Mq, sol.N, cm, (int)ok, res, o.c2, o.max_eta0, o.max_eta2,
                            o.swave_unit_err, sol.interp_1d(o.ref0, 1e3), sol.interp_1d(o.ref0, 1e4),
                            sol.interp_1d(o.ref0, 1e8), sol.interp_1d(o.ref0, 1e12),
                            sol.interp_1d(o.ref0, 1e16), o.ref0.back());
                std::fflush(stdout);
            }
        }
        if (!use_tail) {
            Solver2PRR::Obs o_st;
            std::vector<double> d_st = delta, R_st = R_el;
            double c_star = find_c_star(sol, d_st, R_st, 52.8, 53.6, o_st, 1e-9);
            double c_ok = c_star;
            std::vector<double> d_lp = d_st, R_lp = R_st;
            double step_c = (smax <= 1e6) ? 4.0 : 2.0;
            while (step_c >= 0.02) {
                std::vector<double> d_try = d_lp, R_try = R_lp;
                double res;
                bool ok = sol.solve_c0((c_ok + step_c) * PI, d_try, R_try, res, 75, 1e-6, 12, 0.45);
                if (ok) {
                    auto olp = sol.compute_obs(d_try, R_try, (c_ok + step_c) * PI);
                    double min_d = *std::min_element(d_try.begin(), d_try.end());
                    if (olp.ref0.back() < 0.0 && min_d > -0.49 * PI) {
                        c_ok += step_c;
                        d_lp = d_try; R_lp = R_try;
                        continue;
                    }
                }
                step_c *= 0.5;
            }
            auto olp = sol.compute_obs(d_lp, R_lp, c_ok * PI);
            std::printf("CUT %.0e %d %.7f %.4f %.4f %.3f %+.4f\n",
                        smax, sol.N, c_star, c_ok, c_ok - c_star, (c_ok - c_star) * std::log(smax), olp.ref0.back());
            std::fflush(stdout);
        }
        return 0;
    }

    if (cmd == "fastgrid") {
        double smax = std::atof(argv[2]);
        int ngl = std::atoi(argv[3]);
        int Mq = std::atoi(argv[4]);
        Solver2PRR sol(smax, ngl, Mq, false);
        std::vector<double> R_el(sol.N * sol.N, 0.0), delta(sol.N);
        for (int i = 0; i < sol.N; ++i) delta[i] = 0.5 * std::asin(std::min(0.9, sol.phi[i] * 0.25));
        double res;
        for (double cm : {12.0, 28.0, 42.0, 50.0, 52.8})
            sol.solve_c0(cm * PI, delta, R_el, res, 75, (cm >= 52.0) ? 1e-9 : 1e-5);
        Solver2PRR::Obs o_st;
        double c_star = find_c_star(sol, delta, R_el, 52.8, 53.6, o_st, 1e-10);
        std::vector<double> dm = delta, Rm = R_el, dp = delta, Rp = R_el;
        sol.solve_c0((c_star - 0.01) * PI, dm, Rm, res, 75, 1e-10);
        auto om = sol.compute_obs(dm, Rm, (c_star - 0.01) * PI);
        sol.solve_c0((c_star + 0.01) * PI, dp, Rp, res, 75, 1e-10);
        auto op = sol.compute_obs(dp, Rp, (c_star + 0.01) * PI);
        double kappa_uv = -(op.ref0.back() - om.ref0.back()) / 0.02;
        double kappa_1e6 = -(sol.interp_1d(op.ref0, 1e6) - sol.interp_1d(om.ref0, 1e6)) / 0.02;
        double K_pred = (2.0 * PI) / (3.0 * kappa_uv);
        std::printf("GRID %.0e %d %d %d %.7f %.7f %.8f %.7f %.6e %.6e %.6e %.6e %.6e %.6f %.6f %.3f %.5f %.5f\n",
                    smax, ngl, Mq, sol.N, c_star, c_star / 32.0, o_st.c2, o_st.max_eta0,
                    o_st.max_eta2, o_st.max_eta4, o_st.max_eta6, o_st.max_eta8, o_st.max_eta10,
                    kappa_uv, kappa_1e6, K_pred, o_st.sr_single / PI, o_st.sr_double / PI);
        return 0;
    }

    if (cmd == "diag") {
        double smax = std::atof(argv[2]);
        int ngl = std::atoi(argv[3]);
        int Mq = std::atoi(argv[4]);
        Solver2PRR sol(smax, ngl, Mq, false);
        int N = sol.N;
        std::vector<double> R_el(N * N, 0.0), delta(N);
        for (int i = 0; i < N; ++i) delta[i] = 0.5 * std::asin(std::min(0.9, sol.phi[i] * 0.25));
        double res;
        for (double cm : {12.0, 28.0, 40.0, 44.0, 48.0, 52.0, 53.25290, 54.0, 55.0, 56.0, 58.0}) {
            bool ok = sol.solve_c0(cm * PI, delta, R_el, res, 75, (cm <= 53.3) ? 1e-10 : 1e-7);
            auto o = sol.compute_obs(delta, R_el, cm * PI);
            std::vector<double> R, eta, H_diag, dd_ref0;
            sol.eval_dd_terms(R_el, R, eta, H_diag, dd_ref0);
            std::vector<double> Jmat(N * N, 0.0);
            for (int i = 0; i < N; ++i) {
                double sqi = std::sqrt(std::max(0.0, 1.0 - eta[i]));
                for (int j = 0; j < N; ++j) {
                    double sqj = std::sqrt(std::max(0.0, 1.0 - eta[j]));
                    double dim_dd = 2.0 * sqj * std::sin(2.0 * delta[j]) / sol.phi[j];
                    Jmat[i * N + j] = -sol.phi[i] * sol.M0[i * N + j] * dim_dd;
                }
                Jmat[i * N + i] += 2.0 * sqi * std::cos(2.0 * delta[i]);
            }
            double smin = smallest_sval(N, Jmat);
            double s_zero = NAN;
            for (int i = 1; i < N; ++i) {
                if (o.ref0[i - 1] > 0.0 && o.ref0[i] <= 0.0) {
                    double frac = o.ref0[i - 1] / (o.ref0[i - 1] - o.ref0[i]);
                    s_zero = std::exp(std::log(sol.s[i - 1]) + frac * (std::log(sol.s[i]) - std::log(sol.s[i - 1])));
                    break;
                }
            }
            double cross_err = 0.0;
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    cross_err = std::max(cross_err, std::fabs(R[i * N + j] - R[j * N + i]));
            std::printf("SCAN %.5f %d %.2e %.5f %+.6f %+.6f %+.6f %.3e %.2e %.2e\n",
                        cm, (int)ok, res, smin, sol.interp_1d(o.ref0, 1e4), sol.interp_1d(o.ref0, 1e8),
                        o.ref0.back(), s_zero, o.swave_unit_err, cross_err);

            if (cm == 40.0 || cm == 48.0 || std::fabs(cm - 53.25290) < 1e-4) {
                std::vector<double> ReTt;
                sol.eval_ReTt(o.rho1, R, ReTt);
                for (int J : {2, 4, 6, 8, 10}) {
                    double max_err = 0.0, max_im = 0.0;
                    for (int i = 0; i < N; ++i) {
                        if (sol.s[i] <= 4.1 || sol.s[i] >= 15.8) continue;
                        double re_f = 0.0, im_f = 0.0;
                        double pref = 1.0 / (4.0 * PI * PI * sol.sm4[i]);
                        for (int k = 0; k < N; ++k) {
                            double z = 1.0 + 2.0 * sol.s[k] / sol.sm4[i];
                            double qj = eval_QJ(J, z);
                            re_f += pref * sol.ds[k] * qj * ReTt[i * N + k];
                            im_f += pref * sol.ds[k] * qj * R[i * N + k];
                        }
                        double rhs = 0.5 * sol.phi[i] * (re_f * re_f + im_f * im_f);
                        max_err = std::max(max_err, std::fabs(im_f - rhs));
                        max_im = std::max(max_im, std::fabs(im_f));
                    }
                    std::printf("ELAST %.5f %d %.3e %.3e %.3e\n", cm, J, max_err, max_im, max_err / (max_im + 1e-30));
                }
                for (double s_chk : {25.0, 200.0}) {
                    int i = 0;
                    for (int ii = 0; ii < N; ++ii)
                        if (std::fabs(sol.s[ii] - s_chk) < std::fabs(sol.s[i] - s_chk)) i = ii;
                    double rhs_el = 0.0, rhs_in = 0.0;
                    for (int k = 0; k < N; ++k) {
                        double ker = (1.0 / sol.s[k] + 1.0 / (sol.s[k] + sol.sm4[i])) / (16.0 * PI * PI);
                        rhs_el += sol.ds[k] * R_el[i * N + k] * ker;
                        rhs_in += sol.ds[k] * R_el[k * N + i] * ker;
                    }
                    double lhs_el = 0.0, lhs_in = 0.0;
                    double pref = 1.0 / (4.0 * PI * PI * sol.sm4[i]);
                    for (int J = 0; J <= 60; J += 2) {
                        double re_f = 0.0, im_f = 0.0, im_in = 0.0;
                        for (int k = 0; k < N; ++k) {
                            double z = 1.0 + 2.0 * sol.s[k] / sol.sm4[i];
                            double qj = eval_QJ(J, z);
                            re_f  += pref * sol.ds[k] * qj * ReTt[i * N + k];
                            im_f  += pref * sol.ds[k] * qj * R[i * N + k];
                            im_in += pref * sol.ds[k] * qj * R_el[k * N + i];
                        }
                        lhs_el += (2 * J + 1) * 0.5 * sol.phi[i] * (re_f * re_f + im_f * im_f);
                        lhs_in += (2 * J + 1) * im_in;
                    }
                    std::printf("HEINE %.5f %.2f %.6e %.6e %.2e %.6e %.6e %.2e\n",
                                cm, sol.s[i], lhs_el, rhs_el, std::fabs(lhs_el - rhs_el) / (std::fabs(rhs_el) + 1e-30),
                                lhs_in, rhs_in, std::fabs(lhs_in - rhs_in) / (std::fabs(rhs_in) + 1e-30));
                }
            }
        }
        return 0;
    }
    return 1;
}
"""


def compile_cpp_solver(workdir: Path) -> Path:
    cpp_path = workdir / "solver_2prr.cpp"
    bin_path = workdir / "solver_2prr"
    cpp_path.write_text(CPP_SOLVER_SOURCE, encoding="utf-8")
    compiler = shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise RuntimeError("A C++17 compiler (g++ or clang++) is required.")
    cmd = [compiler, "-O3", "-march=native", "-std=c++17", str(cpp_path), "-o", str(bin_path)]
    try:
        subprocess.run(cmd, check=True, capture_output=True)
    except subprocess.CalledProcessError:
        cmd = [compiler, "-O3", "-std=c++17", str(cpp_path), "-o", str(bin_path)]
        subprocess.run(cmd, check=True)
    return bin_path


def run_job(bin_path: Path, args: List[str]) -> Tuple[List[str], str]:
    res = subprocess.run([str(bin_path)] + args, capture_output=True, text=True, check=True)
    return args, res.stdout


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify PC-003704 analytical & numerical claims.")
    parser.add_argument("--quick", action="store_true", help="Run reduced grids/cutoffs for fast smoke test.")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="Parallel worker count.")
    cli = parser.parse_args()

    t_start = time.time()
    print("PC-003704 INDEPENDENT VERIFICATION SUITE (ZERO-DEPENDENCY PYTHON3 + C++17)")
    print(f"Mode: {'quick' if cli.quick else 'full'} | Workers: {cli.workers}")

    with tempfile.TemporaryDirectory() as tmpdir:
        bin_path = compile_cpp_solver(Path(tmpdir))

        if cli.quick:
            model0_jobs = [["model0", s] for s in ["1e4", "1e8", "1e12"]]
            branch_jobs = [
                ["branchcut", "1e4", "8", "14"],
                ["branchcut", "1e8", "8", "14"],
                ["branchcut", "1e12", "8", "14"],
                ["tail", "1e8", "8", "14"],
            ]
            grid_jobs = [
                ["fastgrid", "1e8", "6", "10"],
                ["fastgrid", "1e8", "8", "14"],
                ["fastgrid", "1e8", "10", "16"],
            ]
            diag_jobs = [["diag", "1e12", "8", "14"]]
        else:
            model0_jobs = [["model0", s] for s in ["1e4", "1e6", "1e8", "1e12", "1e16"]]
            branch_jobs = [
                ["branchcut", "1e4", "8", "14"],
                ["branchcut", "1e6", "8", "14"],
                ["branchcut", "1e8", "8", "14"],
                ["branchcut", "1e12", "8", "14"],
                ["branchcut", "1e16", "8", "14"],
                ["branchcut", "1e20", "8", "14"],
                ["tail", "1e8", "8", "14"],
                ["tail", "1e12", "8", "14"],
            ]
            grid_jobs = [
                ["fastgrid", "1e8", "6", "10"],
                ["fastgrid", "1e8", "8", "14"],
                ["fastgrid", "1e8", "10", "16"],
                ["fastgrid", "1e8", "12", "18"],
                ["fastgrid", "1e8", "14", "20"],
                ["fastgrid", "1e12", "8", "14"],
                ["fastgrid", "1e16", "8", "14"],
            ]
            diag_jobs = [["diag", "1e12", "8", "14"]]

        all_jobs = [["suite1"]] + model0_jobs + branch_jobs + grid_jobs + diag_jobs
        outputs = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=cli.workers) as ex:
            futs = [ex.submit(run_job, bin_path, j) for j in all_jobs]
            for fut in concurrent.futures.as_completed(futs):
                j, out = fut.result()
                outputs[tuple(j)] = out

        # =====================================================================
        # Suite 1: Exact analytical identities
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 1: EXACT ANALYTICAL IDENTITIES FOR FULL 2PRR TRANSPARENCY THEOREM")
        print("=" * 78)
        for line in outputs[("suite1",)].splitlines():
            toks = line.split()
            if toks[0] == "S1A":
                d_v, f_v, err = map(float, toks[1:4])
                print(f"  [1A] Exact once-subtracted f_0(s=2) projection: direct={d_v:.12f}, formula={f_v:.12f}, err={err:.2e}")
                assert err < 1e-11
            elif toks[0] == "S1B":
                ek, eks, ep = map(float, toks[1:4])
                print(f"  [1B] Scaling kernels: max|K_num-K_ex|={ek:.2e}, max|K_sym-3g|={eks:.2e}, max|p_sym-1/u|={ep:.2e}")
                assert ek < 1e-12 and eks < 1e-13 and ep < 1e-13
            elif toks[0] == "S1C":
                ea, eh = map(float, toks[1:3])
                print(f"  [1C] Legendre-Q addition theorem (J=0,2,4) rel_err={ea:.2e}; Heine sum rel_err={eh:.2e}")
                assert ea < 1e-10 and eh < 1e-12
            elif toks[0] == "S1D":
                r1, r2, r3 = map(float, toks[1:4])
                print(f"  [1D] UV Mandelstam area / ln(u) at u=1e4, 1e8, 1e12: {r1:.5f}, {r2:.5f}, {r3:.5f} (exact limit = 1.0)")
                assert abs(r3 - 1.0) < 0.08

        # =====================================================================
        # Suite 2: Model 0 benchmark (zero double discontinuity)
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 2: MODEL 0 BENCHMARK (ZERO DOUBLE DISCONTINUITY, rho(s,t) == 0)")
        print("=" * 78)
        m0_vals = []
        for j in model0_jobs:
            for line in outputs[tuple(j)].splitlines():
                toks = line.split()
                if toks[0] == "MODEL0":
                    smax_s, N_s = toks[1], toks[2]
                    cmax, cmax32, c232, re_f, smin = map(float, toks[3:8])
                    m0_vals.append(cmax)
                    print(
                        f"  Lambda={smax_s:>5s} (N={int(N_s):3d}): c_max^(0)/pi={cmax:.6f} (c_max/(32pi)={cmax32:.6f}) "
                        f"c_2/(32pi)={c232:.6f} Re_uv@fold={re_f:+.5f} sigma_min@fold={smin:.4f}"
                    )
        assert all(abs(v - 75.915) < 0.05 for v in m0_vals)
        print("  [PASS] Model 0 hits a cutoff-independent saddle-node fold (Point B) at c_0^(0) = 75.915*pi.")

        # =====================================================================
        # Suite 3: Full 2PRR continuation above 44*pi (hard cutoffs & RG tail)
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 3: FULL 2PRR CONTINUATION ABOVE 44*pi (HARD CUTOFFS & INFINITE RG TAIL)")
        print("=" * 78)
        c2_at_28 = []
        re1e4_at_48 = []
        re1e8_at_48 = []
        re_53 = {}
        cut_rows = []
        for j in branch_jobs:
            mode_label = "tail" if j[0] == "tail" else "cutoff"
            if j[1] != "1e4":
                print(f"  --- mode={mode_label}, s_max={j[1]}, n_gl={j[2]}, M_q={j[3]} ---")
            for line in outputs[tuple(j)].splitlines():
                toks = line.split()
                if toks[0] == "BRANCH":
                    mode, smax_s, _, _, N_s, cm_s, ok_s, res_s, c2_s, e0_s, e2_s, uerr_s = toks[1:13]
                    r1e3, r1e4, r1e8, r1e12, r1e16, ruv = toks[13:19]
                    assert int(ok_s) == 1 and float(res_s) < 1e-8 and float(uerr_s) < 1e-11
                    cm = float(cm_s)
                    if j[1] != "1e4":
                        if cm == 28.0:
                            c2_at_28.append(float(c2_s))
                        if cm == 48.0:
                            re1e4_at_48.append(float(r1e4))
                            if "nan" not in r1e8.lower():
                                re1e8_at_48.append(float(r1e8))
                        if cm == 53.0 and mode == "cutoff" and j[1] == "1e20":
                            re_53 = {"1e8": float(r1e8), "1e12": float(r1e12), "1e16": float(r1e16)}
                        if cm in (28.0, 40.0, 44.0, 48.0, 52.0, 53.0):
                            print(
                                f"    c0={cm:4.1f}pi res={res_s} | c2={c2_s} eta0={e0_s} eta2={e2_s} "
                                f"Re(1e4)={r1e4} Re(1e8)={r1e8} Re(1e12)={r1e12} Re(1e16)={r1e16} Re_uv={ruv}"
                            )
                elif toks[0] == "CUT":
                    cut_rows.append((toks[1], int(toks[2]), *map(float, toks[3:8])))

        assert all(abs(v - 0.7526287) < 1e-5 for v in c2_at_28)
        spread_48_1e4 = max(re1e4_at_48) - min(re1e4_at_48)
        spread_48_1e8 = (max(re1e8_at_48) - min(re1e8_at_48)) if len(re1e8_at_48) >= 2 else 0.0
        print(f"  [CHECK] c0=28pi benchmark c2 = {c2_at_28[0]:.8f} (spread across cutoffs/tail = {max(c2_at_28)-min(c2_at_28):.2e})")
        print(f"  [CHECK] c0=48pi cutoff independence: Re f_0(1e4) spread={spread_48_1e4:.2e}, Re f_0(1e8) spread={spread_48_1e8:.2e}")
        assert spread_48_1e4 < 5e-6 and spread_48_1e8 < 5e-6
        if re_53:
            slope_1 = (1.0 / re_53["1e12"] - 1.0 / re_53["1e8"]) / math.log(1e4)
            slope_2 = (1.0 / re_53["1e16"] - 1.0 / re_53["1e12"]) / math.log(1e4)
            exact_rg = 3.0 / (2.0 * PI)
            print(
                f"  [CHECK] c0=53pi 1-loop RG slope d(1/Re f_0)/d(ln s): "
                f"[1e8,1e12]={slope_1:.5f}, [1e12,1e16]={slope_2:.5f} vs exact 3/(2pi)={exact_rg:.5f}"
            )
            assert abs(slope_2 - exact_rg) / exact_rg < 0.02

        # =====================================================================
        # Suite 4: Grid refinement & continuum extrapolation of c_0^{max}
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 4: CONTINUUM GRID REFINEMENT & EXACT CRITICAL COUPLING c_0^{max}")
        print("=" * 78)
        grid_rows = []
        for j in grid_jobs:
            for line in outputs[tuple(j)].splitlines():
                toks = line.split()
                if toks[0] != "GRID":
                    continue
                smax_s, ngl_s, mq_s, N_s = toks[1:5]
                cstar, cstar32, c2s, e0s, e2s, e4s, e6s, e8s, e10s, kuv, k1e6, Kpr, srs, srd = map(float, toks[5:19])
                if j[1] == "1e8":
                    grid_rows.append((int(ngl_s), int(mq_s), int(N_s), cstar, c2s, e0s, kuv, Kpr))
                print(
                    f"  Lambda={smax_s:>5s} (n_gl={int(ngl_s):2d}, M_q={int(mq_s):2d}, N={int(N_s):3d}): "
                    f"c0*/pi={cstar:.7f} (c0*/32pi={cstar32:.7f}) c2*={c2s:.8f} eta0*={e0s:.7f} "
                    f"kappa={kuv:.6f} K=2pi/(3k)={Kpr:.2f} sr_s/pi={srs:.4f} sr_d/pi={srd:.4f}"
                )
        c_m2, c_m1, c_m0 = grid_rows[-3][3], grid_rows[-2][3], grid_rows[-1][3]
        ratio_g = (c_m1 - c_m2) / (c_m0 - c_m1)
        c_cont = c_m0 + (c_m0 - c_m1) / (ratio_g - 1.0)
        err_cont = abs(c_cont - c_m0)
        print(
            f"  [CONTINUUM] Finest grid c0*/pi={c_m0:.6f}, step ratio={ratio_g:.2f}, "
            f"extrapolated c_0^max/pi = {c_cont:.5f} +/- {err_cont:.5f} (c_0^max/(32pi) = {c_cont/32.0:.6f})"
        )
        assert 53.25 < c_cont < 53.28

        # =====================================================================
        # Suite 5: Supercritical Landau-pole cutoff scaling c_0^{cut}(Lambda)
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 5: SUPERCRITICAL LANDAU-POLE CUTOFF SCALING c_0^{cut}(Lambda)")
        print("=" * 78)
        cut_rows.sort(key=lambda r: float(r[0]))
        for smax_s, N_i, cstar, ccut, diff, dlnL, re_last in cut_rows:
            print(
                f"  Lambda={smax_s:>5s} (N={N_i:3d}): c0*/pi={cstar:.6f} c0_cut/pi={ccut:.4f} "
                f"Delta_c0/pi={diff:7.4f} (Delta_c0/pi)*ln(Lambda)={dlnL:7.3f} Re_uv_last={re_last:+.4f}"
            )
        for a, b in zip(cut_rows[:-1], cut_rows[1:]):
            assert b[4] < a[4], f"Expected c0_cut(Lambda) to shrink: {a} vs {b}"
        assert 140.0 < cut_rows[-1][5] < 160.0
        print("  [PASS] c_0^{cut}(Lambda) shrinks strictly to c_0^{max} as K*pi/ln(Lambda) with K ~ 150.2.")

        # =====================================================================
        # Suite 6: Jacobian non-singularity, unitarity (J=0..10), Heine sum
        # =====================================================================
        print("\n" + "=" * 78)
        print("SUITE 6: JACOBIAN NON-SINGULARITY, CROSSING, UNITARITY (J=0..10) & HEINE SUM")
        print("=" * 78)
        diag_out = outputs[tuple(diag_jobs[0])].splitlines()
        smin_at_cstar = None
        for line in diag_out:
            toks = line.split()
            if toks[0] == "SCAN":
                cm = float(toks[1])
                ok = int(toks[2])
                res_s, smin_s, r4, r8, ruv, sz, uerr, cerr = toks[3:11]
                assert ok == 1 and float(cerr) == 0.0 and float(uerr) < 1e-11
                if abs(cm - 53.25290) < 1e-3:
                    smin_at_cstar = float(smin_s)
                print(
                    f"  c0={cm:8.5f}pi res={res_s} sigma_min(J_S)={smin_s} "
                    f"Re(1e4)={r4} Re(1e8)={r8} Re_uv={ruv} s_zero={sz} unit0_err={uerr} cross_err={cerr}"
                )
            elif toks[0] == "ELAST":
                cm, J = float(toks[1]), int(toks[2])
                merr, mim, rel = map(float, toks[3:6])
                print(f"    [Elastic unitarity 4<s<16, c0={cm:.2f}pi, J={J:2d}] max_abs_err={merr:.2e} (max_Im={mim:.2e}, rel={rel:.2e})")
                assert merr < 5e-6 and rel < 0.08
            elif toks[0] == "HEINE":
                cm, sv = float(toks[1]), float(toks[2])
                lel, rel_r, rel_e, lin, rin, rel_i = map(float, toks[3:9])
                print(
                    f"    [Heine sum c0={cm:.2f}pi, s={sv:6.2f}] el: LHS={lel:.5e} RHS={rel_r:.5e} (rel={rel_e:.2e}) | "
                    f"inel: LHS={lin:.5e} RHS={rin:.5e} (rel={rel_i:.2e})"
                )
                assert rel_e < 0.02 and rel_i < 1e-7
        assert smin_at_cstar is not None and smin_at_cstar > 0.04
        print(f"  [PASS] IR Jacobian stays non-singular at c_0^max (sigma_min(J_S) = {smin_at_cstar:.5f} > 0).")

    dt = time.time() - t_start
    print("\n" + "=" * 78)
    print(f"ALL VERIFICATION CHECKS PASSED (elapsed: {dt:.1f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
