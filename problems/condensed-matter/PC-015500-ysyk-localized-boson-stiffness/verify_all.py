#!/usr/bin/env python3
"""
Standalone independent verification suite for Physics Commons PC-015500:
"Spatial phase stiffness in the localized-boson regime of the two-dimensional Yukawa-SYK model"

Zero external Python dependencies (Python 3 stdlib + auto-compiled C++17/OpenMP engine).
Runs six deterministic verification suites covering:
  Suite 1: Exact gauge-invariant linear response, Ward identities, Schur-complement phase
           relaxation, nonlinear complex finite-twist BdG agreement, and exact nonlocal
           Dirichlet/Thomson variational bounds (Theorems 1 & 2).
  Suite 2: Exact full-Newton self-consistent Hartree disordered boson eigenproblem
           (Harris random-mass localization spectrum, IPR/xi_alpha, zero-residual check).
  Suite 3: Single-mode and two-mode parametric anatomy (dependence on mode position r_a,
           energy e_a, extent xi_a, inter-puddle separation R, and core vs bridge leverage;
           Theorem 3).
  Suite 4: Full multi-mode disordered 2D YSYK ensembles (Model A: Harris random mass;
           Model B: zero-mean random Yukawa g'(r); sweeping W_s and T on L=12, 16;
           exact minimal-cut bounds, Kirchhoff network comparison, and spatial correlations).
  Suite 5: Exact real-space retarded Matsubara Eliashberg solver under finite static phase
           twist (clean v=0 1/Z(r) current expulsion vs dirty v>0 Mattis-Bardeen current
           focusing, thermal contrast crossover, frequency-dispersed phase relaxation, and
           nonlocal boson-mediated pairing V_{r,r'} cross-check; Theorem 4).
  Suite 6: Analytical asymptotics (exact Nam-Eliashberg clean/dirty integral limits, 48x48
           continuum Maxwell-Garnett dipole check, and 32x32 2D puddle percolation crossover;
           Theorem 5).

Usage:
  python3 verify_all.py [--threads 12]
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

CPP_SOURCE = r"""
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
static constexpr double PI = 3.1415926535897932384626433832795;

inline int sidx(int x, int y, int Lx, int Ly) {
    return ((y % Ly + Ly) % Ly) * Lx + ((x % Lx + Lx) % Lx);
}

// ============================================================================
// Exact Linear Algebra Primitives (Zero External Dependencies)
// ============================================================================

// Cache-friendly Wilkinson-Reinsch Householder + implicit QL (tred2 + tql2).
// Output: d[0..n-1] ascending, Zt[k*n + i] = i-th entry of k-th eigenvector.
void sym_eigh_T(int n, const std::vector<double>& A, std::vector<double>& d, std::vector<double>& Zt) {
    std::vector<double> Z = A;
    d.assign(n, 0.0);
    std::vector<double> e(n, 0.0);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        double* Zi = &Z[i * n];
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(Zi[k]);
            if (scale == 0.0) { e[i] = Zi[l]; }
            else {
                double inv_s = 1.0 / scale;
                for (int k = 0; k <= l; ++k) { Zi[k] *= inv_s; h += Zi[k] * Zi[k]; }
                double f = Zi[l], g = (f >= 0.0 ? -std::sqrt(h) : std::sqrt(h));
                e[i] = scale * g; h -= f * g; Zi[l] = f - g;
                double inv_h = 1.0 / h; f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    Z[j * n + i] = Zi[j] * inv_h;
                    const double* Zj = &Z[j * n]; double g0 = 0.0;
                    for (int k = 0; k <= j; ++k) g0 += Zj[k] * Zi[k];
                    for (int k = j + 1; k <= l; ++k) g0 += Z[k * n + j] * Zi[k];
                    e[j] = g0 * inv_h; f += e[j] * Zi[j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    double fj = Zi[j], gj = e[j] - hh * fj; e[j] = gj;
                    double* Zj = &Z[j * n];
                    for (int k = 0; k <= j; ++k) Zj[k] -= (fj * e[k] + gj * Zi[k]);
                }
            }
        } else { e[i] = Zi[l]; }
        d[i] = h;
    }
    d[0] = 0.0; e[0] = 0.0;
    Zt.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (d[i] != 0.0) {
            const double* Zi = &Z[i * n];
            std::vector<double> u(l + 1);
            for (int k = 0; k <= l; ++k) u[k] = Z[k * n + i];
            for (int j = 0; j <= l; ++j) {
                double* Ztj = &Zt[j * n]; double g = 0.0;
                for (int k = 0; k <= l; ++k) g += Zi[k] * Ztj[k];
                for (int k = 0; k <= l; ++k) Ztj[k] -= g * u[k];
            }
        }
        d[i] = Z[i * n + i]; Zt[i * n + i] = 1.0;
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
            if (++iter > 120) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g); e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[m] = 0.0; break; }
                s = f / r; c = g / r; g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b; p = s * r;
                d[i + 1] = g + p; g = c * r - b;
                double* ri = &Zt[i * n]; double* rip1 = &Zt[(i + 1) * n];
                for (int k = 0; k < n; ++k) {
                    double a0 = ri[k], a1 = rip1[k];
                    rip1[k] = s * a0 + c * a1; ri[k] = c * a0 - s * a1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p; e[l] = g; e[m] = 0.0;
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> ds(n), Zts(n * n);
    for (int k = 0; k < n; ++k) {
        ds[k] = d[perm[k]];
        std::memcpy(&Zts[k * n], &Zt[perm[k] * n], n * sizeof(double));
    }
    d.swap(ds); Zt.swap(Zts);
}

// Native complex Hermitian eigensolver (transposed output Zt[k*n + i])
void herm_eigh_T(int n, const std::vector<cd>& A, std::vector<double>& d, std::vector<cd>& Zt) {
    std::vector<cd> Z = A;
    d.assign(n, 0.0);
    std::vector<double> e(n, 0.0), beta_h(n, 0.0);
    std::vector<std::vector<cd>> vs(n);
    for (int k = 0; k < n - 1; ++k) {
        double norm2 = 0.0;
        for (int i = k + 1; i < n; ++i) norm2 += std::norm(Z[i * n + k]);
        double norm = std::sqrt(norm2);
        if (norm == 0.0) { e[k] = 0.0; continue; }
        cd alpha = Z[(k + 1) * n + k];
        double abs_a = std::abs(alpha);
        cd phase = (abs_a > 0.0) ? (alpha / abs_a) : cd(1.0, 0.0);
        cd u0 = alpha + phase * norm;
        double u_norm2 = std::norm(u0);
        for (int i = k + 2; i < n; ++i) u_norm2 += std::norm(Z[i * n + k]);
        double beta = 2.0 / u_norm2;
        int m = n - k - 1;
        std::vector<cd> vk(m);
        vk[0] = u0;
        for (int i = k + 2; i < n; ++i) vk[i - k - 1] = Z[i * n + k];
        std::vector<cd> pk(m, cd(0.0, 0.0));
        for (int i = 0; i < m; ++i) {
            cd acc(0.0, 0.0);
            const cd* row = &Z[(k + 1 + i) * n + (k + 1)];
            for (int j = 0; j < m; ++j) acc += row[j] * vk[j];
            pk[i] = beta * acc;
        }
        cd dot(0.0, 0.0);
        for (int i = 0; i < m; ++i) dot += std::conj(vk[i]) * pk[i];
        double coeff = 0.5 * beta * std::real(dot);
        for (int i = 0; i < m; ++i) pk[i] -= coeff * vk[i];
        for (int i = 0; i < m; ++i) {
            cd* row = &Z[(k + 1 + i) * n + (k + 1)];
            cd vi = vk[i], pi = pk[i];
            for (int j = 0; j < m; ++j) row[j] -= vi * std::conj(pk[j]) + pi * std::conj(vk[j]);
        }
        vs[k] = std::move(vk);
        beta_h[k] = beta;
        Z[(k + 1) * n + k] = -phase * norm;
        Z[k * n + (k + 1)] = std::conj(-phase * norm);
    }
    std::vector<cd> Dphase(n, cd(1.0, 0.0));
    for (int k = 0; k < n; ++k) d[k] = std::real(Z[k * n + k]);
    for (int k = 0; k < n - 1; ++k) {
        cd sub = Z[(k + 1) * n + k];
        double mag = std::abs(sub);
        e[k] = mag;
        Dphase[k + 1] = (mag > 0.0) ? (Dphase[k] * (sub / mag)) : Dphase[k];
    }
    e[n - 1] = 0.0;
    std::vector<double> Zrt(n * n, 0.0);
    for (int i = 0; i < n; ++i) Zrt[i * n + i] = 1.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 120) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, pp = 0.0;
            int i;
            for (i = m - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g); e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= pp; e[m] = 0.0; break; }
                s = f / r; c = g / r; g = d[i + 1] - pp;
                r = (d[i] - g) * s + 2.0 * c * b; pp = s * r;
                d[i + 1] = g + pp; g = c * r - b;
                double* ri = &Zrt[i * n]; double* rip1 = &Zrt[(i + 1) * n];
                for (int k = 0; k < n; ++k) {
                    double a0 = ri[k], a1 = rip1[k];
                    rip1[k] = s * a0 + c * a1; ri[k] = c * a0 - s * a1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= pp; e[l] = g; e[m] = 0.0;
        }
    }
    Zt.assign(n * n, cd(0.0, 0.0));
    for (int col = 0; col < n; ++col) {
        cd* row = &Zt[col * n];
        const double* rrow = &Zrt[col * n];
        for (int i = 0; i < n; ++i) row[i] = Dphase[i] * rrow[i];
    }
    for (int k = n - 2; k >= 0; --k) {
        if (beta_h[k] == 0.0) continue;
        const auto& vk = vs[k];
        int m = n - k - 1;
        double beta = beta_h[k];
        for (int col = 0; col < n; ++col) {
            cd* row = &Zt[col * n + (k + 1)];
            cd dot(0.0, 0.0);
            for (int i = 0; i < m; ++i) dot += std::conj(vk[i]) * row[i];
            cd fac = beta * dot;
            for (int i = 0; i < m; ++i) row[i] -= fac * vk[i];
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> ds(n);
    std::vector<cd> Zts(n * n);
    for (int k = 0; k < n; ++k) {
        ds[k] = d[perm[k]];
        std::memcpy(&Zts[k * n], &Zt[perm[k] * n], n * sizeof(cd));
    }
    d.swap(ds); Zt.swap(Zts);
}

bool solve_small_linear(int n, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    x.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        int piv = i;
        for (int r = i + 1; r < n; ++r)
            if (std::abs(A[r * n + i]) > std::abs(A[piv * n + i])) piv = r;
        if (std::abs(A[piv * n + i]) < 1e-30) return false;
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A[i * n + c], A[piv * n + c]);
            std::swap(b[i], b[piv]);
        }
        for (int r = i + 1; r < n; ++r) {
            double f = A[r * n + i] / A[i * n + i];
            for (int c = i; c < n; ++c) A[r * n + c] -= f * A[i * n + c];
            b[r] -= f * b[i];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < n; ++c) s -= A[i * n + c] * x[c];
        x[i] = s / A[i * n + i];
    }
    return true;
}

bool solve_spd(int n, std::vector<double> A, const std::vector<double>& b, std::vector<double>& x) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            double s = A[i * n + j];
            for (int k = 0; k < j; ++k) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / A[j * n + j];
        }
        double s = A[i * n + i];
        for (int k = 0; k < i; ++k) s -= A[i * n + k] * A[i * n + k];
        if (s <= 1e-30) return false;
        A[i * n + i] = std::sqrt(s);
    }
    x = b;
    for (int i = 0; i < n; ++i) {
        double s = x[i];
        for (int k = 0; k < i; ++k) s -= A[i * n + k] * x[k];
        x[i] = s / A[i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int k = i + 1; k < n; ++k) s -= A[k * n + i] * x[k];
        x[i] = s / A[i * n + i];
    }
    return true;
}

bool invert_complex_matrix(int n, std::vector<cd> A, std::vector<cd>& Inv) {
    Inv.assign(n * n, cd(0.0, 0.0));
    for (int i = 0; i < n; ++i) Inv[i * n + i] = 1.0;
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double maxv = std::abs(A[i * n + i]);
        for (int r = i + 1; r < n; ++r) {
            double v = std::abs(A[r * n + i]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-30) return false;
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A[i * n + c], A[piv * n + c]);
            for (int c = 0; c < n; ++c) std::swap(Inv[i * n + c], Inv[piv * n + c]);
        }
        cd inv_d = cd(1.0, 0.0) / A[i * n + i];
        cd* Ai = &A[i * n]; cd* Ii = &Inv[i * n];
        for (int c = i; c < n; ++c) Ai[c] *= inv_d;
        for (int c = 0; c < n; ++c) Ii[c] *= inv_d;
        for (int r = 0; r < n; ++r) {
            if (r == i) continue;
            cd f = A[r * n + i];
            if (f == cd(0.0, 0.0)) continue;
            cd* Ar = &A[r * n]; cd* Ir = &Inv[r * n];
            for (int c = i + 1; c < n; ++c) Ar[c] -= f * Ai[c];
            for (int c = 0; c < n; ++c) Ir[c] -= f * Ii[c];
            Ar[i] = 0.0;
        }
    }
    return true;
}

double pearson_corr(const std::vector<double>& a, const std::vector<double>& b) {
    int n = (int)a.size();
    double ma = 0.0, mb = 0.0;
    for (int i = 0; i < n; ++i) { ma += a[i]; mb += b[i]; }
    ma /= n; mb /= n;
    double num = 0.0, da = 0.0, db = 0.0;
    for (int i = 0; i < n; ++i) {
        double xa = a[i] - ma, xb = b[i] - mb;
        num += xa * xb; da += xa * xa; db += xb * xb;
    }
    if (da < 1e-30 || db < 1e-30) return 0.0;
    return num / std::sqrt(da * db);
}

// ============================================================================
// Exact Full-Newton Self-Consistent Hartree Boson Solver
// ============================================================================
struct BosonState {
    int Lx, Ly, Ns;
    std::vector<double> evals, phiT, sigmaH, ipr, xi, D_stat;
    int iters;
    double res;
};

BosonState solve_boson_newton(int Lx, int Ly, double c2, double s_mass,
                              const std::vector<double>& delta_s,
                              double u_eff, double c_d, double T_B,
                              int M_mats = 40, double tol = 1e-11, int max_iter = 50) {
    int Ns = Lx * Ly;
    std::vector<double> H0(Ns * Ns, 0.0), sig(Ns, 0.35);
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly);
            H0[i * Ns + i] = 4.0 * c2 + s_mass + delta_s[i];
            H0[i * Ns + sidx(x + 1, y, Lx, Ly)] -= c2;
            H0[i * Ns + sidx(x - 1, y, Lx, Ly)] -= c2;
            H0[i * Ns + sidx(x, y + 1, Lx, Ly)] -= c2;
            H0[i * Ns + sidx(x, y - 1, Lx, Ly)] -= c2;
            // Gershgorin-positive site-local initialization
            sig[i] = std::max(0.35, 0.35 - (s_mass + delta_s[i]));
        }

    auto eval_all = [&](const std::vector<double>& svec, std::vector<double>& ev,
                        std::vector<double>& pT, std::vector<double>& snew, double& obj) -> bool {
        std::vector<double> H = H0;
        for (int i = 0; i < Ns; ++i) H[i * Ns + i] += svec[i];
        sym_eigh_T(Ns, H, ev, pT);
        if (ev[0] <= 1e-12) return false;
        std::vector<double> w(Ns);
        obj = 0.0;
        for (int a = 0; a < Ns; ++a) {
            double ea = ev[a], sm = 1.0 / ea;
            obj += 0.5 * T_B * std::log(ea);
            for (int m = 1; m <= M_mats; ++m) {
                double om = 2.0 * PI * m * T_B;
                double dn = om * om + c_d * om + ea;
                sm += 2.0 / dn;
                obj += T_B * std::log(dn);
            }
            w[a] = u_eff * T_B * sm;
        }
        double s2 = 0.0;
        for (double v : svec) s2 += v * v;
        obj -= 0.25 * s2 / u_eff;
        snew.assign(Ns, 0.0);
        for (int a = 0; a < Ns; ++a) {
            const double* pa = &pT[a * Ns];
            double wa = w[a];
            for (int i = 0; i < Ns; ++i) snew[i] += wa * pa[i] * pa[i];
        }
        return true;
    };

    std::vector<double> ev, pT, snew;
    double obj = 0.0;
    eval_all(sig, ev, pT, snew, obj);
    double res = 1.0;
    int it = 0;
    std::vector<double> Dm(Ns * Ns);
    for (; it < max_iter; ++it) {
        std::vector<double> g(Ns);
        res = 0.0;
        for (int i = 0; i < Ns; ++i) { g[i] = snew[i] - sig[i]; res = std::max(res, std::abs(g[i])); }
        if (res < tol) break;

        std::vector<double> A(Ns * Ns, 0.0);
        for (int i = 0; i < Ns; ++i) A[i * Ns + i] = 1.0;
        for (int m = 0; m <= M_mats; ++m) {
            double om = 2.0 * PI * m * T_B;
            double wt = (m == 0 ? 1.0 : 2.0) * u_eff * T_B;
            std::vector<double> invd(Ns);
            for (int a = 0; a < Ns; ++a) invd[a] = 1.0 / (om * om + c_d * om + ev[a]);
            std::fill(Dm.begin(), Dm.end(), 0.0);
            for (int a = 0; a < Ns; ++a) {
                const double* pa = &pT[a * Ns];
                double d = invd[a];
                for (int i = 0; i < Ns; ++i) {
                    double dai = d * pa[i];
                    double* Drow = &Dm[i * Ns];
                    for (int j = i; j < Ns; ++j) Drow[j] += dai * pa[j];
                }
            }
            for (int i = 0; i < Ns; ++i)
                for (int j = i; j < Ns; ++j) {
                    double v = wt * Dm[i * Ns + j] * Dm[i * Ns + j];
                    A[i * Ns + j] += v;
                    if (j != i) A[j * Ns + i] += v;
                }
        }
        std::vector<double> step;
        if (!solve_spd(Ns, A, g, step)) break;

        double alpha = 1.0;
        std::vector<double> strial(Ns), ev_t, pT_t, sn_t;
        double obj_t = 0.0;
        for (int ls = 0; ls < 40; ++ls) {
            for (int i = 0; i < Ns; ++i) strial[i] = sig[i] + alpha * step[i];
            if (eval_all(strial, ev_t, pT_t, sn_t, obj_t) && ev_t[0] >= 0.1 * ev[0]) {
                double rt = 0.0;
                for (int i = 0; i < Ns; ++i) rt = std::max(rt, std::abs(sn_t[i] - strial[i]));
                if (obj_t >= obj - 1e-10 * std::abs(obj) || rt < 0.9 * res) {
                    sig.swap(strial); ev.swap(ev_t); pT.swap(pT_t); snew.swap(sn_t); obj = obj_t;
                    break;
                }
            }
            alpha *= 0.5;
        }
    }

    BosonState st{Lx, Ly, Ns, ev, pT, sig, std::vector<double>(Ns), std::vector<double>(Ns), std::vector<double>(Ns, 0.0), it, res};
    for (int a = 0; a < Ns; ++a) {
        const double* pa = &pT[a * Ns];
        double ipr = 0.0;
        for (int i = 0; i < Ns; ++i) { double p2 = pa[i] * pa[i]; ipr += p2 * p2; st.D_stat[i] += p2 / ev[a]; }
        st.ipr[a] = ipr;
        st.xi[a] = 1.0 / std::sqrt(2.0 * PI * ipr);
    }
    return st;
}

// ============================================================================
// Real & Complex BdG Solvers (Safeguarded DIIS)
// ============================================================================
struct BdGOut {
    std::vector<double> Delta;
    double Omega;
    std::vector<double> evals, Zt;
    int iters;
    double diff;
};

BdGOut solve_bdg_real(int Lx, int Ly, double t, double mu,
                      const std::vector<double>& v_pot,
                      const std::vector<double>& U_eff,
                      double T, double tol = 1e-12, int max_iter = 220, int m_diis = 8) {
    int Ns = Lx * Ly, N2 = 2 * Ns;
    std::vector<double> H(N2 * N2, 0.0);
    double tr_h = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly);
            double dval = v_pot[i] - mu; tr_h += dval;
            H[i * N2 + i] = dval; H[(Ns + i) * N2 + (Ns + i)] = -dval;
            int jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
            H[i * N2 + jx] = H[jx * N2 + i] = -t; H[i * N2 + jy] = H[jy * N2 + i] = -t;
            H[(Ns + i) * N2 + (Ns + jx)] = H[(Ns + jx) * N2 + (Ns + i)] = +t;
            H[(Ns + i) * N2 + (Ns + jy)] = H[(Ns + jy) * N2 + (Ns + i)] = +t;
        }
    std::vector<double> Delta(Ns);
    for (int i = 0; i < Ns; ++i) Delta[i] = std::max(0.08, 0.15 * U_eff[i]);
    std::vector<double> evals, Zt;
    std::vector<std::vector<double>> xs, rs;
    double beta = 1.0 / T, diff = 1.0;
    int it = 0;
    for (; it < max_iter; ++it) {
        for (int i = 0; i < Ns; ++i) { H[i * N2 + (Ns + i)] = -Delta[i]; H[(Ns + i) * N2 + i] = -Delta[i]; }
        sym_eigh_T(N2, H, evals, Zt);
        std::vector<double> f(N2);
        for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); }
        std::vector<double> Dnew(Ns, 0.0), res(Ns, 0.0);
        for (int nu = 0; nu < N2; ++nu) {
            double fn = f[nu]; if (fn < 1e-17) continue;
            const double* U = &Zt[nu * N2]; const double* V = &Zt[nu * N2 + Ns];
            for (int i = 0; i < Ns; ++i) Dnew[i] += fn * U[i] * V[i];
        }
        diff = 0.0; double maxDnew = 0.0;
        for (int i = 0; i < Ns; ++i) {
            Dnew[i] *= U_eff[i]; maxDnew = std::max(maxDnew, std::abs(Dnew[i]));
            res[i] = Dnew[i] - Delta[i]; diff = std::max(diff, std::abs(res[i]));
        }
        if (diff < tol) { Delta = Dnew; break; }
        if (it < 4) { for (int i = 0; i < Ns; ++i) Delta[i] = std::max(0.0, 0.7 * Dnew[i] + 0.3 * Delta[i]); continue; }
        xs.push_back(Delta); rs.push_back(res);
        if ((int)xs.size() > m_diis) { xs.erase(xs.begin()); rs.erase(rs.begin()); }
        int k = (int)xs.size(); bool ok = false;
        std::vector<double> Dnext(Ns, 0.0);
        if (k >= 2) {
            std::vector<double> M((k + 1) * (k + 1), 1.0); M[(k + 1) * (k + 1) - 1] = 0.0;
            double trG = 0.0;
            for (int a = 0; a < k; ++a) {
                for (int b = 0; b <= a; ++b) { double dot = 0.0; for (int i = 0; i < Ns; ++i) dot += rs[a][i] * rs[b][i]; M[a * (k + 1) + b] = M[b * (k + 1) + a] = dot; }
                trG += M[a * (k + 1) + a];
            }
            double reg = 1e-12 * std::max(trG / k, 1e-30);
            for (int a = 0; a < k; ++a) M[a * (k + 1) + a] += reg;
            std::vector<double> rhs(k + 1, 0.0), sol; rhs[k] = 1.0;
            if (solve_small_linear(k + 1, M, rhs, sol)) {
                double minN = 1e30, maxN = 0.0;
                for (int a = 0; a < k; ++a) for (int i = 0; i < Ns; ++i) Dnext[i] += sol[a] * (xs[a][i] + 0.8 * rs[a][i]);
                for (double v : Dnext) { minN = std::min(minN, v); maxN = std::max(maxN, std::abs(v)); }
                if (minN >= -1e-6 && maxN >= 0.25 * maxDnew) ok = true;
            }
        }
        if (ok) { for (double& v : Dnext) if (v < 0.0) v = 0.0; Delta.swap(Dnext); }
        else { xs.clear(); rs.clear(); for (int i = 0; i < Ns; ++i) Delta[i] = std::max(0.0, 0.7 * Dnew[i] + 0.3 * Delta[i]); }
    }
    for (int i = 0; i < Ns; ++i) { H[i * N2 + (Ns + i)] = -Delta[i]; H[(Ns + i) * N2 + i] = -Delta[i]; }
    sym_eigh_T(N2, H, evals, Zt);
    double of = 0.0, op = 0.0;
    for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); of += std::min(0.0, evals[nu]) - T * std::log1p(std::exp(-std::abs(x))); }
    for (int i = 0; i < Ns; ++i) if (U_eff[i] > 0.0) op += Delta[i] * Delta[i] / U_eff[i];
    return {Delta, tr_h + of + op, evals, Zt, it + 1, diff};
}

struct ComplexBdGOut {
    std::vector<cd> Delta;
    double Omega;
    std::vector<double> J;
    int iters;
    double diff;
};

ComplexBdGOut solve_bdg_complex(int Lx, int Ly, double t, double mu,
                                const std::vector<double>& v_pot,
                                const std::vector<double>& U_eff,
                                double T, double Ax, double Ay,
                                const std::vector<double>& D_init,
                                double tol = 1e-13, int max_iter = 300) {
    int Ns = Lx * Ly, N2 = 2 * Ns;
    std::vector<cd> H(N2 * N2, cd(0.0, 0.0));
    cd ex = std::exp(cd(0.0, -Ax)), ey = std::exp(cd(0.0, -Ay));
    double tr_h = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly);
            double dval = v_pot[i] - mu; tr_h += dval;
            H[i * N2 + i] = dval; H[(Ns + i) * N2 + (Ns + i)] = -dval;
            int jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
            H[i * N2 + jx] = -t * ex; H[jx * N2 + i] = -t * std::conj(ex);
            H[i * N2 + jy] = -t * ey; H[jy * N2 + i] = -t * std::conj(ey);
            H[(Ns + i) * N2 + (Ns + jx)] = +t * std::conj(ex); H[(Ns + jx) * N2 + (Ns + i)] = +t * ex;
            H[(Ns + i) * N2 + (Ns + jy)] = +t * std::conj(ey); H[(Ns + jy) * N2 + (Ns + i)] = +t * ey;
        }
    std::vector<cd> Delta(Ns);
    for (int i = 0; i < Ns; ++i) Delta[i] = cd(D_init[i], 0.0);
    std::vector<double> evals; std::vector<cd> Zt;
    std::vector<std::vector<double>> xs, rs;
    double beta = 1.0 / T, diff = 1.0;
    int it = 0;
    for (; it < max_iter; ++it) {
        for (int i = 0; i < Ns; ++i) { H[i * N2 + (Ns + i)] = -Delta[i]; H[(Ns + i) * N2 + i] = -std::conj(Delta[i]); }
        herm_eigh_T(N2, H, evals, Zt);
        std::vector<double> f(N2);
        for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); }
        std::vector<cd> Dnew(Ns, cd(0.0, 0.0));
        for (int nu = 0; nu < N2; ++nu) {
            double fn = f[nu]; if (fn < 1e-17) continue;
            const cd* U = &Zt[nu * N2]; const cd* V = &Zt[nu * N2 + Ns];
            for (int i = 0; i < Ns; ++i) Dnew[i] += fn * U[i] * std::conj(V[i]);
        }
        std::vector<double> xk(2 * Ns), rk(2 * Ns);
        diff = 0.0;
        for (int i = 0; i < Ns; ++i) {
            Dnew[i] *= U_eff[i]; cd r = Dnew[i] - Delta[i];
            diff = std::max(diff, std::abs(r));
            xk[i] = Delta[i].real(); xk[Ns + i] = Delta[i].imag();
            rk[i] = r.real(); rk[Ns + i] = r.imag();
        }
        if (diff < tol) { Delta = Dnew; break; }
        xs.push_back(std::move(xk)); rs.push_back(std::move(rk));
        if ((int)xs.size() > 10) { xs.erase(xs.begin()); rs.erase(rs.begin()); }
        int k = (int)xs.size(); bool ok = false;
        std::vector<double> xnext(2 * Ns, 0.0);
        if (k >= 2) {
            std::vector<double> M((k + 1) * (k + 1), 1.0); M[(k + 1) * (k + 1) - 1] = 0.0;
            double trG = 0.0;
            for (int a = 0; a < k; ++a) {
                for (int b = 0; b <= a; ++b) { double dot = 0.0; for (int q = 0; q < 2 * Ns; ++q) dot += rs[a][q] * rs[b][q]; M[a * (k + 1) + b] = M[b * (k + 1) + a] = dot; }
                trG += M[a * (k + 1) + a];
            }
            double reg = 1e-12 * std::max(trG / k, 1e-30);
            for (int a = 0; a < k; ++a) M[a * (k + 1) + a] += reg;
            std::vector<double> rhs(k + 1, 0.0), sol; rhs[k] = 1.0;
            if (solve_small_linear(k + 1, M, rhs, sol)) {
                for (int a = 0; a < k; ++a) for (int q = 0; q < 2 * Ns; ++q) xnext[q] += sol[a] * (xs[a][q] + 0.8 * rs[a][q]);
                ok = true;
            }
        }
        if (!ok) for (int q = 0; q < 2 * Ns; ++q) xnext[q] = xs.back()[q] + 0.7 * rs.back()[q];
        cd sumD(0.0, 0.0);
        for (int i = 0; i < Ns; ++i) { Delta[i] = cd(xnext[i], xnext[Ns + i]); sumD += Delta[i]; }
        if (std::abs(sumD) > 1e-12) { cd rot = std::conj(sumD) / std::abs(sumD); for (int i = 0; i < Ns; ++i) Delta[i] *= rot; }
    }
    for (int i = 0; i < Ns; ++i) { H[i * N2 + (Ns + i)] = -Delta[i]; H[(Ns + i) * N2 + i] = -std::conj(Delta[i]); }
    herm_eigh_T(N2, H, evals, Zt);
    std::vector<double> f(N2); double of = 0.0, op = 0.0;
    for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); of += std::min(0.0, evals[nu]) - T * std::log1p(std::exp(-std::abs(x))); }
    for (int i = 0; i < Ns; ++i) if (U_eff[i] > 0.0) op += std::norm(Delta[i]) / U_eff[i];
    std::vector<double> J(2 * Ns, 0.0);
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly), jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
            cd rUx(0,0), rVx(0,0), rUy(0,0), rVy(0,0);
            for (int nu = 0; nu < N2; ++nu) {
                const cd* U = &Zt[nu * N2]; const cd* V = &Zt[nu * N2 + Ns];
                rUx += U[jx] * std::conj(U[i]) * f[nu]; rVx += V[jx] * std::conj(V[i]) * f[nu];
                rUy += U[jy] * std::conj(U[i]) * f[nu]; rVy += V[jy] * std::conj(V[i]) * f[nu];
            }
            J[i]      = -2.0 * std::real(cd(0.0, t) * ex * rUx + cd(0.0, t) * std::conj(ex) * rVx);
            J[Ns + i] = -2.0 * std::real(cd(0.0, t) * ey * rUy + cd(0.0, t) * std::conj(ey) * rVy);
        }
    return {Delta, tr_h + of + op, J, it + 1, diff};
}

// ============================================================================
// Exact Unwrapped Minimal Dual Cut (Strictly w_x=0, w_y=1 Co-boundary on Torus)
// ============================================================================
std::vector<int> find_exact_unwrapped_cut_y(int Lx, int Ly, const std::vector<double>& kappa_b, double& coboundary_err) {
    int Ns = Lx * Ly, Nb = 2 * Ns;
    int W = std::max(1, Lx / 3); // stay within ux in [-W, +W] so x-winding is strictly 0!
    int ncols = 2 * W + 1;
    int n_nodes = ncols * (Ly + 1);
    double best_cost = 1e300;
    std::vector<int> best_sgn(Nb, 0);

    for (int x0 = 0; x0 < Lx; ++x0) {
        std::vector<double> dist(n_nodes, 1e300);
        std::vector<int> prev_node(n_nodes, -1), prev_bond(n_nodes, -1), prev_sgn(n_nodes, 0);
        using State = std::pair<double, int>;
        std::priority_queue<State, std::vector<State>, std::greater<State>> pq;
        int start = 0 * ncols + W;
        int goal  = Ly * ncols + W;
        dist[start] = 0.0; pq.push({0.0, start});
        while (!pq.empty()) {
            auto [d, u] = pq.top(); pq.pop();
            if (d > dist[u]) continue;
            if (u == goal) break;
            int py = u / ncols, cx = u % ncols;
            int ux = cx - W;
            int px = ((x0 + ux) % Lx + Lx) % Lx;
            if (py < Ly) {
                int v = (py + 1) * ncols + cx;
                int b = sidx(px, py + 1, Lx, Ly);
                double w = std::max(1e-12, kappa_b[b]);
                if (d + w < dist[v]) { dist[v] = d + w; prev_node[v] = u; prev_bond[v] = b; prev_sgn[v] = +1; pq.push({dist[v], v}); }
            }
            if (py > 0 && py < Ly) {
                if (cx + 1 < ncols) {
                    int v1 = py * ncols + (cx + 1);
                    int b1 = Ns + sidx(px + 1, py, Lx, Ly);
                    double w1 = std::max(1e-12, kappa_b[b1]);
                    if (d + w1 < dist[v1]) { dist[v1] = d + w1; prev_node[v1] = u; prev_bond[v1] = b1; prev_sgn[v1] = -1; pq.push({dist[v1], v1}); }
                }
                if (cx - 1 >= 0) {
                    int v2 = py * ncols + (cx - 1);
                    int b2 = Ns + sidx(px, py, Lx, Ly);
                    double w2 = std::max(1e-12, kappa_b[b2]);
                    if (d + w2 < dist[v2]) { dist[v2] = d + w2; prev_node[v2] = u; prev_bond[v2] = b2; prev_sgn[v2] = +1; pq.push({dist[v2], v2}); }
                }
            }
        }
        if (dist[goal] < best_cost) {
            best_cost = dist[goal];
            best_sgn.assign(Nb, 0);
            int cur = goal;
            while (cur != start && cur >= 0) {
                best_sgn[prev_bond[cur]] += prev_sgn[cur];
                cur = prev_node[cur];
            }
        }
    }
    // Verify exact torus co-boundary condition: there exists periodic phi with D phi = u_x - Lx * 1_Gamma!
    std::vector<double> phi(Ns, 0.0);
    std::vector<bool> vis(Ns, false);
    std::queue<int> q;
    vis[0] = true; q.push(0);
    while (!q.empty()) {
        int i = q.front(); q.pop();
        int y = i / Lx, x = i % Lx;
        // 4 neighbors with bond diff g_l = (u_x - Lx * 1_Gamma)_l
        struct NB { int j; double g; };
        NB nbs[4] = {
            {sidx(x + 1, y, Lx, Ly),  (1.0 - Lx * (double)best_sgn[i])},
            {sidx(x - 1, y, Lx, Ly), -(1.0 - Lx * (double)best_sgn[sidx(x - 1, y, Lx, Ly)])},
            {sidx(x, y + 1, Lx, Ly),  (0.0 - Lx * (double)best_sgn[Ns + i])},
            {sidx(x, y - 1, Lx, Ly), -(0.0 - Lx * (double)best_sgn[Ns + sidx(x, y - 1, Lx, Ly)])}
        };
        for (auto& nb : nbs) {
            if (!vis[nb.j]) { vis[nb.j] = true; phi[nb.j] = phi[i] + nb.g; q.push(nb.j); }
        }
    }
    coboundary_err = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly);
            double ex = (phi[sidx(x + 1, y, Lx, Ly)] - phi[i]) - (1.0 - Lx * (double)best_sgn[i]);
            double ey = (phi[sidx(x, y + 1, Lx, Ly)] - phi[i]) - (0.0 - Lx * (double)best_sgn[Ns + i]);
            coboundary_err = std::max({coboundary_err, std::abs(ex), std::abs(ey)});
        }
    return best_sgn;
}

// Exact direct Kirchhoff solver for Ns <= 256 (15-digit accuracy), Jacobi-PCG for larger lattices
double solve_kirchhoff_cg(int Lx, int Ly, const std::vector<double>& kappa_b,
                          std::vector<double>* J_out = nullptr, std::vector<double>* a_out = nullptr) {
    int Ns = Lx * Ly;
    std::vector<double> rhs(Ns, 0.0);
    double bare = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly), jx = sidx(x + 1, y, Lx, Ly);
            double kx = std::max(1e-12, kappa_b[i]);
            bare += kx;
            rhs[jx] += kx; rhs[i] -= kx;
        }
    std::vector<double> x(Ns, 0.0);
    if (Ns <= 256) {
        std::vector<double> L(Ns * Ns, 0.0);
        for (int y = 0; y < Ly; ++y)
            for (int x0 = 0; x0 < Lx; ++x0) {
                int i = sidx(x0, y, Lx, Ly), jx = sidx(x0 + 1, y, Lx, Ly), jy = sidx(x0, y + 1, Lx, Ly);
                double kx = std::max(1e-12, kappa_b[i]), ky = std::max(1e-12, kappa_b[Ns + i]);
                L[i * Ns + i] += kx + ky;
                L[jx * Ns + jx] += kx; L[i * Ns + jx] -= kx; L[jx * Ns + i] -= kx;
                L[jy * Ns + jy] += ky; L[i * Ns + jy] -= ky; L[jy * Ns + i] -= ky;
            }
        std::vector<double> ev, Zt;
        sym_eigh_T(Ns, L, ev, Zt);
        double lmax = std::max(ev[Ns - 1], 1e-30);
        for (int k = 0; k < Ns; ++k) {
            if (ev[k] <= 1e-12 * lmax) continue;
            const double* zk = &Zt[k * Ns];
            double proj = 0.0;
            for (int i = 0; i < Ns; ++i) proj += zk[i] * rhs[i];
            double fac = proj / ev[k];
            for (int i = 0; i < Ns; ++i) x[i] += fac * zk[i];
        }
    } else {
        auto matvec = [&](const std::vector<double>& v, std::vector<double>& out) {
            out.assign(Ns, 0.0);
            for (int y = 0; y < Ly; ++y)
                for (int x0 = 0; x0 < Lx; ++x0) {
                    int i = sidx(x0, y, Lx, Ly), jx = sidx(x0 + 1, y, Lx, Ly), jy = sidx(x0, y + 1, Lx, Ly);
                    double kx = std::max(1e-12, kappa_b[i]), ky = std::max(1e-12, kappa_b[Ns + i]);
                    double dx = kx * (v[i] - v[jx]), dy = ky * (v[i] - v[jy]);
                    out[i] += dx + dy; out[jx] -= dx; out[jy] -= dy;
                }
            double m = 0.0; for (double u : v) m += u; m /= Ns;
            for (int i = 0; i < Ns; ++i) out[i] += m;
        };
        std::vector<double> diag(Ns, 0.0);
        for (int y = 0; y < Ly; ++y)
            for (int x0 = 0; x0 < Lx; ++x0) {
                int i = sidx(x0, y, Lx, Ly), jx = sidx(x0 + 1, y, Lx, Ly), jy = sidx(x0, y + 1, Lx, Ly);
                double kx = std::max(1e-12, kappa_b[i]), ky = std::max(1e-12, kappa_b[Ns + i]);
                diag[i] += kx + ky; diag[jx] += kx; diag[jy] += ky;
            }
        std::vector<double> r = rhs, z(Ns), p(Ns), Ap(Ns);
        for (int i = 0; i < Ns; ++i) z[i] = r[i] / std::max(diag[i], 1e-12);
        p = z;
        double rz = 0.0; for (int i = 0; i < Ns; ++i) rz += r[i] * z[i];
        double r0 = std::sqrt(std::max(rz, 1e-30));
        for (int it = 0; it < 4000; ++it) {
            if (std::sqrt(std::max(rz, 0.0)) < 1e-14 * r0) break;
            matvec(p, Ap);
            double pAp = 0.0; for (int i = 0; i < Ns; ++i) pAp += p[i] * Ap[i];
            if (pAp < 1e-30) break;
            double alpha = rz / pAp;
            for (int i = 0; i < Ns; ++i) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; }
            double mean_r = 0.0; for (double v : r) mean_r += v; mean_r /= Ns;
            for (double& v : r) v -= mean_r;
            for (int i = 0; i < Ns; ++i) z[i] = r[i] / std::max(diag[i], 1e-12);
            double rz_new = 0.0; for (int i = 0; i < Ns; ++i) rz_new += r[i] * z[i];
            double beta = rz_new / rz;
            for (int i = 0; i < Ns; ++i) p[i] = z[i] + beta * p[i];
            rz = rz_new;
        }
    }
    double relax = 0.0;
    for (int i = 0; i < Ns; ++i) relax += rhs[i] * x[i];
    if (J_out || a_out) {
        if (J_out) J_out->assign(2 * Ns, 0.0);
        if (a_out) a_out->assign(2 * Ns, 0.0);
        for (int y = 0; y < Ly; ++y)
            for (int x0 = 0; x0 < Lx; ++x0) {
                int i = sidx(x0, y, Lx, Ly), jx = sidx(x0 + 1, y, Lx, Ly), jy = sidx(x0, y + 1, Lx, Ly);
                double ax = 1.0 - (x[jx] - x[i]);
                double ay = 0.0 - (x[jy] - x[i]);
                if (a_out) { (*a_out)[i] = ax; (*a_out)[Ns + i] = ay; }
                if (J_out) { (*J_out)[i] = -kappa_b[i] * ax; (*J_out)[Ns + i] = -kappa_b[Ns + i] * ay; }
            }
    }
    return (bare - relax) / Ns;
}

// ============================================================================
// Exact Matrix-Free O(N2^2 * Ns) Gauge-Invariant Stiffness & Diagnostics
// ============================================================================
struct StiffOut {
    double Ds_bare_x, Ds_phys_x, Ds_relax_x, Ds_phys_y;
    double Ds_kirchhoff_x, Ds_cut_min_x, coboundary_err;
    double div_bare_x, div_eq_x, min_L_pos;
    double ipr_J, corr_J_Delta, corr_a_Delta;
    std::vector<double> J_bare_x, J_eq_x, theta_x, a_star_x;
};

StiffOut compute_stiffness_fast(int Lx, int Ly, double t,
                                const std::vector<double>& U_eff,
                                double T, const BdGOut& bdg) {
    int Ns = Lx * Ly, Nb = 2 * Ns, N2 = 2 * Ns;
    std::vector<int> bi(Nb), bj(Nb);
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly);
            bi[i] = i; bj[i] = sidx(x + 1, y, Lx, Ly);
            bi[Ns + i] = i; bj[Ns + i] = sidx(x, y + 1, Lx, Ly);
        }
    double beta = 1.0 / T;
    std::vector<double> f(N2);
    for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * bdg.evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); }
    std::vector<double> K_dia(Nb, 0.0);
    for (int nu = 0; nu < N2; ++nu) {
        double fn = 2.0 * t * f[nu]; if (std::abs(fn) < 1e-18) continue;
        const double* U = &bdg.Zt[nu * N2]; const double* V = &bdg.Zt[nu * N2 + Ns];
        for (int l = 0; l < Nb; ++l) K_dia[l] += fn * (U[bi[l]] * U[bj[l]] - V[bi[l]] * V[bj[l]]);
    }
    std::vector<double> L_mat(Ns * Ns, 0.0), J_bare_x(Nb, 0.0), J_bare_y(Nb, 0.0), bx(Ns, 0.0), by(Ns, 0.0);
    for (int i = 0; i < Ns; ++i) {
        if (U_eff[i] > 0.0) L_mat[i * Ns + i] = 2.0 * bdg.Delta[i] * bdg.Delta[i] / U_eff[i];
        J_bare_x[i] = -K_dia[i]; J_bare_y[Ns + i] = -K_dia[Ns + i];
    }
    std::vector<double> a(Nb), p(Ns);
    for (int nu = 0; nu < N2; ++nu) {
        const double* Unu = &bdg.Zt[nu * N2]; const double* Vnu = &bdg.Zt[nu * N2 + Ns];
        for (int mu = nu + 1; mu < N2; ++mu) {
            double dE = bdg.evals[nu] - bdg.evals[mu];
            double w = (std::abs(dE) < 1e-11) ? (beta * f[nu] * (1.0 - f[nu])) : (-(f[nu] - f[mu]) / dE);
            if (w < 1e-18) continue;
            double w2 = 2.0 * w;
            const double* Umu = &bdg.Zt[mu * N2]; const double* Vmu = &bdg.Zt[mu * N2 + Ns];
            double Sx = 0.0, Sy = 0.0;
            for (int l = 0; l < Ns; ++l) { double v = (Unu[bi[l]]*Umu[bj[l]] - Unu[bj[l]]*Umu[bi[l]]) + (Vnu[bi[l]]*Vmu[bj[l]] - Vnu[bj[l]]*Vmu[bi[l]]); a[l] = v; Sx += v; }
            for (int l = Ns; l < Nb; ++l) { double v = (Unu[bi[l]]*Umu[bj[l]] - Unu[bj[l]]*Umu[bi[l]]) + (Vnu[bi[l]]*Vmu[bj[l]] - Vnu[bj[l]]*Vmu[bi[l]]); a[l] = v; Sy += v; }
            for (int i = 0; i < Ns; ++i) p[i] = bdg.Delta[i] * (Unu[i]*Vmu[i] - Vnu[i]*Umu[i]);
            double cJx = w2*t*t*Sx, cJy = w2*t*t*Sy, cBx = w2*t*Sx, cBy = w2*t*Sy;
            for (int l = 0; l < Nb; ++l) { J_bare_x[l] += cJx * a[l]; J_bare_y[l] += cJy * a[l]; }
            for (int i = 0; i < Ns; ++i) {
                bx[i] += cBx * p[i]; by[i] += cBy * p[i];
                double wpi = w2 * p[i]; double* Lr = &L_mat[i * Ns];
                for (int j = i; j < Ns; ++j) Lr[j] -= wpi * p[j];
            }
        }
    }
    for (int i = 0; i < Ns; ++i) for (int j = i + 1; j < Ns; ++j) L_mat[j * Ns + i] = L_mat[i * Ns + j];
    std::vector<double> Levals, LZt;
    sym_eigh_T(Ns, L_mat, Levals, LZt);
    double lmax = std::max(Levals[Ns - 1], 1e-30);
    StiffOut out{};
    out.min_L_pos = (Ns >= 2 ? Levals[1] : 0.0);
    out.J_bare_x = J_bare_x;
    double dbx = 0.0, dby = 0.0;
    for (int i = 0; i < Ns; ++i) { dbx += -J_bare_x[i]; dby += -J_bare_y[Ns + i]; }
    out.Ds_bare_x = dbx / Ns;
    out.theta_x.assign(Ns, 0.0);
    double drx = 0.0, dry = 0.0;
    for (int k = 0; k < Ns; ++k) {
        if (Levals[k] <= 1e-13 * lmax) continue;
        const double* zk = &LZt[k * Ns];
        double px = 0.0, py = 0.0;
        for (int i = 0; i < Ns; ++i) { px += zk[i]*bx[i]; py += zk[i]*by[i]; }
        drx += (px*px)/Levals[k]; dry += (py*py)/Levals[k];
        double fx = -px/Levals[k];
        for (int i = 0; i < Ns; ++i) out.theta_x[i] += fx * zk[i];
    }
    out.Ds_relax_x = drx / Ns;
    out.Ds_phys_x = out.Ds_bare_x - out.Ds_relax_x;
    out.Ds_phys_y = (dby - dry) / Ns;

    out.a_star_x.assign(Nb, 0.0);
    std::vector<double> kappa_b(Nb);
    for (int l = 0; l < Nb; ++l) out.a_star_x[l] = (l < Ns ? 1.0 : 0.0) - 0.5 * (out.theta_x[bj[l]] - out.theta_x[bi[l]]);
    for (int i = 0; i < Ns; ++i) { kappa_b[i] = std::max(1e-10, -J_bare_x[i]); kappa_b[Ns + i] = std::max(1e-10, -J_bare_y[Ns + i]); }
    out.Ds_kirchhoff_x = solve_kirchhoff_cg(Lx, Ly, kappa_b);

    auto cut_sgn = find_exact_unwrapped_cut_y(Lx, Ly, kappa_b, out.coboundary_err);
    std::vector<std::pair<int, int>> cut_edges;
    double q_cut = 0.0;
    for (int l = 0; l < Nb; ++l) if (cut_sgn[l] != 0) { cut_edges.push_back({l, cut_sgn[l]}); q_cut += (double)(cut_sgn[l]*cut_sgn[l]) * K_dia[l]; }
    std::vector<double> q_col(Lx, 0.0);
    for (int x0 = 0; x0 < Lx; ++x0) for (int y0 = 0; y0 < Ly; ++y0) q_col[x0] += K_dia[sidx(x0, y0, Lx, Ly)];
    out.J_eq_x.assign(Nb, 0.0);
    for (int l = 0; l < Nb; ++l) out.J_eq_x[l] = -K_dia[l] * out.a_star_x[l];

    for (int nu = 0; nu < N2; ++nu) {
        const double* Unu = &bdg.Zt[nu * N2]; const double* Vnu = &bdg.Zt[nu * N2 + Ns];
        for (int mu = nu + 1; mu < N2; ++mu) {
            double dE = bdg.evals[nu] - bdg.evals[mu];
            double w = (std::abs(dE) < 1e-11) ? (beta * f[nu] * (1.0 - f[nu])) : (-(f[nu] - f[mu]) / dE);
            if (w < 1e-18) continue;
            double w2t2 = 2.0 * t * t * w;
            const double* Umu = &bdg.Zt[mu * N2]; const double* Vmu = &bdg.Zt[mu * N2 + Ns];
            double Ca = 0.0;
            for (int l = 0; l < Nb; ++l) { double v = (Unu[bi[l]]*Umu[bj[l]] - Unu[bj[l]]*Umu[bi[l]]) + (Vnu[bi[l]]*Vmu[bj[l]] - Vnu[bj[l]]*Vmu[bi[l]]); a[l] = v; Ca += v * out.a_star_x[l]; }
            double fac = w2t2 * Ca;
            for (int l = 0; l < Nb; ++l) out.J_eq_x[l] += fac * a[l];
            double Cc = 0.0; for (auto& ce : cut_edges) Cc += ce.second * a[ce.first];
            q_cut -= w2t2 * Cc * Cc;
            for (int x0 = 0; x0 < Lx; ++x0) { double Ccol = 0.0; for (int y0 = 0; y0 < Ly; ++y0) Ccol += a[sidx(x0, y0, Lx, Ly)]; q_col[x0] -= w2t2 * Ccol * Ccol; }
        }
    }
    out.Ds_cut_min_x = ((double)Lx / (double)Ly) * q_cut;
    for (int x0 = 0; x0 < Lx; ++x0) out.Ds_cut_min_x = std::min(out.Ds_cut_min_x, ((double)Lx / (double)Ly) * q_col[x0]);

    out.div_bare_x = 0.0; out.div_eq_x = 0.0;
    std::vector<double> Jmag(Ns), amag(Ns);
    double sJ2 = 0.0, sJ4 = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly), lxm = sidx(x - 1, y, Lx, Ly), lym = Ns + sidx(x, y - 1, Lx, Ly);
            out.div_bare_x = std::max(out.div_bare_x, std::abs((J_bare_x[i] - J_bare_x[lxm]) + (J_bare_x[Ns + i] - J_bare_x[lym])));
            out.div_eq_x   = std::max(out.div_eq_x,   std::abs((out.J_eq_x[i] - out.J_eq_x[lxm]) + (out.J_eq_x[Ns + i] - out.J_eq_x[lym])));
            double jx = 0.5*(out.J_eq_x[i] + out.J_eq_x[lxm]), jy = 0.5*(out.J_eq_x[Ns+i] + out.J_eq_x[lym]);
            double jm2 = jx*jx + jy*jy; Jmag[i] = std::sqrt(jm2); sJ2 += jm2; sJ4 += jm2*jm2;
            double ax = 0.5*(out.a_star_x[i] + out.a_star_x[lxm]), ay = 0.5*(out.a_star_x[Ns+i] + out.a_star_x[lym]);
            amag[i] = std::hypot(ax, ay);
        }
    out.ipr_J = (sJ2 > 1e-30) ? (Ns * sJ4 / (sJ2 * sJ2)) : 1.0;
    out.corr_J_Delta = pearson_corr(Jmag, bdg.Delta);
    out.corr_a_Delta = pearson_corr(amag, bdg.Delta);
    return out;
}

// ============================================================================
// Suite 5: Exact Real-Space Retarded Matsubara Eliashberg + Nonlocal Pairing
// ============================================================================
struct EliashOut {
    std::vector<double> Z;
    std::vector<cd> Phi;
    std::vector<double> J_bare, J_eq;
    double Ds_bare, Ds_phys, div_bare, div_eq, max_phase_freq_spread;
};

EliashOut solve_realspace_eliashberg(int Lx, int Ly, double t, double mu,
                                     const std::vector<double>& v_pot,
                                     const std::vector<double>& D_loc_mat,
                                     double g2, double T, int NM,
                                     double Ax = 1e-4, double tol = 1e-10, int max_iter = 220) {
    int Ns = Lx * Ly, N2 = 2 * Ns, Nb = 2 * Ns;
    std::vector<double> om(NM);
    for (int n = 0; n < NM; ++n) om[n] = (2 * n + 1) * PI * T;
    std::vector<double> KZ(Ns * NM * NM), KP(Ns * NM * NM);
    for (int r = 0; r < Ns; ++r) {
        const double* Dr = &D_loc_mat[r * (2 * NM)];
        for (int n = 0; n < NM; ++n)
            for (int m = 0; m < NM; ++m) {
                double dm = Dr[std::abs(n - m)], dp = Dr[n + m + 1];
                KZ[(r * NM + n) * NM + m] = g2 * T * (dm - dp);
                KP[(r * NM + n) * NM + m] = g2 * T * (dm + dp);
            }
    }
    auto eval_greens = [&](double A_cur, const std::vector<double>& Z, const std::vector<cd>& Phi,
                           std::vector<double>& g_loc, std::vector<cd>& f_loc, std::vector<double>& J_out) {
        g_loc.assign(NM * Ns, 0.0); f_loc.assign(NM * Ns, cd(0.0, 0.0)); J_out.assign(Nb, 0.0);
        cd ex = std::exp(cd(0.0, -A_cur));
        #pragma omp parallel
        {
            std::vector<double> J_loc(Nb, 0.0);
            std::vector<cd> M(N2 * N2), G(N2 * N2);
            #pragma omp for schedule(dynamic)
            for (int n = 0; n < NM; ++n) {
                std::fill(M.begin(), M.end(), cd(0.0, 0.0));
                for (int y = 0; y < Ly; ++y)
                    for (int x = 0; x < Lx; ++x) {
                        int i = sidx(x, y, Lx, Ly);
                        double dval = v_pot[i] - mu;
                        cd iwZ(0.0, om[n] * Z[n * Ns + i]);
                        M[i * N2 + i] = iwZ - dval;
                        M[(Ns + i) * N2 + (Ns + i)] = iwZ + dval;
                        M[i * N2 + (Ns + i)] = +Phi[n * Ns + i];
                        M[(Ns + i) * N2 + i] = +std::conj(Phi[n * Ns + i]);
                        int jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
                        M[i * N2 + jx] = +t * ex; M[jx * N2 + i] = +t * std::conj(ex);
                        M[i * N2 + jy] = +t;      M[jy * N2 + i] = +t;
                        M[(Ns + i) * N2 + (Ns + jx)] = -t * std::conj(ex); M[(Ns + jx) * N2 + (Ns + i)] = -t * ex;
                        M[(Ns + i) * N2 + (Ns + jy)] = -t;                 M[(Ns + jy) * N2 + (Ns + i)] = -t;
                    }
                invert_complex_matrix(N2, M, G);
                for (int i = 0; i < Ns; ++i) {
                    g_loc[n * Ns + i] = -std::imag(G[i * N2 + i]);
                    f_loc[n * Ns + i] = G[i * N2 + (Ns + i)];
                }
                if (A_cur != 0.0) {
                    for (int y = 0; y < Ly; ++y)
                        for (int x = 0; x < Lx; ++x) {
                            int i = sidx(x, y, Lx, Ly), jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
                            cd trx = cd(0.0, t) * ex * G[jx * N2 + i] - cd(0.0, t) * std::conj(ex) * G[i * N2 + jx]
                                   + cd(0.0, t) * std::conj(ex) * G[(Ns + jx) * N2 + (Ns + i)]
                                   - cd(0.0, t) * ex * G[(Ns + i) * N2 + (Ns + jx)];
                            cd try_ = cd(0.0, t) * (G[jy * N2 + i] - G[i * N2 + jy]
                                   + G[(Ns + jy) * N2 + (Ns + i)] - G[(Ns + i) * N2 + (Ns + jy)]);
                            J_loc[i] += -2.0 * T * std::real(trx);
                            J_loc[Ns + i] += -2.0 * T * std::real(try_);
                        }
                }
            }
            #pragma omp critical
            { for (int l = 0; l < Nb; ++l) J_out[l] += J_loc[l]; }
        }
    };

    std::vector<double> Z(NM * Ns, 1.3), g_loc, J_dummy;
    std::vector<cd> Phi(NM * Ns, cd(0.3, 0.0)), f_loc;
    auto run_diis = [&](double A_cur, bool complex_phi) {
        int dim = NM * Ns * (complex_phi ? 3 : 2);
        std::vector<std::vector<double>> xs, rs;
        for (int it = 0; it < max_iter; ++it) {
            eval_greens(A_cur, Z, Phi, g_loc, f_loc, J_dummy);
            std::vector<double> Znew(NM * Ns, 1.0);
            std::vector<cd> Pnew(NM * Ns, cd(0.0, 0.0));
            for (int r = 0; r < Ns; ++r) {
                const double* KZr = &KZ[r * NM * NM]; const double* KPr = &KP[r * NM * NM];
                for (int n = 0; n < NM; ++n) {
                    double aZ = 0.0; cd aP(0.0, 0.0);
                    for (int m = 0; m < NM; ++m) { aZ += KZr[n * NM + m] * g_loc[m * Ns + r]; aP += KPr[n * NM + m] * f_loc[m * Ns + r]; }
                    Znew[n * Ns + r] = 1.0 + aZ / om[n];
                    Pnew[n * Ns + r] = complex_phi ? aP : cd(std::real(aP), 0.0);
                }
            }
            std::vector<double> xk(dim), rk(dim);
            double diff = 0.0;
            for (int k = 0; k < NM * Ns; ++k) {
                double rZ = Znew[k] - Z[k], rPr = std::real(Pnew[k] - Phi[k]), rPi = std::imag(Pnew[k] - Phi[k]);
                diff = std::max({diff, std::abs(rZ), std::abs(rPr), std::abs(rPi)});
                xk[k] = Z[k]; rk[k] = rZ; xk[NM * Ns + k] = std::real(Phi[k]); rk[NM * Ns + k] = rPr;
                if (complex_phi) { xk[2 * NM * Ns + k] = std::imag(Phi[k]); rk[2 * NM * Ns + k] = rPi; }
            }
            if (diff < tol) { Z = Znew; Phi = Pnew; break; }
            if (!complex_phi && it < 4) {
                for (int k = 0; k < NM * Ns; ++k) { Z[k] = 0.65 * Znew[k] + 0.35 * Z[k]; Phi[k] = cd(std::max(0.0, 0.65 * std::real(Pnew[k]) + 0.35 * std::real(Phi[k])), 0.0); }
                continue;
            }
            xs.push_back(std::move(xk)); rs.push_back(std::move(rk));
            if ((int)xs.size() > 8) { xs.erase(xs.begin()); rs.erase(rs.begin()); }
            int m = (int)xs.size(); bool ok = false;
            std::vector<double> xnext(dim, 0.0);
            if (m >= 2) {
                std::vector<double> M((m + 1) * (m + 1), 1.0); M[(m + 1) * (m + 1) - 1] = 0.0;
                double trG = 0.0;
                for (int a = 0; a < m; ++a) {
                    for (int b = 0; b <= a; ++b) { double dot = 0.0; for (int i = 0; i < dim; ++i) dot += rs[a][i] * rs[b][i]; M[a * (m + 1) + b] = M[b * (m + 1) + a] = dot; }
                    trG += M[a * (m + 1) + a];
                }
                double reg = 1e-12 * std::max(trG / m, 1e-30);
                for (int a = 0; a < m; ++a) M[a * (m + 1) + a] += reg;
                std::vector<double> rhs(m + 1, 0.0), sol; rhs[m] = 1.0;
                if (solve_small_linear(m + 1, M, rhs, sol)) {
                    for (int a = 0; a < m; ++a) for (int i = 0; i < dim; ++i) xnext[i] += sol[a] * (xs[a][i] + 0.75 * rs[a][i]);
                    ok = true;
                }
            }
            if (!ok) for (int i = 0; i < dim; ++i) xnext[i] = xs.back()[i] + 0.65 * rs.back()[i];
            for (int k = 0; k < NM * Ns; ++k) {
                Z[k] = std::max(1.0, xnext[k]);
                Phi[k] = complex_phi ? cd(xnext[NM * Ns + k], xnext[2 * NM * Ns + k]) : cd(xnext[NM * Ns + k], 0.0);
            }
            cd sumP(0.0, 0.0); for (int r = 0; r < Ns; ++r) sumP += Phi[r];
            if (std::abs(sumP) > 1e-12) {
                cd rot = complex_phi ? (std::conj(sumP) / std::abs(sumP)) : cd(std::real(sumP) >= 0 ? 1.0 : -1.0, 0.0);
                for (int k = 0; k < NM * Ns; ++k) Phi[k] *= rot;
            }
        }
    };

    run_diis(0.0, false);
    std::vector<double> Z0 = Z, Jb_raw, Je_raw;
    std::vector<cd> Phi0 = Phi;
    eval_greens(Ax, Z0, Phi0, g_loc, f_loc, Jb_raw);
    run_diis(Ax, true);
    eval_greens(Ax, Z, Phi, g_loc, f_loc, Je_raw);

    EliashOut out; out.Z = Z0; out.Phi = Phi0;
    out.J_bare.resize(Nb); out.J_eq.resize(Nb);
    out.Ds_bare = 0.0; out.Ds_phys = 0.0;
    for (int l = 0; l < Nb; ++l) {
        out.J_bare[l] = Jb_raw[l] / Ax; out.J_eq[l] = Je_raw[l] / Ax;
        if (l < Ns) { out.Ds_bare -= out.J_bare[l]; out.Ds_phys -= out.J_eq[l]; }
    }
    out.Ds_bare /= Ns; out.Ds_phys /= Ns;
    out.div_bare = 0.0; out.div_eq = 0.0;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly), lxm = sidx(x - 1, y, Lx, Ly), lym = Ns + sidx(x, y - 1, Lx, Ly);
            out.div_bare = std::max(out.div_bare, std::abs((out.J_bare[i] - out.J_bare[lxm]) + (out.J_bare[Ns + i] - out.J_bare[lym])));
            out.div_eq   = std::max(out.div_eq,   std::abs((out.J_eq[i]   - out.J_eq[lxm])   + (out.J_eq[Ns + i]   - out.J_eq[lym])));
        }
    double max_th0 = 0.0, max_dth = 0.0, m0 = 0.0, m1 = 0.0;
    std::vector<double> th0(Ns), th1(Ns);
    for (int r = 0; r < Ns; ++r) { th0[r] = std::arg(Phi[r]) / Ax; th1[r] = std::arg(Phi[Ns + r]) / Ax; m0 += th0[r]; m1 += th1[r]; }
    m0 /= Ns; m1 /= Ns;
    for (int r = 0; r < Ns; ++r) { max_th0 = std::max(max_th0, std::abs(th0[r] - m0)); max_dth = std::max(max_dth, std::abs((th1[r] - m1) - (th0[r] - m0))); }
    out.max_phase_freq_spread = (max_th0 > 1e-12) ? (max_dth / max_th0) : 0.0;
    return out;
}

struct NonlocalOut { double Ds_bare, Ds_phys, div_bare, div_eq; };

NonlocalOut solve_nonlocal_bdg(int Lx, int Ly, double t, double mu,
                               const std::vector<double>& v_pot,
                               const std::vector<double>& Vmat, double T, double Ax = 1e-4) {
    int Ns = Lx * Ly, N2 = 2 * Ns, Nb = 2 * Ns;
    double beta = 1.0 / T;
    auto run_nl = [&](double A_cur, std::vector<cd>& Dmat, std::vector<double>& J_out, bool fixed_D) {
        std::vector<cd> H(N2 * N2, cd(0.0, 0.0));
        cd ex = std::exp(cd(0.0, -A_cur));
        for (int y = 0; y < Ly; ++y)
            for (int x = 0; x < Lx; ++x) {
                int i = sidx(x, y, Lx, Ly); double dval = v_pot[i] - mu;
                H[i * N2 + i] = dval; H[(Ns + i) * N2 + (Ns + i)] = -dval;
                int jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
                H[i * N2 + jx] = -t * ex; H[jx * N2 + i] = -t * std::conj(ex);
                H[i * N2 + jy] = -t;      H[jy * N2 + i] = -t;
                H[(Ns + i) * N2 + (Ns + jx)] = +t * std::conj(ex); H[(Ns + jx) * N2 + (Ns + i)] = +t * ex;
                H[(Ns + i) * N2 + (Ns + jy)] = +t;                 H[(Ns + jy) * N2 + (Ns + i)] = +t;
            }
        std::vector<double> evals; std::vector<cd> Zt;
        std::vector<std::vector<double>> xs, rs;
        int max_it = fixed_D ? 1 : 350;
        for (int it = 0; it < max_it; ++it) {
            for (int i = 0; i < Ns; ++i) for (int j = 0; j < Ns; ++j) {
                H[i * N2 + (Ns + j)] = -Dmat[i * Ns + j]; H[(Ns + i) * N2 + j] = -std::conj(Dmat[j * Ns + i]);
            }
            herm_eigh_T(N2, H, evals, Zt);
            std::vector<double> f(N2);
            for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); }
            if (fixed_D) break;
            std::vector<cd> F(Ns * Ns, cd(0.0, 0.0));
            for (int nu = 0; nu < N2; ++nu) {
                double fn = f[nu]; if (fn < 1e-17) continue;
                const cd* U = &Zt[nu * N2]; const cd* V = &Zt[nu * N2 + Ns];
                for (int i = 0; i < Ns; ++i) { cd fi = fn * U[i]; for (int j = 0; j < Ns; ++j) F[i * Ns + j] += fi * std::conj(V[j]); }
            }
            std::vector<cd> Dnew(Ns * Ns);
            for (int i = 0; i < Ns; ++i) for (int j = 0; j < Ns; ++j) {
                int id = i * Ns + j;
                Dnew[id] = Vmat[id] * 0.5 * (F[i * Ns + j] + F[j * Ns + i]);
            }
            // Compress DIIS strictly to active nonzero pairing bonds (|Vmat| > 1e-15) for fast exact convergence
            std::vector<int> act;
            act.reserve(Ns * Ns);
            for (int id = 0; id < Ns * Ns; ++id) if (std::abs(Vmat[id]) > 1e-15) act.push_back(id);
            int adim = 2 * (int)act.size();
            std::vector<double> xk(adim), rk(adim);
            double diff = 0.0;
            for (int p = 0; p < (int)act.size(); ++p) {
                int id = act[p];
                cd r = Dnew[id] - Dmat[id]; diff = std::max(diff, std::abs(r));
                xk[p] = Dmat[id].real(); xk[act.size() + p] = Dmat[id].imag();
                rk[p] = r.real(); rk[act.size() + p] = r.imag();
            }
            if (diff < 1e-12) { Dmat = Dnew; break; }
            if (A_cur == 0.0 && it < 8) {
                for (int p = 0; p < (int)act.size(); ++p) {
                    int id = act[p];
                    Dmat[id] = cd(std::max(0.0, 0.7 * Dnew[id].real() + 0.3 * Dmat[id].real()), 0.0);
                }
                continue;
            }
            xs.push_back(std::move(xk)); rs.push_back(std::move(rk));
            if ((int)xs.size() > 10) { xs.erase(xs.begin()); rs.erase(rs.begin()); }
            int k = (int)xs.size(); bool ok = false; std::vector<double> xnext(adim, 0.0);
            if (k >= 2) {
                std::vector<double> M((k + 1) * (k + 1), 1.0); M[(k + 1) * (k + 1) - 1] = 0.0;
                double trG = 0.0;
                for (int a = 0; a < k; ++a) {
                    for (int b = 0; b <= a; ++b) { double dot = 0.0; for (int q = 0; q < adim; ++q) dot += rs[a][q] * rs[b][q]; M[a * (k + 1) + b] = M[b * (k + 1) + a] = dot; }
                    trG += M[a * (k + 1) + a];
                }
                double reg = 1e-13 * std::max(trG / k, 1e-30);
                for (int a = 0; a < k; ++a) M[a * (k + 1) + a] += reg;
                std::vector<double> rhs(k + 1, 0.0), sol; rhs[k] = 1.0;
                if (solve_small_linear(k + 1, M, rhs, sol)) {
                    for (int a = 0; a < k; ++a) for (int q = 0; q < adim; ++q) xnext[q] += sol[a] * (xs[a][q] + 0.8 * rs[a][q]);
                    ok = true;
                }
            }
            if (!ok) for (int q = 0; q < adim; ++q) xnext[q] = xs.back()[q] + 0.7 * rs.back()[q];
            Dmat.assign(Ns * Ns, cd(0.0, 0.0));
            for (int p = 0; p < (int)act.size(); ++p) Dmat[act[p]] = cd(xnext[p], xnext[act.size() + p]);
            cd sD(0,0);
            for (int i = 0; i < Ns; ++i) sD += Dmat[i * Ns + i];
            if (std::abs(sD) > 1e-12) { cd rot = std::conj(sD) / std::abs(sD); for (int p = 0; p < (int)act.size(); ++p) Dmat[act[p]] *= rot; }
        }
        for (int i = 0; i < Ns; ++i) for (int j = 0; j < Ns; ++j) {
            H[i * N2 + (Ns + j)] = -Dmat[i * Ns + j]; H[(Ns + i) * N2 + j] = -std::conj(Dmat[j * Ns + i]);
        }
        herm_eigh_T(N2, H, evals, Zt);
        std::vector<double> f(N2);
        for (int nu = 0; nu < N2; ++nu) { double x = std::clamp(beta * evals[nu], -500.0, 500.0); f[nu] = 1.0 / (std::exp(x) + 1.0); }
        J_out.assign(Nb, 0.0);
        for (int y = 0; y < Ly; ++y)
            for (int x = 0; x < Lx; ++x) {
                int i = sidx(x, y, Lx, Ly), jx = sidx(x + 1, y, Lx, Ly), jy = sidx(x, y + 1, Lx, Ly);
                cd rUx(0,0), rVx(0,0), rUy(0,0), rVy(0,0);
                for (int nu = 0; nu < N2; ++nu) {
                    const cd* U = &Zt[nu * N2]; const cd* V = &Zt[nu * N2 + Ns];
                    rUx += U[jx]*std::conj(U[i])*f[nu]; rVx += V[jx]*std::conj(V[i])*f[nu];
                    rUy += U[jy]*std::conj(U[i])*f[nu]; rVy += V[jy]*std::conj(V[i])*f[nu];
                }
                J_out[i]      = -2.0 * std::real(cd(0.0, t)*ex*rUx + cd(0.0, t)*std::conj(ex)*rVx);
                J_out[Ns + i] = -2.0 * std::real(cd(0.0, t)*rUy    + cd(0.0, t)*rVy);
            }
    };
    std::vector<cd> D0(Ns * Ns, cd(0.0, 0.0));
    for (int i = 0; i < Ns; ++i) D0[i * Ns + i] = 0.3;
    std::vector<double> Jdum, Jb, Je;
    run_nl(0.0, D0, Jdum, false);
    std::vector<cd> DA = D0;
    run_nl(Ax, D0, Jb, true);
    run_nl(Ax, DA, Je, false);
    NonlocalOut out{0, 0, 0, 0};
    for (int l = 0; l < Nb; ++l) { Jb[l] /= Ax; Je[l] /= Ax; }
    for (int i = 0; i < Ns; ++i) { out.Ds_bare -= Jb[i]; out.Ds_phys -= Je[i]; }
    out.Ds_bare /= Ns; out.Ds_phys /= Ns;
    for (int y = 0; y < Ly; ++y)
        for (int x = 0; x < Lx; ++x) {
            int i = sidx(x, y, Lx, Ly), lxm = sidx(x - 1, y, Lx, Ly), lym = Ns + sidx(x, y - 1, Lx, Ly);
            out.div_bare = std::max(out.div_bare, std::abs((Jb[i] - Jb[lxm]) + (Jb[Ns + i] - Jb[lym])));
            out.div_eq   = std::max(out.div_eq,   std::abs((Je[i] - Je[lxm]) + (Je[Ns + i] - Je[lym])));
        }
    return out;
}

// ============================================================================
// MAIN: EXECUTE ALL 6 SUITES + STRICT AUTOMATED PASS/FAIL GATES
// ============================================================================
int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    double t_all = omp_get_wtime();
    int n_pass = 0, n_fail = 0;
    auto check = [&](bool cond, const char* msg) {
        if (cond) { ++n_pass; std::printf("  [PASS] %s\n", msg); }
        else      { ++n_fail; std::printf("  [FAIL] %s\n", msg); }
    };

    std::printf("================================================================================\n");
    std::printf("PC-015500 INDEPENDENT VERIFICATION SUITE (6 SUITES, C++17 + OpenMP)\n");
    std::printf("OpenMP threads = %d\n", omp_get_max_threads());
    std::printf("================================================================================\n");

    // ------------------------------------------------------------------------
    // SUITE 1: EXACT WARD IDENTITIES, SCHUR COMPLEMENT, FINITE TWIST & BOUNDS
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 1: EXACT GAUGE-INVARIANT RESPONSE & THEOREMS 1-2 (L=8) ===\n");
    {
        int L = 8, Ns = L * L, Nb = 2 * Ns, N2 = 2 * Ns;
        std::mt19937_64 rng(42);
        std::normal_distribution<double> nd(0.0, 1.5);
        std::vector<double> vp(Ns), U_eff(Ns, 0.8);
        for (int i = 0; i < Ns; ++i) vp[i] = nd(rng);
        struct P { int cx, cy; double amp, xi; };
        for (auto p : std::vector<P>{{1,2,3.2,1.1},{5,2,2.8,1.0},{3,6,3.5,1.2}})
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x) {
                    double dx = std::min(std::abs(x - p.cx), L - std::abs(x - p.cx));
                    double dy = std::min(std::abs(y - p.cy), L - std::abs(y - p.cy));
                    U_eff[sidx(x, y, L, L)] += p.amp * std::exp(-2.0 * std::hypot(dx, dy) / p.xi);
                }
        double T = 0.05;
        auto bdg0 = solve_bdg_real(L, L, 1.0, -0.5, vp, U_eff, T, 1e-13, 300);

        // Build full Nb x Nb K_bare, Nb x Ns B_mat, Ns x Ns L_mat for exact Ward & Thomson checks
        std::vector<int> bi(Nb), bj(Nb);
        for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
            int i = sidx(x, y, L, L);
            bi[i] = i; bj[i] = sidx(x + 1, y, L, L); bi[Ns + i] = i; bj[Ns + i] = sidx(x, y + 1, L, L);
        }
        double beta = 1.0 / T;
        std::vector<double> f(N2);
        for (int nu = 0; nu < N2; ++nu) f[nu] = 1.0 / (std::exp(std::clamp(beta * bdg0.evals[nu], -500.0, 500.0)) + 1.0);
        std::vector<double> K_bare(Nb * Nb, 0.0), B_mat(Nb * Ns, 0.0), L_mat(Ns * Ns, 0.0);
        for (int nu = 0; nu < N2; ++nu) {
            const double* U = &bdg0.Zt[nu * N2]; const double* V = &bdg0.Zt[nu * N2 + Ns];
            for (int l = 0; l < Nb; ++l) K_bare[l * Nb + l] += 2.0 * f[nu] * (U[bi[l]] * U[bj[l]] - V[bi[l]] * V[bj[l]]);
        }
        for (int i = 0; i < Ns; ++i) L_mat[i * Ns + i] = 2.0 * bdg0.Delta[i] * bdg0.Delta[i] / U_eff[i];
        std::vector<double> a(Nb), p(Ns);
        for (int nu = 0; nu < N2; ++nu) {
            const double* Unu = &bdg0.Zt[nu * N2]; const double* Vnu = &bdg0.Zt[nu * N2 + Ns];
            for (int mu = nu + 1; mu < N2; ++mu) {
                double dE = bdg0.evals[nu] - bdg0.evals[mu];
                double w = (std::abs(dE) < 1e-11) ? (beta * f[nu] * (1.0 - f[nu])) : (-(f[nu] - f[mu]) / dE);
                if (w < 1e-18) continue;
                double w2 = 2.0 * w;
                const double* Umu = &bdg0.Zt[mu * N2]; const double* Vmu = &bdg0.Zt[mu * N2 + Ns];
                for (int l = 0; l < Nb; ++l) a[l] = (Unu[bi[l]]*Umu[bj[l]] - Unu[bj[l]]*Umu[bi[l]]) + (Vnu[bi[l]]*Vmu[bj[l]] - Vnu[bj[l]]*Vmu[bi[l]]);
                for (int i = 0; i < Ns; ++i) p[i] = bdg0.Delta[i] * (Unu[i]*Vmu[i] - Vnu[i]*Umu[i]);
                for (int l = 0; l < Nb; ++l) {
                    for (int lp = 0; lp < Nb; ++lp) K_bare[l * Nb + lp] -= w2 * a[l] * a[lp];
                    for (int i = 0; i < Ns; ++i) B_mat[l * Ns + i] += w2 * a[l] * p[i];
                }
                for (int i = 0; i < Ns; ++i) for (int j = 0; j < Ns; ++j) L_mat[i * Ns + j] -= w2 * p[i] * p[j];
            }
        }
        double errB = 0.0, errL = 0.0, errG = 0.0;
        for (int l = 0; l < Nb; ++l) for (int i = 0; i < Ns; ++i) {
            double kd = 0.0;
            for (int lp = 0; lp < Nb; ++lp) { if (bj[lp] == i) kd += K_bare[l*Nb+lp]; if (bi[lp] == i) kd -= K_bare[l*Nb+lp]; }
            errB = std::max(errB, std::abs(B_mat[l*Ns+i] + 0.5 * kd));
        }
        for (int i = 0; i < Ns; ++i) {
            double rs = 0.0;
            for (int j = 0; j < Ns; ++j) {
                rs += L_mat[i*Ns+j];
                double db = 0.0;
                for (int l = 0; l < Nb; ++l) { if (bj[l] == i) db += B_mat[l*Ns+j]; if (bi[l] == i) db -= B_mat[l*Ns+j]; }
                errL = std::max(errL, std::abs(L_mat[i*Ns+j] + 0.5 * db));
            }
            errG = std::max(errG, std::abs(rs));
        }
        auto st = compute_stiffness_fast(L, L, 1.0, U_eff, T, bdg0);
        // Exact finite-twist verification at Ax = +/- 1e-4
        double Ax = 1e-4;
        auto rp = solve_bdg_complex(L, L, 1.0, -0.5, vp, U_eff, T, +Ax, 0.0, bdg0.Delta, 1e-13);
        auto rm = solve_bdg_complex(L, L, 1.0, -0.5, vp, U_eff, T, -Ax, 0.0, bdg0.Delta, 1e-13);
        double Ds_fd_O = (rp.Omega + rm.Omega - 2.0 * bdg0.Omega) / (Ns * Ax * Ax);
        double Jxp = 0.0, Jxm = 0.0;
        for (int i = 0; i < Ns; ++i) { Jxp += rp.J[i]; Jxm += rm.J[i]; }
        double Ds_fd_J = -(Jxp - Jxm) / (2.0 * Ns * Ax);
        double maxJdiff = 0.0, maxThdiff = 0.0, maxAmp = 0.0;
        for (int l = 0; l < Nb; ++l) maxJdiff = std::max(maxJdiff, std::abs((rp.J[l] - rm.J[l]) / (2.0 * Ax) - st.J_eq_x[l]));
        std::vector<double> tfd(Ns); double m_tfd = 0.0, m_tl = 0.0;
        for (int i = 0; i < Ns; ++i) {
            tfd[i] = (std::arg(rp.Delta[i]) - std::arg(rm.Delta[i])) / (2.0 * Ax);
            m_tfd += tfd[i]; m_tl += st.theta_x[i];
            maxAmp = std::max(maxAmp, std::abs(std::abs(rp.Delta[i]) - bdg0.Delta[i]) / Ax);
        }
        m_tfd /= Ns; m_tl /= Ns;
        for (int i = 0; i < Ns; ++i) maxThdiff = std::max(maxThdiff, std::abs((tfd[i] - m_tfd) - (st.theta_x[i] - m_tl)));

        // Exact Thomson dual lower bound & Dirichlet upper bound on positive-definite local network K_loc = diag(kappa_b) > 0:
        std::vector<double> kappa_loc(Nb);
        for (int i = 0; i < Ns; ++i) {
            kappa_loc[i] = std::max(1e-10, -st.J_bare_x[i]);
            // compute y-bond bare stiffness proxy from K_bare row sum over y-bonds
            double ky = 0.0;
            for (int lp = Ns; lp < Nb; ++lp) ky += K_bare[(Ns + i) * Nb + lp];
            kappa_loc[Ns + i] = std::max(1e-10, ky);
        }
        std::vector<double> Jk_eq;
        double Ds_kirch = solve_kirchhoff_cg(L, L, kappa_loc, &Jk_eq, nullptr);
        // Local Thomson lower bound from horizontal parallel paths (arithmetic mean of row harmonic means):
        double Ds_thomson_loc_lb = 0.0;
        for (int y = 0; y < L; ++y) {
            double r_inv = 0.0;
            for (int x = 0; x < L; ++x) r_inv += 1.0 / kappa_loc[sidx(x, y, L, L)];
            Ds_thomson_loc_lb += (double)L / r_inv;
        }
        Ds_thomson_loc_lb /= L;
        // Local Thomson exact dual value evaluated on the divergence-free equilibrium current Jk_eq:
        double thom_quad = 0.0, flux_x = 0.0;
        for (int i = 0; i < Ns; ++i) flux_x += -Jk_eq[i]; // = Ns * Ds_kirch
        for (int l = 0; l < Nb; ++l) thom_quad += (Jk_eq[l] * Jk_eq[l]) / kappa_loc[l];
        double Ds_thomson_loc_exact = (flux_x * flux_x) / (Ns * thom_quad);
        // Local Dirichlet 1D series upper bound (harmonic mean of column arithmetic means):
        double inv_col = 0.0;
        for (int x = 0; x < L; ++x) {
            double cm = 0.0;
            for (int y = 0; y < L; ++y) cm += kappa_loc[sidx(x, y, L, L)];
            inv_col += 1.0 / (cm / L);
        }
        double Ds_dirichlet_loc_ub = (double)L / inv_col;
        double Ds_loc_mean = 0.0;
        for (int i = 0; i < Ns; ++i) Ds_loc_mean += kappa_loc[i];
        Ds_loc_mean /= Ns;

        std::vector<double> Kev, KZt;
        sym_eigh_T(Nb, K_bare, Kev, KZt);

        std::printf("  Ward ||B + 1/2 K D||_inf = %.2e | ||L - 1/4 D^T K D||_inf = %.2e | ||L 1||_inf = %.2e\n", errB, errL, errG);
        std::printf("  Hodge check: min_eval(K_bare, curl/flux sector) = %.6f | min_nonzero_eval(L, phase sector) = %.6f | coboundary_err = %.2e\n",
                    Kev[0], st.min_L_pos, st.coboundary_err);
        std::printf("  Ds_bare = %.10f | Ds_phys = %.10f | suppress = %.2f%%\n", st.Ds_bare_x, st.Ds_phys_x, 100.0*(1.0 - st.Ds_phys_x/st.Ds_bare_x));
        std::printf("  Finite-twist: Ds_fd_O = %.10f (err=%.2e) | Ds_fd_J = %.10f (err=%.2e)\n",
                    Ds_fd_O, std::abs(Ds_fd_O - st.Ds_phys_x), Ds_fd_J, std::abs(Ds_fd_J - st.Ds_phys_x));
        std::printf("  max|J_fd - J_eq| = %.2e | max|th_fd - th*| = %.2e | max|d|D||/A = %.2e (O(A))\n", maxJdiff, maxThdiff, maxAmp);
        std::printf("  div_bare = %.2e | div_eq = %.2e\n", st.div_bare_x, st.div_eq_x);
        std::printf("  Nonlocal Dirichlet bounds: Ds_phys=%.8f <= Ds_bare=%.8f and Ds_phys=%.8f <= Cut_UB=%.8f\n",
                    st.Ds_phys_x, st.Ds_bare_x, st.Ds_phys_x, st.Ds_cut_min_x);
        std::printf("  Local SPD network bounds:  Thomson_LB=%.8f <= Ds_Kirch=%.8f == Thomson_ex=%.8f <= Series_UB=%.8f <= Mean=%.8f\n",
                    Ds_thomson_loc_lb, Ds_kirch, Ds_thomson_loc_exact, Ds_dirichlet_loc_ub, Ds_loc_mean);

        check(errB < 1e-13 && errL < 1e-13 && errG < 1e-13, "Theorem 1 Ward identities & Goldstone mode to < 1e-13");
        check(st.div_eq_x < 1e-12 && st.div_bare_x > 1e-3, "Exact local current conservation div J_eq < 1e-12 vs div J_bare > 1e-3");
        check(std::abs(Ds_fd_J - st.Ds_phys_x) < 1e-7 && std::abs(Ds_fd_O - st.Ds_phys_x) < 1e-5, "Schur complement matches exact nonlinear finite-twist BdG");
        check(maxJdiff < 1e-6 && maxThdiff < 1e-4 && maxAmp < 1e-3, "Bond currents, relaxed phases, and O(A^2) amplitude decoupling match");
        check(st.min_L_pos > 0.0 && st.Ds_phys_x <= st.Ds_cut_min_x + 1e-12 && st.coboundary_err < 1e-13 &&
              Ds_thomson_loc_lb <= Ds_kirch + 1e-12 && std::abs(Ds_thomson_loc_exact - Ds_kirch) < 1e-11 &&
              Ds_kirch <= Ds_dirichlet_loc_ub + 1e-12 && Ds_dirichlet_loc_ub <= Ds_loc_mean + 1e-12,
              "Theorem 2 exact nonlocal Dirichlet cut bound (L >= 0) & SPD local Thomson/Dirichlet hierarchy");
        std::printf("  [Suite 1 elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    // ------------------------------------------------------------------------
    // SUITE 2: EXACT FULL-NEWTON BOSON HARTREE LOCALIZATION SPECTRUM (L=12)
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 2: SELF-CONSISTENT HARRIS-DISORDERED BOSON LOCALIZATION (L=12, c^2=0.8, s=0.1, u=2.0, T_B=0.10) ===\n");
    std::printf("  W_s   iters   max_res     e_0      e_1     e_mid    xi_0    xi_1   xi_hi   D_min    D_max   Dmax/Dmin\n");
    {
        int L = 12, Ns = L * L;
        double max_res_all = 0.0, xi0_clean = 0.0, xi0_strong = 0.0;
        for (double Ws : {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}) {
            std::mt19937_64 rng(2026 + (int)(Ws * 100));
            std::normal_distribution<double> nd(0.0, Ws);
            std::vector<double> ds(Ns);
            for (int i = 0; i < Ns; ++i) ds[i] = nd(rng);
            auto bs = solve_boson_newton(L, L, 0.8, 0.1, ds, 2.0, 1.0, 0.10);
            max_res_all = std::max(max_res_all, bs.res);
            if (Ws == 0.0) xi0_clean = bs.xi[0];
            if (Ws == 3.0) xi0_strong = bs.xi[0];
            double dmin = *std::min_element(bs.D_stat.begin(), bs.D_stat.end());
            double dmax = *std::max_element(bs.D_stat.begin(), bs.D_stat.end());
            std::printf("  %4.1f   %3d   %.2e   %.5f  %.5f  %6.3f   %5.2f   %5.2f   %5.2f   %.4f  %7.4f   %7.2f\n",
                        Ws, bs.iters, bs.res, bs.evals[0], bs.evals[1], bs.evals[Ns/2],
                        bs.xi[0], bs.xi[1], bs.xi[Ns/2], dmin, dmax, dmax / dmin);
        }
        check(max_res_all < 1e-10, "Full-Newton self-consistent boson Hartree converges to < 1e-10 across all W_s");
        check(xi0_strong < 0.5 * xi0_clean && xi0_strong < 2.5, "Strong spatial localization of lowest boson mode (xi_0 < 0.5 xi_clean << L) confirmed");
        std::printf("  [Suite 2 elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    // ------------------------------------------------------------------------
    // SUITE 3: SINGLE-MODE DIPOLE & TWO-PUDDLE WEAK-LINK / BRIDGE ANATOMY (THEOREM 3)
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 3A: SINGLE LOCALIZED BOSON MODE ON L=12 (v=0, U_bg=2.2, T=0.18) ===\n");
    {
        int L = 12, Ns = L * L, mid = L / 2;
        std::vector<double> v0(Ns, 0.0), U_bg_vec(Ns, 2.2);
        double U_bg = 2.2, T = 0.18, g2 = 2.0, xi1 = 1.6;
        auto bdg_bg = solve_bdg_real(L, L, 1.0, -0.5, v0, U_bg_vec, T, 1e-11);
        auto st_bg = compute_stiffness_fast(L, L, 1.0, U_bg_vec, T, bdg_bg);
        std::printf("  Uniform background: Delta_bg=%.4f, Ds_bare=Ds_phys=%.6f\n", bdg_bg.Delta[0], st_bg.Ds_phys_x);

        std::vector<double> phi2(Ns, 0.0); double norm = 0.0;
        for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
            double dx = std::min(std::abs(x - mid), L - std::abs(x - mid));
            double dy = std::min(std::abs(y - mid), L - std::abs(y - mid));
            double v = std::exp(-2.0 * std::hypot(dx, dy) / xi1);
            phi2[sidx(x, y, L, L)] = v; norm += v;
        }
        for (double& v : phi2) v /= norm;

        std::printf("  [3A-1] Energy sweep (xi_1=1.6, g^2=2.0):\n");
        std::printf("   e_1   U_peak  Delta_core  Ds_bare    Ds_phys   dDs_bare   dDs_phys   Jcore/Jbg  Jside/Jbg  Jfore/Jbg  a_core/a_bg\n");
        std::vector<double> e_list = {2.0, 1.0, 0.5, 0.25, 0.12, 0.06};
        std::vector<std::string> lines(e_list.size());
        double Jc_050 = 0.0, Js_050 = 0.0, Jf_050 = 0.0, ac_050 = 0.0, Jc_006 = 1.0;
        #pragma omp parallel for schedule(dynamic)
        for (int idx_e = 0; idx_e < (int)e_list.size(); ++idx_e) {
            double e1 = e_list[idx_e];
            std::vector<double> U(Ns);
            for (int i = 0; i < Ns; ++i) U[i] = U_bg + (g2 / e1) * phi2[i];
            auto bdg = solve_bdg_real(L, L, 1.0, -0.5, v0, U, T, 1e-11);
            auto st = compute_stiffness_fast(L, L, 1.0, U, T, bdg);
            int ic = sidx(mid, mid, L, L), iside = sidx(mid, mid + 3, L, L), ifore = sidx(mid + 3, mid, L, L), ibg = sidx(0, 0, L, L);
            double Jc = 0.5 * (-st.J_eq_x[ic] - st.J_eq_x[sidx(mid - 1, mid, L, L)]);
            double Js = 0.5 * (-st.J_eq_x[iside] - st.J_eq_x[sidx(mid - 1, mid + 3, L, L)]);
            double Jf = 0.5 * (-st.J_eq_x[ifore] - st.J_eq_x[sidx(mid + 2, mid, L, L)]);
            double Jb = -st.J_eq_x[ibg];
            double ac = 0.5 * (st.a_star_x[ic] + st.a_star_x[sidx(mid - 1, mid, L, L)]);
            double ab = st.a_star_x[ibg];
            if (idx_e == 2) { Jc_050 = Jc/Jb; Js_050 = Js/Jb; Jf_050 = Jf/Jb; ac_050 = ac/ab; }
            if (idx_e == 5) { Jc_006 = Jc/Jb; }
            char buf[256];
            std::snprintf(buf, sizeof(buf),
                "  %5.2f  %6.2f    %7.4f   %.6f   %.6f  %+8.5f  %+8.5f    %6.3f     %6.3f     %6.3f      %6.3f",
                e1, U[ic], bdg.Delta[ic], st.Ds_bare_x, st.Ds_phys_x,
                st.Ds_bare_x - st_bg.Ds_bare_x, st.Ds_phys_x - st_bg.Ds_phys_x,
                Jc/Jb, Js/Jb, Jf/Jb, ac/ab);
            lines[idx_e] = buf;
        }
        for (auto& s : lines) std::printf("%s\n", s.c_str());

        std::printf("  [3A-2] Extent sweep (fixed e_1=0.25, g^2=2.0, normalized sum |phi_1|^2=1):\n");
        std::printf("   xi_1  U_peak  Delta_core  Ds_bare    Ds_phys   dDs_bare   dDs_phys   Jcore/Jbg  a_core/a_bg\n");
        std::vector<double> xi_list = {0.6, 1.0, 1.5, 2.2, 3.0, 4.0};
        std::vector<std::string> xlines(xi_list.size());
        std::vector<double> dDs_xi(xi_list.size()), Jc_xi(xi_list.size()), ac_xi(xi_list.size());
        #pragma omp parallel for schedule(dynamic)
        for (int ix = 0; ix < (int)xi_list.size(); ++ix) {
            double xi = xi_list[ix];
            std::vector<double> p2(Ns, 0.0); double nrm = 0.0;
            for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
                double dx = std::min(std::abs(x - mid), L - std::abs(x - mid));
                double dy = std::min(std::abs(y - mid), L - std::abs(y - mid));
                double v = std::exp(-2.0 * std::hypot(dx, dy) / xi);
                p2[sidx(x, y, L, L)] = v; nrm += v;
            }
            std::vector<double> U(Ns);
            for (int i = 0; i < Ns; ++i) U[i] = U_bg + (g2 / 0.25) * (p2[i] / nrm);
            auto bdg = solve_bdg_real(L, L, 1.0, -0.5, v0, U, T, 1e-11);
            auto st = compute_stiffness_fast(L, L, 1.0, U, T, bdg);
            int ic = sidx(mid, mid, L, L), ibg = sidx(0, 0, L, L);
            double Jc = 0.5 * (-st.J_eq_x[ic] - st.J_eq_x[sidx(mid - 1, mid, L, L)]), Jb = -st.J_eq_x[ibg];
            double ac = 0.5 * (st.a_star_x[ic] + st.a_star_x[sidx(mid - 1, mid, L, L)]), ab = st.a_star_x[ibg];
            dDs_xi[ix] = st.Ds_phys_x - st_bg.Ds_phys_x;
            Jc_xi[ix] = Jc / Jb; ac_xi[ix] = ac / ab;
            char buf[256];
            std::snprintf(buf, sizeof(buf),
                "  %5.2f  %6.2f    %7.4f   %.6f   %.6f  %+8.5f  %+8.5f    %6.3f      %6.3f",
                xi, U[ic], bdg.Delta[ic], st.Ds_bare_x, st.Ds_phys_x,
                st.Ds_bare_x - st_bg.Ds_bare_x, dDs_xi[ix], Jc_xi[ix], ac_xi[ix]);
            xlines[ix] = buf;
        }
        for (auto& s : xlines) std::printf("%s\n", s.c_str());
        check(Jc_050 > 1.08 && Jf_050 > 1.02 && Js_050 < 0.992 && ac_050 < 0.92 && Jc_006 < 1.0,
              "Single-mode 2D dipolar focusing (e_1=0.50: core+, fore+, side-, phase-) & ultra-soft bipolaron turnover (e_1=0.06)");
        check(Jc_xi[2] > Jc_xi[0] && Jc_xi[2] > Jc_xi[5] && ac_xi[3] < ac_xi[0] && ac_xi[3] < ac_xi[5] && dDs_xi[5] > dDs_xi[0],
              "Non-monotonic dipolar focusing/expulsion peak at xi_1* ~ 1.5-2.2 & Jensen recovery of bulk dDs_phys with extent");
        std::printf("  [Suite 3A elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    std::printf("\n=== SUITE 3B: INTER-PUDDLE SEPARATION SCALING & CORE vs BRIDGE LEVERAGE (v_rms=1.2, 8 seeds) ===\n");
    {
        std::printf("  [3B-1] Separation R = Lx scaling (Lx x 8, U_bg=1.4, T=0.08, amp=2.6, xi=1.4):\n");
        std::printf("   R(Lx)  D_core   D_mid    Ds_bare_x   Ds_phys_x   relax%%   Ds_cut_ub   Ds_Kirch   Ds_phys_y\n");
        double Ds_R6 = 0.0, Ds_R16 = 0.0; bool all_cut_ok = true;
        for (int Lx : {6, 8, 10, 12, 14, 16}) {
            int Ly = 8, Nloc = Lx * Ly, n_s = 8;
            double s_dc=0, s_dm=0, s_b=0, s_p=0, s_cut=0, s_k=0, s_py=0;
            bool loc_cut_ok = true;
            #pragma omp parallel for reduction(+:s_dc,s_dm,s_b,s_p,s_cut,s_k,s_py) reduction(&&:loc_cut_ok) schedule(dynamic)
            for (int sd = 0; sd < n_s; ++sd) {
                std::mt19937_64 rng(4000 + sd * 131 + Lx * 19);
                std::normal_distribution<double> nd(0.0, 1.2);
                std::vector<double> vp(Nloc), U(Nloc, 1.4);
                for (int i = 0; i < Nloc; ++i) vp[i] = nd(rng);
                for (int y = 0; y < Ly; ++y) for (int x = 0; x < Lx; ++x) {
                    double dx = std::min(std::abs(x - Lx / 2), Lx - std::abs(x - Lx / 2));
                    double dy = std::min(std::abs(y - Ly / 2), Ly - std::abs(y - Ly / 2));
                    U[sidx(x, y, Lx, Ly)] += 2.6 * std::exp(-2.0 * std::hypot(dx, dy) / 1.4);
                }
                auto bdg = solve_bdg_real(Lx, Ly, 1.0, -0.5, vp, U, 0.08, 1e-11);
                auto st = compute_stiffness_fast(Lx, Ly, 1.0, U, 0.08, bdg);
                if (st.Ds_cut_min_x < st.Ds_phys_x - 1e-10 || st.coboundary_err > 1e-12) loc_cut_ok = false;
                s_dc += bdg.Delta[sidx(Lx/2, Ly/2, Lx, Ly)]; s_dm += bdg.Delta[sidx(0, Ly/2, Lx, Ly)];
                s_b += st.Ds_bare_x; s_p += st.Ds_phys_x; s_cut += st.Ds_cut_min_x; s_k += st.Ds_kirchhoff_x; s_py += st.Ds_phys_y;
            }
            all_cut_ok = all_cut_ok && loc_cut_ok;
            s_dc/=n_s; s_dm/=n_s; s_b/=n_s; s_p/=n_s; s_cut/=n_s; s_k/=n_s; s_py/=n_s;
            if (Lx == 6) Ds_R6 = s_p; if (Lx == 16) Ds_R16 = s_p;
            std::printf("    %2d    %.4f   %.4f   %.6f   %.6f   %5.2f%%   %.6f   %.6f   %.6f\n",
                        Lx, s_dc, s_dm, s_b, s_p, 100.0*(1.0 - s_p/s_b), s_cut, s_k, s_py);
        }

        std::printf("  [3B-2] Core Strengthening vs Weak-Link Bridge at Equal Pairing Budget (Lx=12, Ly=8, T=0.08, U_bg=1.35):\n");
        std::printf("  Configuration                     <U_eff>  D_core   D_mid    Ds_bare     Ds_phys    relax%%    gain_phys\n");
        struct Cfg3B { const char* name; double ac; double ab; };
        std::vector<Cfg3B> cfgs = {
            {"Baseline (core=4.0, br=0.0)", 4.0, 0.0},
            {"Core +2.4 (core=6.4, br=0)",  6.4, 0.0},
            {"Bridge +2.4 (core=4.0, br=2.4)", 4.0, 2.4},
        };
        double base_p = 0.0, core_p = 0.0, br_p = 0.0;
        for (int ci = 0; ci < (int)cfgs.size(); ++ci) {
            int Lx = 12, Ly = 8, Nloc = Lx * Ly, n_s = 8;
            double s_u=0, s_dc=0, s_dm=0, s_b=0, s_p=0;
            #pragma omp parallel for reduction(+:s_u,s_dc,s_dm,s_b,s_p) schedule(dynamic)
            for (int sd = 0; sd < n_s; ++sd) {
                std::mt19937_64 rng(7000 + sd * 97);
                std::normal_distribution<double> nd(0.0, 1.2);
                std::vector<double> vp(Nloc), U(Nloc, 1.35);
                for (int i = 0; i < Nloc; ++i) vp[i] = nd(rng);
                for (int y = 0; y < Ly; ++y) for (int x = 0; x < Lx; ++x) {
                    double dx1 = std::min(std::abs(x - 6), Lx - std::abs(x - 6));
                    double dy1 = std::min(std::abs(y - 4), Ly - std::abs(y - 4));
                    double dx2 = std::min(std::abs(x - 0), Lx - std::abs(x - 0));
                    U[sidx(x, y, Lx, Ly)] += cfgs[ci].ac * std::exp(-2.0 * std::hypot(dx1, dy1) / 1.4)
                                           + cfgs[ci].ab * std::exp(-2.0 * std::hypot(dx2, dy1) / 1.4);
                }
                auto bdg = solve_bdg_real(Lx, Ly, 1.0, -0.5, vp, U, 0.08, 1e-11);
                auto st = compute_stiffness_fast(Lx, Ly, 1.0, U, 0.08, bdg);
                s_u += std::accumulate(U.begin(), U.end(), 0.0) / Nloc;
                s_dc += bdg.Delta[sidx(6, 4, Lx, Ly)]; s_dm += bdg.Delta[sidx(0, 4, Lx, Ly)];
                s_b += st.Ds_bare_x; s_p += st.Ds_phys_x;
            }
            s_u/=n_s; s_dc/=n_s; s_dm/=n_s; s_b/=n_s; s_p/=n_s;
            if (ci == 0) base_p = s_p; if (ci == 1) core_p = s_p; if (ci == 2) br_p = s_p;
            std::printf("  %-32s  %6.3f   %.4f   %.4f   %.6f   %.6f   %5.2f%%    %+.2f%%\n",
                        cfgs[ci].name, s_u, s_dc, s_dm, s_b, s_p,
                        100.0*(1.0 - s_p/s_b), 100.0*(s_p - base_p)/base_p);
        }
        check(Ds_R16 < 0.35 * Ds_R6 && all_cut_ok, "Strong weak-link suppression with separation R & exact cut-set upper bound");
        check((br_p - base_p) > 1.5 * (core_p - base_p), "Weak-link bridge insertion beats equal-weight core strengthening (>1.5x gain, Envelope Theorem)");
        std::printf("  [Suite 3B elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    // ------------------------------------------------------------------------
    // SUITE 4: FULL DISORDERED LOCALIZED-BOSON ENSEMBLES (MODEL A & MODEL B)
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 4A: MODEL A (HARRIS RANDOM MASS W_s SWEEP, L=12, 6 seeds, T=0.05, v_rms=1.2, <U>=2.0) ===\n");
    std::printf("  W_s   e0_mean  xi0   xi_hi  Umax/Umin  Ds_unif   Ds_bare   Ds_phys  phys/bare phys/unif  Ds_Kirch  Ds_cut_ub  IPR_J  corr(J,D) corr(a,D)\n");
    {
        int L = 12, Ns = L * L, n_seeds = 6;
        double T = 0.05, v_rms = 1.2, target_Umean = 2.0;
        // Fix the electron disorder realization v(r) per seed and precompute uniform-boson reference ONCE!
        std::vector<std::vector<double>> vp_fixed(n_seeds);
        std::vector<double> Ds_unif_seed(n_seeds, 0.0);
        #pragma omp parallel for schedule(dynamic)
        for (int seed = 0; seed < n_seeds; ++seed) {
            std::mt19937_64 rng_v(1000 + seed * 37);
            std::normal_distribution<double> nd_v(0.0, v_rms);
            vp_fixed[seed].resize(Ns);
            for (int i = 0; i < Ns; ++i) vp_fixed[seed][i] = nd_v(rng_v);
            std::vector<double> U_unif(Ns, target_Umean);
            auto bdg_u = solve_bdg_real(L, L, 1.0, -0.5, vp_fixed[seed], U_unif, T, 1e-11);
            auto st_u = compute_stiffness_fast(L, L, 1.0, U_unif, T, bdg_u);
            Ds_unif_seed[seed] = st_u.Ds_phys_x;
        }
        double min_phys_unif = 1.0, max_br_4a = 0.0, max_dv_4a = 0.0;
        bool all_bounds_4a = true;
        for (double Ws : {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}) {
            double s_e0=0, s_xi0=0, s_xihi=0, s_urat=0, s_unif=0, s_bare=0, s_phys=0, s_kirch=0, s_cut=0, s_ipr=0, s_cJ=0, s_ca=0;
            double m_br = 0.0, m_dv = 0.0; bool ok_b = true;
            #pragma omp parallel for reduction(+:s_e0,s_xi0,s_xihi,s_urat,s_unif,s_bare,s_phys,s_kirch,s_cut,s_ipr,s_cJ,s_ca) reduction(max:m_br,m_dv) reduction(&&:ok_b) schedule(dynamic)
            for (int seed = 0; seed < n_seeds; ++seed) {
                std::mt19937_64 rng_s(2000 + seed * 37 + (int)(Ws * 100));
                std::normal_distribution<double> nd_s(0.0, Ws);
                std::vector<double> ds(Ns);
                for (int i = 0; i < Ns; ++i) ds[i] = nd_s(rng_s);
                auto bs = solve_boson_newton(L, L, 0.8, 0.1, ds, 2.0, 1.0, 0.10);
                m_br = std::max(m_br, bs.res);
                double meanD = std::accumulate(bs.D_stat.begin(), bs.D_stat.end(), 0.0) / Ns;
                std::vector<double> U(Ns);
                for (int i = 0; i < Ns; ++i) U[i] = (target_Umean / meanD) * bs.D_stat[i];
                double umax = *std::max_element(U.begin(), U.end()), umin = *std::min_element(U.begin(), U.end());
                auto bdg = solve_bdg_real(L, L, 1.0, -0.5, vp_fixed[seed], U, T, 1e-11);
                auto st = compute_stiffness_fast(L, L, 1.0, U, T, bdg);
                if (st.Ds_cut_min_x < st.Ds_phys_x - 1e-10 || st.Ds_phys_x > st.Ds_bare_x + 1e-10 || st.coboundary_err > 1e-12) ok_b = false;
                s_e0 += bs.evals[0]; s_xi0 += bs.xi[0]; s_xihi += bs.xi[Ns/2]; s_urat += umax / umin;
                s_unif += Ds_unif_seed[seed]; s_bare += st.Ds_bare_x; s_phys += st.Ds_phys_x;
                s_kirch += st.Ds_kirchhoff_x; s_cut += st.Ds_cut_min_x;
                s_ipr += st.ipr_J; s_cJ += st.corr_J_Delta; s_ca += st.corr_a_Delta;
                m_dv = std::max(m_dv, st.div_eq_x);
            }
            max_br_4a = std::max(max_br_4a, m_br); max_dv_4a = std::max(max_dv_4a, m_dv); all_bounds_4a = all_bounds_4a && ok_b;
            s_e0/=n_seeds; s_xi0/=n_seeds; s_xihi/=n_seeds; s_urat/=n_seeds;
            s_unif/=n_seeds; s_bare/=n_seeds; s_phys/=n_seeds;
            s_kirch/=n_seeds; s_cut/=n_seeds; s_ipr/=n_seeds; s_cJ/=n_seeds; s_ca/=n_seeds;
            min_phys_unif = std::min(min_phys_unif, s_phys / s_unif);
            std::printf(" %4.1f   %.4f  %.2f   %.2f    %6.2f   %.5f   %.5f   %.5f    %.3f     %.3f    %.5f   %.5f   %.2f    %+.3f     %+.3f  [br=%.1e, dv=%.1e]\n",
                        Ws, s_e0, s_xi0, s_xihi, s_urat, s_unif, s_bare, s_phys,
                        s_phys/s_bare, s_phys/s_unif, s_kirch, s_cut, s_ipr, s_cJ, s_ca, m_br, m_dv);
        }
        check(max_br_4a < 1e-9 && max_dv_4a < 1e-10 && all_bounds_4a, "Suite 4A: 100% boson convergence, div J_eq < 1e-10, and exact cut/bare bounds");
        check(min_phys_unif < 0.72, "Suite 4A: Strong localized-boson bulk stiffness suppression below uniform YSYK");
        std::printf("  [Suite 4A elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    std::printf("\n=== SUITE 4B: TEMPERATURE CROSSOVER SWEEP (W_s=2.5, c^2=0.8, v_rms=1.2, <U>=2.0, L=10, 12 & 14) ===\n");
    std::printf("  L    T    <Delta>  Dmax/Dmin  Ds_unif   Ds_bare   Ds_phys  phys/bare phys/unif  Ds_Kirch  Ds_cut_ub  IPR_J  corr(J,D) corr(a,D)\n");
    {
        bool all_ok_4b = true;
        double rel_lowT = 1.0, rel_highT = 1.0;
        for (int L : {10, 12, 14}) {
            int Ns = L * L, n_seeds = (L == 10 ? 6 : (L == 12 ? 4 : 2));
            std::vector<std::vector<double>> U_seeds(n_seeds), vp_seeds(n_seeds);
            #pragma omp parallel for schedule(dynamic)
            for (int seed = 0; seed < n_seeds; ++seed) {
                std::mt19937_64 rng(5000 + seed * 53 + L * 17);
                std::normal_distribution<double> nd_s(0.0, 2.5), nd_v(0.0, 1.2);
                std::vector<double> ds(Ns), vp(Ns);
                for (int i = 0; i < Ns; ++i) { ds[i] = nd_s(rng); vp[i] = nd_v(rng); }
                auto bs = solve_boson_newton(L, L, 0.8, 0.1, ds, 2.0, 1.0, 0.10);
                double meanD = std::accumulate(bs.D_stat.begin(), bs.D_stat.end(), 0.0) / Ns;
                std::vector<double> U(Ns);
                for (int i = 0; i < Ns; ++i) U[i] = (2.0 / meanD) * bs.D_stat[i];
                U_seeds[seed] = std::move(U); vp_seeds[seed] = std::move(vp);
            }
            std::vector<double> Ts = (L == 10) ? std::vector<double>{0.02, 0.05, 0.09, 0.13, 0.16}
                                               : std::vector<double>{0.04, 0.12};
            for (double T : Ts) {
                double s_dm=0, s_rat=0, s_unif=0, s_bare=0, s_phys=0, s_kirch=0, s_cut=0, s_ipr=0, s_cJ=0, s_ca=0;
                bool ok_t = true;
                #pragma omp parallel for reduction(+:s_dm,s_rat,s_unif,s_bare,s_phys,s_kirch,s_cut,s_ipr,s_cJ,s_ca) reduction(&&:ok_t) schedule(dynamic)
                for (int seed = 0; seed < n_seeds; ++seed) {
                    std::vector<double> U_unif(Ns, 2.0);
                    auto bdg = solve_bdg_real(L, L, 1.0, -0.5, vp_seeds[seed], U_seeds[seed], T, 1e-11);
                    auto st = compute_stiffness_fast(L, L, 1.0, U_seeds[seed], T, bdg);
                    auto bdg_u = solve_bdg_real(L, L, 1.0, -0.5, vp_seeds[seed], U_unif, T, 1e-11);
                    auto st_u = compute_stiffness_fast(L, L, 1.0, U_unif, T, bdg_u);
                    if (st.Ds_cut_min_x < st.Ds_phys_x - 1e-10 || st.Ds_phys_x > st.Ds_bare_x + 1e-10 || st.div_eq_x > 1e-10) ok_t = false;
                    double dm = std::accumulate(bdg.Delta.begin(), bdg.Delta.end(), 0.0) / Ns;
                    double dmin = *std::min_element(bdg.Delta.begin(), bdg.Delta.end());
                    double dmax = *std::max_element(bdg.Delta.begin(), bdg.Delta.end());
                    s_dm += dm; s_rat += dmax / std::max(dmin, 1e-7);
                    s_unif += st_u.Ds_phys_x; s_bare += st.Ds_bare_x; s_phys += st.Ds_phys_x;
                    s_kirch += st.Ds_kirchhoff_x; s_cut += st.Ds_cut_min_x;
                    s_ipr += st.ipr_J; s_cJ += st.corr_J_Delta; s_ca += st.corr_a_Delta;
                }
                all_ok_4b = all_ok_4b && ok_t;
                s_dm/=n_seeds; s_rat/=n_seeds; s_unif/=n_seeds; s_bare/=n_seeds; s_phys/=n_seeds;
                s_kirch/=n_seeds; s_cut/=n_seeds; s_ipr/=n_seeds; s_cJ/=n_seeds; s_ca/=n_seeds;
                if (L == 10 && T == 0.02) rel_lowT = s_phys / s_bare;
                if (L == 10 && T == 0.16) rel_highT = s_phys / s_bare;
                std::printf(" %2d  %.2f   %.4f   %7.1f   %.5f   %.5f   %.5f    %.3f     %.3f    %.5f   %.5f   %.2f    %+.3f     %+.3f\n",
                            L, T, s_dm, s_rat, s_unif, s_bare, s_phys,
                            s_phys/std::max(s_bare, 1e-15), s_phys/std::max(s_unif, 1e-15),
                            s_kirch, s_cut, s_ipr, s_cJ, s_ca);
            }
        }
        check(all_ok_4b && rel_highT < rel_lowT, "Suite 4B: Exact bounds across L=10,12,14 and stronger phase-relaxation collapse at high T");
        std::printf("  [Suite 4B elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    std::printf("\n=== SUITE 4C: MODEL B (ZERO-MEAN RANDOM YUKAWA g'(r), L=10, 6 seeds, <U>=2.0) ===\n");
    std::printf("  v_rms   T    <Delta>   Ds_unif   Ds_bare   Ds_phys  phys/bare phys/unif  Ds_Kirch  Ds_cut_ub  IPR_J  corr(J,D) corr(a,D)\n");
    {
        int L = 10, Ns = L * L, n_seeds = 6;
        bool all_ok_4c = true;
        double pb_4c_dirty = 1.0, pu_4c_min = 1.0;
        for (double v_rms : {0.0, 1.2}) {
            for (double T : {0.04, 0.10, 0.16}) {
                double s_dm=0, s_unif=0, s_bare=0, s_phys=0, s_kirch=0, s_cut=0, s_ipr=0, s_cJ=0, s_ca=0, m_dv=0;
                bool ok_c = true;
                #pragma omp parallel for reduction(+:s_dm,s_unif,s_bare,s_phys,s_kirch,s_cut,s_ipr,s_cJ,s_ca) reduction(max:m_dv) reduction(&&:ok_c) schedule(dynamic)
                for (int seed = 0; seed < n_seeds; ++seed) {
                    std::mt19937_64 rng(9000 + seed * 71 + (int)(v_rms * 10));
                    std::normal_distribution<double> nd_g(0.0, 1.0), nd_v(0.0, v_rms);
                    std::vector<double> gp(Ns), ds_ind(Ns), vp(Ns, 0.0);
                    for (int i = 0; i < Ns; ++i) {
                        gp[i] = nd_g(rng);
                        ds_ind[i] = -0.9 * (gp[i] * gp[i] - 1.0);
                        if (v_rms > 0.0) vp[i] = nd_v(rng);
                    }
                    auto bs = solve_boson_newton(L, L, 0.8, 0.1, ds_ind, 2.0, 1.0, 0.10);
                    std::vector<double> Uraw(Ns), U(Ns), U_unif(Ns, 2.0);
                    double mU = 0.0;
                    for (int i = 0; i < Ns; ++i) { Uraw[i] = gp[i] * gp[i] * bs.D_stat[i]; mU += Uraw[i]; }
                    mU /= Ns;
                    for (int i = 0; i < Ns; ++i) U[i] = (2.0 / mU) * Uraw[i];
                    auto bdg = solve_bdg_real(L, L, 1.0, -0.5, vp, U, T, 1e-11);
                    auto st = compute_stiffness_fast(L, L, 1.0, U, T, bdg);
                    auto bdg_u = solve_bdg_real(L, L, 1.0, -0.5, vp, U_unif, T, 1e-11);
                    auto st_u = compute_stiffness_fast(L, L, 1.0, U_unif, T, bdg_u);
                    if (st.Ds_cut_min_x < st.Ds_phys_x - 1e-10 || st.Ds_phys_x > st.Ds_bare_x + 1e-10 || st.div_eq_x > 1e-8) ok_c = false;
                    m_dv = std::max(m_dv, st.div_eq_x);
                    s_dm += std::accumulate(bdg.Delta.begin(), bdg.Delta.end(), 0.0) / Ns;
                    s_unif += st_u.Ds_phys_x; s_bare += st.Ds_bare_x; s_phys += st.Ds_phys_x;
                    s_kirch += st.Ds_kirchhoff_x; s_cut += st.Ds_cut_min_x;
                    s_ipr += st.ipr_J; s_cJ += st.corr_J_Delta; s_ca += st.corr_a_Delta;
                }
                all_ok_4c = all_ok_4c && ok_c;
                s_dm/=n_seeds; s_unif/=n_seeds; s_bare/=n_seeds; s_phys/=n_seeds;
                s_kirch/=n_seeds; s_cut/=n_seeds; s_ipr/=n_seeds; s_cJ/=n_seeds; s_ca/=n_seeds;
                if (v_rms > 0.5 && T == 0.16) pb_4c_dirty = s_phys / s_bare;
                if (v_rms > 0.5) pu_4c_min = std::min(pu_4c_min, s_phys / s_unif);
                std::printf("  %4.1f   %.2f   %.4f   %.5f   %.5f   %.5f    %.3f     %.3f    %.5f   %.5f   %.2f    %+.3f     %+.3f  [dv=%.1e]\n",
                            v_rms, T, s_dm, s_unif, s_bare, s_phys,
                            s_phys/std::max(s_bare, 1e-15), s_phys/std::max(s_unif, 1e-15),
                            s_kirch, s_cut, s_ipr, s_cJ, s_ca, m_dv);
            }
        }
        check(all_ok_4c && pb_4c_dirty < 0.85 && pu_4c_min < 0.30,
              "Suite 4C: Model B random-Yukawa g'(r) confirms severe weak-link collapse (<30% uniform) & >15% phase relaxation");
        std::printf("  [Suite 4C elapsed: %.2fs]\n", omp_get_wtime() - t_all);
        std::fflush(stdout);
    }

    // ------------------------------------------------------------------------
    // SUITE 5: REAL-SPACE RETARDED MATSUBARA ELIASHBERG & NONLOCAL CHECK (THEOREM 4)
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 5A: SINGLE LOCALIZED BOSON IN RETARDED ELIASHBERG (L=10, NM=24, c_d=0.5) ===\n");
    std::printf("  Regime                     v_rms   T    Z_core  Z_bg   D_core  D_bg   Ds_bare   Ds_phys  Jcore/Jbg Jside/Jbg  div_eq    dth_w\n");
    {
        int L = 10, Ns = L * L, NM = 24;
        std::mt19937_64 rng(777); std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<double> v_unit(Ns), phi2(Ns, 0.0);
        for (int i = 0; i < Ns; ++i) v_unit[i] = nd(rng);
        double norm = 0.0;
        for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
            double dx = std::min(std::abs(x - 5), L - std::abs(x - 5));
            double dy = std::min(std::abs(y - 5), L - std::abs(y - 5));
            double v = std::exp(-2.0 * std::hypot(dx, dy) / 1.2);
            phi2[sidx(x, y, L, L)] = v; norm += v;
        }
        for (double& v : phi2) v /= norm;

        struct Cfg5 { const char* name; double v_rms; double T; double g2; double e_bg; double e_loc; double w_loc; double cd_val; };
        std::vector<Cfg5> cfgs = {
            {"Clean Low-T (1/Z expul) ", 0.0, 0.04, 5.0, 0.8, 0.06, 2.5, 0.5},
            {"Dirty Low-T (MB focus)  ", 1.8, 0.04, 5.0, 0.8, 0.06, 2.5, 0.5},
            {"Clean Strong (1/Z expul)", 0.0, 0.04, 5.0, 1.4, 0.12, 10.0, 0.2},
            {"Clean Mid-T  (thermal Z)", 0.0, 0.09, 5.0, 1.4, 0.12, 10.0, 0.2},
        };
        double Jc_clean = 1.0, Js_clean = 1.0, Jc_dirty = 0.0, div_5a = 0.0;
        for (int ci = 0; ci < (int)cfgs.size(); ++ci) {
            auto& c = cfgs[ci];
            std::vector<double> vp(Ns), Dmat(Ns * 2 * NM, 0.0);
            for (int i = 0; i < Ns; ++i) vp[i] = c.v_rms * v_unit[i];
            for (int r = 0; r < Ns; ++r) for (int m = 0; m < 2 * NM; ++m) {
                double om_m = 2.0 * PI * m * c.T;
                Dmat[r * (2 * NM) + m] = 1.0 / (om_m*om_m + c.cd_val*om_m + c.e_bg)
                                       + c.w_loc * phi2[r] / (om_m*om_m + c.cd_val*om_m + c.e_loc);
            }
            auto eo = solve_realspace_eliashberg(L, L, 1.0, -0.5, vp, Dmat, c.g2, c.T, NM, 1e-4, 1e-10, 220);
            int ic = sidx(5, 5, L, L), ibg = sidx(0, 0, L, L), iside = sidx(5, 7, L, L);
            double Zc = eo.Z[ic], Zb = eo.Z[ibg];
            double Dc = std::abs(eo.Phi[ic]) / Zc, Db = std::abs(eo.Phi[ibg]) / Zb;
            double Jc = 0.5 * (-eo.J_eq[ic] - eo.J_eq[sidx(4, 5, L, L)]);
            double Jb = 0.5 * (-eo.J_eq[ibg] - eo.J_eq[sidx(9, 0, L, L)]);
            double Js = 0.5 * (-eo.J_eq[iside] - eo.J_eq[sidx(4, 7, L, L)]);
            if (ci == 0) { Jc_clean = Jc/Jb; Js_clean = Js/Jb; }
            if (ci == 1) { Jc_dirty = Jc/Jb; }
            div_5a = std::max(div_5a, eo.div_eq);
            std::printf("  %-26s %4.1f  %.2f   %5.2f  %5.2f  %.4f %.4f  %.6f  %.6f   %6.3f    %6.3f   %.2e  %.3f\n",
                        c.name, c.v_rms, c.T, Zc, Zb, Dc, Db, eo.Ds_bare, eo.Ds_phys, Jc/Jb, Js/Jb, eo.div_eq, eo.max_phase_freq_spread);
        }
        check(Jc_clean < 0.80 && Js_clean > 1.05 && Jc_dirty > 1.05 && div_5a < 1e-6,
              "Theorem 4 verified: Clean 1/Z(r) current expulsion (Jcore/Jbg<0.8, Jside>1) vs Dirty MB focusing (Jcore/Jbg>1)");
        std::fflush(stdout);
    }

    std::printf("\n=== SUITE 5B: MULTI-MODE HARRIS-DISORDERED RETARDED ELIASHBERG (L=8, NM=20, W_s=2.0) ===\n");
    std::printf("  v_rms    T    <Z>   Zmax/Zmin  <Delta>  Ds_unif   Ds_bare   Ds_phys  phys/bare  corr(|J|,Z) corr(|J|,D)  div_eq   dth_w\n");
    {
        int L = 8, Ns = L * L, NM = 20;
        std::mt19937_64 rng(888); std::normal_distribution<double> nd_s(0.0, 2.0), nd_v(0.0, 1.0);
        std::vector<double> ds(Ns), v_unit(Ns);
        for (int i = 0; i < Ns; ++i) { ds[i] = nd_s(rng); v_unit[i] = nd_v(rng); }
        double c_d = 0.5;
        auto bm = solve_boson_newton(L, L, 0.25, 0.1, ds, 2.0, c_d, 0.10);
        // Normalize g^2 by dynamic first Matsubara frequency <D(i*2*pi*T_ref)> (since static m=0 cancels out of T_c)
        double T_ref = 0.04, om1_ref = 2.0 * PI * T_ref, meanD1 = 0.0;
        for (int a = 0; a < Ns; ++a) meanD1 += (1.0 / Ns) / (om1_ref*om1_ref + c_d*om1_ref + bm.evals[a]);
        double g2 = 6.5 / meanD1;
        std::printf("  [Bosons converged: it=%d, res=%.2e, e0=%.4f, xi0=%.2f, g^2<D(i*2piT)>=6.5]\n", bm.iters, bm.res, bm.evals[0], bm.xi[0]);
        double cJZ_clean = 0.0, cJD_dirty = 0.0, mD_clean = 0.0, mD_dirty = 0.0, Ds_dirty = 0.0, max_div_5b = 0.0;
        for (double v_rms : {0.0, 1.8}) {
            std::vector<double> vp(Ns);
            for (int i = 0; i < Ns; ++i) vp[i] = v_rms * v_unit[i];
            for (double T : {0.03, 0.045}) {
                std::vector<double> Dmat(Ns * 2 * NM, 0.0), Dmean(2 * NM, 0.0);
                for (int r = 0; r < Ns; ++r) for (int m = 0; m < 2 * NM; ++m) {
                    double om_m = 2.0 * PI * m * T, acc = 0.0;
                    for (int a = 0; a < Ns; ++a) { double p = bm.phiT[a*Ns + r]; acc += (p*p) / (om_m*om_m + c_d*om_m + bm.evals[a]); }
                    Dmat[r * (2 * NM) + m] = acc; Dmean[m] += acc / Ns;
                }
                std::vector<double> Dunif(Ns * 2 * NM, 0.0);
                for (int r = 0; r < Ns; ++r) for (int m = 0; m < 2 * NM; ++m) Dunif[r * (2 * NM) + m] = Dmean[m];
                auto eo = solve_realspace_eliashberg(L, L, 1.0, -0.5, vp, Dmat, g2, T, NM, 1e-4, 1e-10, 220);
                auto eu = solve_realspace_eliashberg(L, L, 1.0, -0.5, vp, Dunif, g2, T, NM, 1e-4, 1e-10, 220);
                std::vector<double> Z0(Ns), D0(Ns), Jmag(Ns);
                for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
                    int i = sidx(x, y, L, L);
                    Z0[i] = eo.Z[i]; D0[i] = std::abs(eo.Phi[i]) / Z0[i];
                    double jx = 0.5*(eo.J_eq[i] + eo.J_eq[sidx(x-1, y, L, L)]);
                    double jy = 0.5*(eo.J_eq[Ns+i] + eo.J_eq[Ns+sidx(x, y-1, L, L)]);
                    Jmag[i] = std::hypot(jx, jy);
                }
                double mZ = std::accumulate(Z0.begin(), Z0.end(), 0.0) / Ns;
                double zmin = *std::min_element(Z0.begin(), Z0.end()), zmax = *std::max_element(Z0.begin(), Z0.end());
                double mD = std::accumulate(D0.begin(), D0.end(), 0.0) / Ns;
                double cJZ = pearson_corr(Jmag, Z0), cJD = pearson_corr(Jmag, D0);
                if (v_rms == 0.0 && T < 0.035) { cJZ_clean = cJZ; mD_clean = mD; }
                if (v_rms > 1.0 && T < 0.035)  { cJD_dirty = cJD; mD_dirty = mD; Ds_dirty = eo.Ds_phys; }
                max_div_5b = std::max(max_div_5b, eo.div_eq);
                std::printf("  %4.1f  %.3f  %5.2f    %5.2f    %.4f  %.6f  %.6f  %.6f   %.3f      %+.3f       %+.3f    %.2e  %.3f\n",
                            v_rms, T, mZ, zmax/zmin, mD, eu.Ds_phys, eo.Ds_bare, eo.Ds_phys,
                            eo.Ds_phys / std::max(eo.Ds_bare, 1e-15), cJZ, cJD, eo.div_eq, eo.max_phase_freq_spread);
            }
        }
        check(mD_clean > 0.10 && mD_dirty > 0.10 && Ds_dirty > 0.02 && cJZ_clean < -0.4 && cJD_dirty > 0.15 && max_div_5b < 1e-6,
              "Suite 5B: Superconducting multi-mode retarded Eliashberg confirms clean corr(|J|,Z)<-0.4 vs dirty corr(|J|,D)>+0.15");
        (void)cJD_dirty;
        std::fflush(stdout);
    }

    std::printf("\n=== SUITE 5C: NONLOCAL PAIRING V_{r,r'}=g^2 D(r,r';0) vs LOCAL U_eff(r)=g^2 D(r,r;0) (L=8) ===\n");
    {
        int L = 8, Ns = L * L;
        std::mt19937_64 rng(999); std::normal_distribution<double> nd_s(0.0, 2.0), nd_v(0.0, 1.2);
        std::vector<double> ds(Ns), vp(Ns);
        for (int i = 0; i < Ns; ++i) { ds[i] = nd_s(rng); vp[i] = nd_v(rng); }
        auto bm = solve_boson_newton(L, L, 0.8, 0.1, ds, 2.0, 1.0, 0.10);
        double meanD = std::accumulate(bm.D_stat.begin(), bm.D_stat.end(), 0.0) / Ns;
        double g2 = 2.2 / meanD;
        std::vector<double> V_nl(Ns * Ns, 0.0), V_loc(Ns * Ns, 0.0);
        for (int a = 0; a < Ns; ++a) {
            const double* pa = &bm.phiT[a * Ns]; double fac = g2 / bm.evals[a];
            for (int i = 0; i < Ns; ++i) for (int j = 0; j < Ns; ++j) V_nl[i*Ns + j] += fac * pa[i] * pa[j];
        }
        for (int i = 0; i < Ns; ++i) V_loc[i*Ns + i] = V_nl[i*Ns + i];
        auto r_loc = solve_nonlocal_bdg(L, L, 1.0, -0.5, vp, V_loc, 0.06);
        auto r_nl  = solve_nonlocal_bdg(L, L, 1.0, -0.5, vp, V_nl,  0.06);
        std::printf("  Local    U(r)  : Ds_bare=%.6f Ds_phys=%.6f (phys/bare=%.3f) div_bare=%.2e div_eq=%.2e\n",
                    r_loc.Ds_bare, r_loc.Ds_phys, r_loc.Ds_phys/r_loc.Ds_bare, r_loc.div_bare, r_loc.div_eq);
        std::printf("  Nonlocal V(r,r'): Ds_bare=%.6f Ds_phys=%.6f (phys/bare=%.3f) div_bare=%.2e div_eq=%.2e\n",
                    r_nl.Ds_bare, r_nl.Ds_phys, r_nl.Ds_phys/r_nl.Ds_bare, r_nl.div_bare, r_nl.div_eq);
        check(r_loc.div_eq < 1e-7 && r_nl.div_eq < 1e-7 && r_loc.Ds_phys < r_loc.Ds_bare && r_nl.Ds_phys < r_nl.Ds_bare,
              "Suite 5C: Both local and full nonlocal boson-mediated pairing satisfy div J_eq < 1e-7 and Ds_phys < Ds_bare");
        std::fflush(stdout);
    }

    // ------------------------------------------------------------------------
    // SUITE 6: ANALYTICAL ASYMPTOTICS, 48x48 DIPOLE & 32x32 PERCOLATION CROSSOVER
    // ------------------------------------------------------------------------
    std::printf("\n=== SUITE 6: ANALYTICAL LIMITS, 48x48 MAXWELL-GARNETT DIPOLE & 32x32 PERCOLATION ===\n");
    {
        // 6A: Exact Nam-Eliashberg formula check (clean 1/Z vs dirty Mattis-Bardeen Z-cancellation)
        double Delta = 0.20, T = 0.01, Z_val = 4.5, rho_tr = 1.0;
        auto eval_nam = [&](double Gamma) {
            double s = 0.0;
            for (int n = 0; n < 4000; ++n) {
                double om = (2 * n + 1) * PI * T;
                double w2 = om * om + Delta * Delta;
                double term = (Delta * Delta) / (w2 * (Z_val * std::sqrt(w2) + Gamma));
                s += 2.0 * T * term;
            }
            return PI * rho_tr * s;
        };
        double Ds_clean_num = eval_nam(0.0);
        double Ds_clean_ana = rho_tr / Z_val; // T -> 0 exact limit
        double Gamma_dirty = 200.0;
        double Ds_dirty_num = eval_nam(Gamma_dirty);
        double Ds_dirty_ana = PI * (rho_tr / (2.0 * Gamma_dirty)) * Delta * std::tanh(Delta / (2.0 * T));
        std::printf("  [6A] Nam-Eliashberg (Z=%.1f, Delta=%.2f, T=%.2f):\n", Z_val, Delta, T);
        std::printf("       Clean (Gamma=0):   num=%.8f vs exact rho_tr/Z=%.8f (rel_err=%.2e)\n",
                    Ds_clean_num, Ds_clean_ana, std::abs(Ds_clean_num - Ds_clean_ana) / Ds_clean_ana);
        std::printf("       Dirty (Gamma=200): num=%.8f vs exact pi*sigma_n*D*tanh(D/2T)=%.8f (rel_err=%.2e)\n",
                    Ds_dirty_num, Ds_dirty_ana, std::abs(Ds_dirty_num - Ds_dirty_ana) / Ds_dirty_ana);
        check(std::abs(Ds_clean_num - Ds_clean_ana)/Ds_clean_ana < 1e-3 && std::abs(Ds_dirty_num - Ds_dirty_ana)/Ds_dirty_ana < 2e-2,
              "Suite 6A: Exact Nam-Eliashberg clean (1/Z) and dirty (Z-cancelled Mattis-Bardeen) limits verified");

        // 6B: 48x48 Continuum Dipole & Maxwell-Garnett Saturation Verification
        int L = 48, Ns = L * L;
        double R_p = 4.0, f_area = PI * R_p * R_p / Ns;
        std::printf("  [6B] 48x48 2D Circular Puddle (R=%.1f, area frac f=%.4f) Maxwell-Garnett Saturation:\n", R_p, f_area);
        std::printf("       rho=kin/kout   Ds_bare/k0   Ds_phys/k0   MG_exact    Jcore/J0   2rho/(rho+1)   a_core/a0   2/(rho+1)\n");
        double max_mg_err = 0.0;
        for (double rho : {0.2, 2.0, 5.0, 20.0, 100.0}) {
            std::vector<double> kb(2 * Ns, 1.0);
            for (int y = 0; y < L; ++y) for (int x = 0; x < L; ++x) {
                double dx1 = std::min(std::abs(x + 0.5 - 24.0), L - std::abs(x + 0.5 - 24.0));
                double dy1 = std::min(std::abs(y - 24.0), L - std::abs(y - 24.0));
                if (std::hypot(dx1, dy1) < R_p) kb[sidx(x, y, L, L)] = rho;
                double dx2 = std::min(std::abs(x - 24.0), L - std::abs(x - 24.0));
                double dy2 = std::min(std::abs(y + 0.5 - 24.0), L - std::abs(y + 0.5 - 24.0));
                if (std::hypot(dx2, dy2) < R_p) kb[Ns + sidx(x, y, L, L)] = rho;
            }
            std::vector<double> Jk, ak;
            double Ds_p = solve_kirchhoff_cg(L, L, kb, &Jk, &ak);
            double Ds_b = 0.0; for (int i = 0; i < Ns; ++i) Ds_b += kb[i]; Ds_b /= Ns;
            double mg = (1.0 + f_area * (rho - 1.0) / (rho + 1.0)) / (1.0 - f_area * (rho - 1.0) / (rho + 1.0));
            double Jc = -Jk[sidx(24, 24, L, L)], ac = ak[sidx(24, 24, L, L)];
            double Jc_ana = 2.0 * rho / (rho + 1.0), ac_ana = 2.0 / (rho + 1.0);
            max_mg_err = std::max(max_mg_err, std::abs(Ds_p - mg) / mg);
            std::printf("         %6.1f        %8.4f     %8.4f    %8.4f    %7.4f      %7.4f       %7.4f     %7.4f\n",
                        rho, Ds_b, Ds_p, mg, Jc, Jc_ana, ac, ac_ana);
        }
        check(max_mg_err < 0.025, "Suite 6B: 48x48 2D circular puddle matches exact Maxwell-Garnett & 2rho/(rho+1) saturation to < 2.5%");

        // 6C: 32x32 2D Puddle Percolation Crossover across eta_c = 1.128 (k_in/k_out = 50)
        int Lp = 32, Np = Lp * Lp;
        double R_d = 2.2, k_out = 0.02, k_in = 1.0;
        std::printf("  [6C] 32x32 2D Puddle Percolation Crossover (k_in=1.0, k_out=0.02, R_eff=%.1f, 8 realizations):\n", R_d);
        std::printf("       N_pud  eta_ov   f_cover   Ds_bare    Ds_phys   phys/bare  phys/k_out   IPR_J\n");
        double phys_sub10 = 0.0, phys_sub25 = 0.0, bare_sub25 = 1.0, phys_sup = 0.0;
        for (int n_pud : {10, 25, 50, 75, 100, 140, 200}) {
            double eta = n_pud * PI * R_d * R_d / Np;
            double sb=0, sp=0, sf=0, sipr=0;
            int n_real = 8;
            #pragma omp parallel for reduction(+:sb,sp,sf,sipr)
            for (int r = 0; r < n_real; ++r) {
                std::mt19937_64 rrng(6000 + r * 43 + n_pud * 7);
                std::uniform_real_distribution<double> ud(0.0, (double)Lp);
                std::vector<std::pair<double, double>> cts(n_pud);
                for (int k = 0; k < n_pud; ++k) cts[k] = {ud(rrng), ud(rrng)};
                std::vector<double> kb(2 * Np, k_out);
                int cov = 0;
                for (int y = 0; y < Lp; ++y) for (int x = 0; x < Lp; ++x) {
                    bool inx = false, iny = false;
                    for (auto& c : cts) {
                        double dx1 = std::min(std::abs(x + 0.5 - c.first), Lp - std::abs(x + 0.5 - c.first));
                        double dy1 = std::min(std::abs(y - c.second), Lp - std::abs(y - c.second));
                        if (dx1*dx1 + dy1*dy1 <= R_d*R_d) { inx = true; break; }
                    }
                    for (auto& c : cts) {
                        double dx2 = std::min(std::abs(x - c.first), Lp - std::abs(x - c.first));
                        double dy2 = std::min(std::abs(y + 0.5 - c.second), Lp - std::abs(y + 0.5 - c.second));
                        if (dx2*dx2 + dy2*dy2 <= R_d*R_d) { iny = true; break; }
                    }
                    if (inx) { kb[sidx(x, y, Lp, Lp)] = k_in; ++cov; }
                    if (iny) { kb[Np + sidx(x, y, Lp, Lp)] = k_in; }
                }
                std::vector<double> Jk;
                double Dsp = solve_kirchhoff_cg(Lp, Lp, kb, &Jk, nullptr);
                double Dsb = 0.0; for (int i = 0; i < Np; ++i) Dsb += kb[i]; Dsb /= Np;
                double s2 = 0.0, s4 = 0.0;
                for (int i = 0; i < Np; ++i) { double j2 = Jk[i]*Jk[i] + Jk[Np+i]*Jk[Np+i]; s2 += j2; s4 += j2*j2; }
                sb += Dsb; sp += Dsp; sf += (double)cov / Np; sipr += Np * s4 / (s2 * s2);
            }
            sb/=n_real; sp/=n_real; sf/=n_real; sipr/=n_real;
            if (n_pud == 10) phys_sub10 = sp;
            if (n_pud == 25) { phys_sub25 = sp; bare_sub25 = sb; }
            if (n_pud == 200) phys_sup = sp;
            std::printf("        %3d    %5.2f    %.3f    %.5f   %.5f    %.3f     %6.2fx    %5.2f\n",
                        n_pud, eta, sf, sb, sp, sp/sb, sp/k_out, sipr);
        }
        check(phys_sub10 < 1.8 * k_out && phys_sub25 < 3.0 * k_out && (phys_sub25 / bare_sub25) < 0.20 && phys_sup > 35.0 * k_out,
              "Suite 6C: Sharp percolation transition from weak-link limited (eta<eta_c, >80% relax) to backbone-enhanced (eta>eta_c, >35x)");
    }

    std::printf("\n================================================================================\n");
    std::printf("SUMMARY: %d PASSED, %d FAILED | Total elapsed: %.2fs\n", n_pass, n_fail, omp_get_wtime() - t_all);
    std::printf("================================================================================\n");
    return (n_fail == 0) ? 0 : 1;
}
"""


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent verification suite for PC-015500")
    parser.add_argument("--threads", type=int, default=8, help="OpenMP thread count (default: 8)")
    args = parser.parse_args()

    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        print("ERROR: C++17 compiler (g++ or clang++) not found on PATH.", file=sys.stderr)
        return 2

    tmpdir = Path(tempfile.mkdtemp(prefix="pc15500_verify_"))
    try:
        src = tmpdir / "verify_pc15500.cpp"
        exe = tmpdir / "verify_pc15500"
        src.write_text(CPP_SOURCE, encoding="utf-8")

        cmd = [cxx, "-O3", "-std=c++17", "-march=native", "-fopenmp", str(src), "-o", str(exe)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            cmd2 = [cxx, "-O3", "-std=c++17", "-fopenmp", str(src), "-o", str(exe)]
            res = subprocess.run(cmd2, capture_output=True, text=True)
        if res.returncode != 0:
            cmd3 = [cxx, "-O3", "-std=c++17", str(src), "-o", str(exe)]
            res2 = subprocess.run(cmd3, capture_output=True, text=True)
            if res2.returncode != 0:
                print("Compilation failed:\n", res.stderr, res2.stderr, file=sys.stderr)
                return 2

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(max(1, args.threads))
        env["OMP_WAIT_POLICY"] = "PASSIVE"
        t0 = time.time()
        run = subprocess.run([str(exe)], env=env)
        dt = time.time() - t0
        if run.returncode != 0:
            print(f"Verification FAILED (exit {run.returncode}, {dt:.2f}s).", file=sys.stderr)
            return run.returncode
        return 0
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
