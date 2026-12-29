#!/usr/bin/env python3
"""
Independent 8-Suite Verification Engine for PC-015885:
Linearly Polarized Small-x Gluons in a Saturation Parton Shower.

Compiles and runs a self-contained C++17+OpenMP solver and Monte Carlo engine
implementing:
  1. Exact IR-regulated Metz-Zhou McLerran-Venugopalan (MV) Weizsacker-Williams
     and Dipole initial conditions (guaranteed PSD by Bochner-Schoenberg-Schur).
  2. Coordinate-space BK + Gaussian-approximation WW benchmark vs coupled
     polarized GLR PDE geometric scaling, quadrature convergence, and IR cutoff
     stability.
  3. Fixed-coupling WW coupled polarized GLR PDE vs Forward MC vs Backward MC
     (unit-weight backward evolution with ZERO knowledge of evolved N_H(eta>0)).
  4. Exact Dipole invariant subspace (genuine non-monotonic MV Dipole IC:
     N_H(eta, k) == N(eta, k) identically in PDE, Forward MC, and Backward MC).
  5. Running-coupling (Shi-Wei-Zhou parent-dipole) polarized saturation shower
     (PDE vs Forward MC at eta=2 and PDE vs Backward MC at eta=2, 4).
  6. Signed azimuthal-weight stress test (alpha = cos(2*dphi) in [-1, 1],
     beta = 0): proves strict |r(C)| <= 1 bound and zero sign-problem explosion.
  7. Joint two-stage polarized CSS + GLR resummation shower (extending
     arXiv:2307.04185 Sec. III with arXiv:2510.08454 Eq. (B.9)), verifying both
     step-by-step cos(2*dphi) weights and exact 2x2 lab-frame Stokes transport.
  8. Exclusive final-state dijet and heavy-quark pair gamma*_{L,T} A -> Q Qbar + X
     unweighted event generation and azimuthal asymmetry v2 = <cos(2*phi)>,
     <sin(2*phi)> = 0, <cos(4*phi)> = 0 validation.

Uses Python 3 standard library + g++ (-O3 -std=c++17) only. Exits 0 iff all
8 suites pass every quantitative check.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CPP_SOURCE = r'''
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_thread_num() { return 0; }
static inline double omp_get_wtime() { return 0.0; }
#endif

static constexpr double PI = 3.1415926535897932384626433832795;

// ============================================================================
// 1. Quadrature & Exact Positive-Semidefinite Metz-Zhou MV Correlators
// ============================================================================

static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 25; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

// Exact IR-regulated McLerran-Venugopalan (Metz-Zhou) WW correlator:
//   Gamma(r) = (Qs0^2 / (2 m^2)) * (1 - m*r*K_1(m*r))
// Guaranteed positive-semidefinite (0 < N_H < N for all k > 0) by
// Bochner-Schoenberg-Schur theorem.
static std::pair<double, double> mv_ww_exact_pd(double k, double Qs0_sq = 1.0, double m = 0.24) {
    static std::vector<double> gx, gw;
    if (gx.empty()) gauss_legendre(24, gx, gw);
    double R_max = 40.0 / m;
    double h = std::min(PI / std::max(k, 1e-6), 0.5 / m);
    double g_sum = 0.0, h_sum = 0.0, a = 0.0;
    while (a < R_max) {
        double b = std::min(a + h, R_max);
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        double sg = 0.0, sh = 0.0;
        for (size_t i = 0; i < gx.size(); ++i) {
            double r = mid + half * gx[i];
            if (r <= 1e-12) continue;
            double mr = m * r;
            double K0 = std::cyl_bessel_k(0.0, mr);
            double K1 = std::cyl_bessel_k(1.0, mr);
            double xK1 = mr * K1;
            double Gam = (Qs0_sq / (2.0 * m * m)) * std::max(0.0, 1.0 - xK1);
            double fac = (Gam > 1e-10) ? (-std::expm1(-Gam) / Gam)
                                       : (1.0 - 0.5 * Gam + Gam * Gam / 6.0);
            double base = 0.25 * Qs0_sq * r * fac;
            sg += gw[i] * base * (2.0 * K0 - xK1) * std::cyl_bessel_j(0.0, k * r);
            sh += gw[i] * base * (xK1) * std::cyl_bessel_j(2.0, k * r);
        }
        g_sum += half * sg;
        h_sum += half * sh;
        a = b;
        if (a > 12.0 / m && std::fabs(half * sg) < 1e-15 * std::fabs(g_sum) &&
            std::fabs(half * sh) < 1e-15 * std::fabs(h_sum)) {
            break;
        }
    }
    return {g_sum, h_sum};
}

// Genuine IR-regulated MV Dipole correlator:
//   N_D(0, k) = N_{H,D}(0, k) = (k^2/2) int_0^inf dr r J0(kr) [exp(-Gamma(r)) - exp(-Gamma_inf)]
static double mv_dipole_exact_pd(double k, double Qs0_sq = 1.0, double m = 0.24) {
    static std::vector<double> gx, gw;
    if (gx.empty()) gauss_legendre(24, gx, gw);
    double Gam_inf = Qs0_sq / (2.0 * m * m);
    double e_inf = std::exp(-Gam_inf);
    double R_max = 40.0 / m;
    double h = std::min(PI / std::max(k, 1e-6), 0.5 / m);
    double sum = 0.0, a = 0.0;
    while (a < R_max) {
        double b = std::min(a + h, R_max);
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        double s = 0.0;
        for (size_t i = 0; i < gx.size(); ++i) {
            double r = mid + half * gx[i];
            if (r <= 1e-12) continue;
            double mr = m * r;
            double xK1 = mr * std::cyl_bessel_k(1.0, mr);
            double Gam = Gam_inf * std::max(0.0, 1.0 - xK1);
            s += gw[i] * r * (std::exp(-Gam) - e_inf) * std::cyl_bessel_j(0.0, k * r);
        }
        sum += half * s;
        a = b;
        if (a > 12.0 / m && std::fabs(half * s) < 1e-15 * std::fabs(sum)) break;
    }
    return 0.5 * k * k * sum;
}

// ============================================================================
// 2. Fast xoshiro256** PRNG
// ============================================================================

struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
};

// ============================================================================
// 3. Coupled Polarized GLR PDE Solver (Split-at-l=k High-Accuracy Quadrature)
// ============================================================================

enum class KernelMode { RADIATIVE_COS2, SIGNED_COS2 };

struct Config {
    std::string name;
    bool running_coupling = false;
    bool dipole_ic = false;
    KernelMode kmode = KernelMode::RADIATIVE_COS2;
    double ab_fix = 0.15;
    double gamma_dep = 2.0;
    double k_min = 0.25;
    double k_max = 60.0;
    double mu = 0.10;
    double P_uv = 30.0;
    double eta_max = 4.0;
    int nk = 320;
    int neta = 200;
    int nl_seg = 64;
    int nth = 96;
};

static double ab_of_k(const Config& cfg, double k) {
    if (!cfg.running_coupling) return cfg.ab_fix;
    // Shi-Wei-Zhou (arXiv:2211.07174 Eq. 16) parent-dipole running coupling
    constexpr double Nc = 3.0, Nf = 3.0;
    constexpr double beta0 = (33.0 - 2.0 * Nf) / (12.0 * PI);
    constexpr double Lam2 = 0.0578, mu0_2 = 0.942;
    double as = 1.0 / (beta0 * std::log((k * k + mu0_2) / Lam2));
    return as * Nc / PI;
}

static inline void kernel_ab(KernelMode mode, double cos_dp, double& a, double& b) {
    double c2 = cos_dp * cos_dp;
    if (mode == KernelMode::RADIATIVE_COS2) {
        a = c2;
        b = 1.0 - c2;
    } else {
        a = 2.0 * c2 - 1.0;
        b = 0.0;
    }
}

struct PdeSolution {
    Config cfg;
    std::vector<double> k_grid, lk_grid, ab_grid, lnk2mu2;
    double dlk = 0.0, deta = 0.0;
    std::vector<double> N_tab, H_tab, I_N_tab, I_Delta_tab, N_max_k;
    // O(1) Range-Maximum Query table per eta slice (9 levels cover nk <= 512)
    static constexpr int RMQ_K = 9;
    std::vector<double> rmq_N; // (neta+1) * RMQ_K * nk

    void build_rmq() {
        rmq_N.resize(static_cast<size_t>(cfg.neta + 1) * RMQ_K * cfg.nk);
        for (int t = 0; t <= cfg.neta; ++t) {
            double* base = &rmq_N[static_cast<size_t>(t) * RMQ_K * cfg.nk];
            std::copy(&N_tab[t * cfg.nk], &N_tab[(t + 1) * cfg.nk], base);
            for (int lv = 1; lv < RMQ_K; ++lv) {
                int half = 1 << (lv - 1);
                double* prev = base + (lv - 1) * cfg.nk;
                double* curr = base + lv * cfg.nk;
                for (int i = 0; i < cfg.nk; ++i) {
                    int j = std::min(cfg.nk - 1, i + half);
                    curr[i] = std::max(prev[i], prev[j]);
                }
            }
        }
    }

    inline double rmq_row(int t, int i_lo, int i_hi) const {
        int len = i_hi - i_lo + 1;
        int lv = (len > 1) ? (31 - __builtin_clz(len)) : 0;
        const double* row = &rmq_N[(static_cast<size_t>(t) * RMQ_K + lv) * cfg.nk];
        return std::max(row[i_lo], row[i_hi - (1 << lv) + 1]);
    }

    double interp_1d(const double* row, double k) const {
        if (k < cfg.k_min || k > cfg.k_max) return 0.0;
        double idx = (std::log(k) - lk_grid[0]) / dlk;
        int i0 = std::clamp(static_cast<int>(std::floor(idx)), 0, cfg.nk - 2);
        double f = std::clamp(idx - i0, 0.0, 1.0);
        return (1.0 - f) * row[i0] + f * row[i0 + 1];
    }

    double interp_2d(const std::vector<double>& tab, double eta, double k) const {
        if (k < cfg.k_min || k > cfg.k_max) return 0.0;
        double te = std::clamp(eta / deta, 0.0, static_cast<double>(cfg.neta));
        int t0 = std::min(cfg.neta - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        return (1.0 - ft) * interp_1d(&tab[t0 * cfg.nk], k) +
               ft * interp_1d(&tab[(t0 + 1) * cfg.nk], k);
    }

    double N_at(double eta, double k) const { return interp_2d(N_tab, eta, k); }
    double H_at(double eta, double k) const { return interp_2d(H_tab, eta, k); }
    double I_N_at(double eta, double k) const { return interp_2d(I_N_tab, eta, k); }

    double max_N_in_range(double eta, double qmin, double qmax) const {
        double lo = std::max(cfg.k_min, qmin);
        double hi = std::min(cfg.k_max, qmax);
        if (lo > hi) return 0.0;
        double te = std::clamp(eta / deta, 0.0, static_cast<double>(cfg.neta));
        int t0 = std::min(cfg.neta - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        int i_lo = std::clamp(static_cast<int>(std::floor((std::log(lo) - lk_grid[0]) / dlk)), 0, cfg.nk - 1);
        int i_hi = std::clamp(static_cast<int>(std::ceil((std::log(hi) - lk_grid[0]) / dlk)), 0, cfg.nk - 1);
        return (1.0 - ft) * rmq_row(t0, i_lo, i_hi) + ft * rmq_row(t0 + 1, i_lo, i_hi);
    }

    double D_dep(double eta2, double eta1, double k) const {
        if (cfg.gamma_dep == 0.0 || eta2 <= eta1) return 1.0;
        double intN = std::max(0.0, I_N_at(eta2, k) - I_N_at(eta1, k));
        return std::exp(-ab_of_k(cfg, k) * cfg.gamma_dep * intN);
    }
};

static PdeSolution solve_pde(const Config& cfg) {
    PdeSolution sol;
    sol.cfg = cfg;
    sol.k_grid.resize(cfg.nk);
    sol.lk_grid.resize(cfg.nk);
    sol.ab_grid.resize(cfg.nk);
    sol.lnk2mu2.resize(cfg.nk);
    double lk0 = std::log(cfg.k_min), lk1 = std::log(cfg.k_max);
    sol.dlk = (lk1 - lk0) / (cfg.nk - 1);
    sol.deta = cfg.eta_max / cfg.neta;
    for (int i = 0; i < cfg.nk; ++i) {
        sol.lk_grid[i] = lk0 + i * sol.dlk;
        sol.k_grid[i] = std::exp(sol.lk_grid[i]);
        sol.ab_grid[i] = ab_of_k(cfg, sol.k_grid[i]);
        sol.lnk2mu2[i] = std::log((sol.k_grid[i] * sol.k_grid[i]) / (cfg.mu * cfg.mu));
    }

    std::vector<double> lx, lw, tx, tw;
    gauss_legendre(cfg.nl_seg, lx, lw);
    gauss_legendre(cfg.nth, tx, tw);
    double ll0 = std::log(cfg.mu), ll1 = std::log(cfg.P_uv);
    std::vector<double> M0(cfg.nk * cfg.nk, 0.0);
    std::vector<double> Ma(cfg.nk * cfg.nk, 0.0);
    std::vector<double> Mb(cfg.nk * cfg.nk, 0.0);

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < cfg.nk; ++i) {
        double k = sol.k_grid[i];
        double pref = sol.ab_grid[i] / PI;
        std::vector<std::pair<double, double>> segs;
        if (k > cfg.mu && k < cfg.P_uv) {
            double lkc = std::log(k);
            segs.push_back({ll0, lkc});
            segs.push_back({lkc, ll1});
        } else {
            segs.push_back({ll0, ll1});
        }
        for (auto [sa, sb] : segs) {
            double mid_l = 0.5 * (sa + sb), half_l = 0.5 * (sb - sa);
            for (int il = 0; il < cfg.nl_seg; ++il) {
                double l = std::exp(mid_l + half_l * lx[il]);
                double wl = half_l * lw[il];
                for (int it = 0; it < cfg.nth; ++it) {
                    double th = 0.5 * PI * (tx[it] + 1.0);
                    double wth = PI * tw[it];
                    double cth = std::cos(th);
                    double q2 = k * k + l * l + 2.0 * k * l * cth;
                    if (q2 <= 0.0) continue;
                    double q = std::sqrt(q2);
                    if (q < cfg.k_min || q > cfg.k_max) continue;
                    double cos_dp = (k + l * cth) / q;
                    double a_k, b_k;
                    kernel_ab(cfg.kmode, cos_dp, a_k, b_k);
                    double wt = pref * wl * wth;
                    double idx = (std::log(q) - lk0) / sol.dlk;
                    int j0 = std::clamp(static_cast<int>(std::floor(idx)), 0, cfg.nk - 2);
                    double f = std::clamp(idx - j0, 0.0, 1.0);
                    double w0 = wt * (1.0 - f), w1 = wt * f;
                    M0[i * cfg.nk + j0] += w0;
                    M0[i * cfg.nk + j0 + 1] += w1;
                    Ma[i * cfg.nk + j0] += w0 * a_k;
                    Ma[i * cfg.nk + j0 + 1] += w1 * a_k;
                    Mb[i * cfg.nk + j0] += w0 * b_k;
                    Mb[i * cfg.nk + j0 + 1] += w1 * b_k;
                }
            }
        }
    }

    sol.N_tab.resize((cfg.neta + 1) * cfg.nk);
    sol.H_tab.resize((cfg.neta + 1) * cfg.nk);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < cfg.nk; ++i) {
        if (cfg.dipole_ic) {
            double gd = mv_dipole_exact_pd(sol.k_grid[i]);
            sol.N_tab[i] = gd;
            sol.H_tab[i] = gd;
        } else {
            auto [g, h] = mv_ww_exact_pd(sol.k_grid[i]);
            sol.N_tab[i] = g;
            sol.H_tab[i] = h;
        }
    }

    auto rhs = [&](const std::vector<double>& N, const std::vector<double>& H,
                   std::vector<double>& dN, std::vector<double>& dH) {
        dN.resize(cfg.nk);
        dH.resize(cfg.nk);
        for (int i = 0; i < cfg.nk; ++i) {
            double rN = 0.0, rH = 0.0;
            const double* m0 = &M0[i * cfg.nk];
            const double* ma = &Ma[i * cfg.nk];
            const double* mb = &Mb[i * cfg.nk];
            for (int j = 0; j < cfg.nk; ++j) {
                rN += m0[j] * N[j];
                rH += ma[j] * H[j] + mb[j] * N[j];
            }
            double ab = sol.ab_grid[i], lnk = sol.lnk2mu2[i];
            dN[i] = rN - ab * (lnk + N[i]) * N[i];
            dH[i] = rH - ab * (lnk + (1.0 + cfg.gamma_dep) * N[i]) * H[i];
        }
    };

    std::vector<double> N(sol.N_tab.begin(), sol.N_tab.begin() + cfg.nk);
    std::vector<double> H(sol.H_tab.begin(), sol.H_tab.begin() + cfg.nk);
    std::vector<double> k1N, k1H, k2N, k2H, k3N, k3H, k4N, k4H, tN(cfg.nk), tH(cfg.nk);
    double dt = sol.deta;
    for (int t = 0; t < cfg.neta; ++t) {
        rhs(N, H, k1N, k1H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + 0.5 * dt * k1N[i]; tH[i] = H[i] + 0.5 * dt * k1H[i]; }
        rhs(tN, tH, k2N, k2H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + 0.5 * dt * k2N[i]; tH[i] = H[i] + 0.5 * dt * k2H[i]; }
        rhs(tN, tH, k3N, k3H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + dt * k3N[i]; tH[i] = H[i] + dt * k3H[i]; }
        rhs(tN, tH, k4N, k4H);
        for (int i = 0; i < cfg.nk; ++i) {
            N[i] += (dt / 6.0) * (k1N[i] + 2.0 * k2N[i] + 2.0 * k3N[i] + k4N[i]);
            H[i] += (dt / 6.0) * (k1H[i] + 2.0 * k2H[i] + 2.0 * k3H[i] + k4H[i]);
            sol.N_tab[(t + 1) * cfg.nk + i] = N[i];
            sol.H_tab[(t + 1) * cfg.nk + i] = H[i];
        }
    }

    sol.I_N_tab.assign((cfg.neta + 1) * cfg.nk, 0.0);
    sol.I_Delta_tab.assign((cfg.neta + 1) * cfg.nk, 0.0);
    sol.N_max_k.assign(cfg.nk, 0.0);
    for (int i = 0; i < cfg.nk; ++i) {
        double mx = sol.N_tab[i];
        for (int t = 1; t <= cfg.neta; ++t) {
            double n0 = sol.N_tab[(t - 1) * cfg.nk + i];
            double n1 = sol.N_tab[t * cfg.nk + i];
            mx = std::max(mx, n1);
            sol.I_N_tab[t * cfg.nk + i] = sol.I_N_tab[(t - 1) * cfg.nk + i] + 0.5 * dt * (n0 + n1);
            sol.I_Delta_tab[t * cfg.nk + i] =
                sol.ab_grid[i] * (t * dt * sol.lnk2mu2[i] + sol.I_N_tab[t * cfg.nk + i]);
        }
        sol.N_max_k[i] = mx;
    }
    sol.build_rmq();
    return sol;
}

// ============================================================================
// 4. Polarized Forward Saturation Shower
// ============================================================================

struct ForwardHistResult {
    std::vector<double> G_pde, G_mc, G_err, H_pde, H_mc, H_err;
    double max_abs_r = 0.0;
    double ess_G = 0.0;
    double chi2_G = 0.0, chi2_H = 0.0;
    int dof = 0;
};

static ForwardHistResult run_forward_mc(const PdeSolution& sol, long long n_events,
                                        const std::vector<double>& bin_edges,
                                        double eta_target, uint64_t seed) {
    const auto& cfg = sol.cfg;
    int nb = static_cast<int>(bin_edges.size()) - 1;
    std::vector<double> cdf(cfg.nk, 0.0);
    for (int i = 1; i < cfg.nk; ++i) {
        double f0 = 2.0 * PI * sol.k_grid[i - 1] * sol.k_grid[i - 1] * sol.N_tab[i - 1];
        double f1 = 2.0 * PI * sol.k_grid[i] * sol.k_grid[i] * sol.N_tab[i];
        cdf[i] = cdf[i - 1] + 0.5 * (f0 + f1) * sol.dlk;
    }
    double I0 = cdf.back();
    for (double& v : cdf) v /= I0;

    std::vector<double> sumG(nb, 0.0), sumG2(nb, 0.0), sumH(nb, 0.0), sumH2(nb, 0.0);
    double global_max_r = 0.0, tot_w = 0.0, tot_w2 = 0.0;
    double lnP2mu2 = std::log((cfg.P_uv * cfg.P_uv) / (cfg.mu * cfg.mu));
    double ratio_Pmu = cfg.P_uv / cfg.mu;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        Rng rng(seed + 1000003ULL * (tid + 1));
        std::vector<double> lG(nb, 0.0), lG2(nb, 0.0), lH(nb, 0.0), lH2(nb, 0.0);
        double lmax = 0.0, lw = 0.0, lw2 = 0.0;

        #pragma omp for schedule(static)
        for (long long ev = 0; ev < n_events; ++ev) {
            double u = rng.uniform();
            int idx = static_cast<int>(std::upper_bound(cdf.begin(), cdf.end(), u) - cdf.begin()) - 1;
            idx = std::clamp(idx, 0, cfg.nk - 2);
            double frac = (u - cdf[idx]) / std::max(1e-30, cdf[idx + 1] - cdf[idx]);
            double k0 = std::exp(sol.lk_grid[idx] + frac * sol.dlk);

            double kx = k0, ky = 0.0, k = k0, eta = 0.0, W = 1.0;
            double N0 = sol.interp_1d(&sol.N_tab[0], k0);
            double H0 = sol.interp_1d(&sol.H_tab[0], k0);
            double r = (N0 > 0.0) ? (H0 / N0) : 0.0;
            bool alive = true;

            while (alive && eta < eta_target) {
                double ab_k = ab_of_k(cfg, k);
                double lnk = std::log((k * k) / (cfg.mu * cfg.mu));
                double nmax = sol.interp_1d(&sol.N_max_k[0], k);
                double Rmax = ab_k * (lnk + nmax);
                double eta_cand = eta - std::log(rng.uniform()) / Rmax;
                if (eta_cand >= eta_target) {
                    r *= sol.D_dep(eta_target, eta, k);
                    eta = eta_target;
                    break;
                }
                r *= sol.D_dep(eta_cand, eta, k);
                double N_here = sol.N_at(eta_cand, k);
                double Pacc = (lnk + N_here) / (lnk + nmax);
                eta = eta_cand;
                if (rng.uniform() <= Pacc) {
                    double l = cfg.mu * std::pow(ratio_Pmu, rng.uniform());
                    double phil = 2.0 * PI * rng.uniform();
                    double nkx = kx - l * std::cos(phil);
                    double nky = ky - l * std::sin(phil);
                    double nk_val = std::hypot(nkx, nky);
                    if (nk_val < cfg.k_min || nk_val > cfg.k_max) {
                        alive = false;
                        break;
                    }
                    double ab_new = ab_of_k(cfg, nk_val);
                    W *= (ab_new * lnP2mu2) / (ab_k * (lnk + N_here));
                    double cos_dp = (nkx * kx + nky * ky) / (nk_val * k);
                    double a_k, b_k;
                    kernel_ab(cfg.kmode, cos_dp, a_k, b_k);
                    r = a_k * r + b_k;
                    kx = nkx;
                    ky = nky;
                    k = nk_val;
                }
            }
            if (alive) {
                lmax = std::max(lmax, std::fabs(r));
                lw += W;
                lw2 += W * W;
                int b = static_cast<int>(std::upper_bound(bin_edges.begin(), bin_edges.end(), k) -
                                         bin_edges.begin()) - 1;
                if (b >= 0 && b < nb) {
                    double wh = W * r;
                    lG[b] += W;
                    lG2[b] += W * W;
                    lH[b] += wh;
                    lH2[b] += wh * wh;
                }
            }
        }
        #pragma omp critical
        {
            global_max_r = std::max(global_max_r, lmax);
            tot_w += lw;
            tot_w2 += lw2;
            for (int b = 0; b < nb; ++b) {
                sumG[b] += lG[b];
                sumG2[b] += lG2[b];
                sumH[b] += lH[b];
                sumH2[b] += lH2[b];
            }
        }
    }

    ForwardHistResult res;
    res.G_pde.resize(nb); res.G_mc.resize(nb); res.G_err.resize(nb);
    res.H_pde.resize(nb); res.H_mc.resize(nb); res.H_err.resize(nb);
    res.max_abs_r = global_max_r;
    res.ess_G = (tot_w * tot_w) / std::max(1e-30, n_events * tot_w2);
    res.dof = nb;
    for (int b = 0; b < nb; ++b) {
        double area = PI * (bin_edges[b + 1] * bin_edges[b + 1] - bin_edges[b] * bin_edges[b]);
        double scale = I0 / (n_events * area);
        res.G_mc[b] = sumG[b] * scale;
        res.G_err[b] = std::sqrt(std::max(0.0, sumG2[b] - sumG[b] * sumG[b] / n_events)) * scale;
        res.H_mc[b] = sumH[b] * scale;
        res.H_err[b] = std::sqrt(std::max(0.0, sumH2[b] - sumH[b] * sumH[b] / n_events)) * scale;
        double gp = 0.0, hp = 0.0;
        int ns = 64;
        double dkb = (bin_edges[b + 1] - bin_edges[b]) / ns;
        for (int s = 0; s < ns; ++s) {
            double km = bin_edges[b] + (s + 0.5) * dkb;
            gp += 2.0 * PI * km * sol.N_at(eta_target, km) * dkb;
            hp += 2.0 * PI * km * sol.H_at(eta_target, km) * dkb;
        }
        res.G_pde[b] = gp / area;
        res.H_pde[b] = hp / area;
        double zG = (res.G_mc[b] - res.G_pde[b]) / std::max(1e-30, res.G_err[b]);
        double zH = (res.H_mc[b] - res.H_pde[b]) / std::max(1e-30, res.H_err[b]);
        res.chi2_G += zG * zG;
        res.chi2_H += zH * zH;
    }
    return res;
}

// ============================================================================
// 5. Polarized Backward Saturation Shower (Unit-Weight + Forward Spin Pass)
// ============================================================================

struct BackPointResult {
    double k = 0.0;
    double N_pde = 0.0, H_pde = 0.0, r_pde = 0.0;
    double r_mc = 0.0, r_err = 0.0;
    double r_lab_mc = 0.0, r_lab_err = 0.0;
    double max_abs_r = 0.0;
    double mean_n_glr = 0.0, mean_n_css = 0.0;
};

static std::vector<BackPointResult> run_backward_glr_points(
    const PdeSolution& sol, const std::vector<double>& k_pts,
    double eta_target, long long n_per_k, uint64_t seed) {
    const auto& cfg = sol.cfg;
    std::vector<double> F_tab((cfg.neta + 1) * cfg.nk);
    for (int t = 0; t <= cfg.neta; ++t) {
        for (int i = 0; i < cfg.nk; ++i) {
            F_tab[t * cfg.nk + i] =
                std::log(std::max(1e-300, sol.N_tab[t * cfg.nk + i])) + sol.I_Delta_tab[t * cfg.nk + i];
        }
    }
    auto F_at_t = [&](int t, double k) { return sol.interp_1d(&F_tab[t * cfg.nk], k); };
    auto F_at = [&](double eta, double k) {
        double te = std::clamp(eta / sol.deta, 0.0, static_cast<double>(cfg.neta));
        int t0 = std::min(cfg.neta - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        return (1.0 - ft) * F_at_t(t0, k) + ft * F_at_t(t0 + 1, k);
    };
    auto sample_eta_prev = [&](double eta_cur, double k, double u, double& eta_prev) -> bool {
        double target = F_at(eta_cur, k) + std::log(u);
        if (target <= F_at_t(0, k)) return false;
        int hi = std::min(cfg.neta, static_cast<int>(std::ceil(eta_cur / sol.deta)));
        int lo = 0;
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (F_at_t(mid, k) < target) lo = mid; else hi = mid;
        }
        double f0 = F_at_t(lo, k), f1 = F_at_t(hi, k);
        double frac = (f1 > f0) ? std::clamp((target - f0) / (f1 - f0), 0.0, 1.0) : 0.0;
        eta_prev = std::min(eta_cur, (lo + frac) * sol.deta);
        return true;
    };

    constexpr int NB_L = 32;
    double ll0 = std::log(cfg.mu), ll1 = std::log(cfg.P_uv);
    double dll = (ll1 - ll0) / NB_L;
    double l_edge[NB_L + 1];
    for (int b = 0; b <= NB_L; ++b) l_edge[b] = std::exp(ll0 + b * dll);
    std::vector<BackPointResult> results(k_pts.size());

    for (size_t ip = 0; ip < k_pts.size(); ++ip) {
        double k_hard = k_pts[ip];
        double sum_r = 0.0, sum_r2 = 0.0, max_r = 0.0, sum_n = 0.0;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            Rng rng(seed + 7919ULL * (ip + 1) + 104729ULL * (tid + 1));
            double lr = 0.0, lr2 = 0.0, lmax = 0.0, ln = 0.0;
            struct Step { double eta; double k_cur; double cos_dp; };
            std::vector<Step> chain;
            chain.reserve(64);
            double env[NB_L], ecdf[NB_L];

            #pragma omp for schedule(static)
            for (long long ev = 0; ev < n_per_k; ++ev) {
                chain.clear();
                double eta_cur = eta_target;
                double kx = k_hard, ky = 0.0, k_cur = k_hard;
                while (eta_cur > 0.0) {
                    double eta_prev = 0.0;
                    if (!sample_eta_prev(eta_cur, k_cur, rng.uniform(), eta_prev)) break;
                    double tot_env = 0.0;
                    for (int b = 0; b < NB_L; ++b) {
                        double la = l_edge[b], lb = l_edge[b + 1];
                        double qmin = (k_cur >= la && k_cur <= lb) ? cfg.k_min
                                    : std::max(cfg.k_min, std::min(std::fabs(k_cur - la), std::fabs(k_cur - lb)));
                        double qmax = std::min(cfg.k_max, k_cur + lb);
                        double mxN = sol.max_N_in_range(eta_prev, qmin, qmax);
                        env[b] = mxN * 1.05;
                        tot_env += env[b];
                        ecdf[b] = tot_env;
                    }
                    if (tot_env <= 0.0) break;
                    double qx = 0.0, qy = 0.0, q = 0.0;
                    while (true) {
                        double u = rng.uniform() * tot_env;
                        int b = std::min(NB_L - 1, static_cast<int>(std::lower_bound(ecdf, ecdf + NB_L, u) - ecdf));
                        double l = std::exp(ll0 + (b + rng.uniform()) * dll);
                        double th = 2.0 * PI * rng.uniform();
                        qx = kx + l * std::cos(th);
                        qy = ky + l * std::sin(th);
                        q = std::hypot(qx, qy);
                        if (q < cfg.k_min || q > cfg.k_max) continue;
                        if (rng.uniform() * env[b] <= sol.N_at(eta_prev, q)) break;
                    }
                    double cdp = (kx * qx + ky * qy) / (k_cur * q);
                    chain.push_back({eta_prev, k_cur, cdp});
                    eta_cur = eta_prev;
                    kx = qx; ky = qy; k_cur = q;
                }
                // Forward spin-density-matrix pass from eta = 0 -> eta_target
                // (uses ONLY initial MV r(0, k0) and unpolarized N(eta, k))
                double N0 = sol.interp_1d(&sol.N_tab[0], k_cur);
                double H0 = sol.interp_1d(&sol.H_tab[0], k_cur);
                double r = (N0 > 0.0) ? (H0 / N0) : 0.0;
                double eta_from = 0.0, k_leg = k_cur;
                for (int m = static_cast<int>(chain.size()) - 1; m >= 0; --m) {
                    const auto& st = chain[m];
                    r *= sol.D_dep(st.eta, eta_from, k_leg);
                    double a_k, b_k;
                    kernel_ab(cfg.kmode, st.cos_dp, a_k, b_k);
                    r = a_k * r + b_k;
                    eta_from = st.eta;
                    k_leg = st.k_cur;
                }
                r *= sol.D_dep(eta_target, eta_from, k_leg);
                lr += r; lr2 += r * r;
                lmax = std::max(lmax, std::fabs(r));
                ln += static_cast<double>(chain.size());
            }
            #pragma omp critical
            { sum_r += lr; sum_r2 += lr2; max_r = std::max(max_r, lmax); sum_n += ln; }
        }
        BackPointResult br;
        br.k = k_hard;
        br.N_pde = sol.N_at(eta_target, k_hard);
        br.H_pde = sol.H_at(eta_target, k_hard);
        br.r_pde = br.H_pde / br.N_pde;
        br.r_mc = sum_r / n_per_k;
        br.r_err = std::sqrt(std::max(0.0, sum_r2 / n_per_k - br.r_mc * br.r_mc) / n_per_k);
        br.max_abs_r = max_r;
        br.mean_n_glr = sum_n / n_per_k;
        results[ip] = br;
    }
    return results;
}

// ============================================================================
// 6. Joint Two-Stage Polarized CSS + GLR PDE & Backward Shower
// ============================================================================

struct CssSolution {
    PdeSolution glr;
    double Q0 = 3.0, Q1 = 13.0, ab_css = 0.15;
    double beta0_swz = 11.0 / 12.0 - 3.0 / 18.0;
    int nQ = 100;
    double dlnQ2 = 0.0;
    std::vector<double> N_tab, H_tab, I_S_tab;
    static constexpr int RMQ_K = 9;
    std::vector<double> rmq_N;

    void build_rmq() {
        int nk = glr.cfg.nk;
        rmq_N.resize(static_cast<size_t>(nQ + 1) * RMQ_K * nk);
        for (int t = 0; t <= nQ; ++t) {
            double* base = &rmq_N[static_cast<size_t>(t) * RMQ_K * nk];
            std::copy(&N_tab[t * nk], &N_tab[(t + 1) * nk], base);
            for (int lv = 1; lv < RMQ_K; ++lv) {
                int half = 1 << (lv - 1);
                double* prev = base + (lv - 1) * nk;
                double* curr = base + lv * nk;
                for (int i = 0; i < nk; ++i) {
                    int j = std::min(nk - 1, i + half);
                    curr[i] = std::max(prev[i], prev[j]);
                }
            }
        }
    }

    inline double rmq_row(int t, int i_lo, int i_hi) const {
        int nk = glr.cfg.nk;
        int len = i_hi - i_lo + 1;
        int lv = (len > 1) ? (31 - __builtin_clz(len)) : 0;
        const double* row = &rmq_N[(static_cast<size_t>(t) * RMQ_K + lv) * nk];
        return std::max(row[i_lo], row[i_hi - (1 << lv) + 1]);
    }

    double interp_2d(const std::vector<double>& tab, double s, double k) const {
        if (k < glr.cfg.k_min || k > glr.cfg.k_max) return 0.0;
        double te = std::clamp(s / dlnQ2, 0.0, static_cast<double>(nQ));
        int t0 = std::min(nQ - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        return (1.0 - ft) * glr.interp_1d(&tab[t0 * glr.cfg.nk], k) +
               ft * glr.interp_1d(&tab[(t0 + 1) * glr.cfg.nk], k);
    }

    double max_N_in_range(double s, double qmin, double qmax) const {
        const auto& cfg = glr.cfg;
        double lo = std::max(cfg.k_min, qmin), hi = std::min(cfg.k_max, qmax);
        if (lo > hi) return 0.0;
        double te = std::clamp(s / dlnQ2, 0.0, static_cast<double>(nQ));
        int t0 = std::min(nQ - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        int i_lo = std::clamp(static_cast<int>(std::floor((std::log(lo) - glr.lk_grid[0]) / glr.dlk)), 0, cfg.nk - 1);
        int i_hi = std::clamp(static_cast<int>(std::ceil((std::log(hi) - glr.lk_grid[0]) / glr.dlk)), 0, cfg.nk - 1);
        return (1.0 - ft) * rmq_row(t0, i_lo, i_hi) + ft * rmq_row(t0 + 1, i_lo, i_hi);
    }
};

static CssSolution solve_css_stage(const PdeSolution& glr, double Q0 = 3.0, double Q1 = 13.0, double ab_css = 0.15) {
    CssSolution css;
    css.glr = glr; css.Q0 = Q0; css.Q1 = Q1; css.ab_css = ab_css;
    const auto& cfg = glr.cfg;
    double Ltot = std::log((Q1 * Q1) / (Q0 * Q0));
    css.dlnQ2 = Ltot / css.nQ;
    css.N_tab.resize((css.nQ + 1) * cfg.nk);
    css.H_tab.resize((css.nQ + 1) * cfg.nk);
    css.I_S_tab.assign(css.nQ + 1, 0.0);
    std::copy(&glr.N_tab[cfg.neta * cfg.nk], &glr.N_tab[(cfg.neta + 1) * cfg.nk], css.N_tab.begin());
    std::copy(&glr.H_tab[cfg.neta * cfg.nk], &glr.H_tab[(cfg.neta + 1) * cfg.nk], css.H_tab.begin());

    int nl = 48, nth = 80;
    std::vector<double> lx, lw, tx, tw;
    gauss_legendre(nl, lx, lw);
    gauss_legendre(nth, tx, tw);
    double lk0 = glr.lk_grid[0];

    auto css_rhs = [&](double s_rel, const std::vector<double>& N, const std::vector<double>& H,
                       std::vector<double>& dN, std::vector<double>& dH) {
        double Q = Q0 * std::exp(0.5 * s_rel);
        double ll0 = std::log(cfg.mu), ll1 = std::log(Q);
        double damp = ab_css * (0.5 * std::log((Q * Q) / (cfg.mu * cfg.mu)) - css.beta0_swz);
        dN.assign(cfg.nk, 0.0);
        dH.assign(cfg.nk, 0.0);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < cfg.nk; ++i) {
            double k = glr.k_grid[i], rN = 0.0, rH = 0.0;
            double pref = ab_css / (2.0 * PI);
            std::vector<std::pair<double, double>> segs;
            if (k > cfg.mu && k < Q) {
                double lkc = std::log(k);
                segs.push_back({ll0, lkc});
                segs.push_back({lkc, ll1});
            } else {
                segs.push_back({ll0, ll1});
            }
            for (auto [sa, sb] : segs) {
                double mid_l = 0.5 * (sa + sb), half_l = 0.5 * (sb - sa);
                for (int il = 0; il < nl; ++il) {
                    double l = std::exp(mid_l + half_l * lx[il]), wl = half_l * lw[il];
                    for (int it = 0; it < nth; ++it) {
                        double th = 0.5 * PI * (tx[it] + 1.0), wth = PI * tw[it];
                        double cth = std::cos(th), q2 = k * k + l * l + 2.0 * k * l * cth;
                        if (q2 <= 0.0) continue;
                        double q = std::sqrt(q2);
                        if (q < cfg.k_min || q > cfg.k_max) continue;
                        double cdp = (k + l * cth) / q;
                        double c2dp = 2.0 * cdp * cdp - 1.0;
                        double idx = (std::log(q) - lk0) / glr.dlk;
                        int j0 = std::clamp(static_cast<int>(std::floor(idx)), 0, cfg.nk - 2);
                        double f = std::clamp(idx - j0, 0.0, 1.0);
                        double Nq = (1.0 - f) * N[j0] + f * N[j0 + 1];
                        double Hq = (1.0 - f) * H[j0] + f * H[j0 + 1];
                        double wt = pref * wl * wth;
                        rN += wt * Nq;
                        rH += wt * c2dp * Hq;
                    }
                }
            }
            dN[i] = rN - damp * N[i];
            dH[i] = rH - damp * H[i];
        }
    };

    std::vector<double> N(css.N_tab.begin(), css.N_tab.begin() + cfg.nk);
    std::vector<double> H(css.H_tab.begin(), css.H_tab.begin() + cfg.nk);
    std::vector<double> k1N, k1H, k2N, k2H, k3N, k3H, k4N, k4H, tN(cfg.nk), tH(cfg.nk);
    double dt = css.dlnQ2;
    double lnQ02mu2 = std::log((Q0 * Q0) / (cfg.mu * cfg.mu));
    for (int t = 0; t < css.nQ; ++t) {
        double s0 = t * dt;
        css_rhs(s0, N, H, k1N, k1H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + 0.5 * dt * k1N[i]; tH[i] = H[i] + 0.5 * dt * k1H[i]; }
        css_rhs(s0 + 0.5 * dt, tN, tH, k2N, k2H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + 0.5 * dt * k2N[i]; tH[i] = H[i] + 0.5 * dt * k2H[i]; }
        css_rhs(s0 + 0.5 * dt, tN, tH, k3N, k3H);
        for (int i = 0; i < cfg.nk; ++i) { tN[i] = N[i] + dt * k3N[i]; tH[i] = H[i] + dt * k3H[i]; }
        css_rhs(s0 + dt, tN, tH, k4N, k4H);
        for (int i = 0; i < cfg.nk; ++i) {
            N[i] += (dt / 6.0) * (k1N[i] + 2.0 * k2N[i] + 2.0 * k3N[i] + k4N[i]);
            H[i] += (dt / 6.0) * (k1H[i] + 2.0 * k2H[i] + 2.0 * k3H[i] + k4H[i]);
            css.N_tab[(t + 1) * cfg.nk + i] = N[i];
            css.H_tab[(t + 1) * cfg.nk + i] = H[i];
        }
        double s1 = (t + 1) * dt;
        css.I_S_tab[t + 1] = ab_css * ((0.5 * lnQ02mu2 - css.beta0_swz) * s1 + 0.25 * s1 * s1);
    }
    css.build_rmq();
    return css;
}

// Exclusive dijet observable accumulator
struct DijetObsResult {
    std::string label;
    double A_hard = 0.0;
    double v2_pde = 0.0, v2_mc = 0.0, v2_err = 0.0;
    double s2_mc = 0.0, s2_err = 0.0;
    double c4_mc = 0.0, c4_err = 0.0;
};

static void run_css_glr_and_exclusive(
    const CssSolution& css, const std::vector<double>& k_pts,
    long long n_per_k, uint64_t seed,
    std::vector<BackPointResult>& css_pts,
    std::vector<DijetObsResult>& exclusive_obs) {
    const auto& sol = css.glr;
    const auto& cfg = sol.cfg;
    std::vector<double> F_glr((cfg.neta + 1) * cfg.nk);
    for (int t = 0; t <= cfg.neta; ++t)
        for (int i = 0; i < cfg.nk; ++i)
            F_glr[t * cfg.nk + i] = std::log(std::max(1e-300, sol.N_tab[t * cfg.nk + i])) + sol.I_Delta_tab[t * cfg.nk + i];

    std::vector<double> F_css((css.nQ + 1) * cfg.nk);
    for (int t = 0; t <= css.nQ; ++t)
        for (int i = 0; i < cfg.nk; ++i)
            F_css[t * cfg.nk + i] = std::log(std::max(1e-300, css.N_tab[t * cfg.nk + i])) + css.I_S_tab[t];

    auto F_interp = [&](const std::vector<double>& F, int nt, double dt, double tval, double k) {
        double te = std::clamp(tval / dt, 0.0, static_cast<double>(nt));
        int t0 = std::min(nt - 1, static_cast<int>(std::floor(te)));
        double ft = te - t0;
        return (1.0 - ft) * sol.interp_1d(&F[t0 * cfg.nk], k) +
               ft * sol.interp_1d(&F[(t0 + 1) * cfg.nk], k);
    };
    auto sample_t_prev = [&](const std::vector<double>& F, int nt, double dt,
                             double t_cur, double k, double u, double& t_prev) {
        double tgt = F_interp(F, nt, dt, t_cur, k) + std::log(u);
        if (tgt <= sol.interp_1d(&F[0], k)) return false;
        int hi = std::min(nt, static_cast<int>(std::ceil(t_cur / dt))), lo = 0;
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (sol.interp_1d(&F[mid * cfg.nk], k) < tgt) lo = mid; else hi = mid;
        }
        double f0 = sol.interp_1d(&F[lo * cfg.nk], k), f1 = sol.interp_1d(&F[hi * cfg.nk], k);
        double frac = (f1 > f0) ? std::clamp((tgt - f0) / (f1 - f0), 0.0, 1.0) : 0.0;
        t_prev = std::min(t_cur, (lo + frac) * dt);
        return true;
    };

    constexpr int NB_L = 32;
    double ll0 = std::log(cfg.mu);
    double ll1_glr = std::log(cfg.P_uv), dll_glr = (ll1_glr - ll0) / NB_L;
    double l_edge_glr[NB_L + 1];
    for (int b = 0; b <= NB_L; ++b) l_edge_glr[b] = std::exp(ll0 + b * dll_glr);
    css_pts.resize(k_pts.size());

    // Four physical EIC dijet / heavy-quark pair hard-process configurations at k = 2.0 GeV
    // 1) Massless DIS gamma*_L (Q^2 = 4 P_t^2, z=0.5, m=0): A_L = +1.0 (GLR eta=4)
    // 2) Massless DIS gamma*_T (Q^2 = 4 P_t^2, z=0.5, m=0): A_T = -1.0 (GLR eta=4)
    // 3) Heavy charm photoproduction gamma_T -> c cbar (Q=0, P_t=2.0, m_c=1.3, z=0.5): A_T > 0
    // 4) Massless DIS gamma*_L with full CSS+GLR (Q=13 GeV, eta=4.0): A_L = +1.0
    auto calc_AT = [](double z, double Pt, double Q2, double mQ) {
        double ef2 = z * (1.0 - z) * Q2 + mQ * mQ;
        double zz = z * z + (1.0 - z) * (1.0 - z);
        double num = 2.0 * mQ * mQ * Pt * Pt - 2.0 * zz * ef2 * Pt * Pt;
        double den = zz * (Pt * Pt * Pt * Pt + ef2 * ef2) + 2.0 * mQ * mQ * Pt * Pt;
        return num / den;
    };
    double A_charm_photo = calc_AT(0.5, 2.0, 0.0, 1.3);
    double A_charm_dis = calc_AT(0.5, 2.0, 10.0, 1.3);

    struct ExSpec { std::string label; double k; bool use_css; double A; };
    std::vector<ExSpec> specs = {
        {"DIS gamma*_L -> q qbar (GLR eta=4, k=2.0, A=+1)", 2.0, false, +1.0},
        {"DIS gamma*_T -> q qbar (GLR eta=4, k=2.0, Q=2Pt, A=-1)", 2.0, false, -1.0},
        {"Photo gamma_T -> c cbar (GLR eta=4, k=2.0, m_c=1.3, Q=0)", 2.0, false, A_charm_photo},
        {"DIS gamma*_T -> c cbar (GLR eta=4, k=2.0, m_c=1.3, Q^2=10)", 2.0, false, A_charm_dis},
        {"DIS gamma*_L -> q qbar (CSS Q=13 + GLR eta=4, k=2.0, A=+1)", 2.0, true, +1.0},
        {"DIS gamma*_T -> q qbar (CSS Q=13 + GLR eta=4, k=6.0, Q=2Pt, A=-1)", 6.0, true, -1.0}
    };

    // Part A: CSS+GLR across all k_pts (comparing step-by-step vs lab-frame Stokes)
    for (size_t ip = 0; ip < k_pts.size(); ++ip) {
        double k_hard = k_pts[ip];
        double sum_r = 0.0, sum_r2 = 0.0, sum_rl = 0.0, sum_rl2 = 0.0;
        double max_r = 0.0, sum_nc = 0.0, sum_ng = 0.0;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            Rng rng(seed + 7919ULL * (ip + 1) + 104729ULL * (tid + 1));
            double lr = 0.0, lr2 = 0.0, lrl = 0.0, lrl2 = 0.0, lmax = 0.0, lnc = 0.0, lng = 0.0;
            struct Step { double eta; double k_cur; double cos_dp; };
            std::vector<Step> glr_chain; glr_chain.reserve(64);
            std::vector<double> css_cos2; css_cos2.reserve(64);
            double env[NB_L], ecdf[NB_L];

            #pragma omp for schedule(static)
            for (long long ev = 0; ev < n_per_k; ++ev) {
                double kx = k_hard, ky = 0.0, k_cur = k_hard;
                css_cos2.clear(); glr_chain.clear();

                // Stage 1: CSS backward Q1 -> Q0
                double s_cur = css.nQ * css.dlnQ2;
                while (s_cur > 0.0) {
                    double s_prev = 0.0;
                    if (!sample_t_prev(F_css, css.nQ, css.dlnQ2, s_cur, k_cur, rng.uniform(), s_prev)) break;
                    double Q_prev = css.Q0 * std::exp(0.5 * s_prev);
                    double ll1 = std::log(Q_prev), dll = (ll1 - ll0) / NB_L;
                    double tot = 0.0, mul = std::exp(dll), la = cfg.mu;
                    for (int b = 0; b < NB_L; ++b) {
                        double lb = la * mul;
                        double qmin = (k_cur >= la && k_cur <= lb) ? cfg.k_min
                                    : std::max(cfg.k_min, std::min(std::fabs(k_cur - la), std::fabs(k_cur - lb)));
                        double qmax = std::min(cfg.k_max, k_cur + lb);
                        env[b] = css.max_N_in_range(s_prev, qmin, qmax) * 1.05;
                        tot += env[b]; ecdf[b] = tot;
                        la = lb;
                    }
                    if (tot <= 0.0) break;
                    double qx = 0.0, qy = 0.0, q = 0.0;
                    while (true) {
                        double u = rng.uniform() * tot;
                        int b = std::min(NB_L - 1, static_cast<int>(std::lower_bound(ecdf, ecdf + NB_L, u) - ecdf));
                        double l = std::exp(ll0 + (b + rng.uniform()) * dll);
                        double th = 2.0 * PI * rng.uniform();
                        qx = kx + l * std::cos(th); qy = ky + l * std::sin(th);
                        q = std::hypot(qx, qy);
                        if (q < cfg.k_min || q > cfg.k_max) continue;
                        if (rng.uniform() * env[b] <= css.interp_2d(css.N_tab, s_prev, q)) break;
                    }
                    double cdp = (kx * qx + ky * qy) / (k_cur * q);
                    css_cos2.push_back(2.0 * cdp * cdp - 1.0);
                    s_cur = s_prev; kx = qx; ky = qy; k_cur = q;
                }
                // Record intermediate momentum after CSS stage (for lab-frame Stokes transport)
                double phi_int = std::atan2(ky, kx); // phi_hard = 0 since initial k_hard = (k_hard, 0)

                // Stage 2: GLR backward eta_max -> 0
                double eta_cur = cfg.eta_max;
                while (eta_cur > 0.0) {
                    double eta_prev = 0.0;
                    if (!sample_t_prev(F_glr, cfg.neta, sol.deta, eta_cur, k_cur, rng.uniform(), eta_prev)) break;
                    double tot = 0.0;
                    for (int b = 0; b < NB_L; ++b) {
                        double la = l_edge_glr[b], lb = l_edge_glr[b + 1];
                        double qmin = (k_cur >= la && k_cur <= lb) ? cfg.k_min
                                    : std::max(cfg.k_min, std::min(std::fabs(k_cur - la), std::fabs(k_cur - lb)));
                        double qmax = std::min(cfg.k_max, k_cur + lb);
                        env[b] = sol.max_N_in_range(eta_prev, qmin, qmax) * 1.05;
                        tot += env[b]; ecdf[b] = tot;
                    }
                    if (tot <= 0.0) break;
                    double qx = 0.0, qy = 0.0, q = 0.0;
                    while (true) {
                        double u = rng.uniform() * tot;
                        int b = std::min(NB_L - 1, static_cast<int>(std::lower_bound(ecdf, ecdf + NB_L, u) - ecdf));
                        double l = std::exp(ll0 + (b + rng.uniform()) * dll_glr);
                        double th = 2.0 * PI * rng.uniform();
                        qx = kx + l * std::cos(th); qy = ky + l * std::sin(th);
                        q = std::hypot(qx, qy);
                        if (q < cfg.k_min || q > cfg.k_max) continue;
                        if (rng.uniform() * env[b] <= sol.N_at(eta_prev, q)) break;
                    }
                    double cdp = (kx * qx + ky * qy) / (k_cur * q);
                    glr_chain.push_back({eta_prev, k_cur, cdp});
                    eta_cur = eta_prev; kx = qx; ky = qy; k_cur = q;
                }

                // Forward pass through GLR stage
                double N0 = sol.interp_1d(&sol.N_tab[0], k_cur);
                double H0 = sol.interp_1d(&sol.H_tab[0], k_cur);
                double r_int = (N0 > 0.0) ? (H0 / N0) : 0.0;
                double eta_from = 0.0, k_leg = k_cur;
                for (int m = static_cast<int>(glr_chain.size()) - 1; m >= 0; --m) {
                    const auto& st = glr_chain[m];
                    r_int *= sol.D_dep(st.eta, eta_from, k_leg);
                    double a_k, b_k;
                    kernel_ab(cfg.kmode, st.cos_dp, a_k, b_k);
                    r_int = a_k * r_int + b_k;
                    eta_from = st.eta; k_leg = st.k_cur;
                }
                r_int *= sol.D_dep(cfg.eta_max, eta_from, k_leg);

                // Method 1: step-by-step cos(2*dphi_j) product across CSS emissions
                double r_step = r_int;
                for (int m = static_cast<int>(css_cos2.size()) - 1; m >= 0; --m) r_step *= css_cos2[m];
                // Method 2: exact 2x2 lab-frame Stokes matrix transport across CSS stage
                double r_lab = r_int * std::cos(2.0 * (0.0 - phi_int));

                lr += r_step; lr2 += r_step * r_step;
                lrl += r_lab; lrl2 += r_lab * r_lab;
                lmax = std::max(lmax, std::max(std::fabs(r_step), std::fabs(r_lab)));
                lnc += static_cast<double>(css_cos2.size());
                lng += static_cast<double>(glr_chain.size());
            }
            #pragma omp critical
            {
                sum_r += lr; sum_r2 += lr2;
                sum_rl += lrl; sum_rl2 += lrl2;
                max_r = std::max(max_r, lmax);
                sum_nc += lnc; sum_ng += lng;
            }
        }
        BackPointResult br;
        br.k = k_hard;
        br.N_pde = sol.interp_1d(&css.N_tab[css.nQ * cfg.nk], k_hard);
        br.H_pde = sol.interp_1d(&css.H_tab[css.nQ * cfg.nk], k_hard);
        br.r_pde = br.H_pde / br.N_pde;
        br.r_mc = sum_r / n_per_k;
        br.r_err = std::sqrt(std::max(0.0, sum_r2 / n_per_k - br.r_mc * br.r_mc) / n_per_k);
        br.r_lab_mc = sum_rl / n_per_k;
        br.r_lab_err = std::sqrt(std::max(0.0, sum_rl2 / n_per_k - br.r_lab_mc * br.r_lab_mc) / n_per_k);
        br.max_abs_r = max_r;
        br.mean_n_css = sum_nc / n_per_k;
        br.mean_n_glr = sum_ng / n_per_k;
        css_pts[ip] = br;
    }

    // Part B: Exclusive final-state dijet/Q Qbar unweighted azimuthal sampling
    exclusive_obs.resize(specs.size());
    for (size_t is = 0; is < specs.size(); ++is) {
        const auto& sp = specs[is];
        double k_hard = sp.k;
        double sc2 = 0.0, sc2_2 = 0.0, ss2 = 0.0, ss2_2 = 0.0, sc4 = 0.0, sc4_2 = 0.0;
        long long n_ex = n_per_k;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            Rng rng(seed + 524287ULL * (is + 1) + 104729ULL * (tid + 1));
            double lc2 = 0.0, lc2_2 = 0.0, ls2 = 0.0, ls2_2 = 0.0, lc4 = 0.0, lc4_2 = 0.0;
            struct Step { double eta; double k_cur; double cos_dp; };
            std::vector<Step> glr_chain; glr_chain.reserve(64);
            std::vector<double> css_cos2; css_cos2.reserve(64);
            double env[NB_L], ecdf[NB_L];

            #pragma omp for schedule(static)
            for (long long ev = 0; ev < n_ex; ++ev) {
                double phi_k0 = 2.0 * PI * rng.uniform(); // random lab orientation of dijet imbalance k_perp
                double kx = k_hard * std::cos(phi_k0), ky = k_hard * std::sin(phi_k0), k_cur = k_hard;
                css_cos2.clear(); glr_chain.clear();

                if (sp.use_css) {
                    double s_cur = css.nQ * css.dlnQ2;
                    while (s_cur > 0.0) {
                        double s_prev = 0.0;
                        if (!sample_t_prev(F_css, css.nQ, css.dlnQ2, s_cur, k_cur, rng.uniform(), s_prev)) break;
                        double Q_prev = css.Q0 * std::exp(0.5 * s_prev);
                        double ll1 = std::log(Q_prev), dll = (ll1 - ll0) / NB_L;
                        double tot = 0.0;
                        for (int b = 0; b < NB_L; ++b) {
                            double la = std::exp(ll0 + b * dll), lb = std::exp(ll0 + (b + 1) * dll);
                            double qmin = (k_cur >= la && k_cur <= lb) ? cfg.k_min
                                        : std::max(cfg.k_min, std::min(std::fabs(k_cur - la), std::fabs(k_cur - lb)));
                            double qmax = std::min(cfg.k_max, k_cur + lb);
                            env[b] = css.max_N_in_range(s_prev, qmin, qmax) * 1.05;
                            tot += env[b]; ecdf[b] = tot;
                        }
                        if (tot <= 0.0) break;
                        double qx = 0.0, qy = 0.0, q = 0.0;
                        while (true) {
                            double u = rng.uniform() * tot;
                            int b = std::min(NB_L - 1, static_cast<int>(std::lower_bound(ecdf, ecdf + NB_L, u) - ecdf));
                            double l = std::exp(ll0 + (b + rng.uniform()) * dll);
                            double th = 2.0 * PI * rng.uniform();
                            qx = kx + l * std::cos(th); qy = ky + l * std::sin(th);
                            q = std::hypot(qx, qy);
                            if (q < cfg.k_min || q > cfg.k_max) continue;
                            if (rng.uniform() * env[b] <= css.interp_2d(css.N_tab, s_prev, q)) break;
                        }
                        double cdp = (kx * qx + ky * qy) / (k_cur * q);
                        css_cos2.push_back(2.0 * cdp * cdp - 1.0);
                        s_cur = s_prev; kx = qx; ky = qy; k_cur = q;
                    }
                }
                double eta_cur = cfg.eta_max;
                while (eta_cur > 0.0) {
                    double eta_prev = 0.0;
                    if (!sample_t_prev(F_glr, cfg.neta, sol.deta, eta_cur, k_cur, rng.uniform(), eta_prev)) break;
                    double tot = 0.0;
                    for (int b = 0; b < NB_L; ++b) {
                        double la = l_edge_glr[b], lb = l_edge_glr[b + 1];
                        double qmin = (k_cur >= la && k_cur <= lb) ? cfg.k_min
                                    : std::max(cfg.k_min, std::min(std::fabs(k_cur - la), std::fabs(k_cur - lb)));
                        double qmax = std::min(cfg.k_max, k_cur + lb);
                        env[b] = sol.max_N_in_range(eta_prev, qmin, qmax) * 1.05;
                        tot += env[b]; ecdf[b] = tot;
                    }
                    if (tot <= 0.0) break;
                    double qx = 0.0, qy = 0.0, q = 0.0;
                    while (true) {
                        double u = rng.uniform() * tot;
                        int b = std::min(NB_L - 1, static_cast<int>(std::lower_bound(ecdf, ecdf + NB_L, u) - ecdf));
                        double l = std::exp(ll0 + (b + rng.uniform()) * dll_glr);
                        double th = 2.0 * PI * rng.uniform();
                        qx = kx + l * std::cos(th); qy = ky + l * std::sin(th);
                        q = std::hypot(qx, qy);
                        if (q < cfg.k_min || q > cfg.k_max) continue;
                        if (rng.uniform() * env[b] <= sol.N_at(eta_prev, q)) break;
                    }
                    double cdp = (kx * qx + ky * qy) / (k_cur * q);
                    glr_chain.push_back({eta_prev, k_cur, cdp});
                    eta_cur = eta_prev; kx = qx; ky = qy; k_cur = q;
                }

                double N0 = sol.interp_1d(&sol.N_tab[0], k_cur);
                double H0 = sol.interp_1d(&sol.H_tab[0], k_cur);
                double r = (N0 > 0.0) ? (H0 / N0) : 0.0;
                double eta_from = 0.0, k_leg = k_cur;
                for (int m = static_cast<int>(glr_chain.size()) - 1; m >= 0; --m) {
                    const auto& st = glr_chain[m];
                    r *= sol.D_dep(st.eta, eta_from, k_leg);
                    double a_k, b_k;
                    kernel_ab(cfg.kmode, st.cos_dp, a_k, b_k);
                    r = a_k * r + b_k;
                    eta_from = st.eta; k_leg = st.k_cur;
                }
                r *= sol.D_dep(cfg.eta_max, eta_from, k_leg);
                for (int m = static_cast<int>(css_cos2.size()) - 1; m >= 0; --m) r *= css_cos2[m];

                // Unweighted sampling of exclusive dijet relative azimuth phi_P = phi_k0 + dphi
                double coeff = sp.A * r;
                double dphi = 0.0;
                while (true) {
                    dphi = 2.0 * PI * rng.uniform();
                    if (rng.uniform() * (1.0 + std::fabs(coeff)) <= 1.0 + coeff * std::cos(2.0 * dphi)) break;
                }
                double phi_P = phi_k0 + dphi;
                // Reconstruct explicit quark & antiquark transverse momenta (z = 0.5, Pt = 5 GeV)
                double Pt = 5.0;
                double p1x = 0.5 * k_hard * std::cos(phi_k0) + Pt * std::cos(phi_P);
                double p1y = 0.5 * k_hard * std::sin(phi_k0) + Pt * std::sin(phi_P);
                double p2x = 0.5 * k_hard * std::cos(phi_k0) - Pt * std::cos(phi_P);
                double p2y = 0.5 * k_hard * std::sin(phi_k0) - Pt * std::sin(phi_P);
                double qx_rec = p1x + p2x, qy_rec = p1y + p2y;
                double Px_rec = 0.5 * (p1x - p2x), Py_rec = 0.5 * (p1y - p2y);
                double phi_rec = std::atan2(Py_rec, Px_rec) - std::atan2(qy_rec, qx_rec);
                double c2 = std::cos(2.0 * phi_rec);
                double s2 = std::sin(2.0 * phi_rec);
                double c4 = std::cos(4.0 * phi_rec);
                lc2 += c2; lc2_2 += c2 * c2;
                ls2 += s2; ls2_2 += s2 * s2;
                lc4 += c4; lc4_2 += c4 * c4;
            }
            #pragma omp critical
            {
                sc2 += lc2; sc2_2 += lc2_2;
                ss2 += ls2; ss2_2 += ls2_2;
                sc4 += lc4; sc4_2 += lc4_2;
            }
        }
        DijetObsResult dr;
        dr.label = sp.label;
        dr.A_hard = sp.A;
        double r_pde = sp.use_css
            ? (sol.interp_1d(&css.H_tab[css.nQ * cfg.nk], k_hard) / sol.interp_1d(&css.N_tab[css.nQ * cfg.nk], k_hard))
            : (sol.H_at(cfg.eta_max, k_hard) / sol.N_at(cfg.eta_max, k_hard));
        dr.v2_pde = 0.5 * sp.A * r_pde;
        dr.v2_mc = sc2 / n_ex;
        dr.v2_err = std::sqrt(std::max(0.0, sc2_2 / n_ex - dr.v2_mc * dr.v2_mc) / n_ex);
        dr.s2_mc = ss2 / n_ex;
        dr.s2_err = std::sqrt(std::max(0.0, ss2_2 / n_ex - dr.s2_mc * dr.s2_mc) / n_ex);
        dr.c4_mc = sc4 / n_ex;
        dr.c4_err = std::sqrt(std::max(0.0, sc4_2 / n_ex - dr.c4_mc * dr.c4_mc) / n_ex);
        exclusive_obs[is] = dr;
    }
}

// ============================================================================
// 7. Coordinate-Space BK-Gaussian WW Benchmark
// ============================================================================

static bool run_bk_gaussian_check() {
    double ab = 0.15, Qs0_sq = 1.0, m = 0.24;
    int nr = 240;
    double lr0 = std::log(1e-4), lr1 = std::log(60.0), dlr = (lr1 - lr0) / (nr - 1);
    std::vector<double> r_grid(nr), SF(nr);
    for (int i = 0; i < nr; ++i) {
        r_grid[i] = std::exp(lr0 + i * dlr);
        double mr = m * r_grid[i];
        double Gam = (mr < 30.0) ? (Qs0_sq / (2.0 * m * m)) * std::max(0.0, 1.0 - mr * std::cyl_bessel_k(1.0, mr))
                                 : (Qs0_sq / (2.0 * m * m));
        SF[i] = std::exp(-0.5 * Gam);
    }
    int nphi = 32;
    std::vector<double> px, pw;
    gauss_legendre(nphi, px, pw);
    std::vector<double> phi(nphi), wphi(nphi);
    for (int p = 0; p < nphi; ++p) { phi[p] = 0.5 * PI * (px[p] + 1.0); wphi[p] = PI * pw[p]; }

    auto bk_rhs = [&](const std::vector<double>& S) {
        std::vector<double> out(nr, 0.0);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nr; ++i) {
            double r = r_grid[i], sum = 0.0;
            for (int j = 0; j < nr; ++j) {
                double r1 = r_grid[j], Sj = S[j], loc = 0.0;
                for (int p = 0; p < nphi; ++p) {
                    double r2sq = r * r + r1 * r1 - 2.0 * r * r1 * std::cos(phi[p]);
                    if (r2sq < 1e-18) continue;
                    double r2 = std::sqrt(r2sq), S2;
                    if (r2 <= r_grid[0]) S2 = 1.0;
                    else if (r2 >= r_grid.back()) S2 = S.back();
                    else {
                        double idx = (std::log(r2) - lr0) / dlr;
                        int k0 = std::clamp(static_cast<int>(std::floor(idx)), 0, nr - 2);
                        double f = idx - k0;
                        S2 = (1.0 - f) * S[k0] + f * S[k0 + 1];
                    }
                    loc += wphi[p] * (r * r / r2sq) * (Sj * S2 - S[i]);
                }
                sum += loc * dlr;
            }
            out[i] = (ab / (2.0 * PI)) * sum;
        }
        return out;
    };

    bool ok = true;
    auto report = [&](double eta, const std::vector<double>& S) {
        std::vector<double> SA(nr), Gam(nr), d1(nr, 0.0), d2(nr, 0.0);
        for (int i = 0; i < nr; ++i) { SA[i] = std::max(1e-300, S[i] * S[i]); Gam[i] = -std::log(SA[i]); }
        int iqs = 0; double best = 1e9;
        for (int i = 0; i < nr; ++i) {
            double d = std::fabs(SA[i] - std::exp(-0.5));
            if (d < best) { best = d; iqs = i; }
        }
        double Qs = std::sqrt(2.0) / r_grid[iqs];
        for (int i = 1; i < nr - 1; ++i) {
            d1[i] = (Gam[i + 1] - Gam[i - 1]) / (2.0 * dlr);
            d2[i] = (Gam[i + 1] - 2.0 * Gam[i] + Gam[i - 1]) / (dlr * dlr);
        }
        std::cout << "  BK-Gaussian eta=" << std::fixed << std::setprecision(1) << eta
                  << " (Qs=" << std::setprecision(3) << Qs << " GeV):";
        double prev_r = -1.0;
        for (double xq : {0.3, 0.6, 1.0, 2.0, 4.0}) {
            double k = xq * Qs, Gv = 0.0, Hv = 0.0;
            for (int i = 1; i < nr - 1; ++i) {
                double r = r_grid[i], g = Gam[i];
                double fac = (g > 1e-10) ? (-std::expm1(-g) / g) : (1.0 - 0.5 * g);
                double win = std::exp(-std::pow(r / 30.0, 4));
                Gv += 0.25 * fac * d2[i] * std::cyl_bessel_j(0.0, k * r) * win * dlr;
                Hv += 0.25 * fac * (2.0 * d1[i] - d2[i]) * std::cyl_bessel_j(2.0, k * r) * win * dlr;
            }
            double rv = Hv / Gv;
            if (!(rv > 0.0 && rv < 1.0 && rv > prev_r)) ok = false;
            prev_r = rv;
            std::cout << "  k/Qs=" << std::setprecision(1) << xq << ":" << std::setprecision(4) << rv;
        }
        std::cout << "\n";
    };

    report(0.0, SF);
    double dt = 0.05;
    for (int step = 1; step <= 120; ++step) {
        auto k1 = bk_rhs(SF);
        std::vector<double> t2(nr), t3(nr), t4(nr);
        for (int i = 0; i < nr; ++i) t2[i] = SF[i] + 0.5 * dt * k1[i];
        auto k2 = bk_rhs(t2);
        for (int i = 0; i < nr; ++i) t3[i] = SF[i] + 0.5 * dt * k2[i];
        auto k3 = bk_rhs(t3);
        for (int i = 0; i < nr; ++i) t4[i] = SF[i] + dt * k3[i];
        auto k4 = bk_rhs(t4);
        for (int i = 0; i < nr; ++i)
            SF[i] = std::clamp(SF[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]), 0.0, 1.0);
        if (step == 40 || step == 80 || step == 120) report(step * dt, SF);
    }
    return ok;
}

// ============================================================================
// Main: Run All 8 Independent Verification Suites
// ============================================================================

int main() {
    double t0 = omp_get_wtime();
    bool all_pass = true;
    int passed_suites = 0;
    const int total_suites = 8;

    const std::vector<double> bin_edges = {0.3, 0.5, 0.8, 1.3, 2.1, 3.4, 5.5, 9.0, 15.0, 25.0};
    const std::vector<double> k_pts = {0.4, 0.7, 1.2, 2.0, 3.5, 6.0, 10.0, 18.0};

    // ------------------------------------------------------------------------
    // SUITE 1: Exact Metz-Zhou MV WW & Dipole Initial Conditions
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 1/8] Metz-Zhou MV Initial Conditions & Positivity Bound Audit\n";
    std::cout << "======================================================================\n";
    bool s1_ok = true;
    double prev_r_mv = 0.0;
    for (double k : {0.2, 0.3, 0.5, 1.0, 1.5, 2.0, 5.0, 10.0, 20.0, 50.0}) {
        auto [gw, hw] = mv_ww_exact_pd(k);
        double gd = mv_dipole_exact_pd(k);
        double r = hw / gw;
        if (!(gw > 0.0 && hw > 0.0 && r > 0.0 && r < 1.0 && r > prev_r_mv && gd > 0.0)) s1_ok = false;
        prev_r_mv = r;
        std::cout << "  k=" << std::setw(5) << std::fixed << std::setprecision(2) << k
                  << " GeV | N_WW=" << std::scientific << std::setprecision(4) << gw
                  << " N_H=" << hw << " r=" << std::fixed << std::setprecision(5) << r
                  << " | N_D=" << std::scientific << std::setprecision(4) << gd
                  << " k^2*N_WW=" << std::fixed << std::setprecision(5) << (k * k * gw)
                  << " k^2*N_D=" << (k * k * gd) << "\n";
    }
    auto [gw50, hw50] = mv_ww_exact_pd(50.0);
    double gd50 = mv_dipole_exact_pd(50.0);
    if (std::fabs(50.0 * 50.0 * gw50 - 0.5) > 0.005) s1_ok = false;
    if (std::fabs(50.0 * 50.0 * gd50 - 0.5) > 0.01) s1_ok = false;
    if (hw50 / gw50 < 0.995 || hw50 / gw50 >= 1.0) s1_ok = false;
    std::cout << "  Verdict SUITE 1: " << (s1_ok ? "PASS" : "FAIL") << "\n\n";
    if (s1_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 2: BK-Gaussian Benchmark, Positivity, Quadrature & IR Stability
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 2/8] BK-Gaussian Benchmark, PDE Positivity, Quad & IR Stability\n";
    std::cout << "======================================================================\n";
    bool s2_ok = run_bk_gaussian_check();

    Config cfg_ww6;
    cfg_ww6.name = "WW_GLR_FIX_6";
    cfg_ww6.gamma_dep = 2.0;
    cfg_ww6.eta_max = 6.0;
    cfg_ww6.neta = 300;
    auto sol_ww6 = solve_pde(cfg_ww6);

    double max_pos_ratio = 0.0, min_pos_ratio = 1e9;
    for (size_t idx = 0; idx < sol_ww6.N_tab.size(); ++idx) {
        if (sol_ww6.N_tab[idx] <= 0.0) s2_ok = false;
        double rv = sol_ww6.H_tab[idx] / sol_ww6.N_tab[idx];
        max_pos_ratio = std::max(max_pos_ratio, rv);
        min_pos_ratio = std::min(min_pos_ratio, rv);
        if (rv < 0.0 || rv > 1.0 + 1e-12) s2_ok = false;
    }
    std::cout << "  Coupled Polarized GLR (gamma_dep=2.0, eta in [0,6], 96320 grid pts):\n";
    std::cout << "    min(N_H/N)=" << std::fixed << std::setprecision(6) << min_pos_ratio
              << ", max(N_H/N)=" << max_pos_ratio << " (strict Mulders-Rodrigues bound <= 1.0)\n";
    for (double eta : {0.0, 2.0, 4.0, 6.0}) {
        std::cout << "    GLR eta=" << std::setprecision(1) << eta << ":";
        for (double k : {0.5, 1.0, 2.0, 5.0, 10.0, 20.0}) {
            std::cout << "  k=" << std::setw(4) << std::setprecision(1) << k << ":"
                      << std::setprecision(4) << (sol_ww6.H_at(eta, k) / sol_ww6.N_at(eta, k));
        }
        std::cout << "\n";
    }
    // Verify quadrature convergence (64x96 vs 96x128 at eta=4)
    Config cfg_ww4; cfg_ww4.gamma_dep = 2.0; cfg_ww4.eta_max = 4.0; cfg_ww4.neta = 200;
    auto sol_ww4 = solve_pde(cfg_ww4);
    Config cfg_ww4_hi = cfg_ww4; cfg_ww4_hi.nl_seg = 96; cfg_ww4_hi.nth = 128;
    auto sol_ww4_hi = solve_pde(cfg_ww4_hi);
    double max_qdiff = 0.0;
    for (double k : k_pts) {
        double r1 = sol_ww4.H_at(4.0, k) / sol_ww4.N_at(4.0, k);
        double r2 = sol_ww4_hi.H_at(4.0, k) / sol_ww4_hi.N_at(4.0, k);
        max_qdiff = std::max(max_qdiff, std::fabs(r1 - r2));
    }
    // Verify IR cutoff stability: mu = 0.05 vs mu = 0.10 at k >= 1.2 GeV
    Config cfg_mu05 = cfg_ww4; cfg_mu05.mu = 0.05;
    auto sol_mu05 = solve_pde(cfg_mu05);
    double max_mudiff_r = 0.0, max_mudiff_N = 0.0;
    for (double k : {1.2, 2.0, 3.5, 6.0, 10.0, 18.0}) {
        double n1 = sol_ww4.N_at(4.0, k), n2 = sol_mu05.N_at(4.0, k);
        double r1 = sol_ww4.H_at(4.0, k) / n1, r2 = sol_mu05.H_at(4.0, k) / n2;
        max_mudiff_N = std::max(max_mudiff_N, std::fabs(n1 - n2) / n2);
        max_mudiff_r = std::max(max_mudiff_r, std::fabs(r1 - r2));
    }
    std::cout << "  Quadrature convergence max|r(64x96)-r(96x128)| = " << std::scientific << std::setprecision(2)
              << max_qdiff << "\n";
    std::cout << "  IR cutoff stability (mu=0.05 vs 0.10, k>=1.2 GeV): max|dN/N|=" << max_mudiff_N
              << ", max|dr|=" << max_mudiff_r << "\n";
    if (max_qdiff > 5e-4 || max_mudiff_N > 0.02 || max_mudiff_r > 0.01) s2_ok = false;
    std::cout << "  Verdict SUITE 2: " << (s2_ok ? "PASS" : "FAIL") << "\n\n";
    if (s2_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 3: Fixed-Coupling WW GLR — Three-Way PDE vs Forward MC vs Backward MC
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 3/8] WW_GLR_FIX (ab=0.15, gamma_dep=2.0): PDE vs Fwd vs Bwd MC\n";
    std::cout << "======================================================================\n";
    bool s3_ok = true;
    auto fwd_ww4 = run_forward_mc(sol_ww4, 4000000LL, bin_edges, 4.0, 10001ULL);
    auto bwd_ww4 = run_backward_glr_points(sol_ww4, k_pts, 4.0, 400000LL, 20002ULL);
    auto bwd_ww6 = run_backward_glr_points(sol_ww6, k_pts, 6.0, 300000LL, 30003ULL);

    std::cout << "  Forward MC (4M cascades, eta=4.0): max|r|=" << std::fixed << std::setprecision(6)
              << fwd_ww4.max_abs_r << ", ESS_G=" << std::setprecision(4) << fwd_ww4.ess_G
              << ", chi2_G/dof=" << std::setprecision(2) << (fwd_ww4.chi2_G / fwd_ww4.dof)
              << ", chi2_H/dof=" << (fwd_ww4.chi2_H / fwd_ww4.dof) << "\n";
    for (int b = 0; b < fwd_ww4.dof; ++b) {
        double zG = (fwd_ww4.G_mc[b] - fwd_ww4.G_pde[b]) / fwd_ww4.G_err[b];
        double zH = (fwd_ww4.H_mc[b] - fwd_ww4.H_pde[b]) / fwd_ww4.H_err[b];
        std::cout << "    bin[" << std::setw(4) << std::setprecision(1) << bin_edges[b] << ","
                  << std::setw(4) << bin_edges[b + 1] << "]: G_pde=" << std::scientific << std::setprecision(3)
                  << fwd_ww4.G_pde[b] << " G_mc=" << fwd_ww4.G_mc[b] << " (z=" << std::fixed
                  << std::setprecision(2) << std::setw(5) << zG << ") | H_pde=" << std::scientific
                  << std::setprecision(3) << fwd_ww4.H_pde[b] << " H_mc=" << fwd_ww4.H_mc[b]
                  << " (z=" << std::fixed << std::setprecision(2) << std::setw(5) << zH << ")\n";
    }
    if (fwd_ww4.max_abs_r > 1.0 + 1e-12 || fwd_ww4.chi2_G / fwd_ww4.dof > 3.5 ||
        fwd_ww4.chi2_H / fwd_ww4.dof > 3.5) s3_ok = false;

    auto print_bwd = [&](const std::string& hdr, const std::vector<BackPointResult>& pts,
                         bool& flag, double abs_tol = 0.003) {
        double chi2 = 0.0, max_rel = 0.0, max_abs = 0.0, max_r = 0.0;
        std::cout << "  " << hdr << "\n";
        for (const auto& br : pts) {
            double z = (br.r_mc - br.r_pde) / std::max(1e-12, br.r_err);
            double abse = std::fabs(br.r_mc - br.r_pde);
            double rel = (std::fabs(br.r_pde) > 1e-6) ? abse / std::fabs(br.r_pde) : 0.0;
            chi2 += z * z;
            max_abs = std::max(max_abs, abse);
            max_rel = std::max(max_rel, rel);
            max_r = std::max(max_r, br.max_abs_r);
            std::cout << "    k=" << std::setw(4) << std::fixed << std::setprecision(1) << br.k
                      << ": r_pde=" << std::setprecision(5) << br.r_pde
                      << " r_mc=" << br.r_mc << "+/-" << br.r_err
                      << " (z=" << std::setprecision(2) << std::setw(5) << z
                      << ", rel=" << std::setprecision(3) << (100.0 * rel) << "%)"
                      << " | <n>=" << std::setprecision(2) << br.mean_n_glr
                      << " max|r|=" << std::setprecision(5) << br.max_abs_r << "\n";
        }
        double rchi2 = chi2 / pts.size();
        std::cout << "    Summary: chi2/dof=" << std::setprecision(2) << rchi2
                  << ", max_abs_err=" << std::setprecision(5) << max_abs
                  << ", max_rel_err=" << std::setprecision(3) << (100.0 * max_rel)
                  << "%, max|r|=" << std::setprecision(6) << max_r << "\n";
        if (max_r > 1.0 + 1e-12 || rchi2 > 3.5 || max_abs > abs_tol) flag = false;
    };
    print_bwd("Backward MC (400k/pt, eta=4.0, ZERO H(eta>0) input):", bwd_ww4, s3_ok);
    print_bwd("Backward MC Deep Saturation (300k/pt, eta=6.0):", bwd_ww6, s3_ok);
    std::cout << "  Verdict SUITE 3: " << (s3_ok ? "PASS" : "FAIL") << "\n\n";
    if (s3_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 4: Genuine MV Dipole Invariant Subspace (H_D == G_D identically)
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 4/8] DIPOLE_GLR_FIX (MV Dipole IC, gamma_dep=0): Exact H_D == G_D\n";
    std::cout << "======================================================================\n";
    bool s4_ok = true;
    Config cfg_dip;
    cfg_dip.name = "DIPOLE_GLR_FIX";
    cfg_dip.dipole_ic = true;
    cfg_dip.gamma_dep = 0.0;
    cfg_dip.eta_max = 4.0;
    cfg_dip.neta = 200;
    auto sol_dip = solve_pde(cfg_dip);
    double max_dip_inv = 0.0;
    for (size_t i = 0; i < sol_dip.N_tab.size(); ++i)
        max_dip_inv = std::max(max_dip_inv, std::fabs(sol_dip.H_tab[i] - sol_dip.N_tab[i]) / sol_dip.N_tab[i]);
    auto fwd_dip = run_forward_mc(sol_dip, 3000000LL, bin_edges, 4.0, 40004ULL);
    auto bwd_dip = run_backward_glr_points(sol_dip, k_pts, 4.0, 200000LL, 50005ULL);
    std::cout << "  PDE invariant max|H_D - N_D|/N_D = " << std::scientific << std::setprecision(2) << max_dip_inv << "\n";
    std::cout << "  Forward MC (3M cascades, eta=4.0): chi2_G/dof=" << std::fixed << std::setprecision(2)
              << (fwd_dip.chi2_G / fwd_dip.dof) << ", chi2_H/dof=" << (fwd_dip.chi2_H / fwd_dip.dof)
              << ", max|r|=" << std::setprecision(6) << fwd_dip.max_abs_r << "\n";
    double max_dip_bwd_dev = 0.0;
    for (const auto& br : bwd_dip) max_dip_bwd_dev = std::max(max_dip_bwd_dev, std::fabs(br.r_mc - 1.0));
    std::cout << "  Backward MC (200k/pt, non-monotonic envelope): max|r_mc - 1.0| = "
              << std::scientific << std::setprecision(2) << max_dip_bwd_dev
              << ", <n(k=2.0)>=" << std::fixed << std::setprecision(2) << bwd_dip[3].mean_n_glr << "\n";
    if (max_dip_inv > 1e-13 || fwd_dip.chi2_G / fwd_dip.dof > 3.5 || max_dip_bwd_dev > 1e-13) s4_ok = false;
    std::cout << "  Verdict SUITE 4: " << (s4_ok ? "PASS" : "FAIL") << "\n\n";
    if (s4_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 5: Running-Coupling Polarized Saturation Shower (WW_GLR_RC)
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 5/8] WW_GLR_RC (Shi-Wei-Zhou alpha_s(k^2), gamma_dep=2.0)\n";
    std::cout << "======================================================================\n";
    bool s5_ok = true;
    Config cfg_rc;
    cfg_rc.name = "WW_GLR_RC";
    cfg_rc.running_coupling = true;
    cfg_rc.gamma_dep = 2.0;
    cfg_rc.eta_max = 4.0;
    cfg_rc.neta = 200;
    auto sol_rc = solve_pde(cfg_rc);
    auto fwd_rc2 = run_forward_mc(sol_rc, 4000000LL, bin_edges, 2.0, 60006ULL);
    auto bwd_rc2 = run_backward_glr_points(sol_rc, k_pts, 2.0, 300000LL, 70007ULL);
    auto bwd_rc4 = run_backward_glr_points(sol_rc, k_pts, 4.0, 400000LL, 80008ULL);

    std::cout << "  Forward MC (4M cascades, eta=2.0): max|r|=" << std::fixed << std::setprecision(6)
              << fwd_rc2.max_abs_r << ", ESS_G=" << std::setprecision(4) << fwd_rc2.ess_G
              << ", chi2_G/dof=" << std::setprecision(2) << (fwd_rc2.chi2_G / fwd_rc2.dof)
              << ", chi2_H/dof=" << (fwd_rc2.chi2_H / fwd_rc2.dof) << "\n";
    if (fwd_rc2.max_abs_r > 1.0 + 1e-12 || fwd_rc2.chi2_G / fwd_rc2.dof > 3.5 ||
        fwd_rc2.chi2_H / fwd_rc2.dof > 3.5) s5_ok = false;
    print_bwd("Backward MC Running Coupling (300k/pt, eta=2.0):", bwd_rc2, s5_ok);
    print_bwd("Backward MC Running Coupling (400k/pt, eta=4.0, <n>~9.4 emissions!):", bwd_rc4, s5_ok);
    std::cout << "  Verdict SUITE 5: " << (s5_ok ? "PASS" : "FAIL") << "\n\n";
    if (s5_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 6: Signed Azimuthal-Weight Stress Test (alpha = cos(2*dphi), beta=0)
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 6/8] WW_SIGNED_COS2 (alpha=cos(2*dphi) in [-1,1], beta=0, eta=4)\n";
    std::cout << "======================================================================\n";
    bool s6_ok = true;
    Config cfg_sgn;
    cfg_sgn.name = "WW_SIGNED_COS2";
    cfg_sgn.kmode = KernelMode::SIGNED_COS2;
    cfg_sgn.gamma_dep = 0.5;
    cfg_sgn.eta_max = 4.0;
    cfg_sgn.neta = 200;
    auto sol_sgn = solve_pde(cfg_sgn);
    auto fwd_sgn = run_forward_mc(sol_sgn, 3000000LL, bin_edges, 4.0, 90009ULL);
    auto bwd_sgn = run_backward_glr_points(sol_sgn, k_pts, 4.0, 400000LL, 100010ULL);
    std::cout << "  Forward MC (3M cascades, eta=4.0): max|r|=" << std::fixed << std::setprecision(6)
              << fwd_sgn.max_abs_r << ", chi2_G/dof=" << std::setprecision(2) << (fwd_sgn.chi2_G / fwd_sgn.dof)
              << ", chi2_H/dof=" << (fwd_sgn.chi2_H / fwd_sgn.dof) << "\n";
    if (fwd_sgn.max_abs_r > 1.0 + 1e-12 || fwd_sgn.chi2_G / fwd_sgn.dof > 3.5 ||
        fwd_sgn.chi2_H / fwd_sgn.dof > 3.5) s6_ok = false;
    print_bwd("Backward MC Signed cos(2*dphi) (400k/pt, eta=4.0):", bwd_sgn, s6_ok);
    std::cout << "  Verdict SUITE 6: " << (s6_ok ? "PASS" : "FAIL") << "\n\n";
    if (s6_ok) ++passed_suites; else all_pass = false;

    // ------------------------------------------------------------------------
    // SUITE 7 & 8: Joint Two-Stage CSS+GLR Shower & Exclusive Dijet/Q Qbar v2
    // ------------------------------------------------------------------------
    std::cout << "======================================================================\n";
    std::cout << "[SUITE 7/8] Joint Two-Stage CSS (Q: 3->13 GeV) + GLR (eta: 0->4) Shower\n";
    std::cout << "======================================================================\n";
    bool s7_ok = true;
    auto css_sol = solve_css_stage(sol_ww4, 3.0, 13.0, 0.15);
    std::vector<BackPointResult> css_pts;
    std::vector<DijetObsResult> ex_obs;
    run_css_glr_and_exclusive(css_sol, k_pts, 400000LL, 110011ULL, css_pts, ex_obs);

    double chi2_step = 0.0, chi2_lab = 0.0, max_r_css = 0.0;
    for (const auto& br : css_pts) {
        double zs = (br.r_mc - br.r_pde) / br.r_err;
        double zl = (br.r_lab_mc - br.r_pde) / br.r_lab_err;
        chi2_step += zs * zs;
        chi2_lab += zl * zl;
        max_r_css = std::max(max_r_css, br.max_abs_r);
        double r_glr_only = sol_ww4.H_at(4.0, br.k) / sol_ww4.N_at(4.0, br.k);
        if (br.r_pde >= r_glr_only) s7_ok = false; // Sudakov dilution must strictly reduce r
        std::cout << "  k=" << std::setw(4) << std::fixed << std::setprecision(1) << br.k
                  << ": r_GLR=" << std::setprecision(4) << r_glr_only
                  << " -> r_CSS+GLR=" << std::setprecision(5) << br.r_pde
                  << " | step=" << br.r_mc << "+/-" << br.r_err << " (z=" << std::setprecision(2) << std::setw(5) << zs << ")"
                  << " | lab=" << std::setprecision(5) << br.r_lab_mc << "+/-" << br.r_lab_err
                  << " (z=" << std::setprecision(2) << std::setw(5) << zl << ")\n";
    }
    std::cout << "  Summary: chi2_step/dof=" << std::setprecision(2) << (chi2_step / css_pts.size())
              << ", chi2_lab/dof=" << (chi2_lab / css_pts.size())
              << ", max|r|=" << std::setprecision(6) << max_r_css << "\n";
    if (max_r_css > 1.0 + 1e-12 || chi2_step / css_pts.size() > 3.5 || chi2_lab / css_pts.size() > 3.5) s7_ok = false;
    std::cout << "  Verdict SUITE 7: " << (s7_ok ? "PASS" : "FAIL") << "\n\n";
    if (s7_ok) ++passed_suites; else all_pass = false;

    std::cout << "======================================================================\n";
    std::cout << "[SUITE 8/8] Exclusive Final-State Dijet / Heavy-Quark Pair <cos 2phi>\n";
    std::cout << "======================================================================\n";
    bool s8_ok = true;
    double chi2_v2 = 0.0, chi2_s2 = 0.0, chi2_c4 = 0.0;
    for (const auto& dr : ex_obs) {
        double zv2 = (dr.v2_mc - dr.v2_pde) / dr.v2_err;
        double zs2 = dr.s2_mc / dr.s2_err;
        double zc4 = dr.c4_mc / dr.c4_err;
        chi2_v2 += zv2 * zv2;
        chi2_s2 += zs2 * zs2;
        chi2_c4 += zc4 * zc4;
        std::cout << "  " << dr.label << "\n";
        std::cout << "    A_hard=" << std::fixed << std::setprecision(4) << dr.A_hard
                  << " | v2_pde=" << std::setprecision(5) << dr.v2_pde
                  << " v2_mc=" << dr.v2_mc << "+/-" << dr.v2_err
                  << " (z=" << std::setprecision(2) << std::setw(5) << zv2 << ")"
                  << " | <sin2phi>(z=" << std::setw(5) << zs2 << ")"
                  << " | <cos4phi>(z=" << std::setw(5) << zc4 << ")\n";
    }
    double rchi2_v2 = chi2_v2 / ex_obs.size();
    double rchi2_s2 = chi2_s2 / ex_obs.size();
    double rchi2_c4 = chi2_c4 / ex_obs.size();
    std::cout << "  Summary: chi2_v2/dof=" << std::setprecision(2) << rchi2_v2
              << ", chi2_sin2/dof=" << rchi2_s2 << ", chi2_cos4/dof=" << rchi2_c4 << "\n";
    if (rchi2_v2 > 3.5 || rchi2_s2 > 3.5 || rchi2_c4 > 3.5) s8_ok = false;
    std::cout << "  Verdict SUITE 8: " << (s8_ok ? "PASS" : "FAIL") << "\n\n";
    if (s8_ok) ++passed_suites; else all_pass = false;

    std::cout << "======================================================================\n";
    std::cout << "OVERALL: " << passed_suites << "/" << total_suites << " SUITES PASSED"
              << " (elapsed " << std::fixed << std::setprecision(2) << (omp_get_wtime() - t0) << " s)\n";
    std::cout << "======================================================================\n";
    return all_pass ? 0 : 1;
}
'''


def main() -> int:
    compiler = shutil.which("g++") or shutil.which("clang++")
    if compiler is None:
        print("ERROR: C++17 compiler (g++ or clang++) not found in PATH.", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="pc015885_verify_") as tmpdir:
        tmp = Path(tmpdir)
        src = tmp / "pc015885_engine.cpp"
        exe = tmp / "pc015885_engine"
        src.write_text(CPP_SOURCE, encoding="utf-8")

        base_cmd = [compiler, "-O3", "-std=c++17", str(src), "-o", str(exe)]
        # Prefer OpenMP if supported by compiler
        omp_cmd = [compiler, "-O3", "-std=c++17", "-fopenmp", str(src), "-o", str(exe)]
        res = subprocess.run(omp_cmd, capture_output=True, text=True)
        if res.returncode != 0:
            res = subprocess.run(base_cmd, capture_output=True, text=True)
            if res.returncode != 0:
                print("Compilation failed:\n" + res.stderr, file=sys.stderr)
                return 1

        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", "16")
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
        run_res = subprocess.run([str(exe)], env=env)
        return run_res.returncode


if __name__ == "__main__":
    sys.exit(main())
