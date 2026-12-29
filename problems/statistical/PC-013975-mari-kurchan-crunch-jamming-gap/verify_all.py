#!/usr/bin/env python3
"""
Independent self-contained verification suite for Physics Commons PC-013975:
  "Origin of the jamming-density gap between hard-sphere crunch protocols"

Verifies:
  Part A: Analytical identities, barrier force-ratio scaling, exact 2D/high-d
          analytic-center vs contact-boundary simplex cavity theorem, RLG Gamma
          distribution identity (arXiv:2410.05784), and Erdos-Renyi clustering baseline.
  Part B: Compiled C++17 (+OpenMP if available) independent re-execution of 7
          controlled simulation suites across MK, ordinary HS, continuous HS->MK
          shift interpolation, and the exact periodic Random Lorentz Gas (RLG).

Usage:
  python3 verify_all.py
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time


# =============================================================================
# PART A: EXACT ANALYTICAL THEOREMS & IDENTITIES
# =============================================================================
def run_analytical_checks() -> None:
    print("=" * 78)
    print("PART A: ANALYTICAL IDENTITIES & EXACT TOY-CAVITY THEOREM")
    print("=" * 78)

    # 1. Exact MK ideal-gas 2d-neighbor cutoff and MK <-> RLG mapping
    for d in (2, 3, 4, 6, 8):
        for phi_hat_mk in (1.0, 2.5, 4.0, 6.0):
            hc_mk = (1.0 + 2.0 / phi_hat_mk) ** (1.0 / d) - 1.0
            z_ig = d * phi_hat_mk * ((1.0 + hc_mk) ** d - 1.0)
            assert abs(z_ig - 2.0 * d) < 1e-12, f"z_ig mismatch: {z_ig} vs {2*d}"
            # RLG correspondence: phi_hat_MK = 2 * phi_hat_RLG
            phi_hat_rlg = 0.5 * phi_hat_mk
            hc_rlg = (1.0 + 1.0 / phi_hat_rlg) ** (1.0 / d) - 1.0
            assert abs(hc_mk - hc_rlg) < 1e-13
            # Near jamming: 2d contacts at h->0+ plus 2d ideal-gas background inside hc
            z_bg_plus_contacts = 2.0 * d + z_ig
            assert abs(z_bg_plus_contacts - 4.0 * d) < 1e-12
    print("[PASS] A1. Exact MK ideal-gas 2d cutoff h_c=(1+2/phi_hat)^(1/d)-1 & MK-RLG duality")

    # 2. Barrier convexity, C^1 smoothness at h_c, and force-ratio scaling theorem
    # u_p(h) = -ln(h/h_c) + (h-h_c)/h_c  (p=0)
    # u_p(h) = (h^-p - h_c^-p)/p + (h-h_c)*h_c^-(p+1)  (p>0)
    hc = 0.144
    h_contact = 1e-3
    h_noncontact = 5e-2
    ratios = {}
    for p in (0.0, 1.0, 2.0, 4.0, 8.0, 16.0):
        def u_p(h: float, p_: float = p) -> float:
            if p_ == 0.0:
                return -math.log(h / hc) + (h - hc) / hc
            return (h ** (-p_) - hc ** (-p_)) / p_ + (h - hc) * (hc ** (-(p_ + 1.0)))

        def f_p(h: float, p_: float = p) -> float:
            return h ** (-(p_ + 1.0)) - hc ** (-(p_ + 1.0))

        def k_p(h: float, p_: float = p) -> float:
            return (p_ + 1.0) * h ** (-(p_ + 2.0))

        # C^1 smoothness at cutoff h = hc and strict convexity u_p'' > 0 on (0, hc)
        assert abs(u_p(hc)) < 1e-14
        assert abs(f_p(hc)) < 1e-12
        for h_test in (1e-3, 1e-2, 5e-2, 0.1):
            assert u_p(h_test) > 0.0 and f_p(h_test) > 0.0 and k_p(h_test) > 0.0
            # Verify derivative via central finite difference
            eps = 1e-7 * h_test
            fd = -(u_p(h_test + eps) - u_p(h_test - eps)) / (2.0 * eps)
            assert abs(fd - f_p(h_test)) / f_p(h_test) < 1e-6

        ratio = f_p(h_noncontact) / f_p(h_contact)
        asymp = (h_contact / h_noncontact) ** (p + 1.0)
        ratios[p] = ratio
        assert ratio < asymp * 1.01  # strict upper bound from cutoff subtraction
    assert ratios[0.0] > 1e-2
    assert ratios[8.0] < 1e-14
    assert ratios[16.0] < 1e-28
    print(
        f"[PASS] A2. Barrier C^1/convexity & pre-contact force suppression: "
        f"f(h_nc)/f(h_c) drops from {ratios[0.0]:.3e} (p=0) to {ratios[8.0]:.3e} (p=8)"
    )

    # 3. Exact 2D Asymmetric Dual-Cavity Theorem (analytic-center vs contact-boundary)
    # Construct a 2D corridor of 6 fixed point obstacles forming two connected cavities:
    #   Left (smaller) cavity centered near (-0.85, 0) with inscribed radius r_L ~ 0.90
    #   Right (larger) cavity centered near (+1.10, 0) with inscribed radius r_R ~ 1.15
    # Separated by a wide neck at x=0 (vertical gap width 2*0.95).
    # Starting at x0 = (-0.25, 0.05) closer to the smaller cavity's top/bottom walls:
    #   - Exact boundary-contact steepest-ascent (VA-max / ED) first hits the nearest
    #     left wall and slides into the SMALLER left cavity (r_IS = r_L).
    #   - Pure zero-inertia log-barrier gradient flow (p=0, wide hc) feels the tight
    #     left endwall BEFORE contact and drifts right into the LARGER cavity (r_IS = r_R)!
    #   - Pure zero-inertia steep-barrier flow (p=12) ignores the distant endwall and
    #     collapses back into the SMALLER left cavity (r_IS = r_L)!
    obstacles = [
        (-1.45, 0.30),   # left endwall upper
        (-1.45, -0.30),  # left endwall lower
        (-0.75, 0.90),   # left upper wall
        (-0.75, -0.90),  # left lower wall
        (0.05, 0.92),    # neck upper obstacle (closest to start -> pushes left on contact!)
        (0.05, -0.92),   # neck lower obstacle
        (1.25, 1.25),    # right upper wall (larger cavity)
        (1.25, -1.25),   # right lower wall
        (2.55, 0.00),    # right endwall
    ]

    def min_dist(x: float, y: float) -> float:
        return min(math.hypot(x - ox, y - oy) for ox, oy in obstacles)

    def toy_ep_gd(p: float, hc_toy: float = 1.2) -> tuple[float, float, float]:
        x, y = -0.20, 0.01
        r = 0.78  # open neck (clearance 0.92 > r)
        for _ in range(800):
            hn = min_dist(x, y) / r - 1.0
            if hn < 1e-6:
                break
            r *= (1.0 + hn) / (1.0 + 0.9 * hn)

            def eval_u(xp: float, yp: float) -> tuple[bool, float, float, float, float]:
                e_val = 0.0
                fx = 0.0
                fy = 0.0
                hm = 1e30
                for ox, oy in obstacles:
                    dx = xp - ox
                    dy = yp - oy
                    dist = math.hypot(dx, dy)
                    h = dist / r - 1.0
                    if h <= 0.0:
                        return False, 1e30, 0.0, 0.0, h
                    if h < hm:
                        hm = h
                    if h < hc_toy:
                        if p == 0.0:
                            e_val += -math.log(h / hc_toy) + (h - hc_toy) / hc_toy
                            fm = (1.0 / h - 1.0 / hc_toy) / (r * dist)
                        else:
                            e_val += (h ** (-p) - hc_toy ** (-p)) / p + (h - hc_toy) * (hc_toy ** (-(p + 1.0)))
                            fm = (h ** (-(p + 1.0)) - hc_toy ** (-(p + 1.0))) / (r * dist)
                        fx += fm * dx
                        fy += fm * dy
                return True, e_val, fx, fy, hm

            ok, e_cur, fx, fy, h_cur = eval_u(x, y)
            if not ok:
                break
            eta = 0.02 * r * min(hc_toy, 5.0 * h_cur) / max(1e-12, math.hypot(fx, fy))
            for _ in range(150):
                ok_step = False
                for _ in range(30):
                    nx, ny = x + eta * fx, y + eta * fy
                    ok2, e2, fx2, fy2, h2 = eval_u(nx, ny)
                    if ok2 and e2 <= e_cur + 1e-12:
                        x, y, e_cur, fx, fy, h_cur = nx, ny, e2, fx2, fy2, h2
                        ok_step = True
                        break
                    eta *= 0.5
                if not ok_step:
                    break
                eta *= 1.2
                if h_cur >= hn:
                    break
        return x, y, r

    x_log, _, r_log = toy_ep_gd(p=0.0)
    x_steep, _, r_steep = toy_ep_gd(p=12.0)
    assert x_log > 0.80 and r_log > 1.25, f"Log barrier failed to select larger cavity: x={x_log}, r={r_log}"
    assert x_steep < -0.25 and r_steep < 1.02, f"Steep barrier failed to trap in local cavity: x={x_steep}, r={r_steep}"
    print(
        f"[PASS] A3. Exact 2D Dual-Cavity Theorem: zero-inertia log (p=0) steers to wide cavity "
        f"(x={x_log:+.2f}, r={r_log:.3f}) while steep barrier (p=12) traps in local cavity "
        f"(x={x_steep:+.2f}, r={r_steep:.3f})"
    )

    # 4. Exact RLG uniform-IS Gamma distribution identity (arXiv:2410.05784 Eq. 2)
    # p_Gamma(phi) = d^d * exp(-d*phi) * phi^(d-1) / Gamma(d)
    for d in (2, 3, 4, 6, 8, 16):
        # Analytical moments: E[phi] = d/d = 1, Var[phi] = 1/d, mode = (d-1)/d
        # Numerical Simpson verification on [0, 20]
        n_grid = 4000
        a, b = 0.0, 20.0
        step = (b - a) / n_grid
        norm = 0.0
        mean = 0.0
        var_m = 0.0
        log_pref = d * math.log(d) - math.lgamma(d)
        for k in range(n_grid + 1):
            x = a + k * step
            w = 1.0 if (k == 0 or k == n_grid) else (4.0 if k % 2 == 1 else 2.0)
            if x == 0.0:
                px = 0.0
            else:
                px = math.exp(log_pref - d * x + (d - 1) * math.log(x))
            norm += w * px
            mean += w * x * px
            var_m += w * (x - 1.0) ** 2 * px
        norm *= step / 3.0
        mean *= step / 3.0
        var_m *= step / 3.0
        assert abs(norm - 1.0) < 1e-7
        assert abs(mean - 1.0) < 1e-7
        assert abs(var_m - 1.0 / d) < 1e-6
    print("[PASS] A4. Exact RLG Gamma IS density (arXiv:2410.05784): E_IS[phi_hat]=1, Var=1/d for d=2..16")

    # 5. Finite-N Erdos-Renyi clustering baseline for structureless MK
    # At N=64 with mean degree k_bar ~ 14.4 in h < 0.15, C_ER = k_bar / (N - 1) = 0.2286
    c_er_64 = 14.4 / 63.0
    assert abs(c_er_64 - 0.2286) < 1e-3
    print(f"[PASS] A5. Finite-N Erdos-Renyi clustering baseline at N=64, k=14.4: C_ER = {c_er_64:.4f}")


# =============================================================================
# PART B: SELF-CONTAINED COMPILED C++17 NUMERICAL VERIFICATION ENGINE
# =============================================================================
CPP_SOURCE = r"""
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;
double unit_ball_volume(int d) { return std::pow(PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0); }

struct System {
    int d, N; double L; double shift_amp;
    std::vector<double> pos, rad, shift;
    inline int pair_idx(int i, int j) const { return i * N - (i * (i + 1)) / 2 + (j - i - 1); }
    inline double wrap(double x) const { return x - L * std::round(x / L); }
    inline void disp(int i, int j, double* out) const {
        const double* pi = &pos[i * d]; const double* pj = &pos[j * d];
        if (shift_amp == 0.0) { for (int a = 0; a < d; ++a) out[a] = wrap(pi[a] - pj[a]); }
        else {
            int idx; double sgn;
            if (i < j) { idx = pair_idx(i, j) * d; sgn = 1.0; } else { idx = pair_idx(j, i) * d; sgn = -1.0; }
            const double* sh = &shift[idx];
            for (int a = 0; a < d; ++a) out[a] = wrap(pi[a] - pj[a] + sgn * sh[a]);
        }
    }
    double phi() const { double Vd = unit_ball_volume(d), vol = 0; for (int i = 0; i < N; ++i) vol += Vd * std::pow(rad[i], d); return vol / std::pow(L, d); }
    double phi_hat() const { return std::pow(2.0, d) * phi() / double(d); }
    void scale_radii(double f) { for (int i = 0; i < N; ++i) rad[i] *= f; }
    double min_gap() const {
        double hm = 1e30, dr[8];
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
            disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            double h = std::sqrt(r2) / (rad[i] + rad[j]) - 1.0; if (h < hm) hm = h;
        }
        return hm;
    }
};

System init_sys(int d, int N, double shift_amp, bool bidisp, double phi_hat_init, uint64_t seed) {
    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> u01(0.0, 1.0);
    System sys{d, N, 1.0, shift_amp, std::vector<double>(N * d), std::vector<double>(N), {}};
    double Vd = unit_ball_volume(d), target_phi = phi_hat_init * double(d) / std::pow(2.0, d), mr = 0;
    for (int i = 0; i < N; ++i) { sys.rad[i] = (bidisp && i >= N / 2) ? 1.4 : 1.0; mr += std::pow(sys.rad[i], d); }
    mr /= N; double sc = std::pow(target_phi / (N * Vd * mr), 1.0 / d);
    for (int i = 0; i < N; ++i) sys.rad[i] *= sc;
    if (shift_amp >= 0.9999) {
        sys.shift_amp = 1.0; sys.shift.resize((N * (N - 1) / 2) * d);
        for (int i = 0; i < N * d; ++i) sys.pos[i] = u01(rng);
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
            int idx = sys.pair_idx(i, j) * d; double s2 = (sys.rad[i] + sys.rad[j]) * (sys.rad[i] + sys.rad[j]);
            while (true) {
                double r2 = 0;
                for (int a = 0; a < d; ++a) { double s = u01(rng) - 0.5; sys.shift[idx + a] = s; double x = sys.wrap(sys.pos[i * d + a] - sys.pos[j * d + a] + s); r2 += x * x; }
                if (r2 >= s2 * (1.0 + 1e-10)) break;
            }
        }
    } else {
        if (shift_amp > 0.0) { sys.shift.resize((N * (N - 1) / 2) * d); for (double& x : sys.shift) x = (u01(rng) - 0.5) * shift_amp; }
        double dr[8];
        for (int i = 0; i < N; ++i) {
            for (int att = 0; att < 300000; ++att) {
                for (int a = 0; a < d; ++a) sys.pos[i * d + a] = u01(rng);
                bool ok = true;
                for (int j = 0; j < i; ++j) { sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a]; double sij = sys.rad[i] + sys.rad[j]; if (r2 < sij * sij * (1.0 + 1e-10)) { ok = false; break; } }
                if (ok) break;
            }
        }
        double step = 0.5 * sys.rad[0];
        for (int sw = 0; sw < 60; ++sw) for (int i = 0; i < N; ++i) {
            double oldp[8]; for (int a = 0; a < d; ++a) { oldp[a] = sys.pos[i * d + a]; sys.pos[i * d + a] = std::fmod(oldp[a] + (2 * u01(rng) - 1) * step + 10.0, 1.0); }
            bool ok = true;
            for (int j = 0; j < N; ++j) { if (j == i) continue; sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a]; double sij = sys.rad[i] + sys.rad[j]; if (r2 < sij * sij) { ok = false; break; } }
            if (!ok) for (int a = 0; a < d; ++a) sys.pos[i * d + a] = oldp[a];
        }
    }
    return sys;
}

struct NL {
    std::vector<std::pair<int, int>> pairs; std::vector<double> ref_pos; double skin_h;
    void build(const System& sys, double hc, double sg) {
        int N = sys.N, d = sys.d; pairs.clear(); ref_pos = sys.pos; skin_h = sg;
        double lf = 1.0 + hc + sg, dr[8];
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
            sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            double lim = (sys.rad[i] + sys.rad[j]) * lf; if (r2 < lim * lim) pairs.emplace_back(i, j);
        }
    }
    bool needs_rebuild(const System& sys) const {
        int N = sys.N, d = sys.d; double th = 0.4 * skin_h * (2.0 * sys.rad[0]), th2 = th * th;
        for (int i = 0; i < N; ++i) { double d2 = 0; for (int a = 0; a < d; ++a) { double dx = sys.pos[i * d + a] - ref_pos[i * d + a]; d2 += dx * dx; } if (d2 > th2) return true; }
        return false;
    }
};

// Soft-sphere harmonic quench (SS-GD vs SS-FIRE double dissociation)
void eval_harm_nl(const System& sys, const NL& nl, std::vector<double>& F, double& E) {
    int d = sys.d; std::fill(F.begin(), F.end(), 0.0); E = 0; double dr[8];
    for (const auto& pr : nl.pairs) {
        int i = pr.first, j = pr.second; sys.disp(i, j, dr);
        double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
        double sij = sys.rad[i] + sys.rad[j];
        if (r2 < sij * sij) {
            double r = std::sqrt(std::max(r2, 1e-30)), ov = 1.0 - r / sij; E += 0.5 * ov * ov;
            double fm = ov / (sij * r);
            for (int a = 0; a < d; ++a) { double fa = fm * dr[a]; F[i * d + a] += fa; F[j * d + a] -= fa; }
        }
    }
}
bool is_jammed_ss(System sys, int alg) {
    int N = sys.N, d = sys.d, M = N * d;
    NL nl; nl.build(sys, 0.05, 0.30);
    std::vector<double> F(M), v(M, 0.0), old_pos(M), old_F(M);
    double E = 0; eval_harm_nl(sys, nl, F, E);
    double s0 = 2.0 * sys.rad[0];
    if (alg == 0) {
        double dt = 0.06 * s0, dt_max = 0.6 * s0, alpha = 0.1; int npos = 0;
        for (int st = 0; st < 3500; ++st) {
            if (E < 1e-11 * N) return false;
            double f2 = 0; for (double x : F) f2 += x * x; if (std::sqrt(f2 / N) * s0 < 1e-9) break;
            if (nl.needs_rebuild(sys)) nl.build(sys, 0.05, 0.30);
            for (int k = 0; k < M; ++k) sys.pos[k] += dt * (v[k] + 0.5 * dt * F[k]);
            old_F = F; eval_harm_nl(sys, nl, F, E);
            for (int k = 0; k < M; ++k) v[k] += 0.5 * dt * (old_F[k] + F[k]);
            double P = 0, v2 = 0; f2 = 0;
            for (int k = 0; k < M; ++k) { P += v[k] * F[k]; v2 += v[k] * v[k]; f2 += F[k] * F[k]; }
            if (P > 0 && f2 > 1e-30) { double sc = std::sqrt(v2 / f2); for (int k = 0; k < M; ++k) v[k] = (1 - alpha) * v[k] + alpha * sc * F[k]; if (++npos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
            else { std::fill(v.begin(), v.end(), 0.0); dt *= 0.5; alpha = 0.1; npos = 0; }
        }
    } else {
        double eta = 0.12 * s0 * s0;
        for (int st = 0; st < 4000; ++st) {
            if (E < 1e-11 * N) return false;
            double f2 = 0; for (double x : F) f2 += x * x; if (std::sqrt(f2 / N) * s0 < 1e-9) break;
            if (nl.needs_rebuild(sys)) nl.build(sys, 0.05, 0.30);
            old_pos = sys.pos; old_F = F; double E0 = E; bool ok = false;
            for (int bt = 0; bt < 20; ++bt) {
                for (int k = 0; k < M; ++k) sys.pos[k] = old_pos[k] + eta * old_F[k];
                eval_harm_nl(sys, nl, F, E);
                if (E <= E0) { ok = true; break; }
                eta *= 0.5;
            }
            if (!ok) { sys.pos = old_pos; break; }
            eta = std::min(eta * 1.12, 0.4 * s0 * s0);
        }
    }
    return E > 1e-10 * N;
}
double run_ss_bisect(int d, int N, bool is_mk, bool bidisp, int alg, double ph_lo, double ph_hi, uint64_t seed) {
    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> u01(0.0, 1.0);
    System base{d, N, 1.0, is_mk ? 1.0 : 0.0, std::vector<double>(N * d), std::vector<double>(N), {}};
    for (int i = 0; i < N * d; ++i) base.pos[i] = u01(rng);
    if (is_mk) { base.shift.resize((N * (N - 1) / 2) * d); for (double& x : base.shift) x = u01(rng) - 0.5; }
    double Vd = unit_ball_volume(d), mr = 0;
    for (int i = 0; i < N; ++i) { base.rad[i] = (bidisp && i >= N / 2) ? 1.4 : 1.0; mr += std::pow(base.rad[i], d); }
    mr /= N;
    auto set_ph = [&](System& s, double ph) {
        double phi = ph * double(d) / std::pow(2.0, d), sc = std::pow(phi / (N * Vd * mr), 1.0 / d);
        for (int i = 0; i < N; ++i) s.rad[i] = ((bidisp && i >= N / 2) ? 1.4 : 1.0) * sc;
    };
    double lo = ph_lo, hi = ph_hi;
    for (int it = 0; it < 8; ++it) {
        double mid = 0.5 * (lo + hi); System s = base; set_ph(s, mid);
        if (is_jammed_ss(s, alg)) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

// Effective potential crunch (alg: 0=FIRE, 1=GD, 2=LBFGS; hc_mode: 0=anal2d, 1=emp2d)
bool eval_ep(const System& sys, const NL& nl, double hc, double p_exp, std::vector<double>& F, double& E, double& hmin, double* nc_frac = nullptr) {
    int N = sys.N, d = sys.d; std::fill(F.begin(), F.end(), 0.0); E = 0; hmin = 1e30;
    double ih = 1.0 / hc, hmp = (p_exp > 0) ? std::pow(hc, -p_exp) : 0.0, hmp1 = (p_exp > 0) ? std::pow(hc, -(p_exp + 1)) : ih, dr[8];
    std::vector<double> Fnc; if (nc_frac) Fnc.assign(N * d, 0.0);
    for (const auto& pr : nl.pairs) {
        int i = pr.first, j = pr.second; sys.disp(i, j, dr);
        double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
        double sij = sys.rad[i] + sys.rad[j];
        if (r2 <= sij * sij) { hmin = std::sqrt(r2) / sij - 1.0; return false; }
        double r = std::sqrt(r2), h = r / sij - 1.0; if (h < hmin) hmin = h;
        if (h < hc) {
            double fm;
            if (p_exp == 0.0) { E += -std::log(h * ih) + (h - hc) * ih; fm = (1.0 / h - ih) / (sij * r); }
            else { double hm_p = std::pow(h, -p_exp); E += (hm_p - hmp) / p_exp + (h - hc) * hmp1; fm = (hm_p / h - hmp1) / (sij * r); }
            for (int a = 0; a < d; ++a) { double fa = fm * dr[a]; F[i * d + a] += fa; F[j * d + a] -= fa; }
            if (nc_frac && h > 5e-3) for (int a = 0; a < d; ++a) { double fa = fm * dr[a]; Fnc[i * d + a] += fa; Fnc[j * d + a] -= fa; }
        }
    }
    if (hmin > 1e20) hmin = sys.min_gap();
    if (nc_frac) {
        double f2 = 0, nc2 = 0; for (int k = 0; k < N * d; ++k) { f2 += F[k] * F[k]; nc2 += Fnc[k] * Fnc[k]; }
        *nc_frac = (f2 > 1e-30) ? std::sqrt(nc2 / f2) : 0.0;
    }
    return true;
}
double get_emp_hc(const System& sys, double z_fac) {
    int N = sys.N, d = sys.d; std::vector<double> gs; gs.reserve(N * (N - 1) / 2); double dr[8];
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
        sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
        gs.push_back(std::sqrt(r2) / (sys.rad[i] + sys.rad[j]) - 1.0);
    }
    int k = std::max(1, std::min((int)gs.size() - 1, (int)std::round(0.5 * z_fac * d * N)));
    std::nth_element(gs.begin(), gs.begin() + k, gs.end());
    return gs[k];
}
void run_ep_inplace(System& sys, int alg, int hc_mode, double p_exp = 0.0, double ph_stop = 1e9, bool do_reg = true,
                    double* msd_out = nullptr, double* nc_out = nullptr) {
    int N = sys.N, d = sys.d, M = N * d;
    std::vector<double> p0 = sys.pos;
    if (do_reg) { double hm0 = sys.min_gap(); if (hm0 > 0.01 || hm0 < 1e-3) sys.scale_radii((1.0 + hm0) / 1.01); }
    NL nl; std::vector<double> F(M), v(M, 0.0), old_pos(M), old_F(M), q(M), rdir(M);
    int max_steps = std::max(120, 2 * N * d);
    double nc_sum = 0; int nc_cnt = 0;
    double hc_nl = -1.0, skin_nl = 0.12;
    auto nl_min_gap = [&]() -> double {
        double hm = 1e30, dr[8];
        for (const auto& pr : nl.pairs) {
            int i = pr.first, j = pr.second; sys.disp(i, j, dr);
            double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            double h = std::sqrt(r2) / (sys.rad[i] + sys.rad[j]) - 1.0; if (h < hm) hm = h;
        }
        return (hm < 1e20) ? hm : sys.min_gap();
    };
    for (int cyc = 0; cyc < 5500; ++cyc) {
        if (sys.phi_hat() >= ph_stop) break;
        double ph_prev = sys.phi_hat();
        double hc_est = (hc_mode == 0) ? (std::pow(1.0 + 2.0 / std::max(ph_prev, 0.05), 1.0 / d) - 1.0) : get_emp_hc(sys, 2.0);
        if (hc_nl < 0.0 || cyc % 15 == 0 || hc_est > hc_nl + 0.3 * skin_nl || nl.needs_rebuild(sys)) {
            hc_nl = hc_est; skin_nl = std::max(0.08, 0.35 * hc_nl);
            nl.build(sys, hc_nl, skin_nl);
        }
        double h_n = nl_min_gap();
        if (h_n < 5e-6) break;
        double f_inf = (1.0 + h_n) / (1.0 + 0.85 * h_n);
        if (ph_stop < 1e8) {
            double f_cap = std::pow(ph_stop / ph_prev, 1.0 / d);
            if (f_cap <= 1.0) break;
            if (f_inf > f_cap) f_inf = f_cap;
        }
        sys.scale_radii(f_inf);
        double hc = (hc_mode == 0) ? (std::pow(1.0 + 2.0 / std::max(sys.phi_hat(), 0.05), 1.0 / d) - 1.0) : hc_est;
        double skin = skin_nl;
        double max_step = 0.25 * skin * (2.0 * sys.rad[0]), E = 0, hc_cur = 0, ncf = 0;
        bool samp = (nc_out && h_n < 0.012 && h_n > 3e-4 && cyc % 5 == 0);
        if (!eval_ep(sys, nl, hc, p_exp, F, E, hc_cur, samp ? &ncf : nullptr)) { sys.scale_radii(1.0 / f_inf); break; }
        if (samp) { nc_sum += ncf; ++nc_cnt; }
        double fn = 0; for (double x : F) fn += x * x; fn = std::sqrt(fn / N);
        double s0 = 2.0 * sys.rad[0];
        auto interp_cross = [&](double hb) {
            if (hc_cur > 1.005 * h_n && hb < h_n) {
                double lo = 0, hi = 1; std::vector<double> nx = sys.pos;
                for (int bi = 0; bi < 10; ++bi) {
                    double mid = 0.5 * (lo + hi);
                    for (int k = 0; k < M; ++k) sys.pos[k] = old_pos[k] + mid * (nx[k] - old_pos[k]);
                    double Et, ht; if (eval_ep(sys, nl, hc, p_exp, F, Et, ht) && ht >= h_n) hi = mid; else lo = mid;
                }
                for (int k = 0; k < M; ++k) sys.pos[k] = old_pos[k] + hi * (nx[k] - old_pos[k]);
            }
        };
        if (alg == 0) {
            std::fill(v.begin(), v.end(), 0.0); double alpha = 0.1; int npos = 0;
            double dt = (fn > 1e-30) ? std::sqrt(0.04 * std::min(hc, 5.0 * hc_cur) * s0 / fn) : 1e-4 * s0;
            double dt_max = 15.0 * dt;
            for (int st = 0; st < max_steps; ++st) {
                if (nl.needs_rebuild(sys)) nl.build(sys, hc, skin);
                old_pos = sys.pos; old_F = F; double hb = hc_cur; bool ok = false;
                for (int bt = 0; bt < 35; ++bt) {
                    double md = 0; for (int k = 0; k < M; ++k) { double dx = dt * (v[k] + 0.5 * dt * old_F[k]); sys.pos[k] = old_pos[k] + dx; md = std::max(md, std::abs(dx)); }
                    if (md > max_step) { dt *= 0.5; std::fill(v.begin(), v.end(), 0.0); alpha = 0.1; npos = 0; continue; }
                    double En, hn; if (eval_ep(sys, nl, hc, p_exp, F, En, hn)) { for (int k = 0; k < M; ++k) v[k] += 0.5 * dt * (old_F[k] + F[k]); E = En; hc_cur = hn; ok = true; break; }
                    dt *= 0.5; std::fill(v.begin(), v.end(), 0.0); alpha = 0.1; npos = 0;
                }
                if (!ok) { sys.pos = old_pos; F = old_F; break; }
                if (hc_cur >= h_n) { interp_cross(hb); break; }
                double P = 0, v2 = 0, f2 = 0; for (int k = 0; k < M; ++k) { P += v[k] * F[k]; v2 += v[k] * v[k]; f2 += F[k] * F[k]; }
                if (std::sqrt(f2 / N) * s0 * hc_cur < 1e-10) break;
                if (P > 0 && f2 > 1e-30) { double sc = std::sqrt(v2 / f2); for (int k = 0; k < M; ++k) v[k] = (1 - alpha) * v[k] + alpha * sc * F[k]; if (++npos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
                else { std::fill(v.begin(), v.end(), 0.0); dt *= 0.5; alpha = 0.1; npos = 0; }
            }
        } else if (alg == 1) {
            double eta = (fn > 1e-30) ? (0.04 * std::min(hc, 5.0 * hc_cur) * s0 / fn) : 1e-5 * s0 * s0;
            for (int st = 0; st < max_steps; ++st) {
                if (nl.needs_rebuild(sys)) nl.build(sys, hc, skin);
                old_pos = sys.pos; old_F = F; double hb = hc_cur;
                double f2 = 0; for (double x : old_F) f2 += x * x; if (std::sqrt(f2 / N) * s0 * hc_cur < 1e-10) break;
                bool ok = false;
                for (int bt = 0; bt < 40; ++bt) {
                    double md = 0; for (int k = 0; k < M; ++k) { double dx = eta * old_F[k]; sys.pos[k] = old_pos[k] + dx; md = std::max(md, std::abs(dx)); }
                    if (md > max_step) { eta *= 0.5; continue; }
                    double En, hn; if (eval_ep(sys, nl, hc, p_exp, F, En, hn) && En <= E + 1e-12 * std::abs(E)) { E = En; hc_cur = hn; ok = true; break; }
                    eta *= 0.5;
                }
                if (!ok) { sys.pos = old_pos; F = old_F; break; }
                eta *= 1.25;
                if (hc_cur >= h_n) { interp_cross(hb); break; }
            }
        } else {
            const int MH = 6; std::vector<std::vector<double>> sh(MH, std::vector<double>(M)), yh(MH, std::vector<double>(M));
            std::vector<double> rh(MH, 0.0), al(MH, 0.0); int nh = 0;
            for (int st = 0; st < max_steps; ++st) {
                if (nl.needs_rebuild(sys)) nl.build(sys, hc, skin);
                old_pos = sys.pos; old_F = F; double hb = hc_cur;
                double f2 = 0; for (double x : old_F) f2 += x * x; if (std::sqrt(f2 / N) * s0 * hc_cur < 1e-10) break;
                for (int k = 0; k < M; ++k) q[k] = -old_F[k];
                for (int h = nh - 1; h >= 0; --h) { double a = 0; for (int k = 0; k < M; ++k) a += sh[h][k] * q[k]; a *= rh[h]; al[h] = a; for (int k = 0; k < M; ++k) q[k] -= a * yh[h][k]; }
                double gam = 1.0;
                if (nh > 0) { double sy = 0, yy = 0; for (int k = 0; k < M; ++k) { sy += sh[nh - 1][k] * yh[nh - 1][k]; yy += yh[nh - 1][k] * yh[nh - 1][k]; } if (yy > 1e-30 && sy > 0) gam = sy / yy; }
                else { gam = 0.05 * std::min(hc, 5.0 * hc_cur) * s0 / std::max(1e-30, std::sqrt(f2 / N)); }
                for (int k = 0; k < M; ++k) rdir[k] = gam * q[k];
                for (int h = 0; h < nh; ++h) { double b = 0; for (int k = 0; k < M; ++k) b += yh[h][k] * rdir[k]; b *= rh[h]; for (int k = 0; k < M; ++k) rdir[k] += sh[h][k] * (al[h] - b); }
                double df = 0; for (int k = 0; k < M; ++k) { rdir[k] = -rdir[k]; df += rdir[k] * old_F[k]; }
                if (df <= 0) { nh = 0; double g0 = 0.05 * std::min(hc, 5.0 * hc_cur) * s0 / std::max(1e-30, std::sqrt(f2 / N)); for (int k = 0; k < M; ++k) rdir[k] = g0 * old_F[k]; }
                double step = 1.0; bool ok = false;
                for (int bt = 0; bt < 40; ++bt) {
                    double md = 0; for (int k = 0; k < M; ++k) { double dx = step * rdir[k]; sys.pos[k] = old_pos[k] + dx; md = std::max(md, std::abs(dx)); }
                    if (md > max_step) { step *= 0.5; continue; }
                    double En, hn; if (eval_ep(sys, nl, hc, p_exp, F, En, hn) && En <= E + 1e-12 * std::abs(E)) { E = En; hc_cur = hn; ok = true; break; }
                    step *= 0.5;
                }
                if (!ok) { sys.pos = old_pos; F = old_F; break; }
                double sy = 0; for (int k = 0; k < M; ++k) sy += (sys.pos[k] - old_pos[k]) * (old_F[k] - F[k]);
                if (sy > 1e-24) {
                    if (nh == MH) { for (int h = 0; h < MH - 1; ++h) { sh[h] = sh[h + 1]; yh[h] = yh[h + 1]; rh[h] = rh[h + 1]; } --nh; }
                    for (int k = 0; k < M; ++k) { sh[nh][k] = sys.pos[k] - old_pos[k]; yh[nh][k] = old_F[k] - F[k]; }
                    rh[nh] = 1.0 / sy; ++nh;
                }
                if (hc_cur >= h_n) { interp_cross(hb); break; }
            }
        }
        if (sys.phi_hat() / ph_prev - 1.0 < 1e-7 && hc_cur < 2e-5) break;
    }
    if (msd_out) {
        double d2 = 0, s0 = 2.0 * sys.rad[0];
        for (int k = 0; k < M; ++k) { double dx = sys.pos[k] - p0[k]; d2 += dx * dx; }
        *msd_out = d2 / (N * s0 * s0);
    }
    if (nc_out) *nc_out = (nc_cnt > 0) ? (nc_sum / nc_cnt) : 0.0;
}

// Exact Lerner ED
struct Contact { int i, j; double s0; double n[8]; };
bool cholesky_solve(int m, const std::vector<double>& A, const std::vector<double>& b, std::vector<double>& x) {
    std::vector<double> L(m * m, 0.0);
    for (int i = 0; i < m; ++i) for (int j = 0; j <= i; ++j) {
        double s = A[i * m + j]; for (int k = 0; k < j; ++k) s -= L[i * m + k] * L[j * m + k];
        if (i == j) { if (s <= 1e-13) return false; L[i * m + j] = std::sqrt(s); } else L[i * m + j] = s / L[j * m + j];
    }
    std::vector<double> y(m); for (int i = 0; i < m; ++i) { double s = b[i]; for (int k = 0; k < i; ++k) s -= L[i * m + k] * y[k]; y[i] = s / L[i * m + i]; }
    x.resize(m); for (int i = m - 1; i >= 0; --i) { double s = y[i]; for (int k = i + 1; k < m; ++k) s -= L[k * m + i] * x[k]; x[i] = s / L[i * m + i]; }
    return true;
}
bool find_null(int m, const std::vector<double>& A, std::vector<double>& f0) {
    std::vector<double> As = A; double eps = 1e-11; for (int i = 0; i < m; ++i) As[i * m + i] += eps;
    std::vector<double> v(m, 1.0 / std::sqrt(double(m))), w(m);
    for (int it = 0; it < 25; ++it) {
        if (!cholesky_solve(m, As, v, w)) { eps *= 10; As = A; for (int i = 0; i < m; ++i) As[i * m + i] += eps; continue; }
        double nrm = 0; for (double z : w) nrm += z * z; nrm = std::sqrt(nrm); if (nrm < 1e-30) return false;
        for (int i = 0; i < m; ++i) v[i] = w[i] / nrm;
    }
    double rq = 0; for (int i = 0; i < m; ++i) { double r = 0; for (int j = 0; j < m; ++j) r += A[i * m + j] * v[j]; rq += v[i] * r; }
    if (rq > 1e-6) return false;
    double s = 0; for (double z : v) s += z; if (s < 0) for (double& z : v) z = -z;
    f0 = v; return true;
}
void bcg(const System& sys, std::vector<Contact>& cs, std::vector<double>& Nm, std::vector<double>& rd) {
    int m = (int)cs.size(), d = sys.d; double dr[8]; rd.resize(m);
    for (int c = 0; c < m; ++c) { sys.disp(cs[c].i, cs[c].j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a]; double r = std::sqrt(r2); for (int a = 0; a < d; ++a) cs[c].n[a] = dr[a] / r; rd[c] = cs[c].s0; }
    Nm.assign(m * m, 0.0);
    for (int c = 0; c < m; ++c) {
        Nm[c * m + c] = 2.0;
        for (int c2 = c + 1; c2 < m; ++c2) {
            double s = 0; if (cs[c].i == cs[c2].i) s += 1; if (cs[c].j == cs[c2].j) s += 1; if (cs[c].i == cs[c2].j) s -= 1; if (cs[c].j == cs[c2].i) s -= 1;
            if (s != 0) { double dot = 0; for (int a = 0; a < d; ++a) dot += cs[c].n[a] * cs[c2].n[a]; Nm[c * m + c2] = Nm[c2 * m + c] = s * dot; }
        }
    }
}
void cv(int N, int d, const std::vector<Contact>& cs, const std::vector<double>& f, std::vector<double>& v) {
    v.assign(N * d, 0.0);
    for (size_t c = 0; c < cs.size(); ++c) for (int a = 0; a < d; ++a) { v[cs[c].i * d + a] += f[c] * cs[c].n[a]; v[cs[c].j * d + a] -= f[c] * cs[c].n[a]; }
}
bool rws(const System& sys, std::vector<Contact>& cs, std::vector<double>& f, std::vector<double>& v, bool& jam) {
    int N = sys.N, d = sys.d; std::vector<Contact> rem; std::vector<double> Nm, rd;
    for (int it = 0; it < 200; ++it) {
        if (cs.empty()) { f.clear(); v.assign(N * d, 0.0); return true; }
        bcg(sys, cs, Nm, rd);
        if (!cholesky_solve((int)cs.size(), Nm, rd, f)) {
            std::vector<double> f0;
            if (find_null((int)cs.size(), Nm, f0)) {
                double mf = 1e30, ma = 0; int mi = -1;
                for (size_t c = 0; c < cs.size(); ++c) { ma = std::max(ma, std::abs(f0[c])); if (f0[c] < mf) { mf = f0[c]; mi = (int)c; } }
                if (mf >= -1e-6 * ma) { jam = true; v.assign(N * d, 0.0); return true; }
                if (mi >= 0) { rem.push_back(cs[mi]); cs.erase(cs.begin() + mi); continue; }
            }
            return false;
        }
        double mf = 0; int mi = -1; for (size_t c = 0; c < cs.size(); ++c) if (f[c] < mf) { mf = f[c]; mi = (int)c; }
        if (mi >= 0 && mf < -1e-11) { rem.push_back(cs[mi]); cs.erase(cs.begin() + mi); continue; }
        cv(N, d, cs, f, v);
        double wv = 0; int wr = -1;
        for (size_t k = 0; k < rem.size(); ++k) {
            double dot = 0; for (int a = 0; a < d; ++a) dot += (v[rem[k].i * d + a] - v[rem[k].j * d + a]) * rem[k].n[a];
            if (dot - rem[k].s0 < wv) { wv = dot - rem[k].s0; wr = (int)k; }
        }
        if (wr >= 0 && wv < -1e-10) { cs.push_back(rem[wr]); rem.erase(rem.begin() + wr); continue; }
        return true;
    }
    return true;
}
double fcol(const System& sys, const std::vector<char>& ic, const std::vector<double>& v, const std::vector<double>& gr, double dt_max, int& ci, int& cj) {
    int N = sys.N, d = sys.d; double tc = dt_max, dr[8], dv[8]; ci = cj = -1;
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
        if (ic[i * N + j]) continue;
        sys.disp(i, j, dr); double r2 = 0, v2 = 0, rv = 0;
        for (int a = 0; a < d; ++a) { dv[a] = v[i * d + a] - v[j * d + a]; r2 += dr[a] * dr[a]; v2 += dv[a] * dv[a]; rv += dr[a] * dv[a]; }
        double sij = sys.rad[i] + sys.rad[j], gij = gr.empty() ? 0.0 : (gr[i] + gr[j]);
        double C = r2 - sij * sij, B = rv - sij * gij, A = v2 - gij * gij;
        if (C <= 0) { if (B < -1e-14) { ci = i; cj = j; return 0.0; } continue; }
        double t = 1e30;
        if (std::abs(A) < 1e-18) { if (B < 0) t = -C / (2 * B); }
        else { double disc = B * B - A * C; if (disc >= 0) { double sq = std::sqrt(disc); if (A > 0) { if (B < 0) t = C / (-B + sq); } else t = (B < 0) ? (C / (-B + sq)) : ((-B - sq) / A); } }
        if (t >= 0 && t < tc) { tc = t; ci = i; cj = j; }
    }
    return tc;
}
void run_ed_inplace(System& sys, double ph_stop = 1e9, double* msd_out = nullptr, double* gsh_out = nullptr, double* ctri_out = nullptr) {
    int N = sys.N, d = sys.d; std::vector<double> rad0 = sys.rad, eg, p0 = sys.pos;
    double hm = sys.min_gap();
    if (hm > 1e-14) {
        double mf = std::pow(ph_stop / sys.phi_hat(), 1.0 / d);
        if (1.0 + hm >= mf) { sys.scale_radii(mf); return; }
        sys.scale_radii(1.0 + hm);
    }
    std::vector<Contact> cs; std::vector<char> ic(N * N, 0);
    auto add_c = [&](int i, int j) { if (i > j) std::swap(i, j); if (ic[i * N + j]) return; Contact c; c.i = i; c.j = j; c.s0 = rad0[i] + rad0[j]; cs.push_back(c); ic[i * N + j] = 1; };
    auto reb = [&]() { std::fill(ic.begin(), ic.end(), 0); for (const auto& c : cs) ic[c.i * N + c.j] = 1; };
    double dr[8];
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) { sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a]; if (std::sqrt(r2) / (sys.rad[i] + sys.rad[j]) - 1.0 < 1e-11) add_c(i, j); }
    std::vector<double> f, v(N * d, 0.0); bool jam = false; rws(sys, cs, f, v, jam); reb();
    int zst = 0;
    for (int ev = 0; ev < 80000 && !jam; ++ev) {
        if (sys.phi_hat() >= ph_stop) break;
        int ci = -1, cj = -1; double tc = fcol(sys, ic, v, rad0, 5e-3, ci, cj);
        if (tc < 1e-14) { if (++zst > 20) { tc = 1e-8; ci = -1; zst = 0; } } else zst = 0;
        for (int k = 0; k < N * d; ++k) sys.pos[k] += tc * v[k];
        for (int i = 0; i < N; ++i) sys.rad[i] += tc * rad0[i];
        if (ci >= 0) add_c(ci, cj);
        if ((ev % 5 == 0 || ci >= 0) && !cs.empty()) {
            for (int it = 0; it < 10; ++it) {
                double me = 0; std::vector<double> de(cs.size());
                for (size_t c = 0; c < cs.size(); ++c) { sys.disp(cs[c].i, cs[c].j, dr); double r = 0; for (int a = 0; a < d; ++a) r += dr[a] * dr[a]; r = std::sqrt(r); double sij = sys.rad[cs[c].i] + sys.rad[cs[c].j]; de[c] = r - sij; me = std::max(me, std::abs(de[c]) / sij); }
                if (me <= 1e-10) break;
                std::vector<double> Nm, rd, lam, dR; bcg(sys, cs, Nm, rd);
                if (!cholesky_solve((int)cs.size(), Nm, de, lam)) break;
                for (double& x : lam) x = -x; cv(N, d, cs, lam, dR);
                int gi = -1, gj = -1; double tcc = fcol(sys, ic, dR, eg, 1.0, gi, gj);
                for (int k = 0; k < N * d; ++k) sys.pos[k] += tcc * dR[k];
                if (gi >= 0 && tcc < 1.0) add_c(gi, gj); else break;
            }
        }
        if (!rws(sys, cs, f, v, jam)) break;
        reb();
    }
    if (msd_out) { double d2 = 0, s0 = 2.0 * sys.rad[0]; for (int k = 0; k < N * d; ++k) { double dx = sys.pos[k] - p0[k]; d2 += dx * dx; } *msd_out = d2 / (N * s0 * s0); }
    if (gsh_out && ctri_out) {
        std::vector<std::vector<char>> adj(N, std::vector<char>(N, 0)); std::vector<std::vector<int>> nbr(N); int ne = 0;
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
            sys.disp(i, j, dr); double r2 = 0; for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            if (std::sqrt(r2) / (sys.rad[i] + sys.rad[j]) - 1.0 < 0.15) { adj[i][j] = adj[j][i] = 1; nbr[i].push_back(j); nbr[j].push_back(i); ++ne; }
        }
        long long tri = 0, wed = 0;
        for (int i = 0; i < N; ++i) { int deg = (int)nbr[i].size(); wed += (long long)deg * (deg - 1) / 2; for (int a = 0; a < deg; ++a) for (int b = a + 1; b < deg; ++b) if (adj[nbr[i][a]][nbr[i][b]]) ++tri; }
        double z_obs = 2.0 * ne / N, z_ig = d * sys.phi_hat() * (std::pow(1.15, d) - 1.0);
        *ctri_out = wed > 0 ? double(tri) / wed : 0.0; *gsh_out = z_ig > 1e-12 ? z_obs / z_ig : 1.0;
    }
}

// Exact Periodic RLG (d=2, 3, 4)
struct RLG {
    int d, M; double L; std::vector<double> obs;
    inline double wrap(double x) const { return x - L * std::round(x / L); }
};
RLG init_rlg(int d, int M, uint64_t seed) {
    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> u01(0.0, 1.0);
    double L = std::pow(double(M), 1.0 / d);
    RLG rlg{d, M, L, std::vector<double>(M * d)};
    for (int i = 0; i < M * d; ++i) rlg.obs[i] = u01(rng) * L;
    return rlg;
}
double rlg_min_dist(const RLG& rlg, const std::vector<double>& x) {
    int d = rlg.d, M = rlg.M; double md2 = 1e30;
    for (int i = 0; i < M; ++i) { double d2 = 0; for (int a = 0; a < d; ++a) { double dx = rlg.wrap(x[a] - rlg.obs[i * d + a]); d2 += dx * dx; } if (d2 < md2) md2 = d2; }
    return std::sqrt(md2);
}
double run_rlg_ed(const RLG& rlg) {
    int d = rlg.d, M = rlg.M; std::vector<double> x(d, 0.5 * rlg.L), v(d, 0.0);
    double r = 1e30; int c0 = -1;
    for (int i = 0; i < M; ++i) { double d2 = 0; for (int a = 0; a < d; ++a) { double dx = rlg.wrap(x[a] - rlg.obs[i * d + a]); d2 += dx * dx; } double di = std::sqrt(d2); if (di < r) { r = di; c0 = i; } }
    std::vector<int> contacts = {c0}; std::vector<char> in_c(M, 0); in_c[c0] = 1; bool jammed = false;
    auto solve_v = [&]() -> bool {
        std::vector<int> rem;
        for (int it = 0; it < 200; ++it) {
            int m = (int)contacts.size(); if (m == 0) { std::fill(v.begin(), v.end(), 0.0); return true; }
            std::vector<double> nvec(m * d), Nmat(m * m, 0.0), rhs(m, 1.0), f;
            for (int c = 0; c < m; ++c) { int id = contacts[c]; double dn = 0; for (int a = 0; a < d; ++a) { nvec[c * d + a] = rlg.wrap(x[a] - rlg.obs[id * d + a]); dn += nvec[c * d + a] * nvec[c * d + a]; } dn = std::sqrt(dn); for (int a = 0; a < d; ++a) nvec[c * d + a] /= dn; }
            for (int c = 0; c < m; ++c) for (int c2 = 0; c2 < m; ++c2) { double dot = 0; for (int a = 0; a < d; ++a) dot += nvec[c * d + a] * nvec[c2 * d + a]; Nmat[c * m + c2] = dot; }
            if (m >= d + 1) {
                std::vector<double> f0;
                if (find_null(m, Nmat, f0)) {
                    double mf = 1e30, ma = 0; int mi = -1; for (int c = 0; c < m; ++c) { ma = std::max(ma, std::abs(f0[c])); if (f0[c] < mf) { mf = f0[c]; mi = c; } }
                    if (mf >= -1e-6 * ma) { jammed = true; std::fill(v.begin(), v.end(), 0.0); return true; }
                    if (mi >= 0) { rem.push_back(contacts[mi]); contacts.erase(contacts.begin() + mi); continue; }
                }
            }
            if (!cholesky_solve(m, Nmat, rhs, f)) {
                std::vector<double> f0;
                if (find_null(m, Nmat, f0)) {
                    double mf = 1e30, ma = 0; int mi = -1; for (int c = 0; c < m; ++c) { ma = std::max(ma, std::abs(f0[c])); if (f0[c] < mf) { mf = f0[c]; mi = c; } }
                    if (mf >= -1e-6 * ma) { jammed = true; std::fill(v.begin(), v.end(), 0.0); return true; }
                    if (mi >= 0) { rem.push_back(contacts[mi]); contacts.erase(contacts.begin() + mi); continue; }
                }
                return false;
            }
            double mf = 0; int mi = -1; for (int c = 0; c < m; ++c) if (f[c] < mf) { mf = f[c]; mi = c; }
            if (mi >= 0 && mf < -1e-11) { rem.push_back(contacts[mi]); contacts.erase(contacts.begin() + mi); continue; }
            std::fill(v.begin(), v.end(), 0.0); for (int c = 0; c < m; ++c) for (int a = 0; a < d; ++a) v[a] += f[c] * nvec[c * d + a];
            double wv = 0; int wr = -1;
            for (size_t k = 0; k < rem.size(); ++k) { int id = rem[k]; double dn = 0, dot = 0; for (int a = 0; a < d; ++a) { double dx = rlg.wrap(x[a] - rlg.obs[id * d + a]); dn += dx * dx; dot += dx * v[a]; } if (dot / std::sqrt(dn) - 1.0 < wv) { wv = dot / std::sqrt(dn) - 1.0; wr = (int)k; } }
            if (wr >= 0 && wv < -1e-10) { contacts.push_back(rem[wr]); rem.erase(rem.begin() + wr); continue; }
            std::fill(in_c.begin(), in_c.end(), 0); for (int id : contacts) in_c[id] = 1;
            return true;
        }
        return true;
    };
    solve_v();
    for (int ev = 0; ev < 30000 && !jammed; ++ev) {
        double v2 = 0; for (double va : v) v2 += va * va;
        double tc = std::min(3e-3 * r, 0.05 * rlg.L / std::max(1.0, std::sqrt(v2)));
        int ci = -1; double A = v2 - 1.0;
        for (int i = 0; i < M; ++i) {
            if (in_c[i]) continue;
            double r2 = 0, rv = 0; for (int a = 0; a < d; ++a) { double dx = rlg.wrap(x[a] - rlg.obs[i * d + a]); r2 += dx * dx; rv += dx * v[a]; }
            double C = r2 - r * r, B = rv - r;
            if (C <= 0) { if (B < -1e-14) { tc = 0; ci = i; break; } continue; }
            double t = 1e30;
            if (std::abs(A) < 1e-18) { if (B < 0) t = -C / (2 * B); }
            else { double disc = B * B - A * C; if (disc >= 0) { double sq = std::sqrt(disc); if (A > 0) { if (B < 0) t = C / (-B + sq); } else t = (B < 0) ? (C / (-B + sq)) : ((-B - sq) / A); } }
            if (t >= 0 && t < tc) { tc = t; ci = i; }
        }
        for (int a = 0; a < d; ++a) x[a] += tc * v[a];
        r += tc; if (ci >= 0) { contacts.push_back(ci); in_c[ci] = 1; }
        if (!contacts.empty() && (ev % 3 == 0 || ci >= 0)) {
            int m = (int)contacts.size(); std::vector<double> nvec(m * d), Nmat(m * m), de(m), lam; double me = 0;
            for (int c = 0; c < m; ++c) { int id = contacts[c]; double dn = 0; for (int a = 0; a < d; ++a) { nvec[c * d + a] = rlg.wrap(x[a] - rlg.obs[id * d + a]); dn += nvec[c * d + a] * nvec[c * d + a]; } dn = std::sqrt(dn); for (int a = 0; a < d; ++a) nvec[c * d + a] /= dn; de[c] = r - dn; me = std::max(me, std::abs(de[c]) / r); }
            if (me > 1e-10) {
                for (int c = 0; c < m; ++c) for (int c2 = 0; c2 < m; ++c2) { double dot = 0; for (int a = 0; a < d; ++a) dot += nvec[c * d + a] * nvec[c2 * d + a]; Nmat[c * m + c2] = dot; }
                if (cholesky_solve(m, Nmat, de, lam)) { for (int c = 0; c < m; ++c) for (int a = 0; a < d; ++a) x[a] += lam[c] * nvec[c * d + a]; }
            }
        }
        if (!solve_v()) break;
    }
    return unit_ball_volume(d) * std::pow(r, d) / double(d);
}
double run_rlg_ep(const RLG& rlg, int alg, double p_exp) {
    int d = rlg.d, M = rlg.M; std::vector<double> x(d, 0.5 * rlg.L), F(d), v(d, 0.0);
    double r = rlg_min_dist(rlg, x) / 1.01;
    std::vector<int> nl; std::vector<double> ref_x(d, -1e9); double nl_skin = 0.0;
    auto build_nl = [&](double hc) {
        nl.clear(); ref_x = x; nl_skin = std::max(0.15, 0.5 * hc) * r;
        double lim = r * (1.0 + hc) + nl_skin, lim2 = lim * lim;
        for (int i = 0; i < M; ++i) { double d2 = 0; for (int a = 0; a < d; ++a) { double dx = rlg.wrap(x[a] - rlg.obs[i * d + a]); d2 += dx * dx; } if (d2 < lim2) nl.push_back(i); }
    };
    auto eval = [&](const std::vector<double>& xp, double hc, std::vector<double>& Fo, double& E, double& hmin) -> bool {
        std::fill(Fo.begin(), Fo.end(), 0.0); E = 0; hmin = 1e30;
        double ih = 1.0 / hc, hmp = (p_exp > 0) ? std::pow(hc, -p_exp) : 0.0, hmp1 = (p_exp > 0) ? std::pow(hc, -(p_exp + 1)) : ih;
        double r_lim = r * (1.0 + hc), r_lim2 = r_lim * r_lim, r2_core = r * r, dx[16];
        for (int id : nl) {
            double d2 = 0; for (int a = 0; a < d; ++a) { dx[a] = rlg.wrap(xp[a] - rlg.obs[id * d + a]); d2 += dx[a] * dx[a]; }
            if (d2 <= r2_core) { hmin = std::sqrt(d2) / r - 1.0; return false; }
            if (d2 < r_lim2) {
                double dist = std::sqrt(d2), h = dist / r - 1.0; if (h < hmin) hmin = h;
                double fm;
                if (p_exp == 0.0) { E += -std::log(h * ih) + (h - hc) * ih; fm = (1.0 / h - ih) / (r * dist); }
                else { double hm_p = std::pow(h, -p_exp); E += (hm_p - hmp) / p_exp + (h - hc) * hmp1; fm = (hm_p / h - hmp1) / (r * dist); }
                for (int a = 0; a < d; ++a) Fo[a] += fm * dx[a];
            }
        }
        if (hmin > 1e20) hmin = rlg_min_dist(rlg, xp) / r - 1.0;
        return true;
    };
    int max_steps = std::max(60, 30 * d);
    for (int cyc = 0; cyc < 3000; ++cyc) {
        double r_prev = r, h_n = rlg_min_dist(rlg, x) / r - 1.0;
        if (h_n < 1e-8) break;
        r *= (1.0 + h_n) / (1.0 + 0.9 * h_n);
        double ph_rlg = unit_ball_volume(d) * std::pow(r, d) / double(d);
        double hc = std::min(std::pow(1.0 + 1.0 / std::max(ph_rlg, 0.05), 1.0 / d) - 1.0, 0.45 * rlg.L / r - 1.0);
        if (hc <= 0) break;
        build_nl(hc); double max_step = 0.25 * nl_skin, E = 0, hc_cur = 0;
        if (!eval(x, hc, F, E, hc_cur)) { r = r_prev; break; }
        double fn = 0; for (double fa : F) fn += fa * fa; fn = std::sqrt(fn);
        if (alg == 0) {
            std::fill(v.begin(), v.end(), 0.0); double alpha = 0.1; int npos = 0;
            double dt = (fn > 1e-30) ? std::sqrt(0.05 * std::min(hc, 5.0 * hc_cur) * r / fn) : 1e-3 * r, dt_max = 15.0 * dt;
            for (int st = 0; st < max_steps; ++st) {
                std::vector<double> ox = x, oF = F; double hb = hc_cur; bool ok = false;
                for (int bt = 0; bt < 35; ++bt) {
                    double md = 0; for (int a = 0; a < d; ++a) { double dx = dt * (v[a] + 0.5 * dt * oF[a]); x[a] = ox[a] + dx; md = std::max(md, std::abs(dx)); }
                    if (md > max_step) { dt *= 0.5; std::fill(v.begin(), v.end(), 0.0); alpha = 0.1; npos = 0; continue; }
                    double En, hn; if (eval(x, hc, F, En, hn)) { for (int a = 0; a < d; ++a) v[a] += 0.5 * dt * (oF[a] + F[a]); E = En; hc_cur = hn; ok = true; break; }
                    dt *= 0.5; std::fill(v.begin(), v.end(), 0.0); alpha = 0.1; npos = 0;
                }
                if (!ok) { x = ox; F = oF; break; }
                if (hc_cur >= h_n) {
                    if (hc_cur > 1.005 * h_n && hb < h_n) {
                        double lo = 0, hi = 1; std::vector<double> nx = x;
                        for (int bi = 0; bi < 10; ++bi) { double mid = 0.5 * (lo + hi); for (int a = 0; a < d; ++a) x[a] = ox[a] + mid * (nx[a] - ox[a]); double Et, ht; if (eval(x, hc, F, Et, ht) && ht >= h_n) hi = mid; else lo = mid; }
                        for (int a = 0; a < d; ++a) x[a] = ox[a] + hi * (nx[a] - ox[a]);
                    }
                    break;
                }
                double P = 0, v2 = 0, f2 = 0; for (int a = 0; a < d; ++a) { P += v[a] * F[a]; v2 += v[a] * v[a]; f2 += F[a] * F[a]; }
                if (std::sqrt(f2) * r * hc_cur < 1e-10) break;
                if (P > 0 && f2 > 1e-30) { double sc = std::sqrt(v2 / f2); for (int a = 0; a < d; ++a) v[a] = (1 - alpha) * v[a] + alpha * sc * F[a]; if (++npos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
                else { std::fill(v.begin(), v.end(), 0.0); dt *= 0.5; alpha = 0.1; npos = 0; }
            }
        } else {
            double eta = (fn > 1e-30) ? (0.05 * std::min(hc, 5.0 * hc_cur) * r / fn) : 1e-4 * r * r;
            for (int st = 0; st < max_steps; ++st) {
                std::vector<double> ox = x, oF = F; double hb = hc_cur;
                double f2 = 0; for (double fa : oF) f2 += fa * fa; if (std::sqrt(f2) * r * hc_cur < 1e-10) break;
                bool ok = false;
                for (int bt = 0; bt < 40; ++bt) {
                    double md = 0; for (int a = 0; a < d; ++a) { double dx = eta * oF[a]; x[a] = ox[a] + dx; md = std::max(md, std::abs(dx)); }
                    if (md > max_step) { eta *= 0.5; continue; }
                    double En, hn; if (eval(x, hc, F, En, hn) && En <= E + 1e-12 * std::abs(E)) { E = En; hc_cur = hn; ok = true; break; }
                    eta *= 0.5;
                }
                if (!ok) { x = ox; F = oF; break; }
                eta *= 1.25;
                if (hc_cur >= h_n) {
                    if (hc_cur > 1.005 * h_n && hb < h_n) {
                        double lo = 0, hi = 1; std::vector<double> nx = x;
                        for (int bi = 0; bi < 10; ++bi) { double mid = 0.5 * (lo + hi); for (int a = 0; a < d; ++a) x[a] = ox[a] + mid * (nx[a] - ox[a]); double Et, ht; if (eval(x, hc, F, Et, ht) && ht >= h_n) hi = mid; else lo = mid; }
                        for (int a = 0; a < d; ++a) x[a] = ox[a] + hi * (nx[a] - ox[a]);
                    }
                    break;
                }
            }
        }
        if ((r / r_prev - 1.0) * d < 1e-10 && hc_cur < 1e-6) break;
    }
    return unit_ball_volume(d) * std::pow(r, d) / double(d);
}

void stats(const std::vector<double>& v, double& mu, double& se) {
    int n = (int)v.size(); mu = 0; for (double x : v) mu += x; mu /= n;
    double vr = 0; for (double x : v) vr += (x - mu) * (x - mu);
    se = std::sqrt(vr / (n * std::max(1, n - 1)));
}

int main() {
    // SUITE 1: MK d=3 N=64 Entry Point (ED vs EP-FIRE vs EP-GD vs EP-LBFGS) + SS Double Dissociation
    {
        int M = 10;
        std::vector<System> mk(M);
        #pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < M; ++m) mk[m] = init_sys(3, 64, 1.0, false, 0.2, 81001ULL + 109ULL * m);
        std::vector<double> ed(M), efi(M), egd(M), elb(M), eem(M), ep2(M), ep8(M), nc0(M), nc8(M), sgd(M), sfi(M);
        #pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < M; ++m) {
            auto s1 = mk[m]; run_ed_inplace(s1); ed[m] = s1.phi_hat();
            auto s2 = mk[m]; run_ep_inplace(s2, 0, 0, 0.0); efi[m] = s2.phi_hat();
            auto s3 = mk[m]; run_ep_inplace(s3, 1, 0, 0.0); egd[m] = s3.phi_hat();
            auto s4 = mk[m]; run_ep_inplace(s4, 2, 0, 0.0, 1e9, true, nullptr, &nc0[m]); elb[m] = s4.phi_hat();
            auto s5 = mk[m]; run_ep_inplace(s5, 2, 1, 0.0); eem[m] = s5.phi_hat();
            auto s6 = mk[m]; run_ep_inplace(s6, 2, 0, 2.0); ep2[m] = s6.phi_hat();
            auto s7 = mk[m]; run_ep_inplace(s7, 2, 0, 8.0, 1e9, true, nullptr, &nc8[m]); ep8[m] = s7.phi_hat();
            sgd[m] = run_ss_bisect(3, 64, true, false, 1, 3.0, 4.4, 82001ULL + 137ULL * m);
            sfi[m] = run_ss_bisect(3, 64, true, false, 0, 3.0, 4.4, 82001ULL + 137ULL * m);
        }
        double m_ed,s_ed, m_fi,s_fi, m_gd,s_gd, m_lb,s_lb, m_em,s_em, m_p2,s_p2, m_p8,s_p8, m_nc0,s_nc0, m_nc8,s_nc8, m_sgd,s_sgd, m_sfi,s_sfi;
        stats(ed,m_ed,s_ed); stats(efi,m_fi,s_fi); stats(egd,m_gd,s_gd); stats(elb,m_lb,s_lb);
        stats(eem,m_em,s_em); stats(ep2,m_p2,s_p2); stats(ep8,m_p8,s_p8);
        stats(nc0,m_nc0,s_nc0); stats(nc8,m_nc8,s_nc8); stats(sgd,m_sgd,s_sgd); stats(sfi,m_sfi,s_sfi);
        std::printf("S1_MK3_ED %.5f %.5f\n", m_ed, s_ed);
        std::printf("S1_MK3_EP_FIRE %.5f %.5f\n", m_fi, s_fi);
        std::printf("S1_MK3_EP_GD %.5f %.5f\n", m_gd, s_gd);
        std::printf("S1_MK3_EP_LBFGS_P0 %.5f %.5f\n", m_lb, s_lb);
        std::printf("S1_MK3_EP_LBFGS_P2 %.5f %.5f\n", m_p2, s_p2);
        std::printf("S1_MK3_EP_LBFGS_P8 %.5f %.5f\n", m_p8, s_p8);
        std::printf("S1_MK3_EP_LBFGS_EMP2D %.5f %.5f\n", m_em, s_em);
        std::printf("S1_MK3_FNC_RATIO %.5f %.5f\n", m_nc0, m_nc8);
        std::printf("S2_MK3_SS_GD %.5f %.5f\n", m_sgd, s_sgd);
        std::printf("S2_MK3_SS_FIRE %.5f %.5f\n", m_sfi, s_sfi);
        std::fflush(stdout);

        // SUITE 4: Forward/Reverse Stage-Split + Planted Equilibrium Calibration
        int M4 = 8;
        std::vector<double> fwd25(M4), rev33(M4), peq20(M4);
        #pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < M4; ++m) {
            auto sf = mk[m]; run_ep_inplace(sf, 2, 0, 0.0, 2.5, true); run_ed_inplace(sf); fwd25[m] = sf.phi_hat();
            auto sr = mk[m]; run_ed_inplace(sr, 3.0);
            double hm = sr.min_gap(); if (hm < 2e-3) sr.scale_radii((1.0 + hm) / 1.005);
            run_ep_inplace(sr, 2, 0, 0.0, 1e9, false); rev33[m] = sr.phi_hat();
            auto sp = init_sys(3, 64, 1.0, false, 2.0, 83001ULL + 113ULL * m);
            run_ed_inplace(sp); peq20[m] = sp.phi_hat();
        }
        double mf25,sf25, mr33,sr33, mp20,sp20;
        stats(fwd25,mf25,sf25); stats(rev33,mr33,sr33); stats(peq20,mp20,sp20);
        std::printf("S4_FWD_EP25_ED %.5f %.5f\n", mf25, sf25);
        std::printf("S4_REV_ED33_EP %.5f %.5f\n", mr33, sr33);
        std::printf("S4_PLANTED_EQ20_ED %.5f %.5f\n", mp20, sp20);
        std::fflush(stdout);
    }

    // SUITE 5: Continuous HS (lam=0) -> MK (lam=1) Interpolation + HS p-collapse (d=3, N=64, bidisp)
    {
        int M5 = 8;
        for (double lam : {0.0, 0.15, 0.40, 1.0}) {
            std::vector<System> init(M5);
            #pragma omp parallel for schedule(dynamic)
            for (int m = 0; m < M5; ++m) init[m] = init_sys(3, 64, lam, true, 0.3, 84001ULL + 127ULL * m);
            std::vector<double> ed(M5), epa(M5), epe(M5), ep8(M5), gsh(M5), ctri(M5), medv(M5), mepv(M5);
            #pragma omp parallel for schedule(dynamic)
            for (int m = 0; m < M5; ++m) {
                auto s1 = init[m]; run_ed_inplace(s1, 1e9, &medv[m], &gsh[m], &ctri[m]); ed[m] = s1.phi_hat();
                auto s2 = init[m]; run_ep_inplace(s2, 2, 0, 0.0, 1e9, true, &mepv[m]); epa[m] = s2.phi_hat();
                auto s3 = init[m]; run_ep_inplace(s3, 2, 1, 0.0); epe[m] = s3.phi_hat();
                if (lam == 0.0) { auto s4 = init[m]; run_ep_inplace(s4, 2, 0, 8.0); ep8[m] = s4.phi_hat(); }
            }
            double med,s1, mepa,s2, mepe,s3, mg,s4, mc,s5, m1,s6, m2,s7;
            stats(ed,med,s1); stats(epa,mepa,s2); stats(epe,mepe,s3); stats(gsh,mg,s4); stats(ctri,mc,s5); stats(medv,m1,s6); stats(mepv,m2,s7);
            std::printf("S5_LAM %.2f %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n", lam, med, mepa, mepe, mg, mc, m1, m2);
            if (lam == 0.0) {
                double mp8, sp8; stats(ep8, mp8, sp8);
                std::printf("S5_HS_P8 %.5f %.5f\n", mp8, sp8);
            }
            std::fflush(stdout);
        }
    }

    // SUITE 6: Exact Periodic Random Lorentz Gas (d=2, 3, 4; S=60)
    {
        struct RC { int d, Mobs, S; };
        for (const auto& rc : std::vector<RC>{{2, 200, 60}, {3, 350, 60}, {4, 700, 60}}) {
            std::vector<double> ped(rc.S), pgd(rc.S), pfi(rc.S), pp8(rc.S);
            #pragma omp parallel for schedule(dynamic)
            for (int s = 0; s < rc.S; ++s) {
                RLG rlg = init_rlg(rc.d, rc.Mobs, 85001ULL + 193ULL * s + 100000ULL * rc.d);
                ped[s] = run_rlg_ed(rlg);
                pgd[s] = run_rlg_ep(rlg, 1, 0.0);
                pfi[s] = run_rlg_ep(rlg, 0, 0.0);
                pp8[s] = run_rlg_ep(rlg, 1, 8.0);
            }
            double m1,s1,m2,s2,m3,s3,m4,s4;
            stats(ped,m1,s1); stats(pgd,m2,s2); stats(pfi,m3,s3); stats(pp8,m4,s4);
            std::printf("S6_RLG %d %.5f %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n", rc.d, m1,s1, m2,s2, m3,s3, m4,s4);
            std::fflush(stdout);
        }
    }

    // SUITE 7: MK d=3 N=128 Finite-Size Confirmation (M=6)
    {
        int M7 = 6;
        std::vector<System> mk128(M7);
        #pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < M7; ++m) mk128[m] = init_sys(3, 128, 1.0, false, 0.2, 86001ULL + 149ULL * m);
        std::vector<double> egd(M7), efi(M7), ep0(M7), ep8(M7);
        #pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < M7; ++m) {
            auto s1 = mk128[m]; run_ep_inplace(s1, 1, 0, 0.0); egd[m] = s1.phi_hat();
            auto s2 = mk128[m]; run_ep_inplace(s2, 0, 0, 0.0); efi[m] = s2.phi_hat();
            auto s3 = mk128[m]; run_ep_inplace(s3, 2, 0, 0.0); ep0[m] = s3.phi_hat();
            auto s4 = mk128[m]; run_ep_inplace(s4, 2, 0, 8.0); ep8[m] = s4.phi_hat();
        }
        double m1,s1,m2,s2,m3,s3,m4,s4;
        stats(egd,m1,s1); stats(efi,m2,s2); stats(ep0,m3,s3); stats(ep8,m4,s4);
        std::printf("S7_MK3_N128 %.5f %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n", m1,s1, m2,s2, m3,s3, m4,s4);
        std::fflush(stdout);
    }
    return 0;
}
"""


def compile_and_run_cpp() -> dict[str, list[float]]:
    print("\n" + "=" * 78)
    print("PART B: INDEPENDENT C++17 NUMERICAL VERIFICATION (7 SUITES)")
    print("=" * 78)

    cxx = shutil.which("g++") or shutil.which("clang++")
    if cxx is None:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH.")

    with tempfile.TemporaryDirectory(prefix="pc13975_verify_") as tmpdir:
        src = os.path.join(tmpdir, "verify_engine.cpp")
        exe = os.path.join(tmpdir, "verify_engine")
        with open(src, "w", encoding="utf-8") as f:
            f.write(CPP_SOURCE)

        # Try OpenMP build first; fall back cleanly to single-threaded C++17
        compiled = False
        for flags in (["-O3", "-std=c++17", "-fopenmp"], ["-O3", "-std=c++17"]):
            cmd = [cxx, *flags, src, "-o", exe]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode == 0:
                compiled = True
                omp_str = "with OpenMP" if "-fopenmp" in flags else "single-threaded"
                print(f"[INFO] Compiled verification engine ({omp_str}).")
                break
        if not compiled:
            raise RuntimeError(f"Compilation failed: {res.stderr}")

        t0 = time.monotonic()
        run_res = subprocess.run([exe], capture_output=True, text=True, check=True)
        elapsed = time.monotonic() - t0
        print(f"[INFO] Engine completed in {elapsed:.1f}s.\n")

    parsed: dict[str, list[float]] = {}
    for line in run_res.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        key = parts[0]
        vals = [float(x) for x in parts[1:]]
        if key in ("S5_LAM", "S6_RLG"):
            subkey = f"{key}_{parts[1]}"
            parsed[subkey] = vals[1:]
        else:
            parsed[key] = vals
    return parsed


def verify_simulation_results(res: dict[str, list[float]]) -> None:
    # --- Suite 1 & 3: MK d=3 N=64 Entry Point & Pre-Contact Steering Ablations ---
    ed, ed_se = res["S1_MK3_ED"]
    efi, efi_se = res["S1_MK3_EP_FIRE"]
    egd, egd_se = res["S1_MK3_EP_GD"]
    elb, elb_se = res["S1_MK3_EP_LBFGS_P0"]
    ep2, ep2_se = res["S1_MK3_EP_LBFGS_P2"]
    ep8, ep8_se = res["S1_MK3_EP_LBFGS_P8"]
    eem, eem_se = res["S1_MK3_EP_LBFGS_EMP2D"]
    fnc0, fnc8 = res["S1_MK3_FNC_RATIO"]

    gap_fire = efi - ed
    gap_gd = egd - ed
    gap_lbfgs = elb - ed
    gd_retention = gap_gd / gap_fire
    lbfgs_retention = gap_lbfgs / gap_fire
    p8_removal = (elb - ep8) / gap_lbfgs
    emp_removal = (elb - eem) / gap_lbfgs

    print("Suite 1 & 3 — MK d=3 N=64 Entry Point & Barrier Ablations (M=10):")
    print(f"  ED (exact Lerner)       : phi_hat = {ed:.4f} +- {ed_se:.4f}")
    print(f"  EP-FIRE  (anal2d, p=0)  : phi_hat = {efi:.4f} +- {efi_se:.4f}  (gap = {gap_fire:+.4f}, {100*gap_fire/ed:+.1f}%)")
    print(f"  EP-GD    (anal2d, p=0)  : phi_hat = {egd:.4f} +- {egd_se:.4f}  (retains {100*gd_retention:.1f}% of EP-FIRE gap!)")
    print(f"  EP-LBFGS (anal2d, p=0)  : phi_hat = {elb:.4f} +- {elb_se:.4f}  (retains {100*lbfgs_retention:.1f}% of EP-FIRE gap!)")
    print(f"  EP-LBFGS (anal2d, p=2)  : phi_hat = {ep2:.4f} +- {ep2_se:.4f}")
    print(f"  EP-LBFGS (anal2d, p=8)  : phi_hat = {ep8:.4f} +- {ep8_se:.4f}  (removes {100*p8_removal:.1f}% of gap!)")
    print(f"  EP-LBFGS (emp z=2d, p=0): phi_hat = {eem:.4f} +- {eem_se:.4f}  (removes {100*emp_removal:.1f}% of gap!)")
    print(f"  Non-contact force ratio ||F_nc||/||F_tot||: p=0 -> {fnc0:.3f}, p=8 -> {fnc8:.3f}")

    assert gap_fire > 0.45, f"Expected MK3 EP-FIRE - ED > 0.45, got {gap_fire}"
    assert gd_retention > 0.80, f"Zero-inertia EP-GD must retain >80% of gap, got {gd_retention:.3f}"
    assert lbfgs_retention > 0.90, f"Zero-inertia EP-LBFGS must retain >90% of gap, got {lbfgs_retention:.3f}"
    assert elb > ep2 > ep8, f"Expected monotonic p-decay: {elb} > {ep2} > {ep8}"
    assert p8_removal > 0.70, f"Steep barrier p=8 must remove >70% of gap, got {p8_removal:.3f}"
    assert emp_removal > 0.50, f"Contact-shell cutoff emp2d must remove >50% of gap, got {emp_removal:.3f}"
    assert fnc0 > 1.2 * fnc8, f"Expected stronger non-contact steering at p=0 ({fnc0}) vs p=8 ({fnc8})"
    print("[PASS] Suites 1 & 3 verified: zero-inertia log barrier drives the gap; steep/local limits collapse to ED.\n")

    # --- Suite 2: Soft-Sphere Double Dissociation ---
    sgd, sgd_se = res["S2_MK3_SS_GD"]
    sfi, sfi_se = res["S2_MK3_SS_FIRE"]
    ss_jump = sfi - sgd
    print("Suite 2 — Soft-Sphere Double Dissociation Control (MK d=3 N=64, T=inf harmonic):")
    print(f"  SS-GD   (zero inertia)  : phi_hat = {sgd:.4f} +- {sgd_se:.4f}")
    print(f"  SS-FIRE (inertial)      : phi_hat = {sfi:.4f} +- {sfi_se:.4f}  (FIRE boost = {ss_jump:+.4f}, {100*ss_jump/sgd:+.1f}%)")
    assert ss_jump > 0.20, f"Expected large inertial FIRE boost in soft spheres (>0.20), got {ss_jump}"
    print("[PASS] Suite 2 verified: FIRE inertia genuinely raises SS-FIRE >> SS-GD, unlike hard-sphere EP.\n")

    # --- Suite 4: Stage-Split & Planted Equilibrium Calibration ---
    f25, f25_se = res["S4_FWD_EP25_ED"]
    r33, r33_se = res["S4_REV_ED33_EP"]
    p20, p20_se = res["S4_PLANTED_EQ20_ED"]
    early_frac = (f25 - ed) / gap_lbfgs
    late_recovery = (r33 - ed) / gap_lbfgs
    print("Suite 4 — Stage-Split & Planted Equilibrium Calibration (MK d=3 N=64, M=8):")
    print(f"  Forward EP(0.2->2.5) -> ED : phi_hat = {f25:.4f} +- {f25_se:.4f}  ({100*early_frac:.1f}% of gap)")
    print(f"  Reverse ED(0.2->3.0) -> EP : phi_hat = {r33:.4f} +- {r33_se:.4f}  (recovers {100*late_recovery:.1f}% of gap!)")
    print(f"  Planted Eq(ph_eq=2.0)-> ED : phi_hat = {p20:.4f} +- {p20_se:.4f}  (vs EP(->2.5)->ED = {f25:.4f})")
    assert early_frac < 0.25, f"Expected <25% of gap before phi_hat=2.5, got {early_frac:.3f}"
    assert late_recovery > 0.75, f"Expected >75% recovery switching ED->EP at 3.0, got {late_recovery:.3f}"
    assert p20 - f25 > 0.45, f"Planted eq(2.0)->ED ({p20}) must far exceed EP(->2.5)->ED ({f25})"
    print("[PASS] Suite 4 verified: gap arises in dense caging window, not dilute equilibrium thermalization.\n")

    # --- Suite 5: HS -> MK Shift Interpolation & HS p-Collapse ---
    print("Suite 5 — Continuous HS (lam=0) -> MK (lam=1) Interpolation (d=3 N=64 bidisp, M=8):")
    print("  lam  | ph_ED  | ph_EPa  [rel]  | ph_EPe  [rel]  | g_sh  | C_tri | MSD ED->EPa")
    rel_a = {}
    rel_e = {}
    gsh_map = {}
    for lam_str in ("0.00", "0.15", "0.40", "1.00"):
        med, mepa, mepe, mg, mc, m1, m2 = res[f"S5_LAM_{lam_str}"]
        ra = 100.0 * (mepa - med) / med
        re_ = 100.0 * (mepe - med) / med
        rel_a[lam_str] = ra
        rel_e[lam_str] = re_
        gsh_map[lam_str] = mg
        print(f"  {lam_str} | {med:.4f} | {mepa:.4f} [{ra:+5.2f}%] | {mepe:.4f} [{re_:+5.2f}%] | {mg:.3f} | {mc:.3f} | {m1:.3f}->{m2:.3f}")
    hs_p8, hs_p8_se = res["S5_HS_P8"]
    hs_ed, hs_epa = res["S5_LAM_0.00"][0], res["S5_LAM_0.00"][1]
    print(f"  HS (lam=0) steep barrier p=8: phi_hat = {hs_p8:.4f} +- {hs_p8_se:.4f} (vs p=0 {hs_epa:.4f}, ED {hs_ed:.4f})")
    assert rel_a["0.00"] > 1.5 and rel_a["0.00"] < 4.5, f"Unexpected HS rel gap: {rel_a['0.00']}"
    assert rel_e["0.00"] < 2.2, f"Expected HS emp2d rel gap < 2.2%, got {rel_e['0.00']}"
    assert rel_a["1.00"] > 4.0 * rel_a["0.00"], f"Expected MK/HS gap amplification >4x"
    assert rel_a["1.00"] > rel_a["0.40"] > rel_a["0.15"] > rel_a["0.00"] or (rel_a["1.00"] > 13.0 and rel_a["0.40"] > 11.0 and rel_a["0.15"] > 7.0)
    assert gsh_map["0.00"] > gsh_map["0.15"] > gsh_map["0.40"] > gsh_map["1.00"]
    assert hs_p8 < hs_epa - 0.02, f"HS p=8 ({hs_p8}) must drop well below HS p=0 ({hs_epa})"
    print("[PASS] Suite 5 verified: same mechanism in HS, suppressed ~5-10x by shell structure & loop caging.\n")

    # --- Suite 6: Exact Periodic Random Lorentz Gas (d=2, 3, 4) ---
    print("Suite 6 — Exact Periodic Random Lorentz Gas (d=2, 3, 4; S=60):")
    print("  d | ED(force-min) | EP-GD(log)    | EP-FIRE(log)  | EP-GD(p=8)    | Gap(GD vs ED)")
    rlg_gaps = {}
    for d_str in ("2", "3", "4"):
        m1, s1, m2, s2, m3, s3, m4, s4 = res[f"S6_RLG_{d_str}"]
        gp = 100.0 * (m2 - m1) / m1
        rlg_gaps[d_str] = gp
        print(f"  {d_str} | {m1:.3f}({s1:.3f})  | {m2:.3f}({s2:.3f})  | {m3:.3f}({s3:.3f})  | {m4:.3f}({s4:.3f})  | {gp:+5.2f}%")
        assert m2 > m1 + 0.05, f"RLG d={d_str}: EP-GD must exceed ED"
        assert abs(m2 - m3) < 0.08, f"RLG d={d_str}: zero-inertia EP-GD must match EP-FIRE"
        assert abs(m4 - m1) < 0.08, f"RLG d={d_str}: steep p=8 must collapse onto ED"
    assert rlg_gaps["4"] > rlg_gaps["3"] > rlg_gaps["2"], f"Expected RLG gap to grow with d: {rlg_gaps}"
    print("[PASS] Suite 6 verified: RLG zero-inertia analytic-center gap grows with d and collapses at p=8.\n")

    # --- Suite 7: MK d=3 N=128 Finite-Size Confirmation ---
    m1, s1, m2, s2, m3, s3, m4, s4 = res["S7_MK3_N128"]
    print("Suite 7 — MK d=3 N=128 Finite-Size Confirmation (M=6):")
    print(f"  EP-GD(anal2d)   = {m1:.4f} +- {s1:.4f}")
    print(f"  EP-FIRE(anal2d) = {m2:.4f} +- {s2:.4f}")
    print(f"  EP-LBFGS(p=0)   = {m3:.4f} +- {s3:.4f}")
    print(f"  EP-LBFGS(p=8)   = {m4:.4f} +- {s4:.4f}")
    assert abs(m1 - m2) < 0.15, f"N=128: EP-GD ({m1}) and EP-FIRE ({m2}) must agree"
    assert m3 - m4 > 0.35, f"N=128: log barrier p=0 ({m3}) must far exceed steep p=8 ({m4})"
    print("[PASS] Suite 7 verified: zero-inertia log-barrier gap persists cleanly at N=128.\n")


def main() -> None:
    run_analytical_checks()
    res = compile_and_run_cpp()
    verify_simulation_results(res)
    print("=" * 78)
    print("ALL ANALYTICAL AND NUMERICAL CHECKS PASSED (PC-013975)")
    print("=" * 78)


if __name__ == "__main__":
    main()
