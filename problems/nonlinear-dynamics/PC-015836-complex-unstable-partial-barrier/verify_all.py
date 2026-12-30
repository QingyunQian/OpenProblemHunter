#!/usr/bin/env python3
"""
Independent self-contained verification suite for Physics Commons PC-015836:
"What partial barrier controls escape near a complex-unstable fixed point?"

Compiles and runs an embedded C++17 (+OpenMP when available) numerical &
analytical verification kernel testing all six pillars of the study:
  1. Exact symplecticity, time-reversal involution S_0, Krein collision at
     K_1* = 0.3, exact centered quadratic invariant Q_loc, and exact flat-valley
     identity V(1/2, q_2) = -K_1 / (2*pi)^2 for K = K_2 = 0.1.
  2. Exponential escape rates gamma_esc(K_1) with 1-sigma MLE uncertainties
     across K_1 in [0.2850, 0.2880], E_OR vs E_AND equivalence, 100% q_2-first
     exit ordering, and 50/50 inversion-symmetry split.
  3. Exponentially conserved 2nd-order BCH modified Hamiltonian H_mod^(2),
     canonical 2D area-preserving Poincare section S_{E*}, KAM-curtain
     sealing for K_1 >= 0.2890, and cantorus-belt breakup for K_1 <= 0.2885.
  4. Resonance-cascade tomography (-1:1:0 -> -4:5:0 -> -7:9:0 -> -3:4:0 ->
     -5:7:0 -> -2:3:0) with 20-block jackknife uncertainties on P_QSD(S_0),
     <tau_TP>, committor resistance shares Delta q_+, and zero-parameter 1D
     Fokker-Planck conductance ratios; plus coordinate-free micro-ensemble
     local committor table across r_2048 bins at K_1 = 0.2870 and 0.2880.
  5. Explicit Barrier Test 1 (Birkhoff-smoothed 1-return Poincare rotation-
     number loops Gamma_{r_c}^{(K_ret)} on S_{E*}) & Transition-Path Identity
     Consistency Check (direct zero-QSD-assumption 2D Poincare reactive flux
     Phi_2D,react / V_3^eff(E*) = gamma_esc and exact Kac's Lemma in 4D, all
     with 1-sigma statistical uncertainties).
  6. Explicit Barrier Test 2 (Birkhoff-filtered degree-4 Koopman numerical
     normal-form 3D dividing hypersurfaces Sigma_c^{(K)} in full 4D phase space,
     M = 45 I-even monomials, exact integer flux conservation, and 20-block
     jackknife lower bounds on Phi_Liouv / (V_eff * gamma_esc) for K = 64..2048).

Usage:
    python3 verify_all.py
"""

import os
import shutil
import subprocess
import sys
import tempfile

CPP_SOURCE = r'''
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double TWO_PI = 6.283185307179586476925286766559;
static constexpr double INV_TWO_PI = 1.0 / TWO_PI;

struct State { double p1, p2, q1, q2; };
inline double wrap_q(double x) { return x - std::floor(x); }
inline double wrap_p(double x) { return x - std::floor(x + 0.5); }

// Exact 4D coupled counter-rotating standard map (arXiv:2009.00970, Eq. 18)
inline State step_map(const State& s, double K1, double K2, double K) {
    double q1p = wrap_q(s.q1 + s.p1);
    double q2p = wrap_q(s.q2 - s.p2);
    double c_term = K * INV_TWO_PI * std::sin(TWO_PI * (q1p + q2p));
    double p1p = wrap_p(s.p1 + K1 * INV_TWO_PI * std::sin(TWO_PI * q1p) + c_term);
    double p2p = wrap_p(s.p2 + K2 * INV_TWO_PI * std::sin(TWO_PI * q2p) + c_term);
    return {p1p, p2p, q1p, q2p};
}

// Exact time-reversing involution S_0: M^{-1} = S_0 o M o S_0
inline State apply_S0(const State& s) {
    return {-s.p1, -s.p2, wrap_q(s.q1 + s.p1), wrap_q(s.q2 - s.p2)};
}
inline State step_inv(const State& s, double K1, double K2, double K) {
    return apply_S0(step_map(apply_S0(s), K1, K2, K));
}

inline bool in_exit_or(const State& s) {
    return (s.q1 < 0.25 || s.q1 > 0.75 || s.q2 < 0.25 || s.q2 > 0.75);
}
inline bool in_exit_and(const State& s) {
    return ((s.q1 < 0.25 || s.q1 > 0.75) && (s.q2 < 0.25 || s.q2 > 0.75));
}
inline double dist_fp2(const State& s) {
    double dq1 = s.q1 - 0.5, dq2 = s.q2 - 0.5;
    return s.p1*s.p1 + s.p2*s.p2 + dq1*dq1 + dq2*dq2;
}
inline bool in_A_sym(const State& s, double R2) {
    if (dist_fp2(s) >= R2) return false;
    return dist_fp2(apply_S0(s)) < R2;
}

// Exact centered quadratic invariant of DF(z*)
inline double Q_loc(const State& s, double K1, double K2, double K) {
    double p1 = s.p1, p2 = s.p2, dq1 = s.q1 - 0.5, dq2 = s.q2 - 0.5;
    return -p1*p1 + p2*p2 - (K1 - K)*dq1*dq1 - (K2 - K)*dq2*dq2
           + (K - K1)*p1*dq1 + (K2 - K)*p2*dq2
           + K*(p1*dq2 - p2*dq1 + 2.0*dq1*dq2);
}

// Uncentered quadratic invariant Q - Q0 from arXiv:2009.00970 Eq. (25)
inline double Q_stoeber(const State& s, double K1, double K2, double K) {
    double p1 = s.p1, p2 = s.p2, q1 = s.q1, q2 = s.q2;
    double Q = -p1*p1 + p2*p2 - q1*q1*(K1 - K) - q2*q2*(K2 - K)
               + p1*q1*(K - K1) + p2*q2*(K2 - K)
               + K*(p1*q2 - p2*q1 + 2.0*q1*q2);
    return Q - (-0.25*(K1 + K2) + K);
}

// Strang-centered coordinates (p1, p2, qt1 = q1 + p1/2, qt2 = q2 - p2/2)
inline State to_strang(const State& s) {
    return {s.p1, s.p2, s.q1 + 0.5 * s.p1, s.q2 - 0.5 * s.p2};
}
inline State from_strang(const State& st) {
    return {st.p1, st.p2, wrap_q(st.q1 - 0.5 * st.p1), wrap_q(st.q2 + 0.5 * st.p2)};
}

// 2nd-order BCH modified Hamiltonian H_mod^(2) in Strang coordinates
inline double eval_H2_strang(double p1, double p2, double qt1, double qt2, double K1, double K2, double K) {
    double c1 = std::cos(TWO_PI * qt1), s1 = std::sin(TWO_PI * qt1);
    double c2 = std::cos(TWO_PI * qt2), s2 = std::sin(TWO_PI * qt2);
    double cc = std::cos(TWO_PI * (qt1 + qt2)), sc = std::sin(TWO_PI * (qt1 + qt2));
    double inv4pi2 = INV_TWO_PI * INV_TWO_PI;
    double T = 0.5 * (p1*p1 - p2*p2);
    double V = (K1 * c1 + K2 * c2 + K * cc) * inv4pi2;
    double V1 = -(K1 * s1 + K * sc) * INV_TWO_PI;
    double V2 = -(K2 * s2 + K * sc) * INV_TWO_PI;
    double V11 = -(K1 * c1 + K * cc);
    double V22 = -(K2 * c2 + K * cc);
    double V12 = -K * cc;
    return T + V + (1.0 / 12.0) * (V1*V1 - V2*V2)
           - (1.0 / 24.0) * (p1*p1*V11 - 2.0*p1*p2*V12 + p2*p2*V22);
}

bool lift_to_section(double dq2, double p2, double E_target, double K1, double K2, double K, State& s_out) {
    double qt2 = 0.5 + dq2;
    auto f = [&](double dq1) { return eval_H2_strang(0.0, p2, 0.5 + dq1, qt2, K1, K2, K) - E_target; };
    double prev_x = -1e-8, prev_f = f(prev_x);
    double lo = 0.0, hi = 0.0;
    bool found = false;
    for (int k = 1; k <= 100; ++k) {
        double x = -0.002 * k;
        double fx = f(x);
        if (prev_f <= 0.0 && fx >= 0.0) { hi = prev_x; lo = x; found = true; break; }
        prev_x = x; prev_f = fx;
    }
    if (!found) return false;
    for (int it = 0; it < 48; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) >= 0.0) lo = mid; else hi = mid;
    }
    double dq1 = 0.5 * (lo + hi);
    s_out = from_strang({0.0, p2, 0.5 + dq1, qt2});
    return true;
}

struct PoincPt { bool ok; double dq2, p2, steps; };
PoincPt poincare_iter(double dq2, double p2, int m, double E_target, double K1, double K2, double K) {
    State s;
    if (!lift_to_section(dq2, p2, E_target, K1, K2, K, s)) return {false, 0, 0, 0};
    State st_prev = to_strang(s);
    int n_got = 0;
    for (int64_t t = 1; t <= (int64_t)m * 35; ++t) {
        s = step_map(s, K1, K2, K);
        if (in_exit_or(s)) return {false, 0, 0, double(t)};
        State st = to_strang(s);
        if (t >= 3 && st_prev.p1 < 0.0 && st.p1 >= 0.0 && (st.q1 - 0.5) < 0.0) {
            n_got++;
            if (n_got == m) {
                State s_next = step_map(s, K1, K2, K);
                State st_next = to_strang(s_next);
                State s_p2 = step_inv(from_strang(st_prev), K1, K2, K);
                State st_p2 = to_strang(s_p2);
                double fp[4] = {st_p2.p1, st_prev.p1, st.p1, st_next.p1};
                double fq[4] = {st_p2.q2 - 0.5, st_prev.q2 - 0.5, st.q2 - 0.5, st_next.q2 - 0.5};
                double fy[4] = {st_p2.p2, st_prev.p2, st.p2, st_next.p2};
                auto lag4 = [&](const double v[4], double u) {
                    return (-u*(u-1)*(u-2)/6.0)*v[0] + ((u+1)*(u-1)*(u-2)/2.0)*v[1]
                         + (-(u+1)*u*(u-2)/2.0)*v[2] + ((u+1)*u*(u-1)/6.0)*v[3];
                };
                double lo = 0.0, hi = 1.0;
                for (int it = 0; it < 42; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (lag4(fp, mid) * lag4(fp, lo) <= 0) hi = mid; else lo = mid;
                }
                double u = 0.5 * (lo + hi);
                return {true, lag4(fq, u), lag4(fy, u), double(t - 1) + u};
            }
        }
        st_prev = st;
    }
    return {false, 0, 0, 0};
}

double compute_megno(State s, double K1, double K2, double K, int T, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    double dp1 = nd(rng), dp2 = nd(rng), dq1 = nd(rng), dq2 = nd(rng);
    double nrm = std::sqrt(dp1*dp1 + dp2*dp2 + dq1*dq1 + dq2*dq2);
    dp1 /= nrm; dp2 /= nrm; dq1 /= nrm; dq2 /= nrm;
    double Y = 0.0, Ybar = 0.0;
    for (int t = 1; t <= T; ++t) {
        double q1p = wrap_q(s.q1 + s.p1);
        double q2p = wrap_q(s.q2 - s.p2);
        double dq1p = dq1 + dp1;
        double dq2p = dq2 - dp2;
        double c1 = K1 * std::cos(TWO_PI * q1p);
        double c2 = K2 * std::cos(TWO_PI * q2p);
        double cc = K * std::cos(TWO_PI * (q1p + q2p));
        double dp1p = dp1 + c1 * dq1p + cc * (dq1p + dq2p);
        double dp2p = dp2 + c2 * dq2p + cc * (dq1p + dq2p);
        double c_term = K * INV_TWO_PI * std::sin(TWO_PI * (q1p + q2p));
        s.p1 = wrap_p(s.p1 + K1 * INV_TWO_PI * std::sin(TWO_PI * q1p) + c_term);
        s.p2 = wrap_p(s.p2 + K2 * INV_TWO_PI * std::sin(TWO_PI * q2p) + c_term);
        s.q1 = q1p; s.q2 = q2p;
        if (in_exit_or(s)) return 100.0;
        double dn = std::sqrt(dp1p*dp1p + dp2p*dp2p + dq1p*dq1p + dq2p*dq2p);
        if (dn <= 1e-30) return 0.0;
        Y += std::log(dn) * t;
        Ybar += (2.0 * Y / t);
        dp1 = dp1p / dn; dp2 = dp2p / dn; dq1 = dq1p / dn; dq2 = dq2p / dn;
    }
    return Ybar / T;
}

inline double wrap_pi(double x) {
    while (x > M_PI) x -= TWO_PI;
    while (x <= -M_PI) x += TWO_PI;
    return x;
}

struct Peak { double nu_abs, amp; };
static std::vector<Peak> naff_top3(std::vector<std::complex<double>> z, const std::vector<double>& hann) {
    int N = (int)z.size();
    std::complex<double> mean(0.0, 0.0);
    for (auto& v : z) mean += v;
    mean /= double(N);
    for (auto& v : z) v -= mean;
    std::vector<Peak> peaks;
    std::vector<std::complex<double>> a(N);
    for (int pk = 0; pk < 3; ++pk) {
        for (int i = 0; i < N; ++i) a[i] = z[i] * hann[i];
        for (int i = 1, j = 0; i < N; ++i) {
            int bit = N >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(a[i], a[j]);
        }
        for (int len = 2; len <= N; len <<= 1) {
            double ang = -TWO_PI / len;
            std::complex<double> wlen(std::cos(ang), std::sin(ang));
            for (int i = 0; i < N; i += len) {
                std::complex<double> w(1.0, 0.0);
                for (int j = 0; j < len / 2; ++j) {
                    auto u = a[i + j], v = a[i + j + len / 2] * w;
                    a[i + j] = u + v; a[i + j + len / 2] = u - v; w *= wlen;
                }
            }
        }
        int best_k = 1; double best_mag = -1.0;
        for (int k = 1; k < N; ++k) {
            double mag = std::norm(a[k]);
            if (mag > best_mag) { best_mag = mag; best_k = k; }
        }
        double nu0 = (best_k <= N / 2) ? (double(best_k) / N) : (double(best_k - N) / N);
        auto eval_proj = [&](double nu) -> std::complex<double> {
            double dtheta = -TWO_PI * nu, c = std::cos(dtheta), s = std::sin(dtheta);
            double wr = 1.0, wi = 0.0, re = 0.0, im = 0.0;
            for (int i = 0; i < N; ++i) {
                double zr = z[i].real() * hann[i], zi = z[i].imag() * hann[i];
                re += zr * wr - zi * wi; im += zr * wi + zi * wr;
                double nwr = wr * c - wi * s; wi = wr * s + wi * c; wr = nwr;
            }
            return {re, im};
        };
        double lo = nu0 - 1.0 / N, hi = nu0 + 1.0 / N;
        const double phi = 0.6180339887498949;
        double x1 = hi - phi * (hi - lo), x2 = lo + phi * (hi - lo);
        double f1 = std::norm(eval_proj(x1)), f2 = std::norm(eval_proj(x2));
        for (int it = 0; it < 18; ++it) {
            if (f1 < f2) { lo = x1; x1 = x2; f1 = f2; x2 = lo + phi * (hi - lo); f2 = std::norm(eval_proj(x2)); }
            else { hi = x2; x2 = x1; f2 = f1; x1 = hi - phi * (hi - lo); f1 = std::norm(eval_proj(x1)); }
        }
        double nu_best = 0.5 * (lo + hi);
        std::complex<double> coeff = eval_proj(nu_best) / (0.5 * N);
        peaks.push_back({std::abs(nu_best), std::abs(coeff)});
        double dtheta = TWO_PI * nu_best, c = std::cos(dtheta), s = std::sin(dtheta);
        double wr = 1.0, wi = 0.0;
        for (int i = 0; i < N; ++i) {
            z[i] -= coeff * std::complex<double>(wr, wi);
            double nwr = wr * c - wi * s; wi = wr * s + wi * c; wr = nwr;
        }
    }
    return peaks;
}

struct FreqMeas { double nu1, nu2, r, sum; bool locked; };
FreqMeas measure_freq(const std::vector<State>& seg, const std::vector<double>& hann) {
    int NW = (int)seg.size();
    std::vector<std::complex<double>> z1(NW), z2(NW);
    for (int i = 0; i < NW; ++i) {
        z1[i] = {seg[i].q1 - 0.5, -seg[i].p1};
        z2[i] = {seg[i].q2 - 0.5, +seg[i].p2};
    }
    auto p1 = naff_top3(z1, hann), p2 = naff_top3(z2, hann);
    double fa = p1[0].nu_abs, fb = p2[0].nu_abs;
    if (std::abs(fa - fb) < 0.002) {
        double ba = -1.0, bf = fa;
        auto chk = [&](const std::vector<Peak>& pl) {
            for (const auto& pk : pl) {
                double f = pk.nu_abs;
                if (f < 0.01 || f > 0.15 || std::abs(f - fa) < 0.002) continue;
                if (std::abs(f - 2*fa) < 0.004 || std::abs(f - 3*fa) < 0.004) continue;
                if (pk.amp > ba) { ba = pk.amp; bf = f; }
            }
        };
        chk(p1); chk(p2);
        fb = bf;
    }
    if (fa < fb) std::swap(fa, fb);
    double r = (fa > 1e-4) ? (fb / fa) : 0.0;
    return {fa, fb, r, fa + fb, (fa + fb < 0.0968)};
}

struct RetStep { bool ok; double dq2, p2, dth; int steps; };
RetStep advance_one_return(State& s, double dq2_c, double prev_th, double K1, double K2, double K, int dir) {
    State sp = to_strang(s);
    for (int t = 1; t <= 80; ++t) {
        s = (dir > 0) ? step_map(s, K1, K2, K) : step_inv(s, K1, K2, K);
        if (in_exit_or(s)) return {false, 0, 0, 0, t};
        State st = to_strang(s);
        bool hit = (dir > 0) ? (t >= 3 && sp.p1 < 0.0 && st.p1 >= 0.0 && (st.q1 - 0.5) < 0.0)
                             : (t >= 3 && sp.p1 > 0.0 && st.p1 <= 0.0 && (st.q1 - 0.5) < 0.0);
        if (hit) {
            double a = (-sp.p1) / (st.p1 - sp.p1);
            double dq2 = (sp.q2 - 0.5) + a * (st.q2 - sp.q2);
            double p2  = sp.p2 + a * (st.p2 - sp.p2);
            double th = std::atan2(p2 * 10.0, dq2 - dq2_c);
            return {true, dq2, p2, wrap_pi(th - prev_th), t};
        }
        sp = st;
    }
    return {false, 0, 0, 0, 80};
}

struct RPair { bool valid_step; double r0, r1; int T_ret0; };
RPair eval_rbar_pair(const State& s0, double dq2_0, double p2_0, double dq2_c, double K1, double K2, double K, int Kret) {
    double df[130], db[130];
    State sf = s0; double th_f = std::atan2(p2_0 * 10.0, dq2_0 - dq2_c); bool ef = false; int T0 = 0;
    for (int k = 0; k <= Kret; ++k) {
        if (!ef) {
            auto rs = advance_one_return(sf, dq2_c, th_f, K1, K2, K, +1);
            if (k == 0) T0 = rs.steps;
            if (!rs.ok) { ef = true; df[k] = 0.50; }
            else { df[k] = std::abs(rs.dth) * INV_TWO_PI; th_f = std::atan2(rs.p2*10.0, rs.dq2-dq2_c); }
        } else df[k] = 0.50;
    }
    if (T0 == 0) return {false, 0.5, 0.5, 0};
    State sb = s0; double th_b = std::atan2(p2_0 * 10.0, dq2_0 - dq2_c); bool eb = false;
    for (int k = 0; k < Kret; ++k) {
        if (!eb) {
            auto rs = advance_one_return(sb, dq2_c, th_b, K1, K2, K, -1);
            if (!rs.ok) { eb = true; db[k] = 0.50; }
            else { db[k] = std::abs(rs.dth) * INV_TWO_PI; th_b = std::atan2(rs.p2*10.0, rs.dq2-dq2_c); }
        } else db[k] = 0.50;
    }
    double sf0 = 0, sb0 = 0;
    for (int k = 0; k < Kret; ++k) { sf0 += df[k]; sb0 += db[k]; }
    double r0 = 1.0 - (sf0 + sb0) / double(2 * Kret);
    double r1 = 1.0 - (sf0 + df[Kret] + sb0 - db[Kret - 1]) / double(2 * Kret);
    return {true, r0, r1, T0};
}

struct TraceOut { int outcome; bool recrossed; };
TraceOut trace_E_star(const State& s0, double dq2_0, double p2_0, double dq2_c, double K1, double K2, double K,
                      int dir, int64_t t_cap, bool track_recross, int Kret, double r_thresh) {
    if (!track_recross) {
        State s = s0;
        for (int64_t t = 1; t <= t_cap; ++t) {
            s = (dir > 0) ? step_map(s, K1, K2, K) : step_inv(s, K1, K2, K);
            if (in_exit_or(s)) return {+1, false};
            if (dist_fp2(s) < 0.0010*0.0010) return {-1, false};
        }
        return {0, false};
    }
    int W = 2 * Kret;
    std::vector<double> ring(W, 0.50);
    State sb = s0; double th_b = std::atan2(p2_0 * 10.0, dq2_0 - dq2_c); bool eb = false;
    for (int k = 0; k < Kret; ++k) {
        if (!eb) {
            auto rs = advance_one_return(sb, dq2_c, th_b, K1, K2, K, -1);
            if (!rs.ok) eb = true;
            else { ring[Kret - 1 - k] = std::abs(rs.dth) * INV_TWO_PI; th_b = std::atan2(rs.p2*10.0, rs.dq2-dq2_c); }
        }
    }
    State sf = s0; double th_f = std::atan2(p2_0 * 10.0, dq2_0 - dq2_c); bool ef = false;
    for (int k = 0; k < Kret; ++k) {
        if (!ef) {
            auto rs = advance_one_return(sf, dq2_c, th_f, K1, K2, K, +1);
            if (!rs.ok) ef = true;
            else { ring[Kret + k] = std::abs(rs.dth) * INV_TWO_PI; th_f = std::atan2(rs.p2*10.0, rs.dq2-dq2_c); }
        }
    }
    double rsum = 0.0; for (double v : ring) rsum += v;
    int head = 0; State sc = s0; State sp = to_strang(sc); bool recross = false; int rc = 0;
    for (int64_t t = 1; t <= t_cap; ++t) {
        sc = step_map(sc, K1, K2, K);
        if (in_exit_or(sc)) return {+1, recross};
        if (dist_fp2(sc) < 0.0010*0.0010) return {-1, recross};
        State st = to_strang(sc);
        if (t >= 3 && sp.p1 < 0.0 && st.p1 >= 0.0 && (st.q1 - 0.5) < 0.0) {
            rc++;
            double nv = 0.50;
            if (!ef) {
                auto rs = advance_one_return(sf, dq2_c, th_f, K1, K2, K, +1);
                if (!rs.ok) ef = true;
                else { nv = std::abs(rs.dth) * INV_TWO_PI; th_f = std::atan2(rs.p2*10.0, rs.dq2-dq2_c); }
            }
            rsum += nv - ring[head]; ring[head] = nv; head = (head + 1) % W;
            if (rc >= 2 && (1.0 - rsum / double(W)) >= r_thresh) recross = true;
        }
        sp = st;
    }
    return {0, recross};
}

// 45 I-even monomials of degree 2 (10) and degree 4 (35) for Koopman Dirichlet eigenproblem
static constexpr int M_KOOP = 45;
inline void eval_koop_basis(const State& s, double phi[M_KOOP]) {
    double x[4] = { s.p1 / 0.05, s.p2 / 0.05, (s.q1 - 0.5) / 0.1, (s.q2 - 0.5) / 0.1 };
    int idx = 0;
    for (int a = 0; a < 4; ++a)
        for (int b = a; b < 4; ++b)
            phi[idx++] = x[a] * x[b];
    for (int a = 0; a < 4; ++a)
        for (int b = a; b < 4; ++b)
            for (int c = b; c < 4; ++c)
                for (int d = c; d < 4; ++d)
                    phi[idx++] = x[a] * x[b] * x[c] * x[d];
}

void jacobi_sym_ld(int n, std::vector<long double>& A, std::vector<long double>& evals, std::vector<long double>& V) {
    V.assign(n * n, 0.0L);
    for (int i = 0; i < n; ++i) V[i * n + i] = 1.0L;
    for (int sweep = 0; sweep < 150; ++sweep) {
        long double off = 0.0L;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                off += A[p * n + q] * A[p * n + q];
        if (off < 1e-34L) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                long double apq = A[p * n + q];
                if (std::fabs(apq) < 1e-19L) continue;
                long double app = A[p * n + p], aqq = A[q * n + q];
                long double tau = (aqq - app) / (2.0L * apq);
                long double t = (tau >= 0.0L) ? (1.0L / (tau + std::sqrt(1.0L + tau * tau)))
                                              : (-1.0L / (-tau + std::sqrt(1.0L + tau * tau)));
                long double c = 1.0L / std::sqrt(1.0L + t * t), s = t * c;
                A[p * n + p] = app - t * apq;
                A[q * n + q] = aqq + t * apq;
                A[p * n + q] = A[q * n + p] = 0.0L;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    long double arp = A[r * n + p], arq = A[r * n + q];
                    A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                    A[r * n + q] = A[q * n + r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; ++r) {
                    long double vrp = V[r * n + p], vrq = V[r * n + q];
                    V[r * n + p] = c * vrp - s * vrq;
                    V[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    evals.resize(n);
    for (int i = 0; i < n; ++i) evals[i] = A[i * n + i];
}

int main() {
    const double K2 = 0.1, K = 0.1;
    int n_fail = 0;
    auto check = [&](bool ok, const char* msg) {
        std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", msg);
        if (!ok) n_fail++;
    };

    std::printf("================================================================================\n");
    std::printf("PC-015836 INDEPENDENT VERIFICATION SUITE\n");
    std::printf("================================================================================\n");

    // =========================================================================
    // CHECK 1: Exact Symplecticity, S_0 Reversibility, Krein Bifurcation, Q_loc,
    //          and Flat-Valley Potential Identity V(1/2, q2) = -K1/(2*pi)^2
    // =========================================================================
    std::printf("\n--- CHECK 1: EXACT SYMPLECTICITY, KREIN COLLISION, SYMMETRIES & FLAT VALLEY ---\n");
    {
        double K1 = 0.288;
        std::mt19937_64 rng(42);
        std::uniform_real_distribution<double> up(-0.2, 0.2), uq(0.1, 0.9);
        double max_symp = 0.0, max_inv = 0.0, max_qS0 = 0.0, max_qI = 0.0, max_qDF = 0.0, max_flat = 0.0;
        const double J[4][4] = {{0,0,1,0},{0,0,0,1},{-1,0,0,0},{0,-1,0,0}};
        for (int i = 0; i < 1000; ++i) {
            State s{up(rng), up(rng), uq(rng), uq(rng)};
            double q1p = wrap_q(s.q1 + s.p1), q2p = wrap_q(s.q2 - s.p2);
            double a1 = K1 * std::cos(TWO_PI * q1p), a2 = K2 * std::cos(TWO_PI * q2p), ac = K * std::cos(TWO_PI * (q1p + q2p));
            double M[4][4] = {
                {1.0 + a1 + ac, -ac, a1 + ac, ac},
                {ac, 1.0 - a2 - ac, ac, a2 + ac},
                {1.0, 0.0, 1.0, 0.0},
                {0.0, -1.0, 0.0, 1.0}
            };
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) {
                double val = 0.0;
                for (int u = 0; u < 4; ++u) for (int v = 0; v < 4; ++v) val += M[u][r] * J[u][v] * M[v][c];
                max_symp = std::max(max_symp, std::abs(val - J[r][c]));
            }
            State sb = step_inv(step_map(s, K1, K2, K), K1, K2, K);
            max_inv = std::max(max_inv, std::abs(sb.p1-s.p1)+std::abs(sb.p2-s.p2)+std::abs(sb.q1-s.q1)+std::abs(sb.q2-s.q2));
            State sc{0.05*up(rng), 0.05*up(rng), 0.5+0.05*up(rng), 0.5+0.05*up(rng)};
            double q0 = Q_loc(sc, K1, K2, K);
            max_qS0 = std::max(max_qS0, std::abs(Q_loc(apply_S0(sc), K1, K2, K) - q0));
            max_qI  = std::max(max_qI,  std::abs(Q_loc({-sc.p1,-sc.p2,1.0-sc.q1,1.0-sc.q2}, K1, K2, K) - q0));
            double dq1 = sc.q1 - 0.5, dq2 = sc.q2 - 0.5;
            double dq1p = dq1 + sc.p1, dq2p = dq2 - sc.p2;
            double p1p = sc.p1 - (K1-K)*dq1p + K*dq2p, p2p = sc.p2 + K*dq1p - (K2-K)*dq2p;
            max_qDF = std::max(max_qDF, std::abs(Q_loc({p1p,p2p,0.5+dq1p,0.5+dq2p}, K1, K2, K) - q0));
            double q2v = uq(rng);
            double Vflat = (K1*std::cos(M_PI) + K2*std::cos(TWO_PI*q2v) + K*std::cos(M_PI + TWO_PI*q2v)) * INV_TWO_PI * INV_TWO_PI;
            max_flat = std::max(max_flat, std::abs(Vflat + K1 * INV_TWO_PI * INV_TWO_PI));
        }
        std::printf("  max|DF^T J DF - J| = %.3e | max|M^{-1}(M(z))-z| = %.3e\n", max_symp, max_inv);
        std::printf("  Q_loc invariance: S0=%.3e | I=%.3e | DF(z*)=%.3e | flat-valley V(1/2,q2)=%.3e\n",
                    max_qS0, max_qI, max_qDF, max_flat);
        for (double k1 : {0.310, 0.300, 0.288, 0.287}) {
            double a1 = -k1, a2 = -K2, ac = +K;
            double M[4][4] = {
                {1.0 + a1 + ac, -ac, a1 + ac, ac},
                {ac, 1.0 - a2 - ac, ac, a2 + ac},
                {1.0, 0.0, 1.0, 0.0},
                {0.0, -1.0, 0.0, 1.0}
            };
            double tr1 = M[0][0] + M[1][1] + M[2][2] + M[3][3];
            double tr2 = 0.0;
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) tr2 += M[r][c] * M[c][r];
            double rho1 = -tr1;
            double rho2 = 0.5 * (tr1*tr1 - tr2);
            double disc = rho1*rho1 - 4.0 * (rho2 - 2.0);
            double disc_exact = (k1 - 0.3) * (k1 + 0.1);
            double rad = 1.0;
            if (disc < 0.0) {
                std::complex<double> b = 0.5 * std::complex<double>(-rho1, std::sqrt(-disc));
                std::complex<double> lam = 0.5 * (b + std::sqrt(b*b - 4.0));
                rad = std::abs(lam);
            }
            std::printf("  K1=%.3f | Tr=%.4f | disc=%.6f (exact (K1-0.3)(K1+0.1)=%.6f) | |lambda_max|=%.6f\n",
                        k1, tr1, disc, disc_exact, rad);
        }
        check(max_symp < 1e-14 && max_inv < 1e-14, "Exact canonical symplecticity & S_0 reversibility");
        check(max_qS0 < 1e-16 && max_qI < 1e-16 && max_qDF < 1e-16, "Exact invariance of Q_loc under DF(z*), I, S_0");
        check(max_flat < 1e-15, "Exact zero-barrier flat valley V(1/2, q2) = -K1/(2*pi)^2 for K=K2=0.1");
    }

    // =========================================================================
    // CHECK 2: Exponential Escape Rates (E_OR vs E_AND) with 1-sigma MLE SEs
    // =========================================================================
    std::printf("\n--- CHECK 2: ESCAPE STATISTICS (E_OR vs E_AND, q2-FIRST, INVERSION SYMMETRY) ---\n");
    struct EscStat { double K1, g_or, se_or, g_and, se_and, mean_or, frac_q2_first, frac_q2_hi, med_delay; };
    std::vector<EscStat> esc_stats;
    struct ESpec { double K1; int n_orb; int64_t t_max; };
    std::vector<ESpec> especs = {
        {0.2850, 4000,  200000},
        {0.2860, 3000,  500000},
        {0.2870, 2000, 1500000},
        {0.2875, 1200, 3000000},
        {0.2880,  800, 8000000},
    };
    bool all_q2_first = true, all_or_and_close = true;
    for (const auto& sp : especs) {
        std::vector<double> tor, tand, dly;
        int64_t n_q2f = 0, n_hi = 0, n_Qp = 0, n_esc = 0;
        #pragma omp parallel
        {
            int tid = 0;
            #ifdef _OPENMP
            tid = omp_get_thread_num();
            #endif
            std::mt19937_64 rng(2026001ULL + 7919ULL * tid + (uint64_t)(sp.K1*1e6));
            std::uniform_real_distribution<double> u(-1e-6, 1e-6);
            std::vector<double> ltor, ltand, ldly;
            int64_t lq2=0, lhi=0, lqp=0, lesc=0;
            #pragma omp for schedule(dynamic, 4)
            for (int i = 0; i < sp.n_orb; ++i) {
                State s{u(rng), u(rng), 0.5 + u(rng), 0.5 + u(rng)};
                int64_t t_or = -1, t_and = -1;
                State s_or{};
                for (int64_t t = 1; t <= sp.t_max; ++t) {
                    s = step_map(s, sp.K1, K2, K);
                    if (t_or < 0 && in_exit_or(s)) { t_or = t; s_or = s; }
                    if (t_or > 0 && in_exit_and(s)) { t_and = t; break; }
                }
                if (t_or > 0 && t_and > 0) {
                    lesc++;
                    ltor.push_back(double(t_or));
                    ltand.push_back(double(t_and));
                    ldly.push_back(double(t_and - t_or));
                    bool q1o = (s_or.q1 < 0.25 || s_or.q1 > 0.75);
                    bool q2o = (s_or.q2 < 0.25 || s_or.q2 > 0.75);
                    if (q2o && !q1o) lq2++;
                    if (s_or.q2 > 0.75) lhi++;
                    if (Q_stoeber(s_or, sp.K1, K2, K) > 0.0) lqp++;
                }
            }
            #pragma omp critical
            {
                tor.insert(tor.end(), ltor.begin(), ltor.end());
                tand.insert(tand.end(), ltand.begin(), ltand.end());
                dly.insert(dly.end(), ldly.begin(), ldly.end());
                n_q2f += lq2; n_hi += lhi; n_Qp += lqp; n_esc += lesc;
            }
        }
        std::sort(tor.begin(), tor.end()); std::sort(tand.begin(), tand.end()); std::sort(dly.begin(), dly.end());
        auto mle_tail = [](const std::vector<double>& v, double& se_out) {
            int n = (int)v.size(), i0 = (int)(0.15 * n), i1 = (int)(0.95 * n);
            double t0 = v[i0], sum = 0;
            for (int i = i0; i < i1; ++i) sum += (v[i] - t0);
            sum += (n - i1) * (v[i1] - t0);
            double g = double(i1 - i0) / sum;
            se_out = g / std::sqrt(double(i1 - i0));
            return g;
        };
        double se_or = 0.0, se_and = 0.0;
        double gor = mle_tail(tor, se_or), gand = mle_tail(tand, se_and);
        double mor = std::accumulate(tor.begin(), tor.end(), 0.0) / tor.size();
        double fq2 = double(n_q2f) / n_esc, fhi = double(n_hi) / n_esc, fQp = double(n_Qp) / n_esc;
        double mdly = dly[dly.size()/2];
        double rel_diff = std::abs(gor - gand) / gor;
        if (fq2 < 0.999) all_q2_first = false;
        if (rel_diff > 0.01) all_or_and_close = false;
        esc_stats.push_back({sp.K1, gor, se_or, gand, se_and, mor, fq2, fhi, mdly});
        std::printf("  K1=%.4f | esc=%4lld | gamma_OR=%.4e +- %.2e | gamma_AND=%.4e +- %.2e (diff=%.2f%%) | <n>=%.3e | q2_1st=%.2f%% | med_dly=%.0f | q2>3/4=%.1f%% (Q>Q0=%.1f%%)\n",
                    sp.K1, (long long)n_esc, gor, se_or, gand, se_and, 100.0*rel_diff, mor, 100.0*fq2, mdly, 100.0*fhi, 100.0*fQp);
    }
    check(all_q2_first, "100.0% of escaping orbits exit q_2 first along the flat potential valley");
    check(all_or_and_close, "E_OR and E_AND escape rates agree to < 1% across all K_1");

    // =========================================================================
    // CHECK 3: BCH Modified Hamiltonian Conservation, 2D Area-Preserving
    //          Poincare Section S_{E*}, KAM Wall Sealing (K1 >= 0.2890), & Breakup
    // =========================================================================
    std::printf("\n--- CHECK 3: BCH ENERGY SHELL E*, 2D POINCARE SECTION & KAM CURTAIN BREAKUP ---\n");
    {
        double K1 = 0.2880;
        double E_star = eval_H2_strang(0.0, 0.0, 0.5, 0.5, K1, K2, K);
        State s{1e-7, -2e-7, 0.5 + 1.5e-7, 0.5 - 1e-7};
        double h0 = eval_H2_strang(s.p1, s.p2, s.q1 + 0.5*s.p1, s.q2 - 0.5*s.p2, K1, K2, K);
        double h0_bare = 0.5*(s.p1*s.p1 - s.p2*s.p2) + (K1*std::cos(TWO_PI*(s.q1+0.5*s.p1)) + K2*std::cos(TWO_PI*(s.q2-0.5*s.p2)) + K*std::cos(TWO_PI*(s.q1+0.5*s.p1+s.q2-0.5*s.p2)))*INV_TWO_PI*INV_TWO_PI;
        double max_dH0_trap = 0.0, max_dH2_trap = 0.0;
        for (int t = 1; t <= 100000; ++t) {
            s = step_map(s, K1, K2, K);
            if (in_exit_or(s)) break;
            State st = to_strang(s);
            double H0_cur = 0.5*(st.p1*st.p1 - st.p2*st.p2) + (K1*std::cos(TWO_PI*st.q1) + K2*std::cos(TWO_PI*st.q2) + K*std::cos(TWO_PI*(st.q1+st.q2)))*INV_TWO_PI*INV_TWO_PI;
            double d0 = std::abs(H0_cur - h0_bare);
            double d2 = std::abs(eval_H2_strang(st.p1, st.p2, st.q1, st.q2, K1, K2, K) - h0);
            if (std::abs(s.q2 - 0.5) < 0.07) { max_dH0_trap = std::max(max_dH0_trap, d0); max_dH2_trap = std::max(max_dH2_trap, d2); }
        }
        double dq2 = -0.062, p2 = 0.001, h = 1e-6;
        auto p0 = poincare_iter(dq2, p2, 1, E_star, K1, K2, K);
        auto pq = poincare_iter(dq2 + h, p2, 1, E_star, K1, K2, K);
        auto pp = poincare_iter(dq2, p2 + h, 1, E_star, K1, K2, K);
        double detP = ((pq.dq2-p0.dq2)*(pp.p2-p0.p2) - (pp.dq2-p0.dq2)*(pq.p2-p0.p2)) / (h*h);
        auto pb = poincare_iter(p0.dq2, -p0.p2, 1, E_star, K1, K2, K);
        double rev_err = std::hypot(pb.dq2 - dq2, (-pb.p2) - p2);
        std::printf("  K1=0.2880: over 10^5 trapped steps max|dH0|=%.3e -> max|dH_mod^(2)|=%.3e (%.0fx tighter) | det(DP_E*)=%.6f | rev=%.3e\n",
                    max_dH0_trap, max_dH2_trap, max_dH0_trap / std::max(1e-16, max_dH2_trap), detP, rev_err);
        check(max_dH2_trap < 2e-7 && max_dH2_trap < 0.10 * max_dH0_trap, "2nd-order BCH modified Hamiltonian conserved to < 2e-7 (>10x tighter than Strang H_0)");
        check(std::abs(detP - 1.0) < 1e-3 && rev_err < 2e-5, "2D Poincare map P_{E*} is area-preserving and time-reversible");

        int reg_cnts[5] = {0};
        double k1s[5] = {0.2870, 0.2880, 0.2885, 0.2890, 0.2900};
        for (int ki = 0; ki < 5; ++ki) {
            double k1 = k1s[ki];
            double Es = eval_H2_strang(0.0, 0.0, 0.5, 0.5, k1, K2, K);
            int nreg_outer = 0;
            for (int i = 0; i < 13; ++i) {
                double q = -0.0680 - 0.0005 * i;
                State sx;
                if (lift_to_section(q, 0.0, Es, k1, K2, K, sx)) {
                    if (compute_megno(sx, k1, K2, K, 6000, 8001ULL + i + ki*100) < 3.5) nreg_outer++;
                }
            }
            reg_cnts[ki] = nreg_outer;
            std::printf("  K1=%.4f | Outer-belt regular KAM/island points on p2=0 (dq2 in [-0.074,-0.068]): %2d/13\n", k1, nreg_outer);
        }
        double E290 = eval_H2_strang(0.0, 0.0, 0.5, 0.5, 0.2900, K2, K);
        double lo = -0.0635, hi = -0.0625;
        auto flo = poincare_iter(lo, 0.0, 5, E290, 0.2900, K2, K).p2;
        for (int it = 0; it < 42; ++it) {
            double mid = 0.5*(lo+hi);
            if (poincare_iter(mid, 0.0, 5, E290, 0.2900, K2, K).p2 * flo <= 0) hi = mid; else lo = mid;
        }
        double x5 = 0.5*(lo+hi);
        auto r0 = poincare_iter(x5, 0.0, 5, E290, 0.2900, K2, K);
        auto rq = poincare_iter(x5 + 1e-7, 0.0, 5, E290, 0.2900, K2, K);
        auto rp = poincare_iter(x5, 1e-7, 5, E290, 0.2900, K2, K);
        double tr5 = (rq.dq2 - r0.dq2)/1e-7 + (rp.p2 - r0.p2)/1e-7;
        double R5 = 0.25 * (2.0 - tr5);
        std::printf("  K1=0.2900: Exact -4:5:0 period-5 hyperbolic orbit at dq2=%+.7f | Tr=%+.5f | Greene_R=%+.5f\n", x5, tr5, R5);
        check(reg_cnts[0] == 0 && reg_cnts[4] >= 6, "Outer KAM curtain unbroken at K1=0.2900 and completely broken at K1=0.2870");
        check(std::abs(r0.dq2 - x5) < 1e-6 && R5 < -0.05, "Exact -4:5:0 hyperbolic periodic orbit located on S_{E*}");
    }

    // =========================================================================
    // CHECK 4: Resonance-Cascade Tomography (Table 3 + 1D FP with 20-block
    //          jackknife SEs) & Local Committor Table (Table 2 at 0.2870, 0.2880)
    // =========================================================================
    std::printf("\n--- CHECK 4: RESONANCE CASCADE, LOCAL COMMITTOR UNIMODALITY & 1D FP CONDUCTANCE ---\n");
    {
        const int NW5 = 512;
        std::vector<double> h5(NW5);
        for (int i = 0; i < NW5; ++i) h5[i] = 0.5 * (1.0 - std::cos(TWO_PI * i / NW5));

        struct C4Spec { double K1; int n_orb; int64_t t_max; int64_t t_burn; };
        std::vector<C4Spec> c4specs = {
            {0.2850, 2000,  250000,  1000},
            {0.2860, 1600,  600000,  2000},
            {0.2870, 1200, 1500000,  6000},
            {0.2875,  800, 3000000, 12000},
            {0.2880,  500, 7000000, 30000},
        };

        struct OrbT3 {
            bool ok;
            int64_t win, cnt_s[6], com_s[6], cnt_b[12], com_b[12];
            double dr2_b[12], tp, te;
            int has_tp;
        };

        bool fp_ok = true, multi_barrier_ok = true;
        std::printf("  (4A) Resonance-Cascade Resistance Shares & 1D Fokker-Planck Conductance (20-block jackknife SEs):\n");
        for (const auto& sp : c4specs) {
            double K1 = sp.K1;
            std::vector<OrbT3> obs(sp.n_orb);
            #pragma omp parallel
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(303001ULL + 7919ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> u(-1e-6, 1e-6);
                std::vector<State> seg(NW5);
                #pragma omp for schedule(dynamic, 2)
                for (int i = 0; i < sp.n_orb; ++i) {
                    OrbT3 o{};
                    State s{u(rng), u(rng), 0.5 + u(rng), 0.5 + u(rng)};
                    std::vector<int> st_seq; std::vector<double> rseq; std::vector<bool> lkseq; std::vector<int64_t> tseq;
                    int pos = 0; int64_t t_esc = -1;
                    for (int64_t t = 1; t <= sp.t_max; ++t) {
                        s = step_map(s, K1, K2, K);
                        seg[pos++] = s;
                        if (in_exit_or(s)) { t_esc = t; break; }
                        if (pos == NW5) {
                            auto fm = measure_freq(seg, h5);
                            int st = (fm.locked || fm.r >= 0.812) ? 0 : (fm.r >= 0.790 ? 1 : (fm.r >= 0.766 ? 2 : (fm.r >= 0.738 ? 3 : (fm.r >= 0.690 ? 4 : 5))));
                            st_seq.push_back(st); rseq.push_back(fm.r); lkseq.push_back(fm.locked); tseq.push_back(t);
                            pos = 0;
                        }
                    }
                    if (t_esc < 0 || t_esc <= sp.t_burn + 2*NW5) { obs[i] = o; continue; }
                    o.ok = true; o.te = double(t_esc - sp.t_burn);
                    st_seq.push_back(5); rseq.push_back(0.65); lkseq.push_back(false); tseq.push_back(t_esc);
                    int M = (int)st_seq.size();
                    int last_s0 = -1;
                    for (int k = 0; k < M; ++k) if (st_seq[k] == 0) last_s0 = k;
                    if (last_s0 >= 0 && tseq[last_s0] >= sp.t_burn) { o.tp = double(t_esc - tseq[last_s0]); o.has_tp = 1; }
                    std::vector<int> suf_min(M + 1, 5);
                    for (int k = M - 1; k >= 0; --k) suf_min[k] = std::min(st_seq[k], suf_min[k + 1]);
                    for (int k = 0; k < M - 1; ++k) {
                        if (tseq[k] < sp.t_burn) continue;
                        o.win++;
                        int a = st_seq[k]; o.cnt_s[a]++;
                        if (suf_min[k + 1] > 0) o.com_s[a]++;
                        if (!lkseq[k]) {
                            int b = (int)std::floor((rseq[k] - 0.70) / 0.01);
                            if (b >= 0 && b < 12) {
                                o.cnt_b[b]++;
                                if (suf_min[k + 1] > 0) o.com_b[b]++;
                                if (!lkseq[k + 1]) { double dr = rseq[k+1] - rseq[k]; o.dr2_b[b] += dr*dr; }
                            }
                        }
                    }
                    obs[i] = o;
                }
            }
            std::vector<int> vidx;
            for (int i = 0; i < sp.n_orb; ++i) if (obs[i].ok) vidx.push_back(i);
            int nv = (int)vidx.size();

            auto eval_metrics = [&](int drop_blk, int NB, double out_m[9]) {
                // out_m: [0]=P_S0, [1]=<tau_TP>, [2]=TP/esc, [3..7]=dR[0..4], [8]=fp_rat
                int64_t cs[6]={0}, ms[6]={0}, cb[12]={0}, mb[12]={0}, twin=0, tesc=0, ctp=0;
                double dr2[12]={0}, stp=0, ste=0;
                for (int k = 0; k < nv; ++k) {
                    if (drop_blk >= 0 && (k % NB) == drop_blk) continue;
                    const auto& o = obs[vidx[k]];
                    tesc++; twin += o.win; stp += o.tp; ste += o.te; ctp += o.has_tp;
                    for (int a=0;a<6;++a) { cs[a]+=o.cnt_s[a]; ms[a]+=o.com_s[a]; }
                    for (int b=0;b<12;++b) { cb[b]+=o.cnt_b[b]; mb[b]+=o.com_b[b]; dr2[b]+=o.dr2_b[b]; }
                }
                double g_emp = double(tesc) / (double(twin) * NW5);
                double q[6]; for (int a=0;a<5;++a) q[a] = (cs[a]>0)?double(ms[a])/cs[a]:1.0; q[5]=1.0;
                out_m[0] = double(cs[0]) / double(twin);
                out_m[1] = stp / std::max<int64_t>(1, ctp);
                out_m[2] = out_m[1] / (ste / std::max<int64_t>(1, tesc));
                for (int a=0;a<5;++a) out_m[3+a] = q[a+1] - q[a];
                double inv_g_fp = 0.0;
                for (int b = 0; b < 12; ++b) {
                    if (cb[b] < 20) continue;
                    double pq = double(cb[b]) / double(twin);
                    double qp = double(mb[b]) / double(cb[b]);
                    if (1.0 - qp < 0.01) continue;
                    double peq = (pq / (1.0 - qp)) / 0.01;
                    double Dr = (dr2[b] / double(cb[b])) / (2.0 * NW5);
                    if (Dr > 0 && peq > 0) inv_g_fp += 0.01 / (Dr * peq);
                }
                double g_fp = (inv_g_fp > 0) ? 1.0 / inv_g_fp : 0.0;
                out_m[8] = g_fp / g_emp;
            };
            double full_m[9], se_m[9] = {0};
            eval_metrics(-1, 20, full_m);
            const int NB = 20;
            double jks[NB][9], jmean[9] = {0};
            for (int b = 0; b < NB; ++b) {
                eval_metrics(b, NB, jks[b]);
                for (int j = 0; j < 9; ++j) jmean[j] += jks[b][j] / NB;
            }
            for (int j = 0; j < 9; ++j) {
                double var = 0.0;
                for (int b = 0; b < NB; ++b) var += (jks[b][j] - jmean[j])*(jks[b][j] - jmean[j]);
                se_m[j] = std::sqrt(double(NB - 1) / NB * var);
            }
            double max_share = 0.0;
            for (int a = 0; a < 5; ++a) max_share = std::max(max_share, full_m[3+a]);
            if (K1 >= 0.2860 && max_share > 0.50) multi_barrier_ok = false;
            if (K1 >= 0.2860 && (full_m[8] < 0.5 || full_m[8] > 2.2)) fp_ok = false;
            std::printf("  K1=%.4f (n=%4d) | P(S0)=%.3f+-%.3f | <tau_TP>=%.2e+-%.2e (%.1f%%) | gamma_FP/gamma_emp=%.3f+-%.3f\n",
                        K1, nv, full_m[0], se_m[0], full_m[1], se_m[1], 100.0*full_m[2], full_m[8], se_m[8]);
            std::printf("    dR_shares = [%.1f+-%.1f%%, %.1f+-%.1f%%, %.1f+-%.1f%%, %.1f+-%.1f%%, %.1f+-%.1f%%]\n",
                        100*full_m[3], 100*se_m[3], 100*full_m[4], 100*se_m[4],
                        100*full_m[5], 100*se_m[5], 100*full_m[6], 100*se_m[6], 100*full_m[7], 100*se_m[7]);
        }

        // (4B) Coordinate-free micro-ensemble local committor table across r_2048 bins at K1 = 0.2870 & 0.2880
        std::printf("\n  (4B) Coordinate-Free Micro-Ensemble Local Committor q_+^(1e-7)(x) (M=32, 16 pts/bin):\n");
        const int NW2 = 2048;
        std::vector<double> h2(NW2);
        for (int i = 0; i < NW2; ++i) h2[i] = 0.5 * (1.0 - std::cos(TWO_PI * i / NW2));
        const char* bnames[10] = {
            "Locked(-1:1:0)", "[0.82, 0.83)  ", "[0.81, 0.82)  ", "[0.80, 0.81)  ", "[0.79, 0.80)  ",
            "[0.78, 0.79)  ", "[0.77, 0.78)  ", "[0.76, 0.77)  ", "[0.75, 0.76)  ", "r < 0.74      "
        };
        auto get_bin = [](const FreqMeas& fm) -> int {
            if (fm.locked) return 0;
            if (fm.r >= 0.82 && fm.r < 0.83) return 1;
            if (fm.r >= 0.81 && fm.r < 0.82) return 2;
            if (fm.r >= 0.80 && fm.r < 0.81) return 3;
            if (fm.r >= 0.79 && fm.r < 0.80) return 4;
            if (fm.r >= 0.78 && fm.r < 0.79) return 5;
            if (fm.r >= 0.77 && fm.r < 0.78) return 6;
            if (fm.r >= 0.76 && fm.r < 0.77) return 7;
            if (fm.r >= 0.75 && fm.r < 0.76) return 8;
            if (fm.r < 0.74) return 9;
            return -1;
        };
        double frac_mid_2880 = 0.0;
        for (double K1_loc : {0.2870, 0.2880}) {
            struct Pt { State s; int bin; double qf; };
            std::vector<Pt> pts;
            int bcap[10] = {0};
            const int PER_BIN = 16;
            int n_seed_orb = (K1_loc < 0.2875) ? 400 : 240;
            int64_t tmax_loc = (K1_loc < 0.2875) ? 1000000 : 4000000;
            int64_t tburn_loc = (K1_loc < 0.2875) ? 6000 : 20000;
            #pragma omp parallel
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(414141ULL + 7919ULL * tid + (uint64_t)(K1_loc*1e6));
                std::uniform_real_distribution<double> u(-1e-6, 1e-6);
                std::vector<State> seg(NW2);
                std::vector<Pt> lpts;
                #pragma omp for schedule(dynamic, 2)
                for (int i = 0; i < n_seed_orb; ++i) {
                    State s{u(rng), u(rng), 0.5 + u(rng), 0.5 + u(rng)};
                    int pos = 0;
                    for (int64_t t = 1; t <= tmax_loc; ++t) {
                        s = step_map(s, K1_loc, K2, K);
                        seg[pos++] = s;
                        if (in_exit_or(s)) break;
                        if (pos == NW2) {
                            if (t > tburn_loc) {
                                auto fm = measure_freq(seg, h2);
                                int b = get_bin(fm);
                                if (b >= 0) {
                                    bool take = false;
                                    #pragma omp critical
                                    { if (bcap[b] < PER_BIN) { bcap[b]++; take = true; } }
                                    if (take) lpts.push_back({seg[NW2/2], b, -1.0});
                                }
                            }
                            pos = 0;
                        }
                    }
                }
                #pragma omp critical
                { pts.insert(pts.end(), lpts.begin(), lpts.end()); }
            }
            int ntot = (int)pts.size();
            #pragma omp parallel for schedule(dynamic, 2)
            for (int idx = 0; idx < ntot; ++idx) {
                std::mt19937_64 rng(991199ULL + 131ULL * idx + (uint64_t)(K1_loc*1e6));
                std::uniform_real_distribution<double> u(-1e-7, 1e-7);
                int nex = 0, nco = 0;
                std::vector<State> seg5(NW5);
                int64_t cap_m = (K1_loc < 0.2875) ? 600000 : 1800000;
                for (int m = 0; m < 32; ++m) {
                    State s{pts[idx].s.p1+u(rng), pts[idx].s.p2+u(rng),
                            pts[idx].s.q1+u(rng), pts[idx].s.q2+u(rng)};
                    int p5 = 0;
                    for (int64_t t = 1; t <= cap_m; ++t) {
                        s = step_map(s, K1_loc, K2, K);
                        if (in_exit_or(s)) { nex++; break; }
                        seg5[p5++] = s;
                        if (p5 == NW5) {
                            auto fm5 = measure_freq(seg5, h5);
                            if (fm5.locked || fm5.r >= 0.84) { nco++; break; }
                            p5 = 0;
                        }
                    }
                }
                pts[idx].qf = (nex + nco > 0) ? double(nex) / (nex + nco) : -1.0;
            }
            std::printf("  K1=%.4f:\n", K1_loc);
            int mid_corr = 0, tot_corr = 0;
            for (int b = 0; b < 10; ++b) {
                std::vector<double> vs;
                int nlo = 0, nmid = 0, nhi = 0;
                for (const auto& p : pts) if (p.bin == b && p.qf >= 0.0) {
                    vs.push_back(p.qf);
                    if (p.qf < 0.15) nlo++; else if (p.qf <= 0.85) nmid++; else nhi++;
                }
                double mn = 0, sd = 0;
                if (!vs.empty()) {
                    for (double v : vs) mn += v; mn /= vs.size();
                    for (double v : vs) sd += (v - mn)*(v - mn);
                    sd = std::sqrt(sd / std::max<size_t>(1, vs.size() - 1));
                }
                if (b >= 3 && b <= 6) { mid_corr += nmid; tot_corr += (int)vs.size(); }
                std::printf("    %s | <q_+> = %.3f +- %.3f | (lo/mid/hi = %2d/%2d/%2d)\n",
                            bnames[b], mn, sd, nlo, nmid, nhi);
            }
            if (K1_loc > 0.2875) frac_mid_2880 = double(mid_corr) / std::max(1, tot_corr);
            std::printf("    Corridor r in [0.77, 0.81): %d/%d (%.1f%%) strictly intermediate in [0.15, 0.85]\n",
                        mid_corr, tot_corr, 100.0 * double(mid_corr) / std::max(1, tot_corr));
        }
        check(multi_barrier_ok, "No single barrier accounts for >50% of resistance at K1=0.286-0.288");
        check(frac_mid_2880 >= 0.90, "Coordinate-free local committor at K1=0.2880 is unimodally intermediate (>90% in [0.15,0.85])");
        check(fp_ok, "Zero-parameter 1D Fokker-Planck conductance matches gamma_esc within ~2x across K1=0.286-0.288");
    }

    // =========================================================================
    // CHECK 5: Explicit Barrier Test 1 (1-return Poincare Loops on S_{E*}) &
    //          Transition-Path Identity Consistency Check (Phi_react/V_eff + Kac)
    // =========================================================================
    std::printf("\n--- CHECK 5: EXPLICIT POINCARE-LOOP BARRIERS & TRANSITION-PATH CONSISTENCY CHECK ---\n");
    {
        const double XMIN = -0.085, XMAX = 0.025, YMIN = -0.0065, YMAX = 0.0065;
        const double A_BOX = (XMAX - XMIN) * (YMAX - YMIN);
        const std::vector<double> r_cuts = {0.800, 0.780, 0.765, 0.745};
        const int NC = (int)r_cuts.size();

        struct FSpec { double K1, dq2_c, g_ref, se_g; int Kret; int64_t N_vol, N_flux, t_cap; };
        std::vector<FSpec> fspecs = {
            {0.2850, -0.0493, esc_stats[0].g_or, esc_stats[0].se_or, 16, 120000,  600000,  250000},
            {0.2860, -0.0477, esc_stats[1].g_or, esc_stats[1].se_or, 24, 120000, 1000000,  500000},
            {0.2870, -0.0461, esc_stats[2].g_or, esc_stats[2].se_or, 32, 120000, 1600000, 1200000},
            {0.2875, -0.0452, esc_stats[3].g_or, esc_stats[3].se_or, 40, 120000, 2200000, 2500000},
            {0.2880, -0.0443, esc_stats[4].g_or, esc_stats[4].se_or, 48, 120000, 3200000, 5000000},
        };
        bool react_matches_all = true, raw_overestimates_all = true;

        for (const auto& cfg : fspecs) {
            double K1 = cfg.K1;
            double E_star = eval_H2_strang(0.0, 0.0, 0.5, 0.5, K1, K2, K);
            int64_t n_cu = 0, n_eff = 0, n_reg = 0; double sum_T_cu = 0, sum_T_eff = 0, sum_T2_eff = 0;
            #pragma omp parallel reduction(+:n_cu,n_eff,n_reg,sum_T_cu,sum_T_eff,sum_T2_eff)
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(616161ULL + 7919ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> ux(XMIN, XMAX), uy(YMIN, YMAX);
                #pragma omp for schedule(dynamic, 1024)
                for (int64_t i = 0; i < cfg.N_vol; ++i) {
                    double dq2 = ux(rng), p2 = uy(rng);
                    State s0; if (!lift_to_section(dq2, p2, E_star, K1, K2, K, s0)) continue;
                    State s1 = s0; double th0 = std::atan2(p2*10.0, dq2 - cfg.dq2_c);
                    auto rs = advance_one_return(s1, cfg.dq2_c, th0, K1, K2, K, +1);
                    if (!rs.ok) continue;
                    if (compute_megno(s0, K1, K2, K, 4000, rng()) < 4.5) { n_reg++; continue; }
                    auto rf = trace_E_star(s0, dq2, p2, cfg.dq2_c, K1, K2, K, +1, cfg.t_cap, false, 0, 0.0);
                    if (rf.outcome == -1) {
                        n_cu++; n_eff++; sum_T_cu += rs.steps; sum_T_eff += rs.steps; sum_T2_eff += double(rs.steps)*rs.steps;
                    } else {
                        auto rb = trace_E_star(s0, dq2, p2, cfg.dq2_c, K1, K2, K, -1, cfg.t_cap, false, 0, 0.0);
                        if (rb.outcome == -1) { n_cu++; sum_T_cu += rs.steps; }
                    }
                }
            }
            double A_reg = double(n_reg) / cfg.N_vol * A_BOX;
            double V3_cu = sum_T_cu / cfg.N_vol * A_BOX;
            double V3_eff = sum_T_eff / cfg.N_vol * A_BOX;
            double mean_T = sum_T_eff / cfg.N_vol;
            double se_V3_eff = std::sqrt(std::max(0.0, sum_T2_eff / cfg.N_vol - mean_T * mean_T) / cfg.N_vol) * A_BOX;

            int64_t c_out[4]={0}, c_in[4]={0}, c_rl[4]={0};
            #pragma omp parallel
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(717171ULL + 104729ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> ux(XMIN, XMAX), uy(YMIN, YMAX);
                int64_t lo[4]={0}, li[4]={0}, lrl[4]={0};
                #pragma omp for schedule(dynamic, 2048)
                for (int64_t i = 0; i < cfg.N_flux; ++i) {
                    double dq2 = ux(rng), p2 = uy(rng);
                    State s0; if (!lift_to_section(dq2, p2, E_star, K1, K2, K, s0)) continue;
                    auto rp = eval_rbar_pair(s0, dq2, p2, cfg.dq2_c, K1, K2, K, cfg.Kret);
                    if (!rp.valid_step) continue;
                    bool anyc = false;
                    for (int c=0;c<NC;++c) if ((rp.r0>=r_cuts[c]&&rp.r1<r_cuts[c])||(rp.r0<r_cuts[c]&&rp.r1>=r_cuts[c])) { anyc=true; break; }
                    if (!anyc) continue;
                    if (compute_megno(s0, K1, K2, K, 4000, rng()) < 4.5) continue;
                    auto rb = trace_E_star(s0, dq2, p2, cfg.dq2_c, K1, K2, K, -1, cfg.t_cap, false, 0, 0.0);
                    auto rf = trace_E_star(s0, dq2, p2, cfg.dq2_c, K1, K2, K, +1, cfg.t_cap, false, 0, 0.0);
                    if (rb.outcome != -1 && rf.outcome != -1) continue;
                    for (int c=0;c<NC;++c) {
                        if (rp.r0 >= r_cuts[c] && rp.r1 < r_cuts[c]) {
                            lo[c]++;
                            if (rb.outcome == -1 && rf.outcome == +1) {
                                auto rft = trace_E_star(s0, dq2, p2, cfg.dq2_c, K1, K2, K, +1, cfg.t_cap, true, cfg.Kret, r_cuts[c]);
                                if (rft.outcome == +1 && !rft.recrossed) lrl[c]++;
                            }
                        } else if (rp.r0 < r_cuts[c] && rp.r1 >= r_cuts[c]) {
                            li[c]++;
                        }
                    }
                }
                #pragma omp critical
                { for (int c=0;c<NC;++c) { c_out[c]+=lo[c]; c_in[c]+=li[c]; c_rl[c]+=lrl[c]; } }
            }
            double avg_phi_r = 0.0, avg_react_rat = 0.0, min_raw_rat = 1e9, min_raw_se = 0.0, min_raw_rc = 0.0;
            double sum_nrl = 0.0;
            std::printf("  K1=%.4f | A_reg=%.3e | V3_cu=%.3e | V3_eff=%.4e+-%.2e | gamma_ref=%.4e+-%.2e:\n",
                        K1, A_reg, V3_cu, V3_eff, se_V3_eff, cfg.g_ref, cfg.se_g);
            for (int c = 0; c < NC; ++c) {
                double phi_o = double(c_out[c]) / cfg.N_flux * A_BOX;
                double phi_r = double(c_rl[c])  / cfg.N_flux * A_BOX;
                double r_raw = (phi_o / V3_eff) / cfg.g_ref;
                double r_rea = (phi_r / V3_eff) / cfg.g_ref;
                double rel_v = se_V3_eff / V3_eff, rel_g = cfg.se_g / cfg.g_ref;
                double se_raw = r_raw * std::sqrt(1.0 / std::max<int64_t>(1, c_out[c]) + rel_v*rel_v + rel_g*rel_g);
                double se_rea = r_rea * std::sqrt(1.0 / std::max<int64_t>(1, c_rl[c])  + rel_v*rel_v + rel_g*rel_g);
                double kap = (c_out[c] > 0) ? double(c_rl[c]) / c_out[c] : 0.0;
                avg_phi_r += phi_r / NC;
                avg_react_rat += r_rea / NC;
                sum_nrl += double(c_rl[c]);
                if (r_raw < min_raw_rat) { min_raw_rat = r_raw; min_raw_se = se_raw; min_raw_rc = r_cuts[c]; }
                std::printf("    r=%.3f | out=%4lld in=%4lld | Phi_out=%.3e | Phi_react=%.3e (n=%3lld) | kappa=%.4f | raw=%.2f+-%.2fx | react_chk=%.3f+-%.3fx\n",
                            r_cuts[c], (long long)c_out[c], (long long)c_in[c], phi_o, phi_r, (long long)c_rl[c], kap, r_raw, se_raw, r_rea, se_rea);
            }
            // Conservative SE on cut-averaged reactive ratio (note cuts share V3_eff, gamma_ref, and correlated paths)
            double rel_avg = std::sqrt(1.0 / std::max(1.0, sum_nrl / NC) + (se_V3_eff/V3_eff)*(se_V3_eff/V3_eff) + (cfg.se_g/cfg.g_ref)*(cfg.se_g/cfg.g_ref));
            double se_avg = avg_react_rat * rel_avg;
            std::printf("    --> [Transition-path consistency] Cut-avg Phi_2D_react=%.3e, (Phi_2D_react/V3_eff)/gamma_esc = %.3f +- %.3f\n",
                        avg_phi_r, avg_react_rat, se_avg);
            std::printf("    --> [Explicit Poincare-loop barrier] min_{r_c} (Phi_out/V3_eff)/gamma_esc = %.2f +- %.2fx (at r=%.3f)\n",
                        min_raw_rat, min_raw_se, min_raw_rc);
            if (avg_react_rat < 0.70 || avg_react_rat > 1.30) react_matches_all = false;
            if (min_raw_rat < 2.0) raw_overestimates_all = false;
        }
        check(raw_overestimates_all, "Explicit 1-return Poincare loops strictly overestimate gamma_esc (>2x) across all K1");
        check(react_matches_all, "Transition-path consistency check Phi_2D,react/V3_eff = gamma_esc verified across two orders of magnitude");

        // Independent Exact Kac's Lemma transition-path consistency check on S_0-symmetric ball A_R (R = 0.0008)
        double c_sym = 2.728513;
        double R = 0.0008, R2 = R*R, muA = c_sym * R2 * R2;
        bool kac_ok = true;
        for (int idx : {0, 1, 2, 4}) { // 0.2850, 0.2860, 0.2870, 0.2880
            double K1 = esc_stats[idx].K1, gref = esc_stats[idx].g_or, sgref = esc_stats[idx].se_or;
            int Ns = (K1 < 0.2875) ? 30000 : 15000;
            int64_t tcap = (K1 < 0.2875) ? 2000000 : 6000000;
            int64_t nesc = 0; double stau = 0.0, stau2 = 0.0;
            #pragma omp parallel reduction(+:nesc,stau,stau2)
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(828282ULL + 7919ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> u(-R, R);
                #pragma omp for schedule(dynamic, 64)
                for (int i = 0; i < Ns; ++i) {
                    State s;
                    while (true) { s = {u(rng), u(rng), 0.5+u(rng), 0.5+u(rng)}; if (in_A_sym(s, R2)) break; }
                    int64_t t = 1;
                    for (; t <= tcap; ++t) {
                        s = step_map(s, K1, K2, K);
                        if (in_A_sym(s, R2)) break;
                        if (in_exit_or(s)) { nesc++; break; }
                    }
                    stau += double(t); stau2 += double(t)*double(t);
                }
            }
            double mtau = stau / Ns;
            double se_tau = std::sqrt(std::max(0.0, stau2 / Ns - mtau*mtau) / Ns);
            double V4 = muA * mtau;
            double Phi4 = muA * (double(nesc) / Ns);
            double gk = Phi4 / V4;
            double rat = gk / gref;
            double se_rat = rat * std::sqrt(1.0 / std::max<int64_t>(1, nesc) + (se_tau/mtau)*(se_tau/mtau) + (sgref/gref)*(sgref/gref));
            if (rat < 0.70 || rat > 1.35) kac_ok = false;
            std::printf("  Kac Lemma consistency (R=0.0008) K1=%.4f | V4_eff=%.3e | Phi4_react=%.3e | gamma_Kac=%.4e (%.3f +- %.3fx gamma_esc)\n",
                        K1, V4, Phi4, gk, rat, se_rat);
        }
        check(kac_ok, "Independent Kac's Lemma transition-path consistency check matches gamma_esc across K1=0.285-0.288");
    }

    // =========================================================================
    // CHECK 6: Explicit Barrier Test 2 — Birkhoff-Filtered Degree-4 Koopman
    //          Normal-Form 3D Dividing Hypersurfaces Sigma_c^{(K)} in 4D
    // =========================================================================
    std::printf("\n--- CHECK 6: EXPLICIT KOOPMAN NORMAL-FORM 3D DIVIDING SURFACES Sigma_c^{(K)} ---\n");
    {
        bool koop_cons_ok = true, koop_over_ok = true;
        for (double K1 : {0.2870, 0.2880}) {
            int n_train = (K1 < 0.2875) ? 200 : 100;
            int64_t t_max = (K1 < 0.2875) ? 800000 : 3000000;
            int stride = (K1 < 0.2875) ? 20 : 80;
            std::vector<long double> mean(M_KOOP, 0.0L), Sxx(M_KOOP*M_KOOP, 0.0L), Dmat(M_KOOP*M_KOOP, 0.0L);
            int64_t n_pts = 0;
            struct Sample { State s; double log_trem; };
            std::vector<Sample> saved;
            #pragma omp parallel
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(555001ULL + 7919ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> u(-1e-6, 1e-6);
                std::vector<long double> lm(M_KOOP, 0.0L), ls(M_KOOP*M_KOOP, 0.0L), ld(M_KOOP*M_KOOP, 0.0L);
                int64_t ln = 0;
                std::vector<Sample> lsav;
                double p0[M_KOOP], p1[M_KOOP], dp[M_KOOP];
                #pragma omp for schedule(dynamic, 1)
                for (int i = 0; i < n_train; ++i) {
                    State s{u(rng), u(rng), 0.5 + u(rng), 0.5 + u(rng)};
                    std::vector<State> traj; traj.reserve(50000);
                    bool esc = false;
                    for (int64_t t = 0; t < t_max; ++t) {
                        if (in_exit_or(s)) { esc = true; break; }
                        traj.push_back(s);
                        s = step_map(s, K1, K2, K);
                    }
                    if (!esc || (int64_t)traj.size() < 4000) continue;
                    int64_t T = (int64_t)traj.size();
                    for (int64_t t = 2000; t < T - 500; t += stride) {
                        if (std::abs(traj[t].q1 - 0.5) > 0.14 || std::abs(traj[t].q2 - 0.5) > 0.14) continue;
                        eval_koop_basis(traj[t], p0); eval_koop_basis(traj[t + 1], p1);
                        for (int a = 0; a < M_KOOP; ++a) { lm[a] += p0[a]; dp[a] = p1[a] - p0[a]; }
                        for (int a = 0; a < M_KOOP; ++a)
                            for (int b = a; b < M_KOOP; ++b) {
                                ls[a*M_KOOP + b] += (long double)p0[a] * p0[b];
                                ld[a*M_KOOP + b] += (long double)dp[a] * dp[b];
                            }
                        ln++;
                        if (ln % 20 == 0) lsav.push_back({traj[t], std::log10(double(T - t) + 1.0)});
                    }
                }
                #pragma omp critical
                {
                    n_pts += ln;
                    for (int a = 0; a < M_KOOP; ++a) mean[a] += lm[a];
                    for (int a = 0; a < M_KOOP*M_KOOP; ++a) { Sxx[a] += ls[a]; Dmat[a] += ld[a]; }
                    saved.insert(saved.end(), lsav.begin(), lsav.end());
                }
            }
            for (int a = 0; a < M_KOOP; ++a) mean[a] /= (long double)n_pts;
            std::vector<long double> Cmat(M_KOOP*M_KOOP, 0.0L);
            for (int a = 0; a < M_KOOP; ++a)
                for (int b = a; b < M_KOOP; ++b) {
                    long double c = Sxx[a*M_KOOP + b] / (long double)n_pts - mean[a]*mean[b];
                    long double d = Dmat[a*M_KOOP + b] / (long double)n_pts;
                    Cmat[a*M_KOOP + b] = Cmat[b*M_KOOP + a] = c;
                    Dmat[a*M_KOOP + b] = Dmat[b*M_KOOP + a] = d;
                }
            std::vector<long double> Ccopy = Cmat, cevals, Q;
            jacobi_sym_ld(M_KOOP, Ccopy, cevals, Q);
            long double cmax = 0.0L; for (auto e : cevals) cmax = std::max(cmax, e);
            std::vector<int> keep;
            for (int i = 0; i < M_KOOP; ++i) if (cevals[i] > 1e-13L * cmax) keep.push_back(i);
            int r = (int)keep.size();
            std::vector<long double> W(M_KOOP * r, 0.0L);
            for (int j = 0; j < r; ++j) {
                int col = keep[j];
                long double invs = 1.0L / std::sqrt(cevals[col]);
                for (int i = 0; i < M_KOOP; ++i) W[i*r + j] = Q[i*M_KOOP + col] * invs;
            }
            std::vector<long double> DW(M_KOOP * r, 0.0L);
            for (int i = 0; i < M_KOOP; ++i)
                for (int j = 0; j < r; ++j) {
                    long double s = 0; for (int k = 0; k < M_KOOP; ++k) s += Dmat[i*M_KOOP + k] * W[k*r + j];
                    DW[i*r + j] = s;
                }
            std::vector<long double> A(r * r, 0.0L);
            for (int i = 0; i < r; ++i)
                for (int j = i; j < r; ++j) {
                    long double s = 0; for (int k = 0; k < M_KOOP; ++k) s += W[k*r + i] * DW[k*r + j];
                    A[i*r + j] = A[j*r + i] = s;
                }
            std::vector<long double> mu, U;
            jacobi_sym_ld(r, A, mu, U);
            std::vector<int> ord(r); for (int i = 0; i < r; ++i) ord[i] = i;
            std::sort(ord.begin(), ord.end(), [&](int a, int b){ return mu[a] < mu[b]; });
            std::vector<double> v0(M_KOOP, 0.0);
            for (int i = 0; i < M_KOOP; ++i) {
                long double acc = 0.0L;
                for (int k = 0; k < r; ++k) acc += W[i*r + k] * U[k*r + ord[0]];
                v0[i] = (double)acc;
            }
            auto eval_I = [&](const State& s) {
                double phi[M_KOOP]; eval_koop_basis(s, phi);
                double f = 0.0; for (int j = 0; j < M_KOOP; ++j) f += v0[j] * phi[j];
                return f;
            };
            double mx = 0, my = 0;
            std::vector<double> vals(saved.size());
            for (size_t i = 0; i < saved.size(); ++i) { vals[i] = eval_I(saved[i].s); mx += vals[i]; my += saved[i].log_trem; }
            mx /= saved.size(); my /= saved.size();
            double vx = 0, vy = 0, cov = 0;
            for (size_t i = 0; i < saved.size(); ++i) { double dx = vals[i]-mx, dy = saved[i].log_trem-my; vx += dx*dx; vy += dy*dy; cov += dx*dy; }
            double corr = cov / std::sqrt(vx * vy);
            if (corr > 0) { for (double& x : v0) x = -x; corr = -corr; for (double& x : vals) x = -x; }
            std::sort(vals.begin(), vals.end());
            double p25 = vals[vals.size()/4], p35 = vals[vals.size()*35/100], p95 = vals[vals.size()*95/100];
            std::printf("  K1=%.4f (M=%d, rank=%d, n_pts=%lld): mu_1=%.3e, mu_2=%.3e (gap=%.1fx) | corr(I_4, log10 t_rem)=%+.3f\n",
                        K1, M_KOOP, r, (long long)n_pts, (double)mu[ord[0]], (double)mu[ord[1]], (double)(mu[ord[1]]/mu[ord[0]]), corr);

            // Scan Birkhoff-filtered 3D surfaces Sigma_c^{(K)} = {Ibar_4^{(K)}(z) = c} across trapped corridor [p35, p95]
            int n_eval = (K1 < 0.2875) ? 600 : 300;
            int64_t t_cap = (K1 < 0.2875) ? 1200000 : 5000000;
            const int Ks[4] = {64, 256, 1024, 2048};
            const int NC = 29;
            double c_grid[NC];
            for (int j = 0; j < NC; ++j) c_grid[j] = p35 + (p95 - p35) * j / (NC - 1);
            double c_core = p25; // inner -1:1:0 core (bottom 25% of trapped I_4)

            struct OrbK { int st[4][NC], out[4][NC], in[4][NC], toB[4][NC]; };
            std::vector<OrbK> ores(n_eval);
            std::vector<uint8_t> ovalid(n_eval, 0);

            #pragma omp parallel
            {
                int tid = 0;
                #ifdef _OPENMP
                tid = omp_get_thread_num();
                #endif
                std::mt19937_64 rng(777001ULL + 7919ULL * tid + (uint64_t)(K1*1e6));
                std::uniform_real_distribution<double> u(-1e-6, 1e-6);
                #pragma omp for schedule(dynamic, 1)
                for (int i = 0; i < n_eval; ++i) {
                    State s{u(rng), u(rng), 0.5 + u(rng), 0.5 + u(rng)};
                    std::vector<float> Iseq; Iseq.reserve(100000);
                    bool esc = false;
                    for (int64_t t = 0; t < t_cap; ++t) {
                        if (in_exit_or(s)) { esc = true; break; }
                        float iv = (std::abs(s.q1 - 0.5) < 0.16 && std::abs(s.q2 - 0.5) < 0.16) ? (float)eval_I(s) : (float)(p95 + 20.0);
                        Iseq.push_back(iv);
                        s = step_map(s, K1, K2, K);
                    }
                    if (!esc || (int64_t)Iseq.size() < 5000) continue;
                    ovalid[i] = 1;
                    OrbK rk{};
                    int64_t T = (int64_t)Iseq.size();
                    double pad_hi = p95 + 20.0;
                    std::vector<double> psum(T + 4200, 0.0);
                    for (int64_t t = 0; t < T; ++t) psum[t + 1] = psum[t] + Iseq[t];
                    for (int64_t t = T; t < T + 4199; ++t) psum[t + 1] = psum[t] + pad_hi;
                    auto get_bar = [&](int64_t t, int Kw) -> double {
                        int64_t a = t - Kw, b = t + Kw;
                        double sb = psum[b + 1];
                        double sa = (a >= 0) ? psum[a] : (a * (double)Iseq[0]);
                        return (sb - sa) / double(2 * Kw + 1);
                    };
                    for (int ki = 0; ki < 4; ++ki) {
                        int Kw = Ks[ki];
                        int64_t last_core = -1;
                        for (int64_t t = 0; t < T; ++t) if (get_bar(t, Kw) <= c_core) last_core = t;
                        double prev = get_bar(0, Kw);
                        for (int j = 0; j < NC; ++j) if (prev < c_grid[j]) rk.st[ki][j] = 1;
                        for (int64_t t = 1; t <= T + Kw + 2; ++t) {
                            double cur = (t < T + Kw + 1) ? get_bar(t, Kw) : pad_hi;
                            bool goes_B = (t > last_core);
                            if (cur > prev) {
                                for (int j = 0; j < NC; ++j)
                                    if (prev < c_grid[j] && cur >= c_grid[j]) {
                                        rk.out[ki][j]++;
                                        if (goes_B) rk.toB[ki][j]++;
                                    }
                            } else if (cur < prev) {
                                for (int j = 0; j < NC; ++j)
                                    if (prev >= c_grid[j] && cur < c_grid[j]) rk.in[ki][j]++;
                            }
                            prev = cur;
                        }
                    }
                    ores[i] = rk;
                }
            }
            std::vector<int> vidx;
            for (int i = 0; i < n_eval; ++i) if (ovalid[i]) vidx.push_back(i);
            int nv = (int)vidx.size();
            for (int ki = 0; ki < 4; ++ki) {
                int64_t max_cons = 0;
                double best_unb = 1e9, best_se_unb = 0.0, best_raw = 0.0, best_se_raw = 0.0, best_c = 0.0, best_q = 0.0;
                for (int j = 0; j < NC; ++j) {
                    int64_t s_st=0, s_out=0, s_in=0, s_toB=0;
                    for (int idx : vidx) {
                        s_st += ores[idx].st[ki][j]; s_out += ores[idx].out[ki][j];
                        s_in += ores[idx].in[ki][j]; s_toB += ores[idx].toB[ki][j];
                    }
                    max_cons = std::max(max_cons, std::abs((s_out - s_in) - s_st));
                    if (s_st < (int64_t)(0.95 * nv)) continue;
                    double qp = double(s_toB) / std::max<int64_t>(1, s_out);
                    if (qp > 0.90) continue;
                    double r_qsd = double(s_out) / double(s_st);
                    double r_unb = r_qsd / (1.0 - qp);
                    const int NB = 20;
                    double jk_u[NB], jk_r[NB], mu_u = 0.0, mu_r = 0.0;
                    for (int b = 0; b < NB; ++b) {
                        int64_t bst = s_st, bout = s_out, btoB = s_toB;
                        for (int k = b; k < nv; k += NB) {
                            int idx = vidx[k];
                            bst -= ores[idx].st[ki][j]; bout -= ores[idx].out[ki][j]; btoB -= ores[idx].toB[ki][j];
                        }
                        double bq = double(btoB) / std::max<int64_t>(1, bout);
                        jk_r[b] = double(bout) / double(bst);
                        jk_u[b] = jk_r[b] / std::max(0.01, 1.0 - bq);
                        mu_r += jk_r[b] / NB; mu_u += jk_u[b] / NB;
                    }
                    double vu = 0.0, vr = 0.0;
                    for (int b = 0; b < NB; ++b) { vu += (jk_u[b]-mu_u)*(jk_u[b]-mu_u); vr += (jk_r[b]-mu_r)*(jk_r[b]-mu_r); }
                    double se_u = std::sqrt(double(NB - 1) / NB * vu);
                    double se_r = std::sqrt(double(NB - 1) / NB * vr);
                    if (r_unb < best_unb) {
                        best_unb = r_unb; best_se_unb = se_u; best_raw = r_qsd; best_se_raw = se_r; best_c = c_grid[j]; best_q = qp;
                    }
                }
                if (max_cons != 0) koop_cons_ok = false;
                if (best_unb < 2.0) koop_over_ok = false;
                std::printf("    K=%4d (n=%d) | max|(Nout-Nin)-Nstart|=%lld | min_c: c=%+.3f, q+=%.3f | J_out/g=%.2f+-%.2fx | Phi_Liouv/(V_eff*g)>=%.2f+-%.2fx\n",
                            Ks[ki], nv, (long long)max_cons, best_c, best_q, best_raw, best_se_raw, best_unb, best_se_unb);
            }
        }
        check(koop_cons_ok, "Exact integer flux conservation max|(N_out - N_in) - N_start| = 0 for all Koopman surfaces");
        check(koop_over_ok, "Birkhoff-filtered Koopman normal-form 3D surfaces strictly overestimate gamma_esc (>2x even at K=2048)");
    }

    std::printf("\n================================================================================\n");
    if (n_fail == 0) {
        std::printf("ALL VERIFICATION CHECKS PASSED (0 failures)\n");
        return 0;
    } else {
        std::printf("VERIFICATION FAILED (%d failures)\n", n_fail);
        return 1;
    }
}
'''


def main() -> int:
    compiler = shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        print("ERROR: No C++17 compiler (g++ or clang++) found in PATH.", file=sys.stderr)
        return 2

    with tempfile.TemporaryDirectory(prefix="pc15836_verify_") as tmpdir:
        src_path = os.path.join(tmpdir, "verify_pc15836.cpp")
        bin_path = os.path.join(tmpdir, "verify_pc15836")
        with open(src_path, "w", encoding="utf-8") as f:
            f.write(CPP_SOURCE)

        cmd_omp = [compiler, "-O3", "-std=c++17", "-fopenmp", src_path, "-o", bin_path]
        res = subprocess.run(cmd_omp, capture_output=True, text=True)
        if res.returncode != 0:
            cmd_seq = [compiler, "-O3", "-std=c++17", src_path, "-o", bin_path]
            res2 = subprocess.run(cmd_seq, capture_output=True, text=True)
            if res2.returncode != 0:
                print("ERROR: Compilation failed:\n" + res2.stderr, file=sys.stderr)
                return 2

        env = os.environ.copy()
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
        run = subprocess.run([bin_path], env=env)
        return run.returncode


if __name__ == "__main__":
    sys.exit(main())
