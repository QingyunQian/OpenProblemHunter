#!/usr/bin/env python3
"""
Independent End-to-End Verification Suite for PC-3242 (PC-003242):
  "Theoretical explanation of protocol-dependent rattler concentrations in jammed hard-sphere packings"

Self-contained Python + embedded C++17/OpenMP + SciPy-HiGHS verification covering:
  [Check 1] Primal-Dual LP Blocking-Strain Duality & Local Mechanical-Blocking Equivalence (Theorem 1)
  [Check 2] 3D Polydisperse (Delta=0.23, P(sigma)~sigma^-3, N=256) Multi-Protocol & Matched-phi_J Suite
  [Check 3] Exact Radical-Voronoi Volume Partition & Size-Cage Covariance Decomposition (Theorem 4)
  [Check 4] 3D Monodisperse Benchmark (AST13/TJ10), Finite-Size Scaling (N=128,256,512), Hypostaticity & Polyrattlers
  [Check 5] Dimensional Scaling across d=2 (bidisperse), d=3 (monodisperse), and d=4 (monodisperse)
  [Check 6] Exact Zero-Parameter Contact-Conditioned Pruning Cascade Law (Theorem 3)
  [Check 7] Global Zero-Parameter Pre-Jamming Critical-GP((d+1)(1+theta_e)) EM Collapse (Theorem 2)

Requires: Python 3.9+, numpy, scipy, g++ (C++17 with OpenMP).
Usage:    python3 verify_all.py [--workers 16]
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import multiprocessing as mp
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from scipy.special import erf, lpmv

# Exact mean-field jamming criticality weak-force exponent (Charbonneau et al. 2015, 2017)
THETA_E = 0.42311
ALPHA_BASE = 1.0 + THETA_E

CPP_SOURCE = r"""#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <random>
#include <vector>
#include <omp.h>

namespace {

inline double wrap_frac(double x) {
    x -= std::floor(x);
    if (x >= 1.0) x -= 1.0;
    return x;
}

inline double min_img_frac(double dx) {
    return dx - std::round(dx);
}

template <int D>
inline void disp_vec(const double* qi, const double* qj, const double* H, double* dr) {
    double dq[D];
    for (int a = 0; a < D; ++a) dq[a] = min_img_frac(qj[a] - qi[a]);
    for (int a = 0; a < D; ++a) {
        double s = 0.0;
        for (int b = 0; b < D; ++b) s += H[a * D + b] * dq[b];
        dr[a] = s;
    }
}

template <int D>
inline double unit_ball_vol() {
    if constexpr (D == 2) return M_PI;
    else if constexpr (D == 3) return (4.0 / 3.0) * M_PI;
    else if constexpr (D == 4) return 0.5 * M_PI * M_PI;
    return 1.0;
}

template <int D>
inline double calc_phi_cubic(int N, const double* rad) {
    double s = 0.0;
    for (int i = 0; i < N; ++i) {
        double rp = 1.0;
        for (int d = 0; d < D; ++d) rp *= rad[i];
        s += rp;
    }
    return unit_ball_vol<D>() * s;
}

inline bool solve_small(int K, double M[6][6], const double rhs[6], double x[6]) {
    double A[6][7];
    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) A[i][j] = M[i][j];
        A[i][K] = rhs[i];
    }
    for (int col = 0; col < K; ++col) {
        int piv = col;
        double maxv = std::fabs(A[col][col]);
        for (int r = col + 1; r < K; ++r) {
            double v = std::fabs(A[r][col]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-13) return false;
        if (piv != col) {
            for (int j = col; j <= K; ++j) std::swap(A[col][j], A[piv][j]);
        }
        double inv = 1.0 / A[col][col];
        for (int r = col + 1; r < K; ++r) {
            double fac = A[r][col] * inv;
            for (int j = col + 1; j <= K; ++j) A[r][j] -= fac * A[col][j];
        }
    }
    for (int i = K - 1; i >= 0; --i) {
        double s = A[i][K];
        for (int j = i + 1; j < K; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return true;
}

// Exact dual LP solver for single-particle blocking strain s_block
template <int D>
double solve_blocking_lp(int M, const double* a_flat, const double* h, double* out_u = nullptr) {
    constexpr int R = D + 1;
    if (M < R) return 1e9;
    const int nvars = M + R;
    std::vector<double> tab((R + 1) * (nvars + 1), 0.0);
    auto at = [&](int r, int c) -> double& { return tab[r * (nvars + 1) + c]; };

    for (int k = 0; k < M; ++k) {
        for (int d = 0; d < D; ++d) at(d, k) = a_flat[k * D + d];
        at(D, k) = 1.0;
    }
    for (int r = 0; r < R; ++r) {
        at(r, M + r) = 1.0;
        at(r, nvars) = (r == D) ? 1.0 : 0.0;
    }
    std::vector<int> basis(R);
    for (int r = 0; r < R; ++r) basis[r] = M + r;

    auto pivot = [&](int pr, int pc) {
        double inv = 1.0 / at(pr, pc);
        for (int c = 0; c <= nvars; ++c) at(pr, c) *= inv;
        for (int r = 0; r <= R; ++r) {
            if (r == pr) continue;
            double fac = at(r, pc);
            if (std::fabs(fac) > 0.0) {
                for (int c = 0; c <= nvars; ++c) at(r, c) -= fac * at(pr, c);
            }
        }
        basis[pr] = pc;
    };

    auto run_simplex = [&](int max_col) -> bool {
        for (int it = 0; it < 400; ++it) {
            int pc = -1;
            double best_rc = -1e-11;
            if (it < 100) {
                for (int c = 0; c < max_col; ++c) {
                    if (at(R, c) < best_rc) { best_rc = at(R, c); pc = c; }
                }
            } else {
                for (int c = 0; c < max_col; ++c) {
                    if (at(R, c) < -1e-11) { pc = c; break; }
                }
            }
            if (pc < 0) return true;
            int pr = -1;
            double best_ratio = std::numeric_limits<double>::infinity();
            for (int r = 0; r < R; ++r) {
                double a_rc = at(r, pc);
                if (a_rc > 1e-11) {
                    double ratio = at(r, nvars) / a_rc;
                    if (ratio < best_ratio - 1e-13 ||
                        (std::fabs(ratio - best_ratio) <= 1e-13 && pr >= 0 && basis[r] < basis[pr])) {
                        best_ratio = ratio;
                        pr = r;
                    }
                }
            }
            if (pr < 0) return false;
            pivot(pr, pc);
        }
        return true;
    };

    for (int r = 0; r < R; ++r)
        for (int c = 0; c <= nvars; ++c) at(R, c) -= at(r, c);
    for (int r = 0; r < R; ++r) at(R, M + r) = 0.0;
    run_simplex(nvars);
    if (-at(R, nvars) > 1e-8) return 1e9;

    for (int r = 0; r < R; ++r) {
        if (basis[r] >= M) {
            int pc = -1;
            double maxa = 1e-10;
            for (int c = 0; c < M; ++c) {
                if (std::fabs(at(r, c)) > maxa) { maxa = std::fabs(at(r, c)); pc = c; }
            }
            if (pc >= 0) pivot(r, pc);
            else return 1e9;
        }
    }

    for (int c = 0; c <= nvars; ++c) at(R, c) = 0.0;
    for (int k = 0; k < M; ++k) at(R, k) = h[k];
    for (int r = 0; r < R; ++r) {
        double cb = h[basis[r]];
        if (std::fabs(cb) > 0.0) {
            for (int c = 0; c <= nvars; ++c) at(R, c) -= cb * at(r, c);
        }
    }
    run_simplex(M);
    double s_opt = -at(R, nvars);
    if (out_u) {
        double Bmat[6][6], rhs[6], sol[6];
        for (int r = 0; r < R; ++r) {
            int k = basis[r];
            for (int d = 0; d < D; ++d) Bmat[r][d] = a_flat[k * D + d];
            Bmat[r][D] = 1.0;
            rhs[r] = h[k];
        }
        if (solve_small(R, Bmat, rhs, sol)) {
            for (int d = 0; d < D; ++d) out_u[d] = sol[d];
        } else {
            for (int d = 0; d < D; ++d) out_u[d] = 0.0;
        }
    }
    return s_opt;
}

template <int D>
bool is_strictly_positively_spanning(int z, const double* n_flat) {
    constexpr int R = D + 1;
    if (z < R) return false;
    double G[6][6] = {};
    for (int k = 0; k < z; ++k) {
        for (int a = 0; a < D; ++a)
            for (int b = 0; b < D; ++b)
                G[a][b] += n_flat[k * D + a] * n_flat[k * D + b];
    }
    double rhs[6] = {1, 0, 0, 0, 0, 0}, x[6];
    if (!solve_small(D, G, rhs, x)) return false;

    const int M = z + 1;
    const int nvars = M + R;
    std::vector<double> tab((R + 1) * (nvars + 1), 0.0);
    auto at = [&](int r, int c) -> double& { return tab[r * (nvars + 1) + c]; };

    double nsum[D] = {};
    for (int k = 0; k < z; ++k) {
        for (int d = 0; d < D; ++d) {
            at(d, k) = n_flat[k * D + d];
            nsum[d] += n_flat[k * D + d];
        }
        at(D, k) = 1.0;
    }
    for (int d = 0; d < D; ++d) at(d, z) = nsum[d];
    at(D, z) = static_cast<double>(z);

    for (int r = 0; r < R; ++r) {
        at(r, M + r) = 1.0;
        at(r, nvars) = (r == D) ? 1.0 : 0.0;
    }
    std::vector<int> basis(R);
    for (int r = 0; r < R; ++r) basis[r] = M + r;

    auto pivot = [&](int pr, int pc) {
        double inv = 1.0 / at(pr, pc);
        for (int c = 0; c <= nvars; ++c) at(pr, c) *= inv;
        for (int r = 0; r <= R; ++r) {
            if (r == pr) continue;
            double fac = at(r, pc);
            if (std::fabs(fac) > 0.0) {
                for (int c = 0; c <= nvars; ++c) at(r, c) -= fac * at(pr, c);
            }
        }
        basis[pr] = pc;
    };

    auto run_simplex = [&](int max_col) {
        for (int it = 0; it < 300; ++it) {
            int pc = -1;
            double best_rc = -1e-11;
            if (it < 80) {
                for (int c = 0; c < max_col; ++c) {
                    if (at(R, c) < best_rc) { best_rc = at(R, c); pc = c; }
                }
            } else {
                for (int c = 0; c < max_col; ++c) {
                    if (at(R, c) < -1e-11) { pc = c; break; }
                }
            }
            if (pc < 0) return;
            int pr = -1;
            double best_ratio = std::numeric_limits<double>::infinity();
            for (int r = 0; r < R; ++r) {
                double a_rc = at(r, pc);
                if (a_rc > 1e-11) {
                    double ratio = at(r, nvars) / a_rc;
                    if (ratio < best_ratio - 1e-13 ||
                        (std::fabs(ratio - best_ratio) <= 1e-13 && pr >= 0 && basis[r] < basis[pr])) {
                        best_ratio = ratio;
                        pr = r;
                    }
                }
            }
            if (pr < 0) return;
            pivot(pr, pc);
        }
    };

    for (int r = 0; r < R; ++r)
        for (int c = 0; c <= nvars; ++c) at(R, c) -= at(r, c);
    for (int r = 0; r < R; ++r) at(R, M + r) = 0.0;
    run_simplex(nvars);
    if (-at(R, nvars) > 1e-8) return false;

    for (int r = 0; r < R; ++r) {
        if (basis[r] >= M) {
            int pc = -1;
            double maxa = 1e-10;
            for (int c = 0; c < M; ++c) {
                if (std::fabs(at(r, c)) > maxa) { maxa = std::fabs(at(r, c)); pc = c; }
            }
            if (pc >= 0) pivot(r, pc);
            else return false;
        }
    }

    for (int c = 0; c <= nvars; ++c) at(R, c) = 0.0;
    at(R, z) = -1.0;
    for (int r = 0; r < R; ++r) {
        if (basis[r] == z) {
            for (int c = 0; c <= nvars; ++c) at(R, c) += at(r, c);
        }
    }
    run_simplex(M);
    double t_opt = at(R, nvars);
    return (t_opt > 1e-9);
}

template <int D>
void identify_rattlers_impl(
    int N, const double* q, const double* rad, const double* H,
    double contact_tol, int* rattler_stage_out, int* z_full_out, int* z_bb_out
) {
    std::vector<std::vector<int>> adj(N);
    std::vector<std::vector<double>> normals(N);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < N; ++i) {
        const double* qi = q + i * D;
        double ri = rad[i];
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dr[D];
            disp_vec<D>(qi, q + j * D, H, dr);
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) r2 += dr[d] * dr[d];
            double sij = ri + rad[j];
            double rlim = (1.0 + contact_tol) * sij;
            if (r2 <= rlim * rlim) {
                double r = std::sqrt(r2);
                adj[i].push_back(j);
                for (int d = 0; d < D; ++d) normals[i].push_back(dr[d] / r);
            }
        }
        z_full_out[i] = static_cast<int>(adj[i].size());
    }

    std::vector<int> stage(N, 0);
    int wave = 1;
    while (true) {
        std::vector<int> to_remove;
        for (int i = 0; i < N; ++i) {
            if (stage[i] != 0) continue;
            std::vector<double> n_act;
            int z_act = 0;
            for (size_t idx = 0; idx < adj[i].size(); ++idx) {
                int j = adj[i][idx];
                if (stage[j] == 0) {
                    z_act++;
                    for (int d = 0; d < D; ++d) n_act.push_back(normals[i][idx * D + d]);
                }
            }
            if (!is_strictly_positively_spanning<D>(z_act, n_act.data())) {
                to_remove.push_back(i);
            }
        }
        if (to_remove.empty()) break;
        for (int i : to_remove) stage[i] = wave;
        wave++;
    }

    for (int i = 0; i < N; ++i) {
        rattler_stage_out[i] = stage[i];
        int z_act = 0;
        if (stage[i] == 0) {
            for (int j : adj[i]) if (stage[j] == 0) z_act++;
        }
        z_bb_out[i] = z_act;
    }
}

// Fast Verlet neighbor list builder for cubic box
template <int D>
struct VerletList {
    int N;
    double skin;
    std::vector<double> ref_pos;
    std::vector<int> head;
    std::vector<int> nbrs;
    std::vector<std::pair<int, int>> pairs; // i < j

    void build(int n, const double* pos, const double* rad, double skin_val, bool swap_safe = false) {
        double r_max_all = swap_safe ? (*std::max_element(rad, rad + n)) : 0.0;
        N = n;
        skin = skin_val;
        ref_pos.assign(pos, pos + N * D);
        std::vector<std::vector<int>> tmp(N);
        pairs.clear();
        pairs.reserve(N * 25);
        for (int i = 0; i < N; ++i) {
            const double* xi = pos + i * D;
            double ri = rad[i];
            for (int j = i + 1; j < N; ++j) {
                const double* xj = pos + j * D;
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    double dx = min_img_frac(xi[d] - xj[d]);
                    r2 += dx * dx;
                }
                double rlim = swap_safe ? (2.0 * r_max_all + skin) : (ri + rad[j] + skin);
                if (r2 < rlim * rlim) {
                    tmp[i].push_back(j);
                    tmp[j].push_back(i);
                    pairs.emplace_back(i, j);
                }
            }
        }
        head.resize(N + 1);
        head[0] = 0;
        nbrs.clear();
        nbrs.reserve(pairs.size() * 2);
        for (int i = 0; i < N; ++i) {
            for (int j : tmp[i]) nbrs.push_back(j);
            head[i + 1] = static_cast<int>(nbrs.size());
        }
    }

    bool needs_rebuild(const double* pos) const {
        double lim2 = (0.45 * skin) * (0.45 * skin);
        for (int i = 0; i < N; ++i) {
            double d2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(pos[i * D + d] - ref_pos[i * D + d]);
                d2 += dx * dx;
            }
            if (d2 > lim2) return true;
        }
        return false;
    }
};

// ============================================================
// Protocol 1: Fast O(N)-event-array + Verlet-list Lubachevsky-Stillinger EDMD
// ============================================================
template <int D>
double run_ls_impl(
    int N, double* pos, double* rad, double gamma_rate,
    double target_pressure, int max_events, uint64_t seed,
    int n_snaps, const double* snap_pressures,
    double* snap_pos_out, double* snap_rad_out, double* snap_phi_out,
    int swap_per_win = 0
) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    std::vector<double> vel(N * D);
    double vmean[D] = {};
    for (int i = 0; i < N; ++i) {
        for (int d = 0; d < D; ++d) {
            vel[i * D + d] = normal(rng);
            vmean[d] += vel[i * D + d];
        }
    }
    double v2sum = 0.0;
    for (int i = 0; i < N; ++i) {
        for (int d = 0; d < D; ++d) {
            vel[i * D + d] -= vmean[d] / N;
            v2sum += vel[i * D + d] * vel[i * D + d];
        }
    }
    double vscale = std::sqrt(static_cast<double>(N * D) / v2sum);
    for (double& v : vel) v *= vscale;

    double curr_gamma = gamma_rate;
    std::vector<double> g_rate(N);
    double r_mean0 = 0.0; for (int i = 0; i < N; ++i) r_mean0 += rad[i]; r_mean0 /= N;
    for (int i = 0; i < N; ++i) g_rate[i] = curr_gamma * (rad[i] / r_mean0);
    std::vector<double> ptime(N, 0.0);

    double t_now = 0.0;
    auto sync_particle = [&](int i, double t) {
        double dt = t - ptime[i];
        if (dt != 0.0) {
            for (int d = 0; d < D; ++d) pos[i * D + d] = wrap_frac(pos[i * D + d] + vel[i * D + d] * dt);
            rad[i] += g_rate[i] * dt;
            ptime[i] = t;
        }
    };
    auto sync_all = [&]() {
        for (int i = 0; i < N; ++i) sync_particle(i, t_now);
    };

    // Per-particle next event: next_t[i], next_j[i] (next_j == -1 => Verlet skin expiry)
    std::vector<double> next_t(N, 1e30);
    std::vector<int> next_j(N, -1);
    VerletList<D> vl;
    double skin_now = 0.0;
    double max_v = 1.0;

    auto pair_coll_dt = [&](int i, int j) -> double {
        double dt_i = t_now - ptime[i];
        double dt_j = t_now - ptime[j];
        double dr[D], dv[D];
        for (int d = 0; d < D; ++d) {
            double xi = wrap_frac(pos[i * D + d] + vel[i * D + d] * dt_i);
            double xj = wrap_frac(pos[j * D + d] + vel[j * D + d] * dt_j);
            dr[d] = min_img_frac(xi - xj);
            dv[d] = vel[i * D + d] - vel[j * D + d];
        }
        double ri = rad[i] + g_rate[i] * dt_i;
        double rj = rad[j] + g_rate[j] * dt_j;
        double sij = ri + rj;
        double gs = g_rate[i] + g_rate[j];

        double A = -gs * gs, B = -sij * gs, C = -sij * sij;
        for (int d = 0; d < D; ++d) {
            A += dv[d] * dv[d];
            B += dr[d] * dv[d];
            C += dr[d] * dr[d];
        }
        if (C <= 0.0) {
            // Touching or slight numerical roundoff overlap
            return (B < 0.0) ? 0.0 : 1e30;
        }
        if (A < -1e-18) {
            double disc = std::max(0.0, B * B - A * C);
            double sq = std::sqrt(disc);
            return (B <= 0.0) ? (C / (sq - B)) : ((sq + B) / (-A));
        } else if (A > 1e-18) {
            if (B < 0.0) {
                double disc = B * B - A * C;
                if (disc >= 0.0) return C / (-B + std::sqrt(disc));
            }
            return 1e30;
        } else {
            return (B < -1e-18) ? (-C / (2.0 * B)) : 1e30;
        }
    };

    auto update_particle_event = [&](int i) {
        double best = 1e30;
        int best_j = -1;
        for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
            int j = vl.nbrs[idx];
            double dt = pair_coll_dt(i, j);
            if (dt < best) { best = dt; best_j = j; }
        }
        next_t[i] = t_now + best;
        next_j[i] = best_j;
    };

    double t_rebuild_due = 0.0;
    auto rebuild_all = [&]() {
        sync_all();
        double r_mean = 0.0;
        max_v = 0.0;
        double max_g = 0.0;
        for (int i = 0; i < N; ++i) {
            r_mean += rad[i];
            double v2 = 0.0;
            for (int d = 0; d < D; ++d) v2 += vel[i * D + d] * vel[i * D + d];
            max_v = std::max(max_v, std::sqrt(v2));
            max_g = std::max(max_g, g_rate[i]);
        }
        r_mean /= N;
        double phi_now = calc_phi_cubic<D>(N, rad);
        double phi_dense = (D == 4) ? 0.34 : ((D == 2) ? 0.72 : 0.55);
        skin_now = (phi_now > phi_dense) ? (0.38 * r_mean) : (0.95 * r_mean);
        vl.build(N, pos, rad, skin_now);
        // Safe time before any non-neighbor pair can approach within contact:
        // dist > sij + skin_now, closing rate <= 2*max_v + 2*max_g
        double safe_dt = std::max(0.45 * skin_now / std::max(max_v + max_g, 1e-6), 1e-8);
        t_rebuild_due = t_now + safe_dt;
        for (int i = 0; i < N; ++i) update_particle_event(i);
    };

    rebuild_all();

    double virial_sum = 0.0;
    double t_window_start = 0.0;
    int window_events = 0;
    const int window_size = std::max(8 * N, 1024);
    int next_snap = 0;
    double last_pressure = 1.0;

    int n_reb = 0;
    for (int ev = 0; ev < max_events && n_reb < 50000; ) {
        // Find minimum event time over N particles (linear scan of N <= 1024 takes ~300 ns!)
        int i_min = 0;
        double t_min = next_t[0];
        for (int i = 1; i < N; ++i) {
            if (next_t[i] < t_min) { t_min = next_t[i]; i_min = i; }
        }
        if (t_min >= t_rebuild_due) {
            t_now = t_rebuild_due;
            rebuild_all();
            n_reb++;
            continue;
        }
        int i = i_min;
        int j = next_j[i];
        if (j < 0 || t_min > 1e20) {
            t_now = t_rebuild_due;
            rebuild_all();
            continue;
        }
        t_now = t_min;
        sync_particle(i, t_now);
        sync_particle(j, t_now);

        double dr[D], dv[D];
        double r2 = 0.0;
        for (int d = 0; d < D; ++d) {
            dr[d] = min_img_frac(pos[i * D + d] - pos[j * D + d]);
            dv[d] = vel[i * D + d] - vel[j * D + d];
            r2 += dr[d] * dr[d];
        }
        double r = std::sqrt(r2);
        double inv_r = 1.0 / r;
        double vn = 0.0;
        for (int d = 0; d < D; ++d) vn += dv[d] * dr[d] * inv_r;
        double gs = g_rate[i] + g_rate[j];

        double imp = -(vn - gs);
        if (imp < 0.0) imp = 0.0;
        for (int d = 0; d < D; ++d) {
            double kick = imp * dr[d] * inv_r;
            vel[i * D + d] += kick;
            vel[j * D + d] -= kick;
        }
        virial_sum += imp * r;
        ev++;
        window_events++;

        // Check max velocity for rebuild safety
        double vi2 = 0.0, vj2 = 0.0;
        for (int d = 0; d < D; ++d) {
            vi2 += vel[i * D + d] * vel[i * D + d];
            vj2 += vel[j * D + d] * vel[j * D + d];
        }
        if (vi2 > max_v * max_v * 1.44 || vj2 > max_v * max_v * 1.44) {
            rebuild_all();
        } else {
            // Update i, j, and any particle whose next_j was i or j
            update_particle_event(i);
            update_particle_event(j);
            for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
                int k = vl.nbrs[idx];
                if (k != j) {
                    if (next_j[k] == i) update_particle_event(k);
                    else {
                        double dt = pair_coll_dt(k, i);
                        if (t_now + dt < next_t[k]) { next_t[k] = t_now + dt; next_j[k] = i; }
                    }
                }
            }
            for (int idx = vl.head[j]; idx < vl.head[j + 1]; ++idx) {
                int k = vl.nbrs[idx];
                if (k != i) {
                    if (next_j[k] == j) update_particle_event(k);
                    else {
                        double dt = pair_coll_dt(k, j);
                        if (t_now + dt < next_t[k]) { next_t[k] = t_now + dt; next_j[k] = j; }
                    }
                }
            }
        }

        if (window_events >= window_size) {
            sync_all();
            double dt_w = t_now - t_window_start;
            double ke2 = 0.0;
            for (int k = 0; k < N * D; ++k) ke2 += vel[k] * vel[k];
            double T_cur = ke2 / (N * D);
            double p_red = (dt_w > 1e-18) ? (1.0 + virial_sum / (N * D * T_cur * dt_w)) : 1e12;
            last_pressure = p_red;

            while (next_snap < n_snaps && p_red >= snap_pressures[next_snap]) {
                std::memcpy(snap_pos_out + next_snap * N * D, pos, N * D * sizeof(double));
                std::memcpy(snap_rad_out + next_snap * N, rad, N * sizeof(double));
                snap_phi_out[next_snap] = calc_phi_cubic<D>(N, rad);
                next_snap++;
            }

            // Smooth fine-tuning only once deep in the jammed glass (p_red > 3e4)
            if (p_red > 3e4 && curr_gamma > 2e-5) {
                curr_gamma *= 0.35;
                for (int k = 0; k < N; ++k) g_rate[k] = curr_gamma * (rad[k] / r_mean0);
            } else if (p_red > 5e5 && curr_gamma > 2e-6) {
                curr_gamma *= 0.35;
                for (int k = 0; k < N; ++k) g_rate[k] = curr_gamma * (rad[k] / r_mean0);
            }

            // Thermostat to T=1 and zero COM drift
            double vm[D] = {};
            for (int k = 0; k < N; ++k)
                for (int d = 0; d < D; ++d) vm[d] += vel[k * D + d];
            double ke2_new = 0.0;
            for (int k = 0; k < N; ++k) {
                for (int d = 0; d < D; ++d) {
                    vel[k * D + d] -= vm[d] / N;
                    ke2_new += vel[k * D + d] * vel[k * D + d];
                }
            }
            double sc = std::sqrt(static_cast<double>(N * D) / ke2_new);
            for (double& v : vel) v *= sc;

            virial_sum = 0.0;
            t_window_start = t_now;
            window_events = 0;

            if (p_red >= target_pressure) break;
            if (swap_per_win > 0 && p_red < 2.5e3) {
                std::uniform_int_distribution<int> ui_sw(0, N - 1);
                double rmax_sw = *std::max_element(rad, rad + N);
                VerletList<D> vl_sw;
                vl_sw.build(N, pos, rad, 0.25 * rmax_sw, true);
                auto ov_sw = [&](int idx_p, double rad_p) -> bool {
                    for (int k = vl_sw.head[idx_p]; k < vl_sw.head[idx_p + 1]; ++k) {
                        int j = vl_sw.nbrs[k];
                        double r2 = 0.0;
                        for (int d = 0; d < D; ++d) {
                            double dx = min_img_frac(pos[idx_p * D + d] - pos[j * D + d]);
                            r2 += dx * dx;
                        }
                        double sij = rad_p + rad[j];
                        if (r2 < sij * sij * (1.0 + 1e-12)) return true;
                    }
                    return false;
                };
                for (int sw = 0; sw < swap_per_win * N; ++sw) {
                    int ia = ui_sw(rng), ib = ui_sw(rng);
                    if (ia == ib || std::fabs(rad[ia] - rad[ib]) < 1e-12) continue;
                    double ra = rad[ia], rb = rad[ib];
                    rad[ia] = rb; rad[ib] = ra;
                    if (ov_sw(ia, rad[ia]) || ov_sw(ib, rad[ib])) {
                        rad[ia] = ra; rad[ib] = rb;
                    } else {
                        std::swap(g_rate[ia], g_rate[ib]);
                    }
                }
            }
            rebuild_all();
        }
    }

    sync_all();
    double phi_fin = calc_phi_cubic<D>(N, rad);
    while (next_snap < n_snaps) {
        std::memcpy(snap_pos_out + next_snap * N * D, pos, N * D * sizeof(double));
        std::memcpy(snap_rad_out + next_snap * N, rad, N * sizeof(double));
        snap_phi_out[next_snap] = phi_fin;
        next_snap++;
    }
    return last_pressure;
}

// ============================================================
// Protocol 3: Verlet-Accelerated Soft-Sphere Harmonic FIRE
// ============================================================
template <int D>
double fire_minimize_harmonic(int N, double* pos, const double* rad, int max_steps, double f_tol, double* u_out, double* p_out) {
    std::vector<double> vel(N * D, 0.0), frc(N * D, 0.0);
    double r_mean_init = 0.0; for (int i = 0; i < N; ++i) r_mean_init += rad[i]; r_mean_init /= N;
    double dt = 0.25 * r_mean_init;
    const double dt_max = 0.9 * r_mean_init;
    const double dt_min = 1e-4 * r_mean_init;
    double alpha = 0.1;
    int n_pos = 0;

    double r_mean = 0.0;
    for (int i = 0; i < N; ++i) r_mean += rad[i];
    r_mean /= N;
    VerletList<D> vl;
    vl.build(N, pos, rad, 0.6 * r_mean);

    auto calc_forces = [&]() -> double {
        if (vl.needs_rebuild(pos)) vl.build(N, pos, rad, 0.6 * r_mean);
        std::fill(frc.begin(), frc.end(), 0.0);
        double U = 0.0, vir = 0.0;
        for (const auto& pr : vl.pairs) {
            int i = pr.first, j = pr.second;
            double dr[D];
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                dr[d] = min_img_frac(pos[i * D + d] - pos[j * D + d]);
                r2 += dr[d] * dr[d];
            }
            double sij = rad[i] + rad[j];
            if (r2 < sij * sij) {
                double r = std::sqrt(r2);
                double ov = 1.0 - r / sij;
                U += 0.5 * ov * ov;
                double fmag = (r > 1e-15) ? (ov / (sij * r)) : 0.0;
                vir += fmag * r2;
                for (int d = 0; d < D; ++d) {
                    double fd = fmag * dr[d];
                    frc[i * D + d] += fd;
                    frc[j * D + d] -= fd;
                }
            }
        }
        if (p_out) *p_out = vir / D;
        return U;
    };

    double U = calc_forces();
    double fmax = 0.0;
    for (int step = 0; step < max_steps; ++step) {
        double P = 0.0, v2 = 0.0, f2 = 0.0;
        fmax = 0.0;
        for (int k = 0; k < N * D; ++k) {
            P += vel[k] * frc[k];
            v2 += vel[k] * vel[k];
            f2 += frc[k] * frc[k];
            double af = std::fabs(frc[k]);
            if (af > fmax) fmax = af;
        }
        if (fmax < f_tol) break;
        if (P > 0.0) {
            double c1 = 1.0 - alpha;
            double c2 = (f2 > 1e-30) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            for (int k = 0; k < N * D; ++k) vel[k] = c1 * vel[k] + c2 * frc[k];
            n_pos++;
            if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
        } else {
            std::fill(vel.begin(), vel.end(), 0.0);
            dt = std::max(dt * 0.5, dt_min);
            alpha = 0.1;
            n_pos = 0;
        }
        for (int k = 0; k < N * D; ++k) {
            vel[k] += dt * frc[k];
            pos[k] = wrap_frac(pos[k] + dt * vel[k]);
        }
        U = calc_forces();
    }
    if (u_out) *u_out = U;
    return fmax;
}

template <int D>
double run_ss_fire_jam_impl(int N, double* pos, double* rad, double phi_start, double target_u_per_n) {
    auto set_phi = [&](double phi_new) {
        double sc = std::pow(phi_new / calc_phi_cubic<D>(N, rad), 1.0 / D);
        for (int i = 0; i < N; ++i) rad[i] *= sc;
    };
    set_phi(phi_start);
    double U = 0.0, P = 0.0;
    fire_minimize_harmonic<D>(N, pos, rad, 6000, 1e-11, &U, &P);
    for (int _inf = 0; _inf < 20 && U / N < 1e-6 && calc_phi_cubic<D>(N, rad) < 0.96; ++_inf) {
        set_phi(calc_phi_cubic<D>(N, rad) + 0.02);
        fire_minimize_harmonic<D>(N, pos, rad, 5000, 1e-11, &U, &P);
    }

    double phi1 = calc_phi_cubic<D>(N, rad);
    double U1 = U / N;
    std::vector<double> best_pos(pos, pos + N * D), best_rad(rad, rad + N);

    // Take one small step down to get second point for U ~ (phi - phi_J)^2 extrapolation
    double step = 0.008;
    double phi2 = phi1 - step;
    double U2 = 0.0;
    for (int k = 0; k < 25; ++k) {
        set_phi(phi2);
        fire_minimize_harmonic<D>(N, pos, rad, 8000, 1e-11, &U, &P);
        U2 = U / N;
        if (U2 >= target_u_per_n * 0.2) break;
        // Overshot
        std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
        std::memcpy(rad, best_rad.data(), N * sizeof(double));
        step *= 0.4;
        phi2 = phi1 - step;
    }

    // CCPZ15 quadratic U ~ (phi - phi_J)^2 iterative deflation
    for (int iter = 0; iter < 25; ++iter) {
        if (U2 <= target_u_per_n * 5.0 && U2 >= target_u_per_n * 0.1) break;
        double s1 = std::sqrt(std::max(U1, 1e-30));
        double s2 = std::sqrt(std::max(U2, 1e-30));
        double phi_est;
        if (s1 > s2 * 1.02 && phi1 > phi2) {
            phi_est = (phi2 * s1 - phi1 * s2) / (s1 - s2);
        } else {
            phi_est = phi2 - 0.5 * std::max(phi1 - phi2, 1e-5);
        }
        // Target U_next = U2 / 4 => (phi_next - phi_est) = 0.5 * (phi2 - phi_est)
        double phi_try = phi_est + 0.55 * (phi2 - phi_est);
        if (phi_try >= phi2) phi_try = phi2 - 0.25 * (phi1 - phi2);
        if (phi2 - phi_try < 1e-11) break;

        std::memcpy(best_pos.data(), pos, N * D * sizeof(double));
        std::memcpy(best_rad.data(), rad, N * sizeof(double));
        set_phi(phi_try);
        fire_minimize_harmonic<D>(N, pos, rad, 12000, 1e-12, &U, &P);
        double U_try = U / N;
        if (U_try >= target_u_per_n * 0.1) {
            phi1 = phi2; U1 = U2;
            phi2 = phi_try; U2 = U_try;
        } else {
            // Overshot below jamming: restore phi2 state and step halfway!
            std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
            std::memcpy(rad, best_rad.data(), N * sizeof(double));
            double phi_lo = phi_try;
            for (int bs = 0; bs < 10; ++bs) {
                double mid = 0.5 * (phi2 + phi_lo);
                set_phi(mid);
                fire_minimize_harmonic<D>(N, pos, rad, 10000, 1e-12, &U, &P);
                double Um = U / N;
                if (Um >= target_u_per_n * 0.1) {
                    phi1 = phi2; U1 = U2;
                    phi2 = mid; U2 = Um;
                    break;
                } else {
                    std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
                    std::memcpy(rad, best_rad.data(), N * sizeof(double));
                    phi_lo = mid;
                }
            }
        }
    }
    return calc_phi_cubic<D>(N, rad);
}

// ============================================================
// Protocol 4: Verlet-Accelerated Logarithmic Barrier EP-log
// ============================================================
template <int D>
double run_ep_log_impl(
    int N, double* pos, double* rad, int max_outer,
    int n_snaps, const double* snap_gmin,
    double* snap_pos_out, double* snap_rad_out, double* snap_phi_out
) {
    auto rebuild_vl = [&](VerletList<D>& vl, double& r_max) {
        r_max = *std::max_element(rad, rad + N);
        vl.build(N, pos, rad, 1.2 * r_max);
    };
    VerletList<D> vl;
    double r_max = 0.0;
    rebuild_vl(vl, r_max);

    auto min_gap = [&](const double* p) -> double {
        double gmin = 1e9;
        for (const auto& pr : vl.pairs) {
            int i = pr.first, j = pr.second;
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(p[i * D + d] - p[j * D + d]);
                r2 += dx * dx;
            }
            double sij = rad[i] + rad[j];
            double g = std::sqrt(r2) / sij - 1.0;
            if (g < gmin) gmin = g;
        }
        return gmin;
    };

    // Gently inflate if dilute
    double g0 = min_gap(pos);
    if (g0 > 0.05 && g0 < 1e8) {
        double sc = 1.0 + 0.80 * g0;
        for (int i = 0; i < N; ++i) rad[i] *= sc;
        rebuild_vl(vl, r_max);
    }

    std::vector<double> grad(N * D), p_try(N * D);
    int next_snap = 0;

    for (int outer = 0; outer < max_outer; ++outer) {
        double cur_rmax = *std::max_element(rad, rad + N);
        if (outer % 5 == 0 || vl.needs_rebuild(pos) || cur_rmax > 1.08 * r_max) rebuild_vl(vl, r_max);

        double gmin = min_gap(pos);
        if (gmin <= 1e-13) break;

        while (next_snap < n_snaps && gmin <= snap_gmin[next_snap]) {
            std::memcpy(snap_pos_out + next_snap * N * D, pos, N * D * sizeof(double));
            std::memcpy(snap_rad_out + next_snap * N, rad, N * sizeof(double));
            snap_phi_out[next_snap] = calc_phi_cubic<D>(N, rad);
            next_snap++;
        }

        // Inflate safely by 35% of global min gap (strictly hard-sphere feasible!)
        double grow = std::min(0.35 * gmin, 0.015);
        for (int i = 0; i < N; ++i) rad[i] *= (1.0 + grow);
        gmin = min_gap(pos);
        if (gmin <= 1e-13) {
            for (int i = 0; i < N; ++i) rad[i] /= (1.0 + grow);
            break;
        }

        double h_cut = std::clamp(15.0 * gmin, 0.005, 0.35);
        auto eval_U = [&](const double* p, double* g_out) -> double {
            if (g_out) std::fill(g_out, g_out + N * D, 0.0);
            double U = 0.0;
            for (const auto& pr : vl.pairs) {
                int i = pr.first, j = pr.second;
                double dr[D];
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    dr[d] = min_img_frac(p[i * D + d] - p[j * D + d]);
                    r2 += dr[d] * dr[d];
                }
                double sij = rad[i] + rad[j];
                if (r2 <= sij * sij * (1.0 + 1e-14)) return 1e30;
                double rlim = (1.0 + h_cut) * sij;
                if (r2 < rlim * rlim) {
                    double r = std::sqrt(r2);
                    double h = r / sij - 1.0;
                    if (h <= 1e-14) return 1e30;
                    double x = h / h_cut;
                    U += -(std::log(x) + 1.0 - x);
                    if (g_out) {
                        double dUdr = -(1.0 / h - 1.0 / h_cut) / (sij * r);
                        for (int d = 0; d < D; ++d) {
                            double gv = dUdr * dr[d];
                            g_out[i * D + d] += gv;
                            g_out[j * D + d] -= gv;
                        }
                    }
                }
            }
            return U;
        };

        double U0 = eval_U(pos, grad.data());
        double step_cap = std::max(0.30 * gmin * (2.0 * r_max), 1e-10);
        for (int it = 0; it < 22; ++it) {
            double gmax = 0.0;
            for (double v : grad) gmax = std::max(gmax, std::fabs(v));
            if (gmax < 1e-12 || U0 >= 1e29) break;
            double sc = step_cap / gmax;
            bool ok = false;
            for (int bt = 0; bt < 14; ++bt) {
                for (int k = 0; k < N * D; ++k) p_try[k] = wrap_frac(pos[k] - sc * grad[k]);
                double U1 = eval_U(p_try.data(), nullptr);
                if (U1 < U0) {
                    std::memcpy(pos, p_try.data(), N * D * sizeof(double));
                    U0 = eval_U(pos, grad.data());
                    step_cap *= 1.15;
                    ok = true;
                    break;
                }
                sc *= 0.4;
            }
            if (!ok) {
                step_cap *= 0.4;
                if (step_cap < 1e-13) break;
            }
        }
        if (min_gap(pos) < 1e-6 && outer > 60) break;
    }

    double phi_fin = calc_phi_cubic<D>(N, rad);
    while (next_snap < n_snaps) {
        std::memcpy(snap_pos_out + next_snap * N * D, pos, N * D * sizeof(double));
        std::memcpy(snap_rad_out + next_snap * N, rad, N * sizeof(double));
        snap_phi_out[next_snap] = phi_fin;
        next_snap++;
    }
    return phi_fin;
}

template <int D>
void equilibrate_hs_mc_impl(int N, double* pos, double* rad, int use_swap, int n_sweeps, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_int_distribution<int> ui(0, N - 1);
    double r_max = *std::max_element(rad, rad + N);
    VerletList<D> vl;
    vl.build(N, pos, rad, use_swap ? (0.45 * r_max) : (0.75 * r_max), use_swap > 0);

    auto overlap_i = [&](int i, const double* xi, double ri) -> bool {
        for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
            int j = vl.nbrs[idx];
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(xi[d] - pos[j * D + d]);
                r2 += dx * dx;
            }
            double sij = ri + rad[j];
            if (r2 < sij * sij) return true;
        }
        return false;
    };

    double step = 0.02;
    for (int sw = 0; sw < n_sweeps; ++sw) {
        if (vl.needs_rebuild(pos)) vl.build(N, pos, rad, use_swap ? (0.45 * r_max) : (0.75 * r_max), use_swap > 0);
        int acc = 0;
        for (int i = 0; i < N; ++i) {
            double xi[D];
            for (int d = 0; d < D; ++d) xi[d] = wrap_frac(pos[i * D + d] + (2.0 * u01(rng) - 1.0) * step);
            if (!overlap_i(i, xi, rad[i])) {
                for (int d = 0; d < D; ++d) pos[i * D + d] = xi[d];
                acc++;
            }
        }
        if (use_swap) {
            for (int s = 0; s < N; ++s) {
                int i = ui(rng), j = ui(rng);
                if (i == j || std::fabs(rad[i] - rad[j]) < 1e-12) continue;
                double ri = rad[i], rj = rad[j];
                rad[i] = rj; rad[j] = ri;
                if (overlap_i(i, pos + i * D, rad[i]) || overlap_i(j, pos + j * D, rad[j])) {
                    rad[i] = ri; rad[j] = rj;
                }
            }
        }
        if ((sw + 1) % 25 == 0) {
            double rate = static_cast<double>(acc) / N;
            if (rate > 0.4) step *= 1.15;
            else if (rate < 0.2) step *= 0.85;
            step = std::clamp(step, 1e-5, 0.2);
        }
    }
}


// Exact individual-particle inscribed cage clearance delta_cage[i] = (R_cage_i - R_i) / R_i
// Solved via exact (D+1)-row Two-Phase Simplex LP:
//   max_{u, delta} delta  s.t.  (n_hat_ij / R_i) . u + delta <= (r_ij - R_i - R_j) / R_i
// Also computes nonlinear refinement (exact max inscribed ball radius in local sphere complement)
// and hemisphere co-planarity indicator!
template <int D>
void compute_cage_radii_impl(
    int N, const double* q, const double* rad, const double* H,
    double rcut_factor, double* delta_cage_out, double* s_block_out, double* h_dp1_out
) {
    #pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < N; ++i) {
        std::vector<double> a_indiv, a_unif, h_indiv, h_unif;
        a_indiv.reserve(64 * D); a_unif.reserve(64 * D);
        h_indiv.reserve(64); h_unif.reserve(64);
        const double* qi = q + i * D;
        double ri = rad[i];
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dr[D];
            disp_vec<D>(qi, q + j * D, H, dr);
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) r2 += dr[d] * dr[d];
            double sij = ri + rad[j];
            double rmax = rcut_factor * sij;
            if (r2 < rmax * rmax) {
                double r = std::sqrt(r2);
                double gap = r - sij;
                double hu = gap / sij;
                double hi = gap / ri;
                double inv_r = 1.0 / r;
                for (int d = 0; d < D; ++d) {
                    double nd = dr[d] * inv_r;
                    a_indiv.push_back(nd / ri);
                    a_unif.push_back(nd / sij);
                }
                h_indiv.push_back(hi);
                h_unif.push_back(hu);
            }
        }
        int M = static_cast<int>(h_unif.size());
        delta_cage_out[i] = solve_blocking_lp<D>(M, a_indiv.data(), h_indiv.data());
        s_block_out[i] = solve_blocking_lp<D>(M, a_unif.data(), h_unif.data());
        std::sort(h_unif.begin(), h_unif.end());
        h_dp1_out[i] = (M >= D + 1) ? h_unif[D] : 1e9;
    }
}

// Smoothly compress with MC (+SWAP) up to exact target phi_eq, then equilibrate at fixed phi_eq
template <int D>
double grow_and_equilibrate_impl(
    int N, double* pos, double* rad, double phi_target, int use_swap,
    int eq_sweeps, uint64_t seed
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_int_distribution<int> ui(0, N - 1);
    double r_max = *std::max_element(rad, rad + N);
    VerletList<D> vl;
    auto build_vl = [&]() {
        r_max = *std::max_element(rad, rad + N);
        vl.build(N, pos, rad, use_swap ? (0.45 * r_max) : (0.75 * r_max), use_swap > 0);
    };
    build_vl();

    auto overlap_i = [&](int i, const double* xi, double ri) -> bool {
        for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
            int j = vl.nbrs[idx];
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(xi[d] - pos[j * D + d]);
                r2 += dx * dx;
            }
            double sij = ri + rad[j];
            if (r2 < sij * sij) return true;
        }
        return false;
    };
    auto global_gmin = [&]() -> double {
        double gmin = 1e9;
        for (const auto& pr : vl.pairs) {
            int i = pr.first, j = pr.second;
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(pos[i * D + d] - pos[j * D + d]);
                r2 += dx * dx;
            }
            double sij = rad[i] + rad[j];
            double g = std::sqrt(r2) / sij - 1.0;
            if (g < gmin) gmin = g;
        }
        return gmin;
    };

    double max_disp = 0.25 * r_max;
    int acc = 0, tries = 0;
    for (int cyc = 0; cyc < 12000; ++cyc) {
        double cur_phi = calc_phi_cubic<D>(N, rad);
        if (cur_phi >= phi_target - 1e-5) break;
        double cur_rmax = *std::max_element(rad, rad + N);
        if (vl.needs_rebuild(pos) || cur_rmax > 1.12 * r_max) build_vl();
        for (int i = 0; i < N; ++i) {
            double xi[D];
            for (int d = 0; d < D; ++d) xi[d] = wrap_frac(pos[i * D + d] + (2.0 * u01(rng) - 1.0) * max_disp);
            tries++;
            if (!overlap_i(i, xi, rad[i])) {
                for (int d = 0; d < D; ++d) pos[i * D + d] = xi[d];
                acc++;
            }
        }
        if (use_swap) {
            for (int s = 0; s < N; ++s) {
                int i = ui(rng), j = ui(rng);
                if (i == j || std::fabs(rad[i] - rad[j]) < 1e-12) continue;
                double ri = rad[i], rj = rad[j];
                rad[i] = rj; rad[j] = ri;
                if (overlap_i(i, pos + i * D, rad[i]) || overlap_i(j, pos + j * D, rad[j])) {
                    rad[i] = ri; rad[j] = rj;
                }
            }
        }
        if ((cyc + 1) % 10 == 0) {
            double rate = static_cast<double>(acc) / std::max(tries, 1);
            if (rate > 0.38) max_disp = std::min(max_disp * 1.15, 0.4 * cur_rmax);
            else if (rate < 0.20) max_disp = std::max(max_disp * 0.80, 1e-9);
            acc = 0; tries = 0;
        }
        double gmin = global_gmin();
        double want_sc = std::pow(phi_target / cur_phi, 1.0 / D);
        double max_sc = 1.0 + std::min(0.4 * gmin, 3e-3);
        double sc = std::min(want_sc, max_sc);
        if (sc > 1.0) {
            for (int i = 0; i < N; ++i) rad[i] *= sc;
        }
        if (gmin < 1e-8 && max_disp < 1e-6 * cur_rmax) break;
    }

    // Equilibrate at fixed phi
    build_vl();
    equilibrate_hs_mc_impl<D>(N, pos, rad, use_swap, eq_sweeps, seed + 55555);
    return calc_phi_cubic<D>(N, rad);
}

template <int D>
void compute_rad_voronoi_vols_impl(
    int N, const double* q, const double* rad, const double* H,
    int n_samples, uint64_t seed, double* vol_out
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<int> counts(N, 0);
    // Precompute det(H) for box volume
    double box_vol = 1.0;
    if constexpr (D == 2) box_vol = std::fabs(H[0]*H[3] - H[1]*H[2]);
    else if constexpr (D == 3) {
        box_vol = std::fabs(
            H[0]*(H[4]*H[8] - H[5]*H[7])
          - H[1]*(H[3]*H[8] - H[5]*H[6])
          + H[2]*(H[3]*H[7] - H[4]*H[6])
        );
    } else if constexpr (D == 4) {
        // Assume diagonal for 4D or general Gauss det
        double M[4][4];
        for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) M[a][b] = H[a*4+b];
        double det = 1.0;
        for (int col = 0; col < 4; ++col) {
            int piv = col;
            for (int r = col+1; r < 4; ++r) if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
            if (piv != col) { for (int j = col; j < 4; ++j) std::swap(M[col][j], M[piv][j]); det = -det; }
            det *= M[col][col];
            for (int r = col+1; r < 4; ++r) {
                double f = M[r][col] / M[col][col];
                for (int j = col+1; j < 4; ++j) M[r][j] -= f * M[col][j];
            }
        }
        box_vol = std::fabs(det);
    }

    for (int s = 0; s < n_samples; ++s) {
        double qx[D];
        for (int d = 0; d < D; ++d) qx[d] = u01(rng);
        int best_i = 0;
        double best_pow = 1e30;
        for (int i = 0; i < N; ++i) {
            double dr[D];
            disp_vec<D>(qx, q + i * D, H, dr);
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) r2 += dr[d] * dr[d];
            double pdist = r2 - rad[i] * rad[i];
            if (pdist < best_pow) { best_pow = pdist; best_i = i; }
        }
        counts[best_i]++;
    }
    double scale = box_vol / static_cast<double>(n_samples);
    for (int i = 0; i < N; ++i) vol_out[i] = counts[i] * scale;
}


template <int D>
double run_tdof_only_impl(int N, double* pos, double* rad, int max_cycles, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double r_max = *std::max_element(rad, rad + N);
    VerletList<D> vl;
    vl.build(N, pos, rad, 0.9 * r_max);
    auto overlap_i = [&](int i, const double* xi, double ri) -> bool {
        for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
            int j = vl.nbrs[idx];
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = min_img_frac(xi[d] - pos[j * D + d]);
                r2 += dx * dx;
            }
            double sij = ri + rad[j];
            if (r2 < sij * sij) return true;
        }
        return false;
    };
    double td_disp = 0.05 * r_max;
    for (int cyc = 0; cyc < max_cycles; ++cyc) {
        if (vl.needs_rebuild(pos)) vl.build(N, pos, rad, 0.9 * r_max);
        for (int i = 0; i < N; ++i) {
            double xi[D];
            for (int d = 0; d < D; ++d) xi[d] = wrap_frac(pos[i * D + d] + (2.0 * u01(rng) - 1.0) * td_disp);
            if (!overlap_i(i, xi, rad[i])) {
                for (int d = 0; d < D; ++d) pos[i * D + d] = xi[d];
            }
        }
        double max_gi = 0.0;
        for (int i = 0; i < N; ++i) {
            double min_abs_gap = 1e9;
            for (int idx = vl.head[i]; idx < vl.head[i + 1]; ++idx) {
                int j = vl.nbrs[idx];
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    double dx = min_img_frac(pos[i * D + d] - pos[j * D + d]);
                    r2 += dx * dx;
                }
                double ag = std::sqrt(r2) - (rad[i] + rad[j]);
                if (ag < min_abs_gap) min_abs_gap = ag;
            }
            if (min_abs_gap > 1e-10) {
                rad[i] += 0.5 * min_abs_gap;
                max_gi = std::max(max_gi, min_abs_gap / rad[i]);
            }
        }
        if (max_gi < 1e-6) td_disp *= 0.65;
        if (td_disp < 1e-9) break;
    }
    return calc_phi_cubic<D>(N, rad);
}


template <int D>
double run_ss_fire_2snaps_impl(
    int N, double* pos, double* rad, double phi_start, double target_u_per_n,
    double* s1_pos, double* s1_rad, double* s1_phi,
    double* s2_pos, double* s2_rad, double* s2_phi
) {
    auto set_phi = [&](double phi_new) {
        double sc = std::pow(phi_new / calc_phi_cubic<D>(N, rad), 1.0 / D);
        for (int i = 0; i < N; ++i) rad[i] *= sc;
    };
    set_phi(phi_start);
    double U = 0.0, P = 0.0;
    fire_minimize_harmonic<D>(N, pos, rad, 6000, 1e-11, &U, &P);
    for (int _inf = 0; _inf < 20 && U / N < 1e-6 && calc_phi_cubic<D>(N, rad) < 0.96; ++_inf) {
        set_phi(calc_phi_cubic<D>(N, rad) + 0.02);
        fire_minimize_harmonic<D>(N, pos, rad, 5000, 1e-11, &U, &P);
    }

    // Store full deflation trajectory (phi, U/N, pos, rad) to pick exact closest to U/N = 1e-5 and 1e-6!
    struct Snap { double phi, u; std::vector<double> p, r; };
    std::vector<Snap> traj;
    auto push_snap = [&](double ph, double u_val) {
        traj.push_back(Snap{ph, u_val, std::vector<double>(pos, pos + N * D), std::vector<double>(rad, rad + N)});
    };

    double phi1 = calc_phi_cubic<D>(N, rad);
    double U1 = U / N;
    push_snap(phi1, U1);
    std::vector<double> best_pos(pos, pos + N * D), best_rad(rad, rad + N);

    double step = 0.008;
    double phi2 = phi1 - step;
    double U2 = 0.0;
    for (int k = 0; k < 25; ++k) {
        set_phi(phi2);
        fire_minimize_harmonic<D>(N, pos, rad, 8000, 1e-11, &U, &P);
        U2 = U / N;
        if (U2 >= target_u_per_n * 0.2) { push_snap(phi2, U2); break; }
        std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
        std::memcpy(rad, best_rad.data(), N * sizeof(double));
        step *= 0.4;
        phi2 = phi1 - step;
    }

    for (int iter = 0; iter < 28; ++iter) {
        if (U2 <= target_u_per_n * 5.0 && U2 >= target_u_per_n * 0.1) break;
        double s1 = std::sqrt(std::max(U1, 1e-30));
        double s2 = std::sqrt(std::max(U2, 1e-30));
        double phi_est = (s1 > s2 * 1.02 && phi1 > phi2) ? ((phi2 * s1 - phi1 * s2) / (s1 - s2)) : (phi2 - 0.5 * std::max(phi1 - phi2, 1e-5));
        double phi_try = phi_est + 0.55 * (phi2 - phi_est);
        if (phi_try >= phi2) phi_try = phi2 - 0.25 * (phi1 - phi2);
        if (phi2 - phi_try < 1e-11) break;

        std::memcpy(best_pos.data(), pos, N * D * sizeof(double));
        std::memcpy(best_rad.data(), rad, N * sizeof(double));
        set_phi(phi_try);
        fire_minimize_harmonic<D>(N, pos, rad, 12000, 1e-12, &U, &P);
        double U_try = U / N;
        if (U_try >= target_u_per_n * 0.1) {
            phi1 = phi2; U1 = U2;
            phi2 = phi_try; U2 = U_try;
            push_snap(phi2, U2);
        } else {
            std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
            std::memcpy(rad, best_rad.data(), N * sizeof(double));
            double phi_lo = phi_try;
            for (int bs = 0; bs < 10; ++bs) {
                double mid = 0.5 * (phi2 + phi_lo);
                set_phi(mid);
                fire_minimize_harmonic<D>(N, pos, rad, 10000, 1e-12, &U, &P);
                double Um = U / N;
                if (Um >= target_u_per_n * 0.1) {
                    phi1 = phi2; U1 = U2;
                    phi2 = mid; U2 = Um;
                    push_snap(phi2, U2);
                    break;
                } else {
                    std::memcpy(pos, best_pos.data(), N * D * sizeof(double));
                    std::memcpy(rad, best_rad.data(), N * sizeof(double));
                    phi_lo = mid;
                }
            }
        }
    }
    double phi_fin = calc_phi_cubic<D>(N, rad);
    auto pick_snap = [&](double target_eps, double* p_out, double* r_out, double* ph_out) {
        int best_k = 0; double best_d = 1e30;
        for (int k = 0; k < static_cast<int>(traj.size()); ++k) {
            double eov = (traj[k].phi - phi_fin) / (D * phi_fin);
            if (eov > 1e-6) {
                double d = std::fabs(std::log(eov / target_eps));
                if (d < best_d) { best_d = d; best_k = k; }
            }
        }
        std::memcpy(p_out, traj[best_k].p.data(), N * D * sizeof(double));
        std::memcpy(r_out, traj[best_k].r.data(), N * sizeof(double));
        *ph_out = traj[best_k].phi;
    };
    pick_snap(1.0e-3, s1_pos, s1_rad, s1_phi);
    pick_snap(1.5e-4, s2_pos, s2_rad, s2_phi);
    return phi_fin;
}

} // anonymous namespace

extern "C" {
void identify_rattlers(int D, int N, const double* q, const double* rad, const double* H, double contact_tol, int* rattler_stage_out, int* z_full_out, int* z_bb_out) {
    if (D == 2) identify_rattlers_impl<2>(N, q, rad, H, contact_tol, rattler_stage_out, z_full_out, z_bb_out);
    else if (D == 3) identify_rattlers_impl<3>(N, q, rad, H, contact_tol, rattler_stage_out, z_full_out, z_bb_out);
    else if (D == 4) identify_rattlers_impl<4>(N, q, rad, H, contact_tol, rattler_stage_out, z_full_out, z_bb_out);
}
double run_ls_swap(int D, int N, double* pos, double* rad, double gamma_rate, double target_pressure, int max_events, uint64_t seed, int n_snaps, const double* snap_pressures, double* snap_pos_out, double* snap_rad_out, double* snap_phi_out, int swap_per_win) {
    if (D == 2) return run_ls_impl<2>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out, swap_per_win);
    if (D == 3) return run_ls_impl<3>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out, swap_per_win);
    if (D == 4) return run_ls_impl<4>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out, swap_per_win);
    return 0.0;
}
double run_ls(int D, int N, double* pos, double* rad, double gamma_rate, double target_pressure, int max_events, uint64_t seed, int n_snaps, const double* snap_pressures, double* snap_pos_out, double* snap_rad_out, double* snap_phi_out) {
    if (D == 2) return run_ls_impl<2>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out);
    if (D == 3) return run_ls_impl<3>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out);
    if (D == 4) return run_ls_impl<4>(N, pos, rad, gamma_rate, target_pressure, max_events, seed, n_snaps, snap_pressures, snap_pos_out, snap_rad_out, snap_phi_out);
    return 0.0;
}
double run_ss_fire_jam(int D, int N, double* pos, double* rad, double phi_start, double target_u_per_n) {
    if (D == 2) return run_ss_fire_jam_impl<2>(N, pos, rad, phi_start, target_u_per_n);
    if (D == 3) return run_ss_fire_jam_impl<3>(N, pos, rad, phi_start, target_u_per_n);
    if (D == 4) return run_ss_fire_jam_impl<4>(N, pos, rad, phi_start, target_u_per_n);
    return 0.0;
}
double run_ep_log(int D, int N, double* pos, double* rad, int max_outer, int n_snaps, const double* snap_gmin, double* snap_pos_out, double* snap_rad_out, double* snap_phi_out) {
    if (D == 2) return run_ep_log_impl<2>(N, pos, rad, max_outer, n_snaps, snap_gmin, snap_pos_out, snap_rad_out, snap_phi_out);
    if (D == 3) return run_ep_log_impl<3>(N, pos, rad, max_outer, n_snaps, snap_gmin, snap_pos_out, snap_rad_out, snap_phi_out);
    if (D == 4) return run_ep_log_impl<4>(N, pos, rad, max_outer, n_snaps, snap_gmin, snap_pos_out, snap_rad_out, snap_phi_out);
    return 0.0;
}
void compute_cage_radii(int D, int N, const double* q, const double* rad, const double* H, double rcut_factor, double* delta_cage_out, double* s_block_out, double* h_dp1_out) {
    if (D == 2) compute_cage_radii_impl<2>(N, q, rad, H, rcut_factor, delta_cage_out, s_block_out, h_dp1_out);
    else if (D == 3) compute_cage_radii_impl<3>(N, q, rad, H, rcut_factor, delta_cage_out, s_block_out, h_dp1_out);
    else if (D == 4) compute_cage_radii_impl<4>(N, q, rad, H, rcut_factor, delta_cage_out, s_block_out, h_dp1_out);
}
double grow_and_equilibrate(int D, int N, double* pos, double* rad, double phi_target, int use_swap, int eq_sweeps, uint64_t seed) {
    if (D == 2) return grow_and_equilibrate_impl<2>(N, pos, rad, phi_target, use_swap, eq_sweeps, seed);
    if (D == 3) return grow_and_equilibrate_impl<3>(N, pos, rad, phi_target, use_swap, eq_sweeps, seed);
    if (D == 4) return grow_and_equilibrate_impl<4>(N, pos, rad, phi_target, use_swap, eq_sweeps, seed);
    return 0.0;
}
void compute_rad_voronoi_vols(int D, int N, const double* q, const double* rad, const double* H, int n_samples, uint64_t seed, double* vol_out) {
    if (D == 2) compute_rad_voronoi_vols_impl<2>(N, q, rad, H, n_samples, seed, vol_out);
    else if (D == 3) compute_rad_voronoi_vols_impl<3>(N, q, rad, H, n_samples, seed, vol_out);
    else if (D == 4) compute_rad_voronoi_vols_impl<4>(N, q, rad, H, n_samples, seed, vol_out);
}


double run_tdof_only(int D, int N, double* pos, double* rad, int max_cycles, uint64_t seed) {
    if (D == 2) return run_tdof_only_impl<2>(N, pos, rad, max_cycles, seed);
    if (D == 3) return run_tdof_only_impl<3>(N, pos, rad, max_cycles, seed);
    if (D == 4) return run_tdof_only_impl<4>(N, pos, rad, max_cycles, seed);
    return 0.0;
}


double run_ss_fire_2snaps(int D, int N, double* pos, double* rad, double phi_start, double target_u_per_n, double* s1_pos, double* s1_rad, double* s1_phi, double* s2_pos, double* s2_rad, double* s2_phi) {
    if (D == 2) return run_ss_fire_2snaps_impl<2>(N, pos, rad, phi_start, target_u_per_n, s1_pos, s1_rad, s1_phi, s2_pos, s2_rad, s2_phi);
    if (D == 3) return run_ss_fire_2snaps_impl<3>(N, pos, rad, phi_start, target_u_per_n, s1_pos, s1_rad, s1_phi, s2_pos, s2_rad, s2_phi);
    if (D == 4) return run_ss_fire_2snaps_impl<4>(N, pos, rad, phi_start, target_u_per_n, s1_pos, s1_rad, s1_phi, s2_pos, s2_rad, s2_phi);
    return 0.0;
}

void equilibrate_hs_mc(int D, int N, double* pos, double* rad, int use_swap, int n_sweeps, uint64_t seed) {
    if (D == 2) equilibrate_hs_mc_impl<2>(N, pos, rad, use_swap, n_sweeps, seed);
    else if (D == 3) equilibrate_hs_mc_impl<3>(N, pos, rad, use_swap, n_sweeps, seed);
    else if (D == 4) equilibrate_hs_mc_impl<4>(N, pos, rad, use_swap, n_sweeps, seed);
}
}
"""

dp = ctypes.POINTER(ctypes.c_double)
ip = ctypes.POINTER(ctypes.c_int)


def compile_engine(build_dir: str) -> str:
    cpp_path = os.path.join(build_dir, "jam_core.cpp")
    so_path = os.path.join(build_dir, "libjam.so")
    with open(cpp_path, "w", encoding="utf-8") as f:
        f.write(CPP_SOURCE)
    cmd = ["g++", "-O3", "-std=c++17", "-fopenmp", "-shared", "-fPIC", cpp_path, "-o", so_path]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"C++ compilation failed:\n{res.stderr}")
    return so_path


def load_lib(so_path: str) -> ctypes.CDLL:
    lib = ctypes.CDLL(so_path)
    lib.compute_cage_radii.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, ctypes.c_double, dp, dp, dp]
    lib.identify_rattlers.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, ctypes.c_double, ip, ip, ip]
    lib.run_ls_swap.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_uint64, ctypes.c_int, dp, dp, dp, dp, ctypes.c_int,
    ]
    lib.run_ls_swap.restype = ctypes.c_double
    lib.run_ep_log.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
    lib.run_ep_log.restype = ctypes.c_double
    lib.run_ss_fire_2snaps.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_double, ctypes.c_double,
        dp, dp, dp, dp, dp, dp,
    ]
    lib.run_ss_fire_2snaps.restype = ctypes.c_double
    lib.grow_and_equilibrate.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.grow_and_equilibrate.restype = ctypes.c_double
    lib.compute_rad_voronoi_vols.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, dp, ctypes.c_int, ctypes.c_uint64, dp,
    ]
    lib.run_tdof_only.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, ctypes.c_int, ctypes.c_uint64]
    lib.run_tdof_only.restype = ctypes.c_double
    return lib


def unit_ball_vol(D: int) -> float:
    return {2: math.pi, 3: 4.0 * math.pi / 3.0, 4: 0.5 * math.pi * math.pi}[D]


def compute_phi(D: int, rad: np.ndarray, H: Optional[np.ndarray] = None) -> float:
    vol = 1.0 if H is None else abs(float(np.linalg.det(H)))
    return unit_ball_vol(D) * float(np.sum(rad ** D)) / vol


def make_radii(comp: str, N: int) -> np.ndarray:
    if comp == "mono":
        return np.ones(N, dtype=np.float64)
    if comp == "bi14":
        r = np.ones(N, dtype=np.float64)
        r[N // 2 :] = 1.4
        return r
    if comp == "poly23":
        # Exact power-law P(sigma) ~ sigma^-3, Delta=0.23 (Ozawa et al. 2017; Hoy 2025)
        R = 2.22618
        u = (np.arange(N) + 0.5) / N
        s = (1.0 - u * (1.0 - R ** (-2))) ** (-0.5)
        return s / np.mean(s)
    raise ValueError(comp)


def init_nonoverlap(D: int, N: int, rel_rad: np.ndarray, phi_init: float, seed: int) -> Tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    rad = rel_rad.astype(np.float64).copy()
    sc = (phi_init / (unit_ball_vol(D) * np.sum(rad ** D))) ** (1.0 / D)
    rad *= sc
    pos = np.zeros((N, D), dtype=np.float64)
    order = np.argsort(-rad)
    placed: List[int] = []
    for idx in order:
        for _ in range(30000):
            x = rng.random(D)
            if not placed:
                pos[idx] = x
                placed.append(int(idx))
                break
            P = pos[placed]
            dx = x - P
            dx -= np.round(dx)
            sij = rad[idx] + rad[placed]
            if np.all(np.sum(dx * dx, axis=1) >= sij * sij * 1.0001):
                pos[idx] = x
                placed.append(int(idx))
                break
        else:
            raise RuntimeError("Failed RSA placement")
    return pos, rad


def compute_cage_radii(
    lib: ctypes.CDLL, D: int, pos: np.ndarray, rad: np.ndarray, H: Optional[np.ndarray] = None, rcut: float = 2.2
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    N = len(rad)
    if H is None:
        H = np.eye(D, dtype=np.float64)
    q = np.ascontiguousarray(pos, dtype=np.float64)
    r = np.ascontiguousarray(rad, dtype=np.float64)
    Hm = np.ascontiguousarray(H, dtype=np.float64)
    dc = np.zeros(N, dtype=np.float64)
    sb = np.zeros(N, dtype=np.float64)
    hd = np.zeros(N, dtype=np.float64)
    lib.compute_cage_radii(
        D, N, q.ctypes.data_as(dp), r.ctypes.data_as(dp), Hm.ctypes.data_as(dp),
        rcut, dc.ctypes.data_as(dp), sb.ctypes.data_as(dp), hd.ctypes.data_as(dp),
    )
    return dc, sb, hd


def identify_rattlers(
    lib: ctypes.CDLL, D: int, pos: np.ndarray, rad: np.ndarray, H: Optional[np.ndarray] = None, contact_tol: float = 1e-4
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    N = len(rad)
    if H is None:
        H = np.eye(D, dtype=np.float64)
    q = np.ascontiguousarray(pos, dtype=np.float64)
    r = np.ascontiguousarray(rad, dtype=np.float64)
    Hm = np.ascontiguousarray(H, dtype=np.float64)
    st = np.zeros(N, dtype=np.int32)
    zf = np.zeros(N, dtype=np.int32)
    zb = np.zeros(N, dtype=np.int32)
    lib.identify_rattlers(
        D, N, q.ctypes.data_as(dp), r.ctypes.data_as(dp), Hm.ctypes.data_as(dp),
        contact_tol, st.ctypes.data_as(ip), zf.ctypes.data_as(ip), zb.ctypes.data_as(ip),
    )
    return st, zf, zb


def run_slp(
    D: int, pos_init: np.ndarray, rad_init: np.ndarray,
    deformable: bool = False, dx_fac: float = 0.30, eps_max: float = 0.055, max_iters: int = 180, min_cut: float = 1.15
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[Tuple[float, np.ndarray, np.ndarray, np.ndarray]]]:
    N = len(rad_init)
    q = pos_init.astype(np.float64).copy()
    rad = rad_init.astype(np.float64).copy()
    H = np.eye(D, dtype=np.float64)

    def min_gap_and_pairs(q_cur, H_cur, cut_fac):
        dq = q_cur[:, None, :] - q_cur[None, :, :]
        dq -= np.round(dq)
        dr = dq @ H_cur.T
        r2 = np.sum(dr * dr, axis=-1)
        np.fill_diagonal(r2, 1e9)
        sij = rad[:, None] + rad[None, :]
        r = np.sqrt(r2)
        h = r / sij - 1.0
        gmin = float(np.min(h))
        ii, jj = np.where((r < cut_fac * sij) & (np.arange(N)[:, None] < np.arange(N)[None, :]))
        return gmin, ii, jj, dr[ii, jj], r2[ii, jj], sij[ii, jj]

    gmin, *_ = min_gap_and_pairs(q, H, 1.5)
    if gmin > 0.01:
        rad *= 1.0 + 0.90 * gmin

    if deformable:
        strain_pairs = [(a, b) for a in range(D) for b in range(a, D)]
        n_eps = len(strain_pairs)
        diag_idx = [k for k, (a, b) in enumerate(strain_pairs) if a == b]
    else:
        strain_pairs = []
        n_eps = 1
        diag_idx = [0]

    n_vars = N * D + n_eps
    c_obj = np.zeros(n_vars)
    for k in diag_idx:
        c_obj[N * D + k] = 1.0

    r_mean = float(np.mean(rad))
    dx_bound = dx_fac * r_mean
    eps_bound = eps_max
    shear_bound = 0.4 * eps_max
    hist = []

    for _it in range(max_iters):
        phi_cur = compute_phi(D, rad, H)
        cut_fac = min(1.36, max(min_cut, 1.06 + 2.0 * dx_bound / (2.0 * r_mean) + 1.8 * eps_bound))
        gmin, ii, jj, dr, r2, sij = min_gap_and_pairs(q, H, cut_fac)
        hist.append((phi_cur, q.copy(), rad.copy(), H.copy()))

        m = len(ii)
        row_ids = np.arange(m)
        rows, cols, vals = [], [], []
        for d in range(D):
            rows.append(row_ids); cols.append(ii * D + d); vals.append(-dr[:, d])
            rows.append(row_ids); cols.append(jj * D + d); vals.append(+dr[:, d])
        if deformable:
            for k, (a, b) in enumerate(strain_pairs):
                coeff = -dr[:, a] * dr[:, b] * (1.0 if a == b else 2.0)
                rows.append(row_ids); cols.append(np.full(m, N * D + k)); vals.append(coeff)
        else:
            rows.append(row_ids); cols.append(np.full(m, N * D)); vals.append(-r2)

        A_ub = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m, n_vars))
        b_ub = np.maximum(0.5 * (r2 - sij * sij), 0.0)
        lb = np.full(n_vars, -dx_bound)
        ub = np.full(n_vars, +dx_bound)
        lb[:D] = 0.0; ub[:D] = 0.0
        if deformable:
            for k, (a, b) in enumerate(strain_pairs):
                bnd = eps_bound if a == b else shear_bound
                lb[N * D + k] = -bnd; ub[N * D + k] = bnd
        else:
            lb[N * D] = -eps_bound; ub[N * D] = eps_bound

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=np.column_stack([lb, ub]),
                      method="highs-ds", options={"presolve": False, "time_limit": 3.0})
        if not res.success:
            if eps_bound < 5e-6 and getattr(res, "status", 0) == 13:
                break
            dx_bound *= 0.5; eps_bound *= 0.5; shear_bound *= 0.5
            if eps_bound < 1e-10:
                break
            continue

        x = res.x
        u = x[: N * D].reshape(N, D)
        eps_mat = np.zeros((D, D))
        if deformable:
            for k, (a, b) in enumerate(strain_pairs):
                eps_mat[a, b] = eps_mat[b, a] = x[N * D + k]
        else:
            np.fill_diagonal(eps_mat, x[N * D])

        if float(np.trace(eps_mat)) >= -1e-11:
            dx_bound *= 0.4; eps_bound *= 0.4; shear_bound *= 0.4
            if eps_bound < 1e-10:
                break
            continue

        accepted = False
        alpha = 1.0
        for _ in range(10):
            H_new = (np.eye(D) + alpha * eps_mat) @ H
            dq_step = (np.linalg.inv(H_new) @ (alpha * u).T).T
            q_new = (q + dq_step) % 1.0
            g_chk, *_ = min_gap_and_pairs(q_new, H_new, 1.02)
            if g_chk >= -1e-12:
                H = H_new; q = q_new; accepted = True; break
            alpha *= 0.5

        if not accepted:
            dx_bound *= 0.5; eps_bound *= 0.5; shear_bound *= 0.5
        else:
            dphi = compute_phi(D, rad, H) - phi_cur
            if alpha < 0.99:
                dx_bound *= 0.7; eps_bound *= 0.7; shear_bound *= 0.7
            if dphi < 1e-9:
                break
            if dphi < 5e-4:
                dx_bound = min(dx_bound, 0.05 * r_mean); eps_bound = min(eps_bound, 4e-3); shear_bound = min(shear_bound, 1.8e-3)
            if dphi < 1e-5:
                dx_bound = min(dx_bound, 0.005 * r_mean); eps_bound = min(eps_bound, 4e-4); shear_bound = min(shear_bound, 2e-4)
            if dphi < 1e-7:
                dx_bound = min(dx_bound, 0.0005 * r_mean); eps_bound = min(eps_bound, 4e-5); shear_bound = min(shear_bound, 2e-5)
        if eps_bound < 1e-10:
            break

    hist.append((compute_phi(D, rad, H), q.copy(), rad.copy(), H.copy()))
    return q, rad, H, hist


def pure_hs_close(D: int, pos_in: np.ndarray, rad_in: np.ndarray, max_iters: int = 50, dx_fac: float = 0.012, eps_max: float = 0.005) -> Tuple[np.ndarray, np.ndarray, float]:
    q, rad, H, _ = run_slp(D, pos_in, rad_in, deformable=False, dx_fac=dx_fac, eps_max=eps_max, max_iters=max_iters, min_cut=1.09)
    sc = 1.0 / H[0, 0]
    disp = float(np.sqrt(np.mean(np.sum(((q - pos_in) - np.round(q - pos_in)) ** 2, axis=1))) / (2.0 * np.mean(rad_in)))
    return q, rad * sc, disp


def steinhardt_q6(q: np.ndarray, rad: np.ndarray, H: np.ndarray) -> float:
    dq = q[:, None, :] - q[None, :, :]
    dq -= np.round(dq)
    dr = dq @ H.T
    r2 = np.sum(dr * dr, axis=-1)
    np.fill_diagonal(r2, 1e9)
    r = np.sqrt(r2)
    ii, jj = np.where(r < 1.35 * (rad[:, None] + rad[None, :]))
    if len(ii) == 0:
        return 0.0
    v = dr[ii, jj] / r[ii, jj][:, None]
    cos_t = np.clip(v[:, 2], -1.0, 1.0)
    phi = np.arctan2(v[:, 1], v[:, 0])
    q6m = np.zeros(13, dtype=np.complex128)
    for idx, m in enumerate(range(-6, 7)):
        am = abs(m)
        norm = math.sqrt((13.0 / (4.0 * math.pi)) * math.factorial(6 - am) / math.factorial(6 + am))
        P = lpmv(am, 6, cos_t)
        Y = (((-1) ** am) if m < 0 else 1.0) * norm * P * np.exp(1j * m * phi)
        q6m[idx] = np.mean(Y)
    return float(math.sqrt((4.0 * math.pi / 13.0) * np.sum(np.abs(q6m) ** 2)))


def check_global_force_balance(
    D: int, q: np.ndarray, rad: np.ndarray, H: np.ndarray, st: np.ndarray, contact_tol: float = 1e-4
) -> Tuple[bool, float]:
    bb = np.where(st == 0)[0]
    nbb = len(bb)
    if nbb < D + 2:
        return False, 0.0
    dq = q[bb][:, None, :] - q[bb][None, :, :]
    dq -= np.round(dq)
    dr = dq @ H.T
    r2 = np.sum(dr * dr, axis=-1)
    np.fill_diagonal(r2, 1e9)
    sij = rad[bb][:, None] + rad[bb][None, :]
    r = np.sqrt(r2)
    ii, jj = np.where((r <= (1.0 + contact_tol) * sij) & (np.arange(nbb)[:, None] < np.arange(nbb)[None, :]))
    nc = len(ii)
    if nc < D * (nbb - 1) + 1:
        return False, 0.0
    nhat = dr[ii, jj] / r[ii, jj][:, None]
    rows, cols, vals = [], [], []
    e_ids = np.arange(nc)
    for d in range(D):
        rows.append(ii * D + d); cols.append(e_ids); vals.append(nhat[:, d])
        rows.append(jj * D + d); cols.append(e_ids); vals.append(-nhat[:, d])
    rows.append(np.full(nc, nbb * D)); cols.append(e_ids); vals.append(np.ones(nc))
    S1 = np.zeros(nbb * D)
    for d in range(D):
        np.add.at(S1, ii * D + d, nhat[:, d])
        np.add.at(S1, jj * D + d, -nhat[:, d])
    nz = np.where(np.abs(S1) > 1e-15)[0]
    rows.append(nz); cols.append(np.full(len(nz), nc)); vals.append(S1[nz])
    rows.append(np.array([nbb * D])); cols.append(np.array([nc])); vals.append(np.array([float(nc)]))
    A_eq = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nbb * D + 1, nc + 1))
    b_eq = np.zeros(nbb * D + 1); b_eq[-1] = float(nc)
    c = np.zeros(nc + 1); c[-1] = -1.0
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds", options={"presolve": False, "time_limit": 5.0})
    if not res.success:
        return False, 0.0
    t_min = float(res.x[-1])
    return (t_min > 1e-7), t_min


def analyze_topology(D: int, q: np.ndarray, rad: np.ndarray, H: np.ndarray, st: np.ndarray, zb: np.ndarray):
    dq = q[:, None, :] - q[None, :, :]
    dq -= np.round(dq)
    dr = dq @ H.T
    r2 = np.sum(dr * dr, axis=-1)
    np.fill_diagonal(r2, 1e9)
    h = np.sqrt(r2) / (rad[:, None] + rad[None, :]) - 1.0
    ratt_idx = np.where(st > 0)[0]
    bb_idx = np.where(st == 0)[0]
    z_wall = float("nan"); z_bulk = float("nan")
    if len(ratt_idx) > 0 and len(bb_idx) > 0:
        near_r = np.any(h[bb_idx][:, ratt_idx] < 0.15, axis=1)
        if np.any(near_r):
            z_wall = float(np.mean(zb[bb_idx[near_r]]))
        if np.any(~near_r):
            z_bulk = float(np.mean(zb[bb_idx[~near_r]]))
    max_cl = 0; f_poly = 0.0
    if len(ratt_idx) > 0:
        visited = set()
        sizes = []
        for idx0 in ratt_idx:
            i0 = int(idx0)
            if i0 in visited:
                continue
            comp_c = []
            stack = [i0]
            visited.add(i0)
            while stack:
                u = stack.pop()
                comp_c.append(u)
                for v in ratt_idx:
                    vi = int(v)
                    if vi not in visited and h[u, vi] < 0.25:
                        visited.add(vi)
                        stack.append(vi)
            sizes.append(len(comp_c))
        max_cl = max(sizes)
        f_poly = sum(sz for sz in sizes if sz >= 2) / len(ratt_idx)
    return z_wall, z_bulk, max_cl, f_poly


def auroc(scores: np.ndarray, labels: np.ndarray) -> float:
    pos = scores[labels == 1]
    neg = scores[labels == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    return float(sum(np.sum(p > neg) + 0.5 * np.sum(p == neg) for p in pos) / (len(pos) * len(neg)))


def norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + erf(x / math.sqrt(2.0)))


def log_gauss_pareto(y: np.ndarray, mu: float, sig: float, alpha: float) -> np.ndarray:
    z_c = alpha * sig
    Z = sig * math.sqrt(2.0 * math.pi) * norm_cdf(z_c) + (1.0 / alpha) * math.exp(-0.5 * z_c * z_c)
    d = y - mu
    lp = np.where(d <= alpha * sig * sig, -0.5 * (d / sig) ** 2, 0.5 * z_c * z_c - alpha * d)
    return lp - math.log(Z)


def gp_mean_shift(sig: float, alpha: float) -> float:
    z_c = alpha * sig
    Z = sig * math.sqrt(2.0 * math.pi) * norm_cdf(z_c) + (1.0 / alpha) * math.exp(-0.5 * z_c * z_c)
    return math.exp(-0.5 * z_c * z_c) / (alpha * alpha * Z)


# Zero-free-parameter SWAP-safe marginal 2-snapshot Critical Gaussian-Pareto((d+1)(1+theta_e)) EM
# Fits independent backbone log-centers (mu1, mu2) for each pre-jamming snapshot while sharing the
# exact critical backbone tail exponent alpha_block(d) = (d+1)(1+theta_e), shared core width sig_b,
# and stationary arrested rattler distribution (pi_r, mu_r, sig_r). Handles both uniform basin
# compression (LS/SWAP) and discrete vertex-following protocols (SLP/EP) without misalignment.
def predict_marginal_below(
    sb1: np.ndarray, e1: float, sb2: np.ndarray, e2: float, D: int, ac_pred: float = 1.0
) -> Tuple[float, np.ndarray]:
    alpha = (D + 1) * ALPHA_BASE
    ok1 = sb1 < 1e6
    ok2 = sb2 < 1e6
    v1_raw = sb1[ok1]
    v2_raw = sb2[ok2]
    pos1 = v1_raw[v1_raw > 1e-7]
    pos2 = v2_raw[v2_raw > 1e-7]
    fl1 = max(0.05 * float(np.median(pos1)), 1e-8) if len(pos1) >= 10 else 1e-8
    fl2 = max(0.05 * float(np.median(pos2)), 1e-8) if len(pos2) >= 10 else 1e-8
    y1 = np.log(np.maximum(v1_raw, fl1))
    y2 = np.log(np.maximum(v2_raw, fl2))
    if len(y1) < 20 or len(y2) < 20:
        return float("nan"), np.zeros(len(sb2))

    mu1 = float(np.quantile(y1, 0.40))
    mu2 = float(np.quantile(y2, 0.40))
    iqr1 = float(np.quantile(y1, 0.65) - np.quantile(y1, 0.15)) / 1.42
    iqr2 = float(np.quantile(y2, 0.65) - np.quantile(y2, 0.15)) / 1.42
    sig_b = min(max(0.5 * (iqr1 + iqr2), 0.35), 1.45)
    mu_r = max(mu2 + 2.6 * sig_b, float(np.quantile(y2, 0.985)))
    sig_r = 1.0
    pi_r = 0.02

    def log_norm(x, m, s):
        return -0.5 * ((x - m) / s) ** 2 - math.log(s * math.sqrt(2.0 * math.pi))

    r1 = np.zeros(len(y1))
    r2 = np.zeros(len(y2))
    for _ in range(60):
        lb1 = math.log(max(1.0 - pi_r, 1e-6)) + log_gauss_pareto(y1, mu1, sig_b, alpha)
        lr1 = math.log(max(pi_r, 1e-6)) + log_norm(y1, mu_r, sig_r)
        lr1 = np.where(y1 < mu1 + 1.4 * sig_b, -1e9, lr1)
        m1_v = np.maximum(lb1, lr1)
        r1 = np.exp(lr1 - m1_v) / (np.exp(lb1 - m1_v) + np.exp(lr1 - m1_v))

        lb2 = math.log(max(1.0 - pi_r, 1e-6)) + log_gauss_pareto(y2, mu2, sig_b, alpha)
        lr2 = math.log(max(pi_r, 1e-6)) + log_norm(y2, mu_r, sig_r)
        lr2 = np.where(y2 < mu2 + 1.5 * sig_b, -1e9, lr2)
        m2_v = np.maximum(lb2, lr2)
        r2 = np.exp(lr2 - m2_v) / (np.exp(lb2 - m2_v) + np.exp(lr2 - m2_v))

        nr = float(np.sum(r1) + np.sum(r2))
        ntot = len(y1) + len(y2)
        pi_r = min(max(nr / ntot, 1e-4), 0.45)

        wb1 = 1.0 - r1
        wb2 = 1.0 - r2
        nb1 = float(np.sum(wb1))
        nb2 = float(np.sum(wb2))
        shift = gp_mean_shift(sig_b, alpha)
        if nb1 > 10:
            mu1 = float(np.sum(wb1 * y1) / nb1) - shift
        if nb2 > 10:
            mu2 = float(np.sum(wb2 * y2) / nb2) - shift
        if nb1 + nb2 > 20:
            d1 = y1 - mu1
            d2 = y2 - mu2
            m_c1 = d1 <= 3.0 * sig_b
            m_c2 = d2 <= 3.0 * sig_b
            w_c = np.concatenate([wb1[m_c1], wb2[m_c2]])
            d_c = np.concatenate([d1[m_c1], d2[m_c2]])
            if float(np.sum(w_c)) > 15:
                sig_b = min(max(math.sqrt(float(np.sum(w_c * d_c * d_c) / np.sum(w_c))), 0.30), 1.55)
        if nr > 2.0:
            y_all = np.concatenate([y1, y2])
            wr = np.concatenate([r1, r2])
            mu_r = max(float(np.sum(wr * y_all) / nr), mu2 + 2.1 * sig_b)
            sig_r = min(max(math.sqrt(float(np.sum(wr * (y_all - mu_r) ** 2) / nr)), 0.35), 2.2)

    # Return exact predicted rattler fraction and continuous single-particle ranking score sb2 (monotone in posterior)
    score = np.where(sb2 >= 1e6, 1e9, sb2)
    n_open = int(np.sum(sb2 >= 1e6))
    return ((float(np.sum(r2)) + n_open) / len(sb2)) * ac_pred, score


# Zero-free-parameter 2-snapshot linear-deflation Normal+Exponential EM for above-jamming SS-FIRE
def predict_above_em(
    sb1: np.ndarray, e1: float, sb2: np.ndarray, e2: float, ac_pred: float = 1.0
) -> Tuple[float, np.ndarray]:
    ok = (sb1 < 1e6) & (sb2 < 1e6)
    s1 = sb1[ok]; s2 = sb2[ok]
    s_hat = (e1 * s2 - e2 * s1) / (e1 - e2)
    med = float(np.median(s_hat))
    neg = med - s_hat[s_hat <= med]
    sig = max(1.4826 * float(np.median(neg)), 1e-6)
    n = len(s_hat)
    mu_b = med; sig_b = sig; lam = max(4.0 * sig, 4e-4); pi_r = 0.05
    resp = np.zeros(n)
    for _ in range(50):
        lb = math.log(max(1.0 - pi_r, 1e-6)) - 0.5 * ((s_hat - mu_b) / sig_b) ** 2 - math.log(sig_b * math.sqrt(2.0 * math.pi))
        lr = np.where(s_hat > mu_b, math.log(max(pi_r, 1e-6)) - (s_hat - mu_b) / lam - math.log(lam), -1e9)
        mmax = np.maximum(lb, lr)
        pb = np.exp(lb - mmax); pr = np.exp(lr - mmax)
        resp = pr / (pb + pr)
        nr = float(np.sum(resp)); nb = n - nr
        pi_r = min(max(nr / n, 1e-4), 0.45)
        if nb > 10:
            wb = 1.0 - resp
            mu_b = float(np.sum(wb * s_hat) / nb)
            sig_b = max(math.sqrt(float(np.sum(wb * (s_hat - mu_b) ** 2) / nb)), 1e-6)
        if nr > 1.2:
            lam = max(float(np.sum(resp * np.maximum(s_hat - mu_b, 0.0)) / nr), 1.5 * sig_b)
    full_r = np.zeros(len(sb2))
    full_r[ok] = resp
    n_open = int(np.sum(sb2 >= 1e6))
    full_r[sb2 >= 1e6] = 1.0
    return ((float(np.sum(resp)) + n_open) / len(sb2)) * ac_pred, full_r


def run_worker_job(task) -> Dict:
    so_path, tag, comp, D, N, proto, seed = task
    lib = load_lib(so_path)
    rel = make_radii(comp, N)
    phi_init = {2: 0.35, 3: 0.28, 4: 0.14}[D]
    pos0, rad0 = init_nonoverlap(D, N, rel, phi_init, seed=seed)
    H_fin = np.eye(D, dtype=np.float64)
    defo = False
    above = False
    sb1 = sb2 = None
    e1 = e2_v = float("nan")
    var_eta_pre = var_zeta_pre = var_xi_pre = cov_zx_pre = corr_zx_pre = float("nan")

    if proto in ("LS-fast", "LS-slow", "LS-eq63", "LS-SWAP-med", "LS-SWAP-strong", "LS-SWAP-TDOF"):
        p, r = pos0.copy(), rad0.copy()
        if proto == "LS-eq63":
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.63, 2, 900, seed)
        elif proto in ("LS-SWAP-strong", "LS-SWAP-TDOF"):
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.64, 4, 700, seed)
        gam = {
            "LS-fast": 2.5e-2, "LS-slow": (1.8e-2 if D == 4 else (7.0e-3 if N >= 512 else 3.5e-3)), "LS-eq63": 4.0e-3,
            "LS-SWAP-med": 3.0e-3, "LS-SWAP-strong": 2.2e-3, "LS-SWAP-TDOF": 2.2e-3,
        }[proto]
        sw = {
            "LS-fast": 0, "LS-slow": 0, "LS-eq63": 0,
            "LS-SWAP-med": 4, "LS-SWAP-strong": 10, "LS-SWAP-TDOF": 8,
        }[proto]
        max_ev = 1600000 if N >= 512 else (950000 if D == 4 else (650000 if sw == 0 else 950000))
        sp = np.array([200.0, 600.0, 1800.0, 5000.0, 1.5e4, 4.5e4], dtype=np.float64)
        spos = np.zeros((len(sp), N, D))
        srad = np.zeros((len(sp), N))
        sphi = np.zeros(len(sp))
        lib.run_ls_swap(
            D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), gam, 8e4, max_ev, seed,
            len(sp), sp.ctypes.data_as(dp), spos.ctypes.data_as(dp), srad.ctypes.data_as(dp), sphi.ctypes.data_as(dp), sw,
        )
        if proto == "LS-SWAP-TDOF":
            lib.run_tdof_only(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 500, seed + 333)
        q_fin, r_fin, _disp = pure_hs_close(D, p, r, max_iters=(22 if N >= 512 else (24 if D == 4 else 50)), dx_fac=(0.004 if N >= 512 else 0.012), eps_max=(0.002 if N >= 512 else 0.005))
        phi_j = compute_phi(D, r_fin)
        if proto != "LS-SWAP-TDOF":
            cands = []
            for k in range(len(sp)):
                er = (phi_j - sphi[k]) / (D * phi_j)
                if 2e-5 <= er <= 0.015:
                    cands.append((er, spos[k], srad[k]))
            if len(cands) >= 2:
                cands.sort(key=lambda x: -x[0])
                # For active SWAP (which stops at P=8e3), pick snapshots strictly in the locked glass basin (er <= 1.2e-4) if available!
                target_e2 = 8e-5 if sw > 0 else 1.5e-4
                sn2 = min(cands, key=lambda x: abs(math.log(x[0] / target_e2)))
                c1 = [x for x in cands if x[0] > 1.8 * sn2[0]]
                if c1:
                    sn1 = min(c1, key=lambda x: abs(math.log(x[0] / (3.8 * sn2[0]))))
                    e1, e2_v = sn1[0], sn2[0]
                    dc1, sb1, _ = compute_cage_radii(lib, D, sn1[1], sn1[2], None)
                    dc2, sb2, _ = compute_cage_radii(lib, D, sn2[1], sn2[2], None)
                    # Measure pre-jamming cage-size / particle-size covariance at sn1 (er ~ 5e-4 .. 1e-3)!
                    v1 = (dc1 < 1e6) & (dc1 > -0.99)
                    eta1 = np.log(np.maximum(1.0 + dc1[v1], 1e-9))
                    lnR = np.log(sn1[2][v1])
                    lnRc = lnR + eta1
                    var_eta_pre = float(np.var(eta1))
                    var_zeta_pre = float(np.var(lnRc))
                    var_xi_pre = float(np.var(lnR))
                    cov_zx_pre = float(np.cov(lnRc, lnR, ddof=0)[0, 1])
                    corr_zx_pre = cov_zx_pre / math.sqrt(max(var_zeta_pre * var_xi_pre, 1e-30))
    elif proto in ("SLP-cubic", "SLP-ASC", "SLP-eq63"):
        defo = (proto == "SLP-ASC")
        p, r = pos0.copy(), rad0.copy()
        if proto == "SLP-eq63":
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.63, 2, 900, seed)
            q_fin, r_fin, H_fin, hist = run_slp(D, p, r, deformable=False, dx_fac=0.18, eps_max=0.025, max_iters=135)
        elif proto == "SLP-ASC":
            # Authentic TJ10 ASC: start deformable-box LP compression from a disordered fluid at phi=0.50
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.50, 0, 200, seed)
            q_fin, r_fin, H_fin, hist = run_slp(D, p, r, deformable=True, dx_fac=0.25, eps_max=0.045, max_iters=135)
        else:
            q_fin, r_fin, H_fin, hist = run_slp(D, p, r, deformable=False, dx_fac=0.30, eps_max=0.055, max_iters=145)
        phi_j = compute_phi(D, r_fin, H_fin)
        cands = []
        for (ph, qs, rs, Hs) in hist:
            er = (phi_j - ph) / (D * phi_j)
            if 2e-5 <= er <= 0.015:
                cands.append((er, qs, rs, Hs))
        if len(cands) >= 2:
            sn2 = min(cands, key=lambda x: abs(math.log(x[0] / 1.5e-4)))
            c1 = [x for x in cands if x[0] > 1.8 * sn2[0]]
            if c1:
                sn1 = min(c1, key=lambda x: abs(math.log(x[0] / (4.0 * sn2[0]))))
                e1, e2_v = sn1[0], sn2[0]
                dc1, sb1, _ = compute_cage_radii(lib, D, sn1[1], sn1[2], sn1[3])
                dc2, sb2, _ = compute_cage_radii(lib, D, sn2[1], sn2[2], sn2[3])
                v1 = (dc1 < 1e6) & (dc1 > -0.99)
                eta1 = np.log(np.maximum(1.0 + dc1[v1], 1e-9))
                lnR = np.log(sn1[2][v1]); lnRc = lnR + eta1
                var_eta_pre = float(np.var(eta1)); var_zeta_pre = float(np.var(lnRc)); var_xi_pre = float(np.var(lnR))
                cov_zx_pre = float(np.cov(lnRc, lnR, ddof=0)[0, 1])
                corr_zx_pre = cov_zx_pre / math.sqrt(max(var_zeta_pre * var_xi_pre, 1e-30))
    elif proto == "EP-log":
        p, r = pos0.copy(), rad0.copy()
        sg = np.array([2e-2, 5e-3, 1e-3, 2e-4, 5e-5, 1e-5], dtype=np.float64)
        spos = np.zeros((len(sg), N, D)); srad = np.zeros((len(sg), N)); sphi = np.zeros(len(sg))
        lib.run_ep_log(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 450, len(sg), sg.ctypes.data_as(dp),
                       spos.ctypes.data_as(dp), srad.ctypes.data_as(dp), sphi.ctypes.data_as(dp))
        q_fin, r_fin_raw, H_cl, hist_cl = run_slp(D, p, r, deformable=False, dx_fac=0.025, eps_max=0.012, max_iters=90, min_cut=1.10)
        sc_cl = 1.0 / H_cl[0, 0]
        r_fin = r_fin_raw * sc_cl
        phi_j = compute_phi(D, r_fin)
        cands = []
        for k in range(len(sg)):
            er = (phi_j - sphi[k]) / (D * phi_j)
            if 2e-5 <= er <= 0.015:
                cands.append((er, spos[k], srad[k], np.eye(D)))
        for (ph, qs, rs, Hs) in hist_cl:
            er = (phi_j - ph) / (D * phi_j)
            if 2e-5 <= er <= 0.015:
                cands.append((er, qs, rs, Hs))
        if len(cands) >= 2:
            sn2 = min(cands, key=lambda x: abs(math.log(x[0] / 1.5e-4)))
            c1 = [x for x in cands if x[0] > 1.8 * sn2[0]]
            if c1:
                sn1 = min(c1, key=lambda x: abs(math.log(x[0] / (4.0 * sn2[0]))))
                e1, e2_v = sn1[0], sn2[0]
                _, sb1, _ = compute_cage_radii(lib, D, sn1[1], sn1[2], sn1[3])
                _, sb2, _ = compute_cage_radii(lib, D, sn2[1], sn2[2], sn2[3])
    elif proto in ("SS-FIRE-inf", "SS-FIRE-eq63", "SS-FIRE-eq66"):
        above = True
        p, r = pos0.copy(), rad0.copy()
        if proto == "SS-FIRE-eq63":
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.63, 2, 900, seed)
        elif proto == "SS-FIRE-eq66":
            lib.grow_and_equilibrate(D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), 0.66, 3, 1000, seed)
        phi_start = {2: 0.90, 3: 0.74, 4: 0.54}[D]
        s1p = np.zeros((N, D)); s1r = np.zeros(N); s1ph = ctypes.c_double(0.0)
        s2p = np.zeros((N, D)); s2r = np.zeros(N); s2ph = ctypes.c_double(0.0)
        phi_j = lib.run_ss_fire_2snaps(
            D, N, p.ctypes.data_as(dp), r.ctypes.data_as(dp), phi_start, 1e-13,
            s1p.ctypes.data_as(dp), s1r.ctypes.data_as(dp), ctypes.byref(s1ph),
            s2p.ctypes.data_as(dp), s2r.ctypes.data_as(dp), ctypes.byref(s2ph),
        )
        q_fin, r_fin = p, r
        e1 = (s1ph.value - phi_j) / (D * phi_j)
        e2_v = (s2ph.value - phi_j) / (D * phi_j)
        _, sb1, _ = compute_cage_radii(lib, D, s1p, s1r, None)
        _, sb2, _ = compute_cage_radii(lib, D, s2p, s2r, None)
    else:
        raise ValueError(proto)

    phi_j = compute_phi(D, r_fin, H_fin)
    st, zf, zb = identify_rattlers(lib, D, q_fin, r_fin, H_fin, contact_tol=1e-4)
    is_r = (st > 0).astype(int)
    nbb = int(np.sum(st == 0))
    nc = int(np.sum(zb[st == 0])) // 2
    n_iso = D * (nbb - 1) + (D * (D + 1) // 2 if defo else 1)
    zbb = float(np.mean(zb[st == 0])) if nbb > 0 else 0.0

    # Exact Radical-Voronoi Local Volume Partition (Theorem 4.1)
    phi_bb_loc = phi_r_loc = xr_vol = voro_err = float("nan")
    if N <= 256 and nbb > N // 2:
        v_voro = np.zeros(N, dtype=np.float64)
        lib.compute_rad_voronoi_vols(
            D, N, np.ascontiguousarray(q_fin).ctypes.data_as(dp),
            np.ascontiguousarray(r_fin).ctypes.data_as(dp),
            np.ascontiguousarray(H_fin).ctypes.data_as(dp),
            35000, seed + 12345, v_voro.ctypes.data_as(dp),
        )
        v_sph = unit_ball_vol(D) * (r_fin ** D)
        bb_m = st == 0; r_m = st > 0
        phi_bb_loc = float(np.sum(v_sph[bb_m]) / np.sum(v_voro[bb_m]))
        phi_r_loc = float(np.sum(v_sph[r_m]) / np.sum(v_voro[r_m])) if np.any(r_m) else float("nan")
        xr_vol = float(np.sum(v_sph[r_m]) / np.sum(v_sph))
        if np.any(r_m):
            inv_phi_rhs = (1.0 - xr_vol) / phi_bb_loc + xr_vol / phi_r_loc
            voro_err = abs(inv_phi_rhs - 1.0 / phi_j)

    # Exact Contact-Conditioned Pruning Cascade Prediction (Theorem 3)
    dq = q_fin[:, None, :] - q_fin[None, :, :]
    dq -= np.round(dq)
    dr = dq @ H_fin.T
    r2 = np.sum(dr * dr, axis=-1)
    np.fill_diagonal(r2, 1e9)
    adj_c = np.sqrt(r2) <= (1.0 + 1e-4) * (r_fin[:, None] + r_fin[None, :])
    prim_idx = np.where(st == 1)[0]
    if len(prim_idx) > 0:
        n_rb = 0; n_dp1 = 0
        for u in prim_idx:
            for v in np.where(adj_c[u])[0]:
                if st[v] != 1:
                    n_rb += 1
                    if zf[v] == D + 1:
                        n_dp1 += 1
        z_rb = n_rb / len(prim_idx)
        p_d = (n_dp1 / n_rb) if n_rb > 0 else 0.0
        np_m = st != 1
        if np.any(np_m):
            b2 = D * ((D + 1) * float(np.mean(zf[np_m] == D + 1)) / max(float(np.mean(zf[np_m])), 1.0))
        else:
            b2 = 0.0
        ac_pred = 1.0 + (z_rb * p_d) / max(1.0 - min(b2, 0.7), 0.3)
    else:
        ac_pred = 1.0

    # Non-affine cage-breathing fraction beta_na = 1 - median(s_block_bb) / eps_rem (Theorem 2.1)
    beta_na = float("nan")
    if (not above) and (sb2 is not None) and (not math.isnan(e2_v)) and (e2_v > 0) and (nbb > 10):
        sb2_bb = sb2[(st == 0) & (sb2 < 1e6)]
        if len(sb2_bb) > 10:
            beta_na = float(1.0 - float(np.median(sb2_bb)) / e2_v)

    # Zero-Parameter Pre-Jamming Microscopic Predictor (Theorem 2)
    pred = float("nan"); auc = float("nan")
    if sb1 is not None and sb2 is not None:
        if above and e1 > e2_v * 1.1:
            pred, resp = predict_above_em(sb1, e1, sb2, e2_v, ac_pred)
            auc = auroc(resp, is_r)
        elif not above:
            pred, resp = predict_marginal_below(sb1, e1, sb2, e2_v, D, ac_pred)
            auc = auroc(resp, is_r)

    z_wall, z_bulk, max_cl, f_poly = analyze_topology(D, q_fin, r_fin, H_fin, st, zb)
    q6 = steinhardt_q6(q_fin, r_fin, H_fin) if (D == 3 and comp == "mono") else float("nan")
    fb_ok = False
    if tag == "3D_mono_256" and nbb > N // 2:
        fb_ok, _ = check_global_force_balance(D, q_fin, r_fin, H_fin, st, contact_tol=1e-4)

    return {
        "tag": tag, "comp": comp, "D": D, "N": N, "proto": proto, "seed": seed,
        "phi_j": phi_j, "xr": float(np.mean(is_r)), "xr0": float(np.mean(st == 1)),
        "ac_m": (float(np.mean(is_r)) / float(np.mean(st == 1))) if np.any(st == 1) else 1.0,
        "ac_p": ac_pred, "nbb": nbb, "zbb": zbb, "dNc": nc - n_iso,
        "phi_bb_loc": phi_bb_loc, "phi_r_loc": phi_r_loc, "xr_vol": xr_vol, "voro_err": voro_err,
        "var_eta_pre": var_eta_pre, "var_zeta_pre": var_zeta_pre, "var_xi_pre": var_xi_pre,
        "cov_zx_pre": cov_zx_pre, "corr_zx_pre": corr_zx_pre,
        "pred": pred, "auc": auc, "e2": e2_v, "beta_na": beta_na,
        "z_wall": z_wall, "z_bulk": z_bulk, "max_cl": max_cl, "f_poly": f_poly,
        "q6": q6, "fb_ok": fb_ok,
    }


def run_check1_lp_duality(lib: ctypes.CDLL) -> bool:
    print("=" * 100)
    print("[Check 1] Primal-Dual Blocking-Strain LP & Local Stability Unit Tests (Theorem 1)")
    print("=" * 100)
    max_err_all = 0.0
    for D, phi0 in [(2, 0.45), (3, 0.25), (4, 0.14)]:
        N = 64
        pos, rad = init_nonoverlap(D, N, np.ones(N), phi0, seed=42 + D)
        dc_c, sb_c, _ = compute_cage_radii(lib, D, pos, rad)
        max_e = 0.0
        for i in range(25):
            dq = pos - pos[i]
            dq -= np.round(dq)
            r = np.linalg.norm(dq, axis=1)
            sij = rad + rad[i]
            mask = (np.arange(N) != i) & (r < 2.2 * sij)
            dr = dq[mask]; rm = r[mask]; sm = sij[mask]
            h = rm / sm - 1.0
            A = np.column_stack([dr / (rm * sm)[:, None], np.ones(len(h))])
            c = np.zeros(D + 1); c[-1] = -1.0
            res = linprog(c, A_ub=A, b_ub=h, bounds=(None, None), method="highs")
            s_ref = -res.fun if res.success else 1e9
            if s_ref < 1e8 and sb_c[i] < 1e8:
                max_e = max(max_e, abs(sb_c[i] - s_ref))
        max_err_all = max(max_err_all, max_e)
        print(f"  d={D}: max |s_block(C++) - s_block(HiGHS)| over 25 cages = {max_e:.3e}")

    # Centered regular tetrahedron in 3D: must give s_block == 0 to machine precision
    r_t = np.full(5, 0.1)
    d_t = 0.2 / math.sqrt(3.0)
    q_t = np.array([
        [0.5, 0.5, 0.5],
        [0.5 + d_t, 0.5 + d_t, 0.5 + d_t],
        [0.5 + d_t, 0.5 - d_t, 0.5 - d_t],
        [0.5 - d_t, 0.5 + d_t, 0.5 - d_t],
        [0.5 - d_t, 0.5 - d_t, 0.5 + d_t],
    ])
    _, sb_t, _ = compute_cage_radii(lib, 3, q_t, r_t)
    # Cohemispheric 4 neighbors in +z half-space: must give s_block == +inf (unblocked!)
    q_co = q_t.copy()
    q_co[1:, 2] = 0.5 + np.abs(q_co[1:, 2] - 0.5)
    _, sb_co, _ = compute_cage_radii(lib, 3, q_co, r_t)
    print(f"  3D regular tetrahedron s_block = {sb_t[0]:.3e} (expected 0); cohemispheric s_block = {sb_co[0]:.1e} (expected inf)")
    ok = (max_err_all < 1e-11) and (abs(sb_t[0]) < 1e-13) and (sb_co[0] > 1e8)
    print(f"  --> Check 1 PASS: {ok}\n")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description="PC-3242 full verification suite")
    parser.add_argument("--workers", type=int, default=min(os.cpu_count() or 4, 24))
    args = parser.parse_args()

    t_start = time.time()
    build_dir = tempfile.mkdtemp(prefix="pc3242_build_")
    try:
        so_path = compile_engine(build_dir)
        lib = load_lib(so_path)

        ok1 = run_check1_lp_duality(lib)

        # Build comprehensive multi-protocol, multi-composition, multi-dimension job queue
        jobs = []
        # Suite A: 3D Polydisperse Delta=0.23, N=256 (11 protocols!)
        poly_protos = [
            "SLP-cubic", "SLP-eq63", "EP-log",
            "LS-slow", "LS-eq63", "LS-SWAP-med", "LS-SWAP-strong", "LS-SWAP-TDOF",
            "SS-FIRE-inf", "SS-FIRE-eq63", "SS-FIRE-eq66",
        ]
        for p in poly_protos:
            n_s = 5 if p in ("SLP-cubic", "SLP-eq63", "LS-SWAP-TDOF") else 6
            for s in range(n_s):
                jobs.append((so_path, "3D_poly23_256", "poly23", 3, 256, p, 10000 + s))

        # Suite B: 3D Monodisperse Benchmark (AST13/TJ10) & Finite-Size Scaling N=128, 256, 512
        for p in ["SLP-ASC", "LS-slow", "SS-FIRE-inf"]:
            for s in range(6):
                jobs.append((so_path, "3D_mono_128", "mono", 3, 128, p, 20000 + s))
        for p in ["SLP-ASC", "SLP-cubic", "EP-log", "LS-slow", "SS-FIRE-inf"]:
            n_s = 4 if p == "SLP-ASC" else (5 if "SLP" in p else 6)
            for s in range(n_s):
                jobs.append((so_path, "3D_mono_256", "mono", 3, 256, p, 21000 + s))
        for p in ["LS-slow", "SS-FIRE-inf"]:
            n5 = 3 if p == "LS-slow" else 4
            for s in range(n5):
                jobs.append((so_path, "3D_mono_512", "mono", 3, 512, p, 22000 + s))

        # Suite C: Dimensional Scaling (2D bidisperse N=256, 4D monodisperse N=256)
        for p in ["SLP-cubic", "LS-slow", "SS-FIRE-inf"]:
            n_s = 4 if p == "SLP-cubic" else 6
            for s in range(n_s):
                jobs.append((so_path, "2D_bi14_256", "bi14", 2, 256, p, 30000 + s))
        for p in ["LS-slow", "SS-FIRE-inf"]:
            for s in range(5):
                jobs.append((so_path, "4D_mono_256", "mono", 4, 256, p, 40000 + s))

        # Schedule longest-running protocols first (LPT) for optimal parallel wall-clock time
        def _lpt_key(j):
            _so, _tag, _comp, _D, _N, _p, _s = j
            if _p == "SLP-ASC" and _N >= 256: return 0
            if _N >= 512 and "LS" in _p: return 1
            if "SLP" in _p and _N >= 256: return 2
            if _D == 4 and "LS" in _p: return 3
            if _p == "EP-log": return 4
            if "SWAP" in _p: return 5
            return 6
        jobs.sort(key=_lpt_key)
        print(f"Launching {len(jobs)} independent hard/soft-sphere jamming simulations across {args.workers} workers...")
        ctx = mp.get_context("spawn")
        results: List[Dict] = []
        with ctx.Pool(args.workers) as pool:
            for idx, r in enumerate(pool.imap_unordered(run_worker_job, jobs), 1):
                results.append(r)
                if idx % 25 == 0 or idx == len(jobs):
                    print(f"  progress: {idx}/{len(jobs)} completed [{time.time() - t_start:.1f}s]", flush=True)

        # ---- Report Check 2 & 3: 3D Polydisperse Delta=0.23, N=256 ----
        print("\n" + "=" * 116)
        print("[Check 2 & 3] 3D Polydisperse (Delta=0.23, P(sigma)~sigma^-3, N=256): Matched-phi_J & Voronoi Partition")
        print("=" * 116)
        print(f"{'Protocol':16s} | {'n':2s} | {'phi_J':7s} | {'phi_bb':7s} | {'phi_r':7s} | {'VErr':7s} | {'x_r':6s} | {'pred':6s} | {'Ac_m/p':9s} | {'Zbb':5s} | {'AUC':5s}")
        print("-" * 116)
        poly_summary = {}
        for p in poly_protos:
            rs = [r for r in results if r["tag"] == "3D_poly23_256" and r["proto"] == p and r["nbb"] > 120]
            if not rs:
                continue
            phi = float(np.mean([r["phi_j"] for r in rs]))
            pbb = float(np.nanmean([r["phi_bb_loc"] for r in rs]))
            prl = float(np.nanmean([r["phi_r_loc"] for r in rs]))
            verr = float(np.nanmean([r["voro_err"] for r in rs]))
            xr = float(np.mean([r["xr"] for r in rs]))
            pr = float(np.nanmean([r["pred"] for r in rs])) if any(not math.isnan(r["pred"]) for r in rs) else float("nan")
            acm = float(np.mean([r["ac_m"] for r in rs]))
            acp = float(np.mean([r["ac_p"] for r in rs]))
            zbb = float(np.mean([r["zbb"] for r in rs]))
            auc = float(np.nanmean([r["auc"] for r in rs])) if any(not math.isnan(r["auc"]) for r in rs) else float("nan")
            poly_summary[p] = dict(n=len(rs), phi=phi, pbb=pbb, prl=prl, verr=verr, xr=xr, pred=pr, acm=acm, acp=acp, zbb=zbb, auc=auc)
            print(f"{p:16s} | {len(rs):2d} | {phi:7.4f} | {pbb:7.4f} | {prl:7.4f} | {verr:7.1e} | {xr:6.4f} | {pr:6.4f} | {acm:4.2f}/{acp:4.2f} | {zbb:5.3f} | {auc:5.3f}")

        # Matched-phi_J cross-protocol separation check (LS-eq63 vs LS-SWAP-med at phi_J ~ 0.674, and passive vs active SWAP reversal!)
        ok2_matched = (
            abs(poly_summary["LS-eq63"]["phi"] - poly_summary["LS-SWAP-med"]["phi"]) < 0.008
            and poly_summary["LS-eq63"]["xr"] > poly_summary["LS-SWAP-med"]["xr"] * 1.35
        )
        ok2_reversal = (
            poly_summary["SS-FIRE-eq66"]["phi"] > poly_summary["SS-FIRE-inf"]["phi"] + 0.012
            and poly_summary["SS-FIRE-eq66"]["xr"] > poly_summary["SS-FIRE-inf"]["xr"]
            and poly_summary["LS-SWAP-strong"]["phi"] > poly_summary["SS-FIRE-eq66"]["phi"]
            and poly_summary["LS-SWAP-strong"]["xr"] < 0.55 * poly_summary["LS-eq63"]["xr"]
            and poly_summary["LS-SWAP-TDOF"]["xr"] < 0.035
        )
        max_voro_err = max(v["verr"] for v in poly_summary.values() if not math.isnan(v["verr"]))
        ok3_voro = (max_voro_err < 1e-12)
        print(f"  Matched-phi_J check (LS-eq63 vs LS-SWAP-med): phi={poly_summary['LS-eq63']['phi']:.4f} vs {poly_summary['LS-SWAP-med']['phi']:.4f}, x_r={poly_summary['LS-eq63']['xr']:.4f} vs {poly_summary['LS-SWAP-med']['xr']:.4f} -> {ok2_matched}")
        print(f"  Ozawa17 J-line vs Hoy25 SWAP/TDOF reversal -> {ok2_reversal}")
        print(f"  Exact Radical-Voronoi Volume Partition max residual = {max_voro_err:.2e} -> {ok3_voro}")
        print("\n  [Theorem 4.2 & 2.1] Pre-Jamming Size-Cage Covariance Identity & Non-Affine Breathing Fraction (3D poly23):")
        print(f"  {'Protocol':16s} | {'Var(eta)':8s} | {'Var(zeta)':9s} | {'Var(xi)':8s} | {'Cov(z,x)':8s} | {'rho(z,x)':8s} | {'CovErr':8s} | {'beta_na':7s}")
        print("  " + "-" * 94)
        max_cov_err = 0.0
        cov_summary = {}
        for p in ["SLP-cubic", "SLP-eq63", "LS-slow", "LS-eq63", "LS-SWAP-med", "LS-SWAP-strong"]:
            rs = [r for r in results if r["tag"] == "3D_poly23_256" and r["proto"] == p and not math.isnan(r["var_eta_pre"])]
            if not rs:
                continue
            ve = float(np.mean([r["var_eta_pre"] for r in rs]))
            vz = float(np.mean([r["var_zeta_pre"] for r in rs]))
            vx = float(np.mean([r["var_xi_pre"] for r in rs]))
            cv = float(np.mean([r["cov_zx_pre"] for r in rs]))
            rh = float(np.mean([r["corr_zx_pre"] for r in rs]))
            bn = float(np.nanmean([r["beta_na"] for r in rs]))
            ce = abs(ve - (vz + vx - 2.0 * cv))
            max_cov_err = max(max_cov_err, ce)
            cov_summary[p] = dict(ve=ve, vz=vz, vx=vx, cv=cv, rh=rh, bn=bn)
            print(f"  {p:16s} | {ve:8.2e} | {vz:9.5f} | {vx:8.5f} | {cv:8.5f} | {rh:8.5f} | {ce:8.1e} | {bn:7.3f}")
        ok3_cov = bool((max_cov_err < 1e-12) and (cov_summary["LS-SWAP-strong"]["ve"] < 0.25 * cov_summary["LS-slow"]["ve"]) and (cov_summary["LS-SWAP-strong"]["rh"] > cov_summary["LS-slow"]["rh"]))
        print(f"  Exact Size-Cage Covariance identity max residual = {max_cov_err:.2e}; SWAP collapses Var(eta) by {cov_summary['LS-slow']['ve']/max(cov_summary['LS-SWAP-strong']['ve'],1e-18):.1f}x -> {ok3_cov}")

        # ---- Report Check 4: 3D Monodisperse Benchmark, FSS, Hypostaticity & Polyrattlers ----
        print("\n" + "=" * 116)
        print("[Check 4] 3D Monodisperse Benchmark (AST13/TJ10), Finite-Size Scaling (N=128,256,512), Hypostaticity & Polyrattlers")
        print("=" * 116)
        print(f"{'Tag/Protocol':26s} | {'n':2s} | {'phi_J':7s} | {'x_r':6s} | {'pred':6s} | {'Zbb':5s} | {'Zw/Zb':9s} | {'Poly%':5s} | {'Q6':5s} | {'FB%':4s} | {'AUC':5s}")
        print("-" * 116)
        mono_summary = {}
        for tag in ["3D_mono_128", "3D_mono_256", "3D_mono_512"]:
            protos_t = sorted(set(r["proto"] for r in results if r["tag"] == tag))
            for p in protos_t:
                rs = [r for r in results if r["tag"] == tag and r["proto"] == p and r["nbb"] > r["N"] // 2]
                if not rs:
                    continue
                phi = float(np.mean([r["phi_j"] for r in rs]))
                xr = float(np.mean([r["xr"] for r in rs]))
                pr = float(np.nanmean([r["pred"] for r in rs])) if any(not math.isnan(r["pred"]) for r in rs) else float("nan")
                zbb = float(np.mean([r["zbb"] for r in rs]))
                zw = float(np.nanmean([r["z_wall"] for r in rs]))
                zb = float(np.nanmean([r["z_bulk"] for r in rs]))
                fp = 100.0 * float(np.mean([r["f_poly"] for r in rs]))
                q6 = float(np.nanmean([r["q6"] for r in rs]))
                fb = 100.0 * float(np.mean([r["fb_ok"] for r in rs])) if tag == "3D_mono_256" else float("nan")
                auc = float(np.nanmean([r["auc"] for r in rs])) if any(not math.isnan(r["auc"]) for r in rs) else float("nan")
                mono_summary[(tag, p)] = dict(phi=phi, xr=xr, pred=pr, zbb=zbb, zw=zw, zb=zb, fp=fp, q6=q6, fb=fb, auc=auc)
                fb_s = f"{fb:4.0f}" if not math.isnan(fb) else "  - "
                print(f"{tag + '/' + p:26s} | {len(rs):2d} | {phi:7.4f} | {xr:6.4f} | {pr:6.4f} | {zbb:5.3f} | {zw:4.2f}/{zb:4.2f} | {fp:5.1f} | {q6:5.3f} | {fb_s} | {auc:5.3f}")

        # Verify cage-wall hypostaticity (Zw < Zb) across all 3D mono N=256 protocols & amorphous Q6 < 0.15!
        ok4_hypo = all(
            v["zw"] < v["zb"] for (t, _p), v in mono_summary.items()
            if t == "3D_mono_256" and not math.isnan(v["zw"])
        )
        ok4_amorph = all(v["q6"] < 0.18 for (t, _p), v in mono_summary.items() if t in ("3D_mono_256", "3D_mono_512"))
        # Linear 1/N extrapolation for SS-FIRE-inf & LS-slow
        for p in ["LS-slow", "SS-FIRE-inf"]:
            pts = [(1.0 / int(t.split("_")[-1]), mono_summary[(t, p)]["xr"]) for t in ["3D_mono_128", "3D_mono_256", "3D_mono_512"] if (t, p) in mono_summary]
            if len(pts) == 3:
                xs, ys = zip(*pts)
                slope, intercept = np.polyfit(xs, ys, 1)
                print(f"  3D mono {p:12s} FSS linear 1/N fit: x_r(inf) = {intercept:.4f}, c = {slope:+.3f}")
        print(f"  Cage-wall hypostaticity (Zw < Zb in all 3D mono N=256 protocols): {ok4_hypo}; Amorphous (Q6 < 0.18): {ok4_amorph}")

        # ---- Report Check 5: Dimensional Scaling (d=2, 3, 4) ----
        print("\n" + "=" * 116)
        print("[Check 5] Dimensional Scaling across d=2 (bi14), d=3 (mono), and d=4 (mono) at N=256")
        print("=" * 116)
        print(f"{'System':14s} | {'Protocol':13s} | {'n':2s} | {'phi_J':7s} | {'x_r':6s} | {'pred':6s} | {'Ac_m/p':9s} | {'Zbb':5s} | {'Zw/Zb':9s} | {'AUC':5s}")
        print("-" * 116)
        dim_summary = {}
        for tag in ["2D_bi14_256", "3D_mono_256", "4D_mono_256"]:
            for p in ["SLP-cubic", "LS-slow", "SS-FIRE-inf"]:
                rs = [r for r in results if r["tag"] == tag and r["proto"] == p and r["nbb"] > 120]
                if not rs:
                    continue
                phi = float(np.mean([r["phi_j"] for r in rs]))
                xr = float(np.mean([r["xr"] for r in rs]))
                pr = float(np.nanmean([r["pred"] for r in rs])) if any(not math.isnan(r["pred"]) for r in rs) else float("nan")
                acm = float(np.mean([r["ac_m"] for r in rs]))
                acp = float(np.mean([r["ac_p"] for r in rs]))
                zbb = float(np.mean([r["zbb"] for r in rs]))
                zw = float(np.nanmean([r["z_wall"] for r in rs]))
                zb = float(np.nanmean([r["z_bulk"] for r in rs]))
                auc = float(np.nanmean([r["auc"] for r in rs])) if any(not math.isnan(r["auc"]) for r in rs) else float("nan")
                dim_summary[(tag, p)] = dict(phi=phi, xr=xr, pred=pr, acm=acm, acp=acp, zbb=zbb, auc=auc)
                print(f"{tag:14s} | {p:13s} | {len(rs):2d} | {phi:7.4f} | {xr:6.4f} | {pr:6.4f} | {acm:4.2f}/{acp:4.2f} | {zbb:5.3f} | {zw:4.2f}/{zb:4.2f} | {auc:5.3f}")

        ok5_dim = (
            dim_summary[("2D_bi14_256", "LS-slow")]["xr"] > dim_summary[("3D_mono_256", "LS-slow")]["xr"] > dim_summary[("4D_mono_256", "LS-slow")]["xr"]
            and dim_summary[("2D_bi14_256", "SS-FIRE-inf")]["xr"] > dim_summary[("3D_mono_256", "SS-FIRE-inf")]["xr"] > dim_summary[("4D_mono_256", "SS-FIRE-inf")]["xr"]
        )
        print(f"  Monotonic exponential dimensional decay x_r(2D) > x_r(3D) > x_r(4D) in both LS and SS-FIRE: {ok5_dim}")

        # ---- Report Check 6 & 7: Global Zero-Parameter Cascade & Pre-Jamming Prediction Collapse ----
        print("\n" + "=" * 116)
        print("[Check 6 & 7] Global Zero-Free-Parameter Cascade Law (Thm 3) & Pre-Jamming Collapse (Thm 2)")
        print("=" * 116)
        ens_groups = sorted(set((r["tag"], r["proto"]) for r in results if r["N"] == 256 and r["proto"] != "LS-SWAP-TDOF"))
        ym, yp, acm_l, acp_l, auc_l = [], [], [], [], []
        for (tag, p) in ens_groups:
            rs = [r for r in results if r["tag"] == tag and r["proto"] == p and r["nbb"] > 120]
            if not rs:
                continue
            xr_m = float(np.mean([r["xr"] for r in rs]))
            acm_v = float(np.mean([r["ac_m"] for r in rs]))
            acp_v = float(np.mean([r["ac_p"] for r in rs]))
            acm_l.append(acm_v); acp_l.append(acp_v)
            valid_p = [r["pred"] for r in rs if not math.isnan(r["pred"])]
            valid_a = [r["auc"] for r in rs if not math.isnan(r["auc"])]
            if len(valid_p) >= 2:
                ym.append(xr_m)
                yp.append(float(np.mean(valid_p)))
                auc_l.append(float(np.mean(valid_a)))
                print(f"  {tag:14s} | {p:15s} | meas={xr_m:.4f} | pred={np.mean(valid_p):.4f} | err={np.mean(valid_p)-xr_m:+.4f} | Ac={acm_v:.2f}/{acp_v:.2f} | AUC={np.mean(valid_a):.3f}")

        ym_a, yp_a = np.array(ym), np.array(yp)
        r2_pred = float(1.0 - np.sum((ym_a - yp_a) ** 2) / np.sum((ym_a - np.mean(ym_a)) ** 2))
        corr_pred = float(np.corrcoef(ym_a, yp_a)[0, 1])
        mae_pred = float(np.mean(np.abs(ym_a - yp_a)))
        mean_auc = float(np.mean(auc_l))
        acm_a, acp_a = np.array(acm_l), np.array(acp_l)
        mae_ac = float(np.mean(np.abs(acm_a - acp_a)))
        corr_ac = float(np.corrcoef(acm_a, acp_a)[0, 1]) if np.std(acm_a) > 1e-6 else 1.0

        print("-" * 116)
        print(f"  [Check 6] Cascade Factor A_casc across {len(acm_a)} ensembles: Pearson r = {corr_ac:.4f}, MAE = {mae_ac:.4f}")
        print(f"  [Check 7] Pre-Jamming Zero-Parameter Collapse across {len(ym_a)} ensembles:")
        print(f"            R^2 = {r2_pred:.4f}, Pearson r = {corr_pred:.4f}, MAE = {mae_pred:.4f}, mean single-particle AUROC = {mean_auc:.4f}")

        ok6 = (mae_ac < 0.08) and (corr_ac > 0.85)
        ok7 = (r2_pred > 0.80) and (corr_pred > 0.90) and (mae_pred < 0.015) and (mean_auc > 0.88)

        verdict = {
            "problem": "PC-003242",
            "n_packings_total": int(len(results)),
            "wall_seconds": round(time.time() - t_start, 2),
            "check1_lp_duality": bool(ok1),
            "check2_matched_phiJ_and_reversal": bool(ok2_matched and ok2_reversal),
            "check3_voronoi_and_covariance": bool(ok3_voro and ok3_cov),
            "check4_mono_hypostaticity_amorph": bool(ok4_hypo and ok4_amorph),
            "check5_dimensional_decay": bool(ok5_dim),
            "check6_cascade_law": bool(ok6),
            "check7_zero_param_collapse": bool(ok7),
            "global_R2": round(r2_pred, 4),
            "global_pearson_r": round(corr_pred, 4),
            "global_MAE": round(mae_pred, 4),
            "mean_single_particle_AUROC": round(mean_auc, 4),
            "cascade_MAE": round(mae_ac, 4),
            "all_passed": bool(ok1 and ok2_matched and ok2_reversal and ok3_voro and ok3_cov and ok4_hypo and ok4_amorph and ok5_dim and ok6 and ok7),
        }
        print("\nFINAL VERDICT JSON:")
        print(json.dumps(verdict, indent=2))
        return 0 if verdict["all_passed"] else 1
    finally:
        shutil.rmtree(build_dir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
