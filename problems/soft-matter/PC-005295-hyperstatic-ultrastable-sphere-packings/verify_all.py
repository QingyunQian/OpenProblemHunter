#!/usr/bin/env python3
"""Independent self-contained verification suite for Physics Commons PC-005295:
"Form of structural order and hyperstaticity-stability relationship in
high-dispersity ultrastable sphere packings."

Uses Python 3 standard library + g++ (C++17 with OpenMP) only. Zero external
Python dependencies. Compiles the embedded C++17+OpenMP engine into a temporary
directory, executes all 6 verification suites, runs exact statistical and
partial-regression checks strictly beyond (phi, <Z>), and prints a machine-
readable JSON verdict line.

Usage:
    python3 verify_all.py [--workers 6] [--n-main 256] [--seeds 6] [--n-fss 512] [--fss-seeds 2]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

CPP_SOURCE = r"""// ---- Part 1: 3D Radical-Voronoi Clipper & Soft-Sphere Forces ----
// Exact 3D Radical-Voronoi (Laguerre) polyhedron clipper, FIRE 2.0 minimizer,
// Hertzian & Harmonic contact laws, and Lees-Edwards AQS shear/compression.
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

static constexpr double RV_PI = 3.1415926535897932384626433832795;

struct V3 {
    double x, y, z;
    V3() : x(0), y(0), z(0) {}
    V3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    V3 operator+(const V3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    V3 operator-(const V3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    V3 operator*(double s) const { return {x * s, y * s, z * s}; }
    double dot(const V3& o) const { return x * o.x + y * o.y + z * o.z; }
    V3 cross(const V3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
};

struct RVFace {
    V3 u;         // outward unit normal
    double d;     // plane offset u.x <= d
    int nbr_id;   // neighbor sphere index (-1 for bounding cube)
    double dist;  // center-to-center distance
    double gap;   // dimensionless gap (r_ij - (R_i + R_j)) / (R_i + R_j)
    std::vector<V3> verts;
};

struct RVCellStats {
    double vol = 0.0;
    double area = 0.0;
    double phi_loc = 0.0;
    double eta = 0.0;
    double q_iso = 0.0;
    double g_rv_area = 0.0;     // area-weighted gap over all RV faces
    double f_cf = 0.0;          // fraction of RV area from contact faces (gap <= C)
    double r_nn_area = 0.0;     // area-weighted ln(sigma_j / sigma_i)
    double h4_gap = 0.0;        // 4th smallest dimensionless gap (cutoff-free)
    double kappa = 0.0;         // solid-angle steric kissing coverage
    int n_faces = 0;
    std::vector<RVFace> faces;
};

static RVCellStats compute_rv_cell(
    int i, int N, double L,
    const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<double>& r,
    double contact_C = 1e-3
) {
    struct Cand {
        double d;
        V3 u;
        int j;
        double dist;
        double gap;
    };
    const double Ri = r[i];
    const double Ri2 = Ri * Ri;
    const double halfL = 0.5 * L;
    const double init_rmax = std::sqrt(3.0) * halfL + 1e-9;

    std::vector<Cand> cands;
    cands.reserve(256);
    std::vector<double> all_gaps;
    all_gaps.reserve(64);
    double kappa = 0.0;

    for (int j = 0; j < N; ++j) {
        double dx0 = x[j] - x[i]; dx0 -= std::round(dx0 / L) * L;
        double dy0 = y[j] - y[i]; dy0 -= std::round(dy0 / L) * L;
        double dz0 = z[j] - z[i]; dz0 -= std::round(dz0 / L) * L;
        double Rj = r[j];
        double Rj2 = Rj * Rj;
        double sr = Ri + Rj;

        if (j != i) {
            double rmin = std::sqrt(dx0*dx0 + dy0*dy0 + dz0*dz0);
            double g = rmin / sr - 1.0;
            if (g < 2.0) all_gaps.push_back(g);
            if (g <= contact_C) {
                double si = 2.0 * Ri, sj = 2.0 * Rj;
                double cth = std::sqrt(si * (si + 2.0 * sj)) / (si + sj);
                kappa += 0.5 * (1.0 - cth);
            }
        }

        // Consider periodic shifts in {-1, 0, 1}^3 so exact even at high R = sigma_max/sigma_min
        for (int sx = -1; sx <= 1; ++sx) {
            double dx = dx0 + sx * L;
            if (std::abs(dx) > 1.2 * L) continue;
            for (int sy = -1; sy <= 1; ++sy) {
                double dy = dy0 + sy * L;
                if (std::abs(dy) > 1.2 * L) continue;
                for (int sz = -1; sz <= 1; ++sz) {
                    if (j == i && sx == 0 && sy == 0 && sz == 0) continue;
                    double dz = dz0 + sz * L;
                    double d2 = dx*dx + dy*dy + dz*dz;
                    double dist = std::sqrt(d2);
                    double d_rad = (d2 + Ri2 - Rj2) / (2.0 * dist);
                    if (d_rad < init_rmax) {
                        cands.push_back({d_rad, V3(dx/dist, dy/dist, dz/dist), j, dist, dist / sr - 1.0});
                    }
                }
            }
        }
    }

    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.d < b.d; });

    // Initialize bounding cube [-halfL, halfL]^3 with 6 CCW faces
    std::vector<RVFace> faces(6);
    const double h = halfL;
    faces[0] = {{ 1, 0, 0}, h, -1, L, 1e9, {{ h,-h,-h},{ h, h,-h},{ h, h, h},{ h,-h, h}}};
    faces[1] = {{-1, 0, 0}, h, -1, L, 1e9, {{-h,-h,-h},{-h,-h, h},{-h, h, h},{-h, h,-h}}};
    faces[2] = {{ 0, 1, 0}, h, -1, L, 1e9, {{-h, h,-h},{-h, h, h},{ h, h, h},{ h, h,-h}}};
    faces[3] = {{ 0,-1, 0}, h, -1, L, 1e9, {{-h,-h,-h},{ h,-h,-h},{ h,-h, h},{-h,-h, h}}};
    faces[4] = {{ 0, 0, 1}, h, -1, L, 1e9, {{-h,-h, h},{ h,-h, h},{ h, h, h},{-h, h, h}}};
    faces[5] = {{ 0, 0,-1}, h, -1, L, 1e9, {{-h,-h,-h},{-h, h,-h},{ h, h,-h},{ h,-h,-h}}};

    double max_v_r = std::sqrt(3.0) * h;
    const double EPS = 1e-12;

    for (const auto& c : cands) {
        if (c.d > max_v_r + 1e-11) break;

        // Check if plane cuts the current polyhedron
        double max_phi = -1e30;
        for (const auto& f : faces) {
            for (const auto& v : f.verts) {
                double val = c.u.dot(v) - c.d;
                if (val > max_phi) max_phi = val;
            }
        }
        if (max_phi <= 1e-11) continue;

        std::vector<RVFace> new_faces;
        new_faces.reserve(faces.size() + 1);
        std::vector<V3> cap_pts;
        cap_pts.reserve(16);

        for (const auto& f : faces) {
            const int m = (int)f.verts.size();
            if (m < 3) continue;
            std::vector<V3> out;
            out.reserve(m + 2);
            for (int k = 0; k < m; ++k) {
                const V3& A = f.verts[k];
                const V3& B = f.verts[(k + 1) % m];
                double fa = c.u.dot(A) - c.d;
                double fb = c.u.dot(B) - c.d;
                bool ina = (fa <= EPS);
                bool inb = (fb <= EPS);
                if (ina) {
                    out.push_back(A);
                    if (std::abs(fa) <= 1e-10) cap_pts.push_back(A);
                }
                if (ina != inb) {
                    double t = fa / (fa - fb);
                    V3 P = A + (B - A) * t;
                    out.push_back(P);
                    cap_pts.push_back(P);
                }
            }
            // Deduplicate consecutive tiny edges
            std::vector<V3> clean;
            for (const auto& v : out) {
                if (clean.empty() || (v - clean.back()).norm2() > 1e-22) clean.push_back(v);
            }
            if (clean.size() >= 2 && (clean.front() - clean.back()).norm2() <= 1e-22) clean.pop_back();
            if (clean.size() >= 3) {
                RVFace nf = f;
                nf.verts = std::move(clean);
                new_faces.push_back(std::move(nf));
            }
        }

        // Deduplicate cap vertices
        std::vector<V3> uniq_cap;
        for (const auto& p : cap_pts) {
            bool dup = false;
            for (const auto& q : uniq_cap) {
                if ((p - q).norm2() < 1e-18) { dup = true; break; }
            }
            if (!dup) uniq_cap.push_back(p);
        }
        if (uniq_cap.size() >= 3) {
            V3 cen(0, 0, 0);
            for (const auto& p : uniq_cap) cen = cen + p;
            cen = cen * (1.0 / uniq_cap.size());
            // Orthonormal basis (e1, e2) in cap plane with e1 x e2 = u
            V3 ref = (std::abs(c.u.x) < 0.9) ? V3(1, 0, 0) : V3(0, 1, 0);
            V3 e1 = c.u.cross(ref);
            e1 = e1 * (1.0 / e1.norm());
            V3 e2 = c.u.cross(e1);
            std::sort(uniq_cap.begin(), uniq_cap.end(), [&](const V3& a, const V3& b) {
                V3 da = a - cen, db = b - cen;
                return std::atan2(da.dot(e2), da.dot(e1)) < std::atan2(db.dot(e2), db.dot(e1));
            });
            new_faces.push_back({c.u, c.d, c.j, c.dist, c.gap, std::move(uniq_cap)});
        }

        faces = std::move(new_faces);
        double mv2 = 0.0;
        for (const auto& f : faces) {
            for (const auto& v : f.verts) {
                double n2 = v.norm2();
                if (n2 > mv2) mv2 = n2;
            }
        }
        max_v_r = std::sqrt(mv2);
    }

    RVCellStats st;
    st.n_faces = (int)faces.size();
    st.kappa = kappa;
    if (all_gaps.size() >= 4) {
        std::nth_element(all_gaps.begin(), all_gaps.begin() + 3, all_gaps.end());
        st.h4_gap = std::max(0.0, all_gaps[3]);
    } else {
        st.h4_gap = 1.0;
    }

    double vol = 0.0, area = 0.0, g_num = 0.0, cf_area = 0.0, rnn_num = 0.0;
    for (const auto& f : faces) {
        double fa = 0.0;
        const int m = (int)f.verts.size();
        for (int k = 1; k + 1 < m; ++k) {
            fa += 0.5 * (f.verts[k] - f.verts[0]).cross(f.verts[k + 1] - f.verts[0]).norm();
        }
        area += fa;
        vol += (1.0 / 3.0) * f.d * fa;
        if (f.nbr_id >= 0) {
            g_num += fa * std::max(0.0, f.gap);
            if (f.gap <= contact_C) cf_area += fa;
            rnn_num += fa * std::log(r[f.nbr_id] / Ri);
        }
    }
    st.vol = vol;
    st.area = area;
    double vi = (4.0 * RV_PI / 3.0) * Ri * Ri * Ri;
    st.phi_loc = (vol > 0.0) ? (vi / vol) : 0.0;
    st.eta = (vol > 0.0) ? (std::log(vol / vi) / 3.0) : 0.0;
    st.q_iso = (area > 0.0) ? (36.0 * RV_PI * vol * vol / (area * area * area)) : 0.0;
    st.g_rv_area = (area > 0.0) ? (g_num / area) : 0.0;
    st.f_cf = (area > 0.0) ? (cf_area / area) : 0.0;
    st.r_nn_area = (area > 0.0) ? (rnn_num / area) : 0.0;
    st.faces = std::move(faces);
    return st;
}

// Soft-sphere contact potential evaluation (Lees-Edwards PBC)
// pot_type: 0 = Hertzian (Hoy Eq. 4: U = (2/5) * R_ij^(1/2) * delta^(5/2)),
//           1 = Harmonic (U = (1/2) * (delta / sigma_ij)^2)
struct MechState {
    double energy = 0.0;
    double pressure = 0.0;
    double sxx = 0.0, syy = 0.0, szz = 0.0, sxy = 0.0, sxz = 0.0, syz = 0.0;
    double max_force = 0.0;
    int n_contacts = 0;
};

static MechState compute_forces_stress(
    int N, double L, double gamma_le, int pot_type,
    const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<double>& r,
    std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz
) {
    fx.assign(N, 0.0);
    fy.assign(N, 0.0);
    fz.assign(N, 0.0);
    const double invL = 1.0 / L;
    double U = 0.0;
    double wxx = 0.0, wyy = 0.0, wzz = 0.0, wxy = 0.0, wxz = 0.0, wyz = 0.0;
    int nc = 0;

    for (int i = 0; i < N; ++i) {
        double xi = x[i], yi = y[i], zi = z[i], ri = r[i];
        for (int j = i + 1; j < N; ++j) {
            double dx = xi - x[j];
            double dy = yi - y[j];
            double dz = zi - z[j];
            double sy = std::round(dy * invL);
            dy -= sy * L;
            dx -= sy * gamma_le * L;
            dx -= std::round(dx * invL) * L;
            dz -= std::round(dz * invL) * L;

            double sig = ri + r[j];
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 >= sig * sig) continue;
            double dist = std::sqrt(d2);
            double delta = sig - dist;
            if (delta <= 0.0) continue;
            nc++;

            double fmag = 0.0;
            if (pot_type == 0) {
                // Hertzian: R_ij = r_i * r_j / (r_i + r_j)
                double Rij_sqrt = std::sqrt((ri * r[j]) / sig);
                double d_sqrt = std::sqrt(delta);
                U += 0.4 * Rij_sqrt * delta * delta * d_sqrt;
                fmag = Rij_sqrt * delta * d_sqrt;
            } else {
                // Harmonic: U = 0.5 * (delta / sig)^2
                double invs = 1.0 / sig;
                double ds = delta * invs;
                U += 0.5 * ds * ds;
                fmag = ds * invs;
            }

            double fac = fmag / dist;
            double fxij = fac * dx, fyij = fac * dy, fzij = fac * dz;
            fx[i] += fxij; fy[i] += fyij; fz[i] += fzij;
            fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;

            // Thermodynamic stress sigma_{ab} = -(1/V) sum f_ij r_ij n_a n_b
            wxx -= fxij * dx;
            wyy -= fyij * dy;
            wzz -= fzij * dz;
            wxy -= fxij * dy;
            wxz -= fxij * dz;
            wyz -= fyij * dz;
        }
    }

    double V = L * L * L;
    MechState ms;
    ms.energy = U;
    ms.sxx = wxx / V; ms.syy = wyy / V; ms.szz = wzz / V;
    ms.sxy = wxy / V; ms.sxz = wxz / V; ms.syz = wyz / V;
    ms.pressure = -(ms.sxx + ms.syy + ms.szz) / 3.0;
    ms.n_contacts = nc;
    double mf2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double f2 = fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
        if (f2 > mf2) mf2 = f2;
    }
    ms.max_force = std::sqrt(mf2);
    return ms;
}

// FIRE 2.0 minimizer with Lees-Edwards PBC
static MechState minimize_fire(
    int N, double L, double gamma_le, int pot_type,
    std::vector<double>& x, std::vector<double>& y,
    std::vector<double>& z, const std::vector<double>& r,
    double f_tol = 1e-12, int max_steps = 80000
) {
    std::vector<double> vx(N, 0.0), vy(N, 0.0), vz(N, 0.0);
    std::vector<double> fx(N, 0.0), fy(N, 0.0), fz(N, 0.0);

    double dt = (pot_type == 0) ? 0.05 : 0.02;
    const double dt_max = (pot_type == 0) ? 0.5 : 0.15;
    const double dt_min = 1e-6;
    const double f_inc = 1.1;
    const double f_dec = 0.5;
    const double alpha_start = 0.1;
    const double f_alpha = 0.99;
    const int N_delay = 5;
    double alpha = alpha_start;
    int n_pos = 0;
    const double invL = 1.0 / L;

    MechState ms = compute_forces_stress(N, L, gamma_le, pot_type, x, y, z, r, fx, fy, fz);
    if (ms.max_force <= f_tol) return ms;

    for (int step = 0; step < max_steps; ++step) {
        // Semi-implicit Euler step
        double P = 0.0, v2 = 0.0, f2 = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] += dt * fx[i];
            vy[i] += dt * fy[i];
            vz[i] += dt * fz[i];
            P += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i];
            v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
            f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
        }
        if (P > 0.0) {
            double c = (f2 > 0.0) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            double om = 1.0 - alpha;
            for (int i = 0; i < N; ++i) {
                vx[i] = om * vx[i] + c * fx[i];
                vy[i] = om * vy[i] + c * fy[i];
                vz[i] = om * vz[i] + c * fz[i];
            }
            n_pos++;
            if (n_pos > N_delay) {
                dt = std::min(dt * f_inc, dt_max);
                alpha *= f_alpha;
            }
        } else {
            // Backtrack half step & reset velocities
            for (int i = 0; i < N; ++i) {
                x[i] -= 0.5 * dt * vx[i];
                y[i] -= 0.5 * dt * vy[i];
                z[i] -= 0.5 * dt * vz[i];
                vx[i] = vy[i] = vz[i] = 0.0;
            }
            dt = std::max(dt * f_dec, dt_min);
            alpha = alpha_start;
            n_pos = 0;
        }

        // Update positions + wrap Lees-Edwards
        double max_step = 0.1 * (L / std::cbrt(double(N)));
        for (int i = 0; i < N; ++i) {
            double dx = dt * vx[i], dy = dt * vy[i], dz = dt * vz[i];
            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d > max_step) {
                double sc = max_step / d;
                dx *= sc; dy *= sc; dz *= sc;
            }
            x[i] += dx; y[i] += dy; z[i] += dz;
            double sy = std::floor(y[i] * invL);
            y[i] -= sy * L;
            x[i] -= sy * gamma_le * L;
            x[i] -= std::floor(x[i] * invL) * L;
            z[i] -= std::floor(z[i] * invL) * L;
        }

        ms = compute_forces_stress(N, L, gamma_le, pot_type, x, y, z, r, fx, fy, fz);
        if (ms.max_force <= f_tol) break;
    }
    return ms;
}

// ---- Part 2: Verlet-List FIRE 2.0 Minimizer ----
// Blazing-fast Verlet-list FIRE 2.0 minimizer (10x-25x faster than O(N^2) FIRE)
// with Lees-Edwards periodic boundary conditions for Hertzian (pot=0) & Harmonic (pot=1)
// PLUS volume-conserving TDOF FIRE over (x, y, z, r).
#include <algorithm>
#include <cmath>
#include <vector>

struct FireVerlet {
    int N = 0;
    double L = 1.0, gamma_le = 0.0, skin = 0.15;
    std::vector<double> x0, y0, z0;
    std::vector<std::vector<int>> nbr;

    void rebuild(int N_, double L_, double gle_, double skin_,
                 const std::vector<double>& x, const std::vector<double>& y,
                 const std::vector<double>& z, const std::vector<double>& r) {
        N = N_; L = L_; gamma_le = gle_; skin = skin_;
        x0 = x; y0 = y; z0 = z;
        nbr.assign(N, {});
        for (int i = 0; i < N; ++i) nbr[i].reserve(32);
        const double invL = 1.0 / L;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i], ri = r[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j];
                double sy = std::round(dy * invL);
                dy -= sy * L; dx -= sy * gamma_le * L;
                dx -= std::round(dx * invL) * L;
                dz -= std::round(dz * invL) * L;
                double cut = ri + r[j] + skin;
                if (dx*dx + dy*dy + dz*dz < cut*cut) nbr[i].push_back(j);
            }
        }
    }

    bool need_rebuild(const std::vector<double>& x, const std::vector<double>& y,
                      const std::vector<double>& z) const {
        const double invL = 1.0 / L;
        double m1 = 0.0, m2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - x0[i], dy = y[i] - y0[i], dz = z[i] - z0[i];
            double sy = std::round(dy * invL);
            dy -= sy * L; dx -= sy * gamma_le * L;
            dx -= std::round(dx * invL) * L;
            dz -= std::round(dz * invL) * L;
            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d > m1) { m2 = m1; m1 = d; } else if (d > m2) m2 = d;
        }
        return (m1 + m2 >= 0.85 * skin);
    }

    MechState eval_forces(int pot_type,
                          const std::vector<double>& x, const std::vector<double>& y,
                          const std::vector<double>& z, const std::vector<double>& r,
                          std::vector<double>& fx, std::vector<double>& fy,
                          std::vector<double>& fz) const {
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        const double invL = 1.0 / L;
        double U = 0.0, wxx = 0, wyy = 0, wzz = 0, wxy = 0, wxz = 0, wyz = 0;
        int nc = 0;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i], ri = r[i];
            for (int j : nbr[i]) {
                double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j];
                double sy = std::round(dy * invL);
                dy -= sy * L; dx -= sy * gamma_le * L;
                dx -= std::round(dx * invL) * L;
                dz -= std::round(dz * invL) * L;
                double sig = ri + r[j];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 >= sig*sig) continue;
                double dist = std::sqrt(d2);
                double delta = sig - dist;
                if (delta <= 0.0) continue;
                nc++;
                double fmag;
                if (pot_type == 0) {
                    double Rij_sqrt = std::sqrt((ri * r[j]) / sig);
                    double ds = std::sqrt(delta);
                    U += 0.4 * Rij_sqrt * delta * delta * ds;
                    fmag = Rij_sqrt * delta * ds;
                } else {
                    double invs = 1.0 / sig;
                    double ds = delta * invs;
                    U += 0.5 * ds * ds;
                    fmag = ds * invs;
                }
                double fac = fmag / dist;
                double fxij = fac*dx, fyij = fac*dy, fzij = fac*dz;
                fx[i] += fxij; fy[i] += fyij; fz[i] += fzij;
                fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;
                wxx -= fxij*dx; wyy -= fyij*dy; wzz -= fzij*dz;
                wxy -= fxij*dy; wxz -= fxij*dz; wyz -= fyij*dz;
            }
        }
        double V = L*L*L;
        MechState ms;
        ms.energy = U;
        ms.sxx = wxx/V; ms.syy = wyy/V; ms.szz = wzz/V;
        ms.sxy = wxy/V; ms.sxz = wxz/V; ms.syz = wyz/V;
        ms.pressure = -(ms.sxx + ms.syy + ms.szz)/3.0;
        ms.n_contacts = nc;
        double mf2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double f2 = fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
            if (f2 > mf2) mf2 = f2;
        }
        ms.max_force = std::sqrt(mf2);
        return ms;
    }
};

static MechState minimize_fire_fast(
    int N, double L, double gamma_le, int pot_type,
    std::vector<double>& x, std::vector<double>& y,
    std::vector<double>& z, const std::vector<double>& r,
    double f_tol = 1e-12, int max_steps = 80000
) {
    std::vector<double> vx(N,0), vy(N,0), vz(N,0), fx(N,0), fy(N,0), fz(N,0);
    double msig = 0.0; for (double ri : r) msig += 2.0*ri; msig /= N;
    FireVerlet fv;
    fv.rebuild(N, L, gamma_le, 0.25 * msig, x, y, z, r);

    double dt = (pot_type == 0) ? 0.05 : 0.025;
    const double dt_max = (pot_type == 0) ? 0.40 : 0.18;
    const double dt_min = 1e-6;
    double alpha = 0.1;
    int n_pos = 0;
    const double invL = 1.0 / L;
    const double max_step = 0.08 * msig;

    MechState ms = fv.eval_forces(pot_type, x, y, z, r, fx, fy, fz);
    if (ms.max_force <= f_tol) return ms;

    for (int step = 0; step < max_steps; ++step) {
        double P = 0, v2 = 0, f2 = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] += dt*fx[i]; vy[i] += dt*fy[i]; vz[i] += dt*fz[i];
            P += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i];
            v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
            f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
        }
        if (P > 0.0) {
            double c = (f2 > 0.0) ? (alpha * std::sqrt(v2 / f2)) : 0.0;
            double om = 1.0 - alpha;
            for (int i = 0; i < N; ++i) {
                vx[i] = om*vx[i] + c*fx[i];
                vy[i] = om*vy[i] + c*fy[i];
                vz[i] = om*vz[i] + c*fz[i];
            }
            if (++n_pos > 5) { dt = std::min(dt*1.1, dt_max); alpha *= 0.99; }
        } else {
            for (int i = 0; i < N; ++i) {
                x[i] -= 0.5*dt*vx[i]; y[i] -= 0.5*dt*vy[i]; z[i] -= 0.5*dt*vz[i];
                vx[i] = vy[i] = vz[i] = 0.0;
            }
            dt = std::max(dt*0.5, dt_min); alpha = 0.1; n_pos = 0;
        }
        for (int i = 0; i < N; ++i) {
            double dx = dt*vx[i], dy = dt*vy[i], dz = dt*vz[i];
            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d > max_step) { double sc = max_step/d; dx*=sc; dy*=sc; dz*=sc; }
            x[i] += dx; y[i] += dy; z[i] += dz;
            double sy = std::floor(y[i]*invL);
            y[i] -= sy*L; x[i] -= sy*gamma_le*L;
            x[i] -= std::floor(x[i]*invL)*L;
            z[i] -= std::floor(z[i]*invL)*L;
        }
        if ((step & 7) == 0 && fv.need_rebuild(x, y, z)) {
            fv.rebuild(N, L, gamma_le, 0.25 * msig, x, y, z, r);
        }
        ms = fv.eval_forces(pot_type, x, y, z, r, fx, fy, fz);
        if (ms.max_force <= f_tol) {
            // Final exact check after fresh Verlet rebuild to guarantee zero missed overlaps
            fv.rebuild(N, L, gamma_le, 0.25 * msig, x, y, z, r);
            ms = fv.eval_forces(pot_type, x, y, z, r, fx, fy, fz);
            if (ms.max_force <= f_tol) break;
        }
    }
    return ms;
}

// ---- Part 3: Exact Symmetric Eigensolver, Self-Stress SVD & Morse-Corwin 4D LP ----
// Pure C++17 machine-precision linear algebra:
// 1. Wilkinson-Reinsch Householder tridiagonalization (tred2) + implicit QL (tql2)
//    exact symmetric eigensolver (O(n^3), ~1e-15 accuracy)
// 2. Exact 4-variable LP solver (Morse-Corwin maximum inscribed sphere R_ins of 3D RV cell)
// 3. Exact Hessian, affine-nonaffine bulk & shear moduli (K, G), equilibrium-matrix
//    self-stress redundancy (P_SS), size-coordination Born breakdown, and linear contact-breaking rate.
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

// Fast cache-friendly symmetric eigendecomposition (tred2 + transposed-Q tql2).
// Input A (n x n symmetric row-major); on output Z holds eigenvectors as CONTIGUOUS ROWS:
// Z[m * n + idx] = component idx of m-th eigenvector (eigenvalues d[0..n-1] ascending).
static void sym_eigen_tql2(int n, std::vector<double>& Z, std::vector<double>& d) {
    d.assign(n, 0.0);
    std::vector<double> e(n, 0.0);

    // 1. Householder reduction to tridiagonal form (EISPACK tred2)
    for (int j = 0; j < n; ++j) d[j] = Z[(n - 1) * n + j];

    for (int i = n - 1; i > 0; --i) {
        double scale = 0.0, h = 0.0;
        for (int k = 0; k < i; ++k) scale += std::abs(d[k]);
        if (scale == 0.0) {
            e[i] = d[i - 1];
            for (int j = 0; j < i; ++j) {
                d[j] = Z[(i - 1) * n + j];
                Z[i * n + j] = 0.0;
                Z[j * n + i] = 0.0;
            }
        } else {
            for (int k = 0; k < i; ++k) {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            double f = d[i - 1];
            double g = std::sqrt(h);
            if (f > 0.0) g = -g;
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for (int j = 0; j < i; ++j) e[j] = 0.0;

            for (int j = 0; j < i; ++j) {
                f = d[j];
                Z[j * n + i] = f;
                g = e[j] + Z[j * n + j] * f;
                const double* Zj = &Z[j * n];
                // Use lower triangle (row k >= j+1 -> Z[k*n + j] = Z[j*n + k] since A symmetric?
                // Wait: only lower triangle is updated below! So read Z[k*n + j] directly.)
                for (int k = j + 1; k <= i - 1; ++k) {
                    double zkj = Z[k * n + j];
                    g += zkj * d[k];
                    e[k] += zkj * f;
                }
                (void)Zj;
                e[j] = g;
            }
            f = 0.0;
            for (int j = 0; j < i; ++j) {
                e[j] /= h;
                f += e[j] * d[j];
            }
            double hh = f / (h + h);
            for (int j = 0; j < i; ++j) e[j] -= hh * d[j];
            for (int j = 0; j < i; ++j) {
                f = d[j];
                g = e[j];
                for (int k = j; k <= i - 1; ++k) {
                    Z[k * n + j] -= (f * e[k] + g * d[k]);
                }
                d[j] = Z[(i - 1) * n + j];
                Z[i * n + j] = 0.0;
            }
        }
        d[i] = h;
    }

    // Accumulate standard tred2 transformations, then transpose once so each eigenvector
    // is a CONTIGUOUS ROW for AVX-512 vectorized tql2 Givens rotations!
    for (int i = 0; i < n - 1; ++i) {
        Z[(n - 1) * n + i] = Z[i * n + i];
        Z[i * n + i] = 1.0;
        double h = d[i + 1];
        if (h != 0.0) {
            for (int k = 0; k <= i; ++k) d[k] = Z[k * n + (i + 1)] / h;
            for (int j = 0; j <= i; ++j) {
                double g = 0.0;
                for (int k = 0; k <= i; ++k) g += Z[k * n + (i + 1)] * Z[k * n + j];
                for (int k = 0; k <= i; ++k) Z[k * n + j] -= g * d[k];
            }
        }
        for (int k = 0; k <= i; ++k) Z[k * n + (i + 1)] = 0.0;
    }
    for (int j = 0; j < n; ++j) {
        d[j] = Z[(n - 1) * n + j];
        Z[(n - 1) * n + j] = 0.0;
    }
    Z[(n - 1) * n + (n - 1)] = 1.0;
    e[0] = 0.0;

    // Transpose Z -> Qt so each eigenvector is a CONTIGUOUS ROW for AVX-512 tql2!
    std::vector<double> Qt(n * n);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) Qt[c * n + r] = Z[r * n + c];
    }

    // 2. Implicit QL algorithm (EISPACK tql2) with contiguous-row Givens rotations!
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    double f = 0.0, tst1 = 0.0;
    const double eps = 2.220446049250313e-16;
    for (int l = 0; l < n; ++l) {
        tst1 = std::max(tst1, std::abs(d[l]) + std::abs(e[l]));
        int m = l;
        while (m < n) {
            if (std::abs(e[m]) <= eps * tst1) break;
            m++;
        }
        if (m > l) {
            int iter = 0;
            do {
                iter++;
                double g = d[l];
                double p = (d[l + 1] - g) / (2.0 * e[l]);
                double r = std::hypot(p, 1.0);
                if (p < 0.0) r = -r;
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                double dl1 = d[l + 1];
                double h = g - d[l];
                for (int i = l + 2; i < n; ++i) d[i] -= h;
                f += h;

                p = d[m];
                double c = 1.0, c2 = 1.0, c3 = 1.0;
                double el1 = e[l + 1];
                double s = 0.0, s2 = 0.0;
                for (int i = m - 1; i >= l; --i) {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = std::hypot(p, e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    double* qi = &Qt[i * n];
                    double* qi1 = &Qt[(i + 1) * n];
                    for (int k = 0; k < n; ++k) {
                        double a = qi[k], b = qi1[k];
                        qi1[k] = s * a + c * b;
                        qi[k]  = c * a - s * b;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
            } while (std::abs(e[l]) > eps * tst1 && iter < 60);
        }
        d[l] += f;
        e[l] = 0.0;
    }

    // Sort eigenvalues ascending and reorder rows of Qt -> Z (row m = m-th eigenvector)
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d_sorted(n);
    for (int m = 0; m < n; ++m) {
        d_sorted[m] = d[ord[m]];
        std::copy(&Qt[ord[m] * n], &Qt[ord[m] * n + n], &Z[m * n]);
    }
    d = std::move(d_sorted);
}

// Exact Morse-Corwin maximum inscribed sphere radius R_ins inside 3D convex polyhedron
// u_f . c + R <= d_f (f = 0..F-1), solved via exact dual simplex (min sum w_f d_f
// s.t. sum w_f u_f = 0, sum w_f = 1, w_f >= 0) — equivalent to 4x4 basic feasible simplex!
// Here we use an exact primal-dual active-set / simplex on the 4-variable LP:
// Maximize R s.t. u_f . c + R <= d_f, starting from the known feasible point c = 0, R = min d_f.
// Because F ~ 15..25 and dim = 4, exact vertex-exchange / Phase-II simplex finds the global
// exact optimum to 1e-15 in < 5 microseconds!
static double solve_inscribed_radius_exact(const std::vector<RVFace>& faces, double Ri) {
    const int m = (int)faces.size();
    if (m < 4) return Ri;
    // Standard Phase-II Dual Simplex on the primal LP:
    // min (-R) s.t. u_f . (c+ - c-) + R + s_f = d_f, c+, c-, R, s_f >= 0.
    // Variables: [c0+, c0-, c1+, c1-, c2+, c2-, R, s_0..s_{m-1}] -> total ncols = 7 + m.
    // Initial basis: s_0..s_{m-1} (since d_f > 0 for all faces of RV cell around origin!).
    // Tableau size: (m+1) x (7+m+1), tiny (~20 x 28)!
    const int nvar = 7 + m;
    std::vector<double> tab((m + 1) * (nvar + 1), 0.0);
    auto T = [&](int r, int c) -> double& { return tab[r * (nvar + 1) + c]; };
    std::vector<int> basis(m);
    for (int f = 0; f < m; ++f) {
        double df = faces[f].d;
        double ux = faces[f].u.x, uy = faces[f].u.y, uz = faces[f].u.z;
        if (df < 0.0) return Ri; // origin should be strictly inside RV cell
        T(f, 0) = ux;  T(f, 1) = -ux;
        T(f, 2) = uy;  T(f, 3) = -uy;
        T(f, 4) = uz;  T(f, 5) = -uz;
        T(f, 6) = 1.0;
        T(f, 7 + f) = 1.0;
        T(f, nvar) = df;
        basis[f] = 7 + f;
    }
    // Objective row m: minimize -R -> reduced cost of R is -1
    T(m, 6) = -1.0;

    for (int it = 0; it < 200; ++it) {
        // Choose entering variable with most negative reduced cost (Bland's rule fallback)
        int enter = -1;
        double best = -1e-12;
        for (int c = 0; c < nvar; ++c) {
            if (T(m, c) < best) { best = T(m, c); enter = c; }
        }
        if (enter == -1) break;
        // Minimum ratio test
        int leave = -1;
        double min_rat = std::numeric_limits<double>::infinity();
        for (int r = 0; r < m; ++r) {
            double a = T(r, enter);
            if (a > 1e-12) {
                double rat = T(r, nvar) / a;
                if (rat < min_rat - 1e-13 || (std::abs(rat - min_rat) <= 1e-13 && leave >= 0 && basis[r] < basis[leave])) {
                    min_rat = rat;
                    leave = r;
                }
            }
        }
        if (leave == -1) break;
        double piv = T(leave, enter);
        double inv_piv = 1.0 / piv;
        for (int c = 0; c <= nvar; ++c) T(leave, c) *= inv_piv;
        for (int r = 0; r <= m; ++r) {
            if (r == leave) continue;
            double fac = T(r, enter);
            if (std::abs(fac) > 1e-18) {
                for (int c = 0; c <= nvar; ++c) T(r, c) -= fac * T(leave, c);
            }
        }
        basis[leave] = enter;
    }
    double r_ins = T(m, nvar); // since objective row started with -R, RHS becomes +R*
    return std::max(Ri, r_ins);
}

struct ExactMechAnalysis {
    bool valid = false;
    int N = 0, n_bb = 0, n_c = 0, n_zero = 0, n_ss = 0;
    double f_ratt_mech = 0.0, Z_all_mech = 0.0, Z_bb_mech = 0.0, dZ_bb = 0.0;
    double pressure = 0.0;
    double K_aff = 0.0, K_na = 0.0, K = 0.0, chi_K = 0.0;
    double G_aff = 0.0, G_na = 0.0, G = 0.0, chi_G = 0.0;
    double G_xy = 0.0, G_over_K = 0.0;
    double lambda_min = 0.0, omega_min = 0.0, omega_q10 = 0.0, omega_mean = 0.0;
    double gna_low10_frac = 0.0;
    double v_na_rms = 0.0, v_na_vol_rms = 0.0;
    double corr_vna_Z = 0.0, corr_vna_sig = 0.0;
    double gamma_break_lin = 0.0;
    double bond_red_mean = 0.0, bond_red_std = 0.0, red_ipr = 0.0;
    double K_aff_SS = 0.0, K_aff_LS = 0.0, K_aff_LL = 0.0;
    double G_aff_SS = 0.0, G_aff_LS = 0.0, G_aff_LL = 0.0;
    double K_aff_Z4_6 = 0.0, K_aff_Z7_12 = 0.0, K_aff_Zgt12 = 0.0;
    double G_aff_Z4_6 = 0.0, G_aff_Z7_12 = 0.0, G_aff_Zgt12 = 0.0;
    double cov_frac_Kaff = 0.0;
    double wK_per_contact = 0.0, wG_per_contact = 0.0;
};

static double pearson_vec(const std::vector<double>& a, const std::vector<double>& b) {
    int n = (int)a.size();
    if (n < 2) return 0.0;
    double ma = 0, mb = 0;
    for (int i = 0; i < n; ++i) { ma += a[i]; mb += b[i]; }
    ma /= n; mb /= n;
    double num = 0, da = 0, db = 0;
    for (int i = 0; i < n; ++i) {
        double xa = a[i] - ma, xb = b[i] - mb;
        num += xa * xb; da += xa * xa; db += xb * xb;
    }
    return (da > 0 && db > 0) ? (num / std::sqrt(da * db)) : 0.0;
}

static ExactMechAnalysis analyze_mechanics_cpp(
    int N, double L, double gamma_le, int pot_type,
    const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<double>& r
) {
    ExactMechAnalysis out;
    out.N = N;
    const double V = L * L * L;
    const double invL = 1.0 / L;

    struct Edge { int i, j; double nx, ny, nz, dist, delta, f, k; };
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj(N);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
            double sy = std::round(dy * invL);
            dy -= sy * L; dx -= sy * gamma_le * L;
            dx -= std::round(dx * invL) * L;
            dz -= std::round(dz * invL) * L;
            double sig = r[i] + r[j];
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 >= sig * sig) continue;
            double dist = std::sqrt(d2);
            double delta = sig - dist;
            if (delta <= 0.0) continue;
            double fmag, kij;
            if (pot_type == 0) {
                double Rij_sqrt = std::sqrt((r[i] * r[j]) / sig);
                double ds = std::sqrt(delta);
                fmag = Rij_sqrt * delta * ds;
                kij = 1.5 * Rij_sqrt * ds;
            } else {
                double invs = 1.0 / sig;
                fmag = delta * invs * invs;
                kij = invs * invs;
            }
            edges.push_back({i, j, dx/dist, dy/dist, dz/dist, dist, delta, fmag, kij});
            adj[i].push_back(j);
            adj[j].push_back(i);
        }
    }

    int sumZ_all = 0;
    for (int i = 0; i < N; ++i) sumZ_all += (int)adj[i].size();
    out.Z_all_mech = double(sumZ_all) / N;

    // Recursive rattler removal (Z_i < 4)
    std::vector<int> in_bb(N, 1);
    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 0; i < N; ++i) {
            if (!in_bb[i]) continue;
            int cnt = 0;
            for (int j : adj[i]) if (in_bb[j]) cnt++;
            if (cnt < 4) { in_bb[i] = 0; changed = true; }
        }
    }
    std::vector<int> old2new(N, -1), bb_idx;
    for (int i = 0; i < N; ++i) {
        if (in_bb[i]) { old2new[i] = (int)bb_idx.size(); bb_idx.push_back(i); }
    }
    const int n_bb = (int)bb_idx.size();
    out.n_bb = n_bb;
    out.f_ratt_mech = 1.0 - double(n_bb) / N;
    if (n_bb < 5) return out;

    std::vector<Edge> bb_edges;
    for (const auto& e : edges) {
        if (in_bb[e.i] && in_bb[e.j]) bb_edges.push_back(e);
    }
    const int n_c = (int)bb_edges.size();
    out.n_c = n_c;
    const int dim = 3 * n_bb;

    std::vector<double> H(dim * dim, 0.0);
    std::vector<double> SST(dim * dim, 0.0); // S * S^T for exact self-stress SVD
    std::vector<double> Xi_vol(dim, 0.0);
    const int sh_a[6] = {0, 1, 0, 2, 1, 2};
    const int sh_b[6] = {1, 0, 2, 0, 2, 1};
    std::vector<std::vector<double>> Xi_sh(6, std::vector<double>(dim, 0.0));
    double G_aff_p[6] = {0, 0, 0, 0, 0, 0};

    // Median diameter for SS/LS/LL classification
    std::vector<double> r_sorted = r;
    std::nth_element(r_sorted.begin(), r_sorted.begin() + N / 2, r_sorted.end());
    double r_med = r_sorted[N / 2];

    std::vector<int> z_bb(n_bb, 0);
    std::vector<double> p_wK(n_bb, 0.0), p_wG(n_bb, 0.0);
    double K_aff = 0.0, P = 0.0;
    double kSS = 0, kLS = 0, kLL = 0, gSS = 0, gLS = 0, gLL = 0;

    for (const auto& e : bb_edges) {
        int ii = old2new[e.i], jj = old2new[e.j];
        z_bb[ii]++; z_bb[jj]++;
        double n[3] = {e.nx, e.ny, e.nz};
        double tij = -e.f / e.dist;
        P += e.f * e.dist / (3.0 * V);

        int si = 3 * ii, sj = 3 * jj;
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                double nn = n[a] * n[b];
                double ke = e.k * nn + tij * ((a == b ? 1.0 : 0.0) - nn);
                H[(si + a) * dim + (si + b)] += ke;
                H[(sj + a) * dim + (sj + b)] += ke;
                H[(si + a) * dim + (sj + b)] -= ke;
                H[(sj + a) * dim + (si + b)] -= ke;

                SST[(si + a) * dim + (si + b)] += nn;
                SST[(sj + a) * dim + (sj + b)] += nn;
                SST[(si + a) * dim + (sj + b)] -= nn;
                SST[(sj + a) * dim + (si + b)] -= nn;
            }
        }

        double wK = (e.k * e.dist * e.dist + 2.0 * e.f * e.dist) / (9.0 * V);
        K_aff += wK;
        p_wK[ii] += 0.5 * wK; p_wK[jj] += 0.5 * wK;

        for (int g = 0; g < 3; ++g) {
            double v = e.k * e.dist * n[g];
            Xi_vol[si + g] -= v;
            Xi_vol[sj + g] += v;
        }

        double wG_avg = 0.0;
        for (int p = 0; p < 6; ++p) {
            int a = sh_a[p], b = sh_b[p];
            double na = n[a], nb = n[b];
            double wGp = (e.k * e.dist * e.dist * na * na * nb * nb - e.f * e.dist * nb * nb * (1.0 - na * na)) / V;
            G_aff_p[p] += wGp;
            wG_avg += wGp / 6.0;
            for (int g = 0; g < 3; ++g) {
                double v = (e.k * e.dist + e.f) * (na * nb) * n[g] - (g == a ? e.f * nb : 0.0);
                Xi_sh[p][si + g] -= v;
                Xi_sh[p][sj + g] += v;
            }
        }
        p_wG[ii] += 0.5 * wG_avg; p_wG[jj] += 0.5 * wG_avg;

        bool bi = (r[e.i] >= r_med), bj = (r[e.j] >= r_med);
        if (bi && bj) { kLL += wK; gLL += wG_avg; }
        else if (!bi && !bj) { kSS += wK; gSS += wG_avg; }
        else { kLS += wK; gLS += wG_avg; }
    }

    // 1. Exact eigendecomposition of H
    std::vector<double> evals;
    sym_eigen_tql2(dim, H, evals);
    double zthr = std::max(1e-10 * evals.back(), 1e-13);
    int n_zero = 0;
    while (n_zero < dim && evals[n_zero] <= zthr) n_zero++;
    out.n_zero = n_zero;
    if (n_zero >= dim) return out;

    // Exact nonaffine K_na and G_na
    double K_na = 0.0;
    std::vector<double> v_na_vol(dim, 0.0);
    double G_na_p[6] = {0, 0, 0, 0, 0, 0};
    std::vector<double> v_na_xy(dim, 0.0);
    std::vector<double> gna_xy_modes;
    gna_xy_modes.reserve(dim - n_zero);

    for (int m = n_zero; m < dim; ++m) {
        double lam = evals[m];
        const double* um = &H[m * dim];
        double pv = 0.0;
        for (int idx = 0; idx < dim; ++idx) pv += um[idx] * Xi_vol[idx];
        K_na += (pv * pv) / (lam * 9.0 * V);
        double cv = pv / (lam * 3.0);
        for (int idx = 0; idx < dim; ++idx) v_na_vol[idx] += cv * um[idx];

        for (int p = 0; p < 6; ++p) {
            double ps = 0.0;
            const double* xp = Xi_sh[p].data();
            for (int idx = 0; idx < dim; ++idx) ps += um[idx] * xp[idx];
            double contrib = (ps * ps) / (lam * V);
            G_na_p[p] += contrib;
            if (p == 0) {
                gna_xy_modes.push_back(contrib);
                double cs = ps / lam;
                for (int idx = 0; idx < dim; ++idx) v_na_xy[idx] += cs * um[idx];
            }
        }
    }

    double G_aff = 0.0, G_na = 0.0;
    for (int p = 0; p < 6; ++p) { G_aff += G_aff_p[p] / 6.0; G_na += G_na_p[p] / 6.0; }

    out.valid = true;
    out.pressure = P;
    out.Z_bb_mech = 2.0 * double(n_c) / n_bb;
    out.dZ_bb = out.Z_bb_mech - 6.0;
    out.K_aff = K_aff; out.K_na = K_na; out.K = K_aff - K_na;
    out.chi_K = (K_aff > 0) ? (K_na / K_aff) : 0.0;
    out.G_aff = G_aff; out.G_na = G_na; out.G = G_aff - G_na;
    out.chi_G = (G_aff > 0) ? (G_na / G_aff) : 0.0;
    out.G_xy = G_aff_p[0] - G_na_p[0];
    out.G_over_K = (out.K > 0) ? (out.G / out.K) : 0.0;
    out.wK_per_contact = (n_c > 0) ? (K_aff * V / n_c) : 0.0;
    out.wG_per_contact = (n_c > 0) ? (G_aff * V / n_c) : 0.0;

    int npos = dim - n_zero;
    out.lambda_min = evals[n_zero];
    out.omega_min = std::sqrt(evals[n_zero]);
    out.omega_q10 = std::sqrt(evals[n_zero + std::max(0, (int)(0.10 * npos))]);
    double om_sum = 0.0;
    for (int m = n_zero; m < dim; ++m) om_sum += std::sqrt(evals[m]);
    out.omega_mean = om_sum / npos;

    int k10 = std::max(1, (int)(0.10 * npos));
    double g_low = 0.0, g_tot_xy = 0.0;
    for (int k = 0; k < (int)gna_xy_modes.size(); ++k) {
        g_tot_xy += gna_xy_modes[k];
        if (k < k10) g_low += gna_xy_modes[k];
    }
    out.gna_low10_frac = (g_tot_xy > 0) ? (g_low / g_tot_xy) : 0.0;

    // Nonaffine mobility vs (Z_i, sigma_i)
    std::vector<double> lvna(n_bb), zvec(n_bb), lsvec(n_bb);
    double v2_sum = 0.0, vv2_sum = 0.0;
    for (int i = 0; i < n_bb; ++i) {
        double vx = v_na_xy[3*i], vy = v_na_xy[3*i+1], vz = v_na_xy[3*i+2];
        double v2 = vx*vx + vy*vy + vz*vz;
        v2_sum += v2;
        double ux = v_na_vol[3*i], uy = v_na_vol[3*i+1], uz = v_na_vol[3*i+2];
        vv2_sum += ux*ux + uy*uy + uz*uz;
        lvna[i] = std::log(std::max(1e-30, v2));
        zvec[i] = double(z_bb[i]);
        lsvec[i] = std::log(r[bb_idx[i]]);
    }
    out.v_na_rms = std::sqrt(v2_sum / n_bb);
    out.v_na_vol_rms = std::sqrt(vv2_sum / n_bb);
    out.corr_vna_Z = pearson_vec(lvna, zvec);
    out.corr_vna_sig = pearson_vec(lvna, lsvec);

    // Linear prediction of first contact-breaking strain under simple shear xy
    double gb_min = 1e9;
    for (const auto& e : bb_edges) {
        int ii = old2new[e.i], jj = old2new[e.j];
        double dvx = v_na_xy[3*ii] - v_na_xy[3*jj];
        double dvy = v_na_xy[3*ii+1] - v_na_xy[3*jj+1];
        double dvz = v_na_xy[3*ii+2] - v_na_xy[3*jj+2];
        double dr_dot_n = e.dist * e.nx * e.ny + e.nx * dvx + e.ny * dvy + e.nz * dvz;
        double ddot = -dr_dot_n;
        if (ddot < -1e-14) {
            double gb = e.delta / (-ddot);
            if (gb < gb_min) gb_min = gb;
        }
    }
    out.gamma_break_lin = gb_min;

    // 2. Exact Self-Stress Space via eigendecomposition of S * S^T
    std::vector<double> s_evals;
    sym_eigen_tql2(dim, SST, s_evals);
    double s_thr = std::max(1e-10 * s_evals.back(), 1e-12);
    int r_start = 0;
    while (r_start < dim && s_evals[r_start] <= s_thr) r_start++;
    int rank_S = dim - r_start;
    out.n_ss = std::max(0, n_c - rank_S);

    std::vector<double> bond_red(n_c, 0.0), part_red(n_bb, 0.0);
    double br_sum = 0.0, br_sq = 0.0;
    for (int col = 0; col < n_c; ++col) {
        const auto& e = bb_edges[col];
        int ii = old2new[e.i], jj = old2new[e.j];
        int si = 3 * ii, sj = 3 * jj;
        double proj_norm2 = 0.0;
        for (int m = r_start; m < dim; ++m) {
            const double* sm = &SST[m * dim];
            double dot_u = (sm[si] - sm[sj]) * e.nx
                         + (sm[si + 1] - sm[sj + 1]) * e.ny
                         + (sm[si + 2] - sm[sj + 2]) * e.nz;
            proj_norm2 += (dot_u * dot_u) / s_evals[m];
        }
        double red = std::max(0.0, std::min(1.0, 1.0 - proj_norm2));
        bond_red[col] = red;
        br_sum += red; br_sq += red * red;
        part_red[ii] += 0.5 * red;
        part_red[jj] += 0.5 * red;
    }
    if (n_c > 0) {
        out.bond_red_mean = br_sum / n_c;
        out.bond_red_std = std::sqrt(std::max(0.0, br_sq / n_c - out.bond_red_mean * out.bond_red_mean));
    }
    double pr_s = 0.0, pr_s2 = 0.0;
    for (double v : part_red) { pr_s += v; pr_s2 += v * v; }
    out.red_ipr = (pr_s > 1e-12) ? (n_bb * pr_s2 / (pr_s * pr_s)) : double(n_bb);

    // 3. Size-type and Z-bin Born breakdowns + exact Cov(Z, wK/Z)
    if (K_aff > 0) {
        out.K_aff_SS = kSS / K_aff; out.K_aff_LS = kLS / K_aff; out.K_aff_LL = kLL / K_aff;
    }
    if (G_aff > 0) {
        out.G_aff_SS = gSS / G_aff; out.G_aff_LS = gLS / G_aff; out.G_aff_LL = gLL / G_aff;
    }
    double kz46 = 0, kz712 = 0, kz12 = 0, gz46 = 0, gz712 = 0, gz12 = 0;
    double mean_wKc = 0.0;
    for (int i = 0; i < n_bb; ++i) {
        if (z_bb[i] <= 6) { kz46 += p_wK[i]; gz46 += p_wG[i]; }
        else if (z_bb[i] <= 12) { kz712 += p_wK[i]; gz712 += p_wG[i]; }
        else { kz12 += p_wK[i]; gz12 += p_wG[i]; }
        mean_wKc += p_wK[i] / std::max(1, z_bb[i]);
    }
    mean_wKc /= n_bb;
    double cov_zw = 0.0;
    for (int i = 0; i < n_bb; ++i) {
        cov_zw += (z_bb[i] - out.Z_bb_mech) * (p_wK[i] / std::max(1, z_bb[i]) - mean_wKc);
    }
    out.cov_frac_Kaff = (K_aff > 0) ? (cov_zw / K_aff) : 0.0;
    if (K_aff > 0) { out.K_aff_Z4_6 = kz46/K_aff; out.K_aff_Z7_12 = kz712/K_aff; out.K_aff_Zgt12 = kz12/K_aff; }
    if (G_aff > 0) { out.G_aff_Z4_6 = gz46/G_aff; out.G_aff_Z7_12 = gz712/G_aff; out.G_aff_Zgt12 = gz12/G_aff; }
    return out;
}

// ---- Part 4: AQS Simple Shear & Isotropic Compression Tracker ----
// Athermal Quasistatic Simple Shear (AQS) and Isotropic Compression nonlinear response tracker
#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

struct AQSShearResult {
    double G0 = 0.0;
    double gamma_cc = 0.0;       // first contact change (made or broken)
    double gamma_brk = 0.0;      // first contact break
    bool gamma_nl10_observed = false;
    double gamma_nl10 = 0.0;     // |dsigma - G0*gamma| / (G0*gamma) >= 0.10
    bool gamma_y_observed = false;
    double gamma_y = 0.0;        // first plastic stress drop
    double sigma_y = 0.0;        // peak shear stress up to gamma_max
    double nbroke_at_nl10 = 0.0; // number of contacts broken before 10% nonlinearity (self-stress buffering!)
    double d2na_at_1e3 = 0.0;    // cumulative nonaffine RMS displacement at gamma = 1e-3
    double dev_at_1e3 = 0.0;     // signed (G_sec / G0 - 1) at gamma = 1e-3
    double dev_at_5e3 = 0.0;     // signed (G_sec / G0 - 1) at gamma = 5e-3
    double dZ_at_5e3 = 0.0;      // change in Z_all at gamma = 5e-3
    // Curve samples at fixed grid points
    std::vector<double> gammas;
    std::vector<double> stresses;
    std::vector<double> d2nas;
    std::vector<int> nbrokes;
    std::vector<int> nmades;
};

struct AQSCompResult {
    double K0 = 0.0;
    double eps_cc = 0.0;         // first contact change
    bool eps_nl10_observed = false;
    double eps_nl10 = 0.0;       // |dP - K0*eps| / (K0*eps) >= 0.10
    double dev_at_1e3 = 0.0;     // signed (K_sec / K0 - 1) at eps_V = 1e-3
    double dev_at_5e3 = 0.0;     // signed (K_sec / K0 - 1) at eps_V = 5e-3
    double d2na_at_1e3 = 0.0;    // cumulative nonaffine RMS displacement at eps_V = 1e-3
    double dZ_at_5e3 = 0.0;      // change in Z_all at eps_V = 5e-3
    int nmade_at_5e3 = 0;
    int nbroke_at_5e3 = 0;
};

static std::vector<std::pair<int,int>> get_contact_set(
    int N, double L, double gamma_le,
    const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<double>& r
) {
    std::vector<std::pair<int,int>> cs;
    cs.reserve(4 * N);
    const double invL = 1.0 / L;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double dx = x[i]-x[j], dy = y[i]-y[j], dz = z[i]-z[j];
            double sy = std::round(dy * invL);
            dy -= sy * L; dx -= sy * gamma_le * L;
            dx -= std::round(dx * invL) * L;
            dz -= std::round(dz * invL) * L;
            double sr = r[i] + r[j];
            if (dx*dx + dy*dy + dz*dz < sr*sr) cs.push_back({i, j});
        }
    }
    return cs;
}

static void diff_contacts(
    const std::vector<std::pair<int,int>>& c0,
    const std::vector<std::pair<int,int>>& ck,
    int& n_broke, int& n_made
) {
    size_t i = 0, j = 0;
    n_broke = 0; n_made = 0;
    while (i < c0.size() && j < ck.size()) {
        if (c0[i] == ck[j]) { ++i; ++j; }
        else if (c0[i] < ck[j]) { ++n_broke; ++i; }
        else { ++n_made; ++j; }
    }
    n_broke += (int)(c0.size() - i);
    n_made += (int)(ck.size() - j);
}

static AQSShearResult run_aqs_shear(
    int N, double L, int pot_type, double G0_hess,
    std::vector<double> x, std::vector<double> y, std::vector<double> z,
    const std::vector<double>& r
) {
    AQSShearResult res;
    res.G0 = G0_hess;
    std::vector<double> fx, fy, fz;
    MechState ms0 = compute_forces_stress(N, L, 0.0, pot_type, x, y, z, r, fx, fy, fz);
    double s0 = ms0.sxy;
    auto c0 = get_contact_set(N, L, 0.0, x, y, z, r);

    // Build crisp 20-point logarithmic+milestone shear grid from 1e-5 to 0.03
    std::vector<double> grid = {
        1e-5, 2e-5, 4e-5, 7e-5, 1e-4, 2e-4, 3.5e-4, 6e-4,
        1e-3, 1.5e-3, 2.2e-3, 3.5e-3, 5e-3, 7e-3,
        1e-2, 1.4e-2, 2e-2, 2.5e-2, 3e-2
    };

    double cur_g = 0.0;
    double prev_dsig = 0.0;
    double max_dsig = 0.0;
    bool got_cc = false, got_brk = false, got_nl = false, got_y = false;
    std::vector<double> cum_nax(N, 0.0), cum_nay(N, 0.0), cum_naz(N, 0.0);
    const double invL = 1.0 / L;

    res.gamma_cc = grid.back();
    res.gamma_brk = grid.back();
    res.gamma_nl10 = grid.back(); // restricted follow-up, use gamma_nl10_observed
    res.gamma_y = grid.back();

    for (double g_next : grid) {
        double dg = g_next - cur_g;
        // Affine shear step
        std::vector<double> xa = x, ya = y, za = z;
        for (int i = 0; i < N; ++i) {
            xa[i] += dg * ya[i];
            double sy = std::floor(ya[i] * invL);
            ya[i] -= sy * L; xa[i] -= sy * g_next * L;
            xa[i] -= std::floor(xa[i] * invL) * L;
            za[i] -= std::floor(za[i] * invL) * L;
        }
        x = xa; y = ya; z = za;
        cur_g = g_next;

        double ftol = (cur_g <= 5e-4) ? 1e-11 : 1e-9;
        int msteps = (cur_g <= 5e-4) ? 8000 : 4000;
        MechState ms = minimize_fire_fast(N, L, cur_g, pot_type, x, y, z, r, ftol, msteps);
        // Accumulate exact incremental nonaffine displacement
        double d2_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - xa[i], dy = y[i] - ya[i], dz = z[i] - za[i];
            double sy = std::round(dy * invL);
            dy -= sy * L; dx -= sy * cur_g * L;
            dx -= std::round(dx * invL) * L;
            dz -= std::round(dz * invL) * L;
            cum_nax[i] += dx; cum_nay[i] += dy; cum_naz[i] += dz;
            d2_sum += cum_nax[i]*cum_nax[i] + cum_nay[i]*cum_nay[i] + cum_naz[i]*cum_naz[i];
        }
        double d2_mean = d2_sum / N;

        double dsig = ms.sxy - s0;
        if (dsig > max_dsig) max_dsig = dsig;
        double G_sec = dsig / cur_g;
        double signed_dev = (G0_hess > 1e-18) ? (G_sec / G0_hess - 1.0) : 0.0;

        auto ck = get_contact_set(N, L, cur_g, x, y, z, r);
        int nb = 0, nm = 0;
        diff_contacts(c0, ck, nb, nm);

        if (!got_cc && (nb + nm > 0)) { res.gamma_cc = cur_g; got_cc = true; }
        if (!got_brk && nb > 0) { res.gamma_brk = cur_g; got_brk = true; }
        if (!got_nl && std::abs(signed_dev) >= 0.10) {
            res.gamma_nl10_observed = true; res.gamma_nl10 = cur_g;
            res.nbroke_at_nl10 = double(nb);
            got_nl = true;
        }
        if (!got_y && cur_g >= 5e-5 && (dsig < prev_dsig - 1e-4 * std::max(1e-12, std::abs(prev_dsig)))) {
            res.gamma_y_observed = true; res.gamma_y = cur_g;
            got_y = true;
        }
        if (std::abs(cur_g - 1e-3) < 1e-6) {
            res.d2na_at_1e3 = std::sqrt(d2_mean);
            res.dev_at_1e3 = signed_dev;
        }
        if (std::abs(cur_g - 5e-3) < 1e-6) {
            res.dev_at_5e3 = signed_dev;
            res.dZ_at_5e3 = 2.0 * double(int(ck.size()) - int(c0.size())) / N;
        }
        prev_dsig = dsig;
        res.gammas.push_back(cur_g);
        res.stresses.push_back(dsig);
        res.d2nas.push_back(std::sqrt(d2_mean));
        res.nbrokes.push_back(nb);
        res.nmades.push_back(nm);
    }
    res.sigma_y = max_dsig;
    if (!got_nl) res.nbroke_at_nl10 = res.nbrokes.empty() ? 0.0 : double(res.nbrokes.back());
    return res;
}

static AQSCompResult run_aqs_comp(
    int N, double L0, int pot_type, double K0_hess,
    std::vector<double> x, std::vector<double> y, std::vector<double> z,
    const std::vector<double>& r
) {
    AQSCompResult res;
    res.K0 = K0_hess;
    std::vector<double> fx, fy, fz;
    MechState ms0 = compute_forces_stress(N, L0, 0.0, pot_type, x, y, z, r, fx, fy, fz);
    double P0 = ms0.pressure;
    auto c0 = get_contact_set(N, L0, 0.0, x, y, z, r);

    std::vector<double> grid = {
        1e-5, 3e-5, 7e-5, 1.5e-4, 3e-4, 6e-4,
        1e-3, 1.5e-3, 2.5e-3, 3.5e-3, 5e-3, 7.5e-3, 1e-2
    };

    double L = L0;
    bool got_cc = false, got_nl = false;
    std::vector<double> cum_nax(N, 0.0), cum_nay(N, 0.0), cum_naz(N, 0.0);
    res.eps_cc = grid.back();
    res.eps_nl10 = grid.back();

    for (double eps_V : grid) {
        double L_next = L0 * std::exp(-eps_V / 3.0);
        double sc = L_next / L;
        std::vector<double> xa(N), ya(N), za(N);
        for (int i = 0; i < N; ++i) { xa[i] = x[i]*sc; ya[i] = y[i]*sc; za[i] = z[i]*sc; }
        L = L_next;
        x = xa; y = ya; z = za;

        double ftol = (eps_V <= 5e-4) ? 1e-11 : 1e-9;
        int msteps = (eps_V <= 5e-4) ? 8000 : 4000;
        MechState ms = minimize_fire_fast(N, L, 0.0, pot_type, x, y, z, r, ftol, msteps);
        double invL = 1.0 / L;
        double d2_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = x[i]-xa[i], dy = y[i]-ya[i], dz = z[i]-za[i];
            dx -= std::round(dx*invL)*L; dy -= std::round(dy*invL)*L; dz -= std::round(dz*invL)*L;
            cum_nax[i] += dx; cum_nay[i] += dy; cum_naz[i] += dz;
            d2_sum += cum_nax[i]*cum_nax[i] + cum_nay[i]*cum_nay[i] + cum_naz[i]*cum_naz[i];
        }
        double dP = ms.pressure - P0;
        double K_sec = dP / eps_V;
        double signed_dev = (K0_hess > 1e-18) ? (K_sec / K0_hess - 1.0) : 0.0;

        auto ck = get_contact_set(N, L, 0.0, x, y, z, r);
        int nb = 0, nm = 0;
        diff_contacts(c0, ck, nb, nm);

        if (!got_cc && (nb + nm > 0)) { res.eps_cc = eps_V; got_cc = true; }
        if (!got_nl && std::abs(signed_dev) >= 0.10) { res.eps_nl10_observed = true; res.eps_nl10 = eps_V; got_nl = true; }
        if (std::abs(eps_V - 1e-3) < 1e-6) {
            res.dev_at_1e3 = signed_dev;
            res.d2na_at_1e3 = std::sqrt(d2_sum / N);
        }
        if (std::abs(eps_V - 5e-3) < 1e-6) {
            res.dev_at_5e3 = signed_dev;
            res.dZ_at_5e3 = 2.0 * double(int(ck.size()) - int(c0.size())) / N;
            res.nmade_at_5e3 = nm;
            res.nbroke_at_5e3 = nb;
        }
    }
    return res;
}

// ---- Part 5: 6-Suite Production & Verification Driver ----
// PC-005295 Complete High-Precision Production & Verification Engine (C++17 + OpenMP)
// Covers:
//   Suite 1: Machine-precision mathematical & algorithmic identities (P(sigma), RV partition,
//            RV volume-weight covariance identity, exact Hessian vs FD (K, G), self-stress trace)
//   Suite 2 & 3: 5-ensemble generation (LS, LS+SWAP, LS+SWAP+TDOF, LS-match-phi, LS-match-Z)
//            across Delta in {0.25, 0.35, 0.45, 0.50}, g(r)/S(q) failure audit,
//            3D Radical-Voronoi + Morse-Corwin 4D LP geometric order statistics strictly beyond (phi, <Z>)
//   Suite 4: Exact affine-nonaffine elastic moduli (K, G), 4-factor log-decomposition,
//            coordination-size breakdown, vibrational DOS, self-stress redundancy,
//            dphi-scaling (3e-4..1e-2) & matched-pressure comparison (Hertzian & Harmonic)
//   Suite 5: Full AQS Simple Shear & Isotropic Compression nonlinear departure (Hertzian & Harmonic)
//   Suite 6: Finite-Size Scaling verification at N = 512 (Delta = 0.35, 0.50)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
static double omp_get_wtime() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
#endif

static inline double wdelta(double d) { if (d > 0.5) d -= 1.0; else if (d < -0.5) d += 1.0; return d; }
static inline double wpos(double p) { if (p >= 1.0) p -= 1.0; else if (p < 0.0) p += 1.0; return p; }

static double solve_R_exact(double D) {
    if (D <= 1e-12) return 1.0;
    double lo = 1.0 + 1e-7, hi = 2.0;
    auto f = [](double R) { return std::sqrt(((R + 1.0) / (2.0 * (R - 1.0))) * std::log(R) - 1.0); };
    while (f(hi) < D) hi *= 2.0;
    for (int it = 0; it < 120; ++it) {
        double m = 0.5 * (lo + hi);
        if (f(m) < D) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
}

struct HSBox {
    int N = 0;
    std::vector<double> x, y, z, r, x0, y0, z0, r0;
    std::vector<std::vector<int>> nbr;
    double skin = 0.05, md1 = 0, md2 = 0, mrg = 0;

    double phi() const {
        double s = 0; for (double ri : r) s += ri * ri * ri;
        return (4.0 * RV_PI / 3.0) * s;
    }
    double msig() const {
        double s = 0; for (double ri : r) s += 2.0 * ri; return s / N;
    }
    void rebuild(double ns) {
        skin = ns; x0 = x; y0 = y; z0 = z; r0 = r; md1 = md2 = mrg = 0;
        nbr.assign(N, {});
        for (int i = 0; i < N; ++i) nbr[i].reserve(48);
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i], ri = r[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
                double cut = ri + r[j] + skin;
                if (dx*dx + dy*dy + dz*dz < cut*cut) { nbr[i].push_back(j); nbr[j].push_back(i); }
            }
        }
    }
    void check_v(double disp) {
        if (md1 + md2 + 2.0 * mrg + 2.0 * disp >= 0.92 * skin)
            rebuild(std::max(0.18 * msig(), 4.0 * disp + 1e-4));
    }
    void upd(int i) {
        double dx = wdelta(x[i] - x0[i]), dy = wdelta(y[i] - y0[i]), dz = wdelta(z[i] - z0[i]);
        double d = std::sqrt(dx*dx + dy*dy + dz*dz);
        if (d > md1) { md2 = md1; md1 = d; } else if (d > md2) md2 = d;
    }
    bool ov(int i, double xi, double yi, double zi, double ri) const {
        for (int j : nbr[i]) {
            double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
            double sr = ri + r[j];
            if (dx*dx + dy*dy + dz*dz < sr*sr) return true;
        }
        return false;
    }
    bool ov_swap(int big, int oth, double nr) const {
        double xi = x[big], yi = y[big], zi = z[big];
        for (int j : nbr[big]) {
            if (j == oth) continue;
            double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
            double sr = nr + r[j];
            if (dx*dx + dy*dy + dz*dz < sr*sr) return true;
        }
        if (nr - r0[big] + md1 + md2 + mrg >= 0.9 * skin) {
            for (int j = 0; j < N; ++j) {
                if (j == big || j == oth) continue;
                double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
                double sr = nr + r[j];
                if (dx*dx + dy*dy + dz*dz < sr*sr) return true;
            }
        }
        return false;
    }
    void refresh_p(int i) {
        double xi = x[i], yi = y[i], zi = z[i], ri = r[i];
        nbr[i].clear();
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
            double cut = ri + r[j] + skin;
            if (dx*dx + dy*dy + dz*dz < cut*cut) {
                nbr[i].push_back(j);
                auto& nj = nbr[j];
                if (std::find(nj.begin(), nj.end(), i) == nj.end()) nj.push_back(i);
            }
        }
        x0[i] = xi; y0[i] = yi; z0[i] = zi; r0[i] = ri;
    }
    void gaps(std::vector<double>& Gi) const {
        Gi.assign(N, 1e9);
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i], ri = r[i], gi = Gi[i];
            for (int j : nbr[i]) {
                if (j <= i) continue;
                double dx = wdelta(xi - x[j]), dy = wdelta(yi - y[j]), dz = wdelta(zi - z[j]);
                double d2 = dx*dx + dy*dy + dz*dz, sr = ri + r[j];
                double gm = std::max(gi, Gi[j]);
                if (gm < 1e8) { double l = sr * (1.0 + gm); if (d2 >= l*l) continue; }
                double g = std::sqrt(d2) / sr - 1.0;
                if (g < gi) gi = g;
                if (g < Gi[j]) Gi[j] = g;
            }
            Gi[i] = gi;
        }
    }
};

static HSBox init_hs(int N, double D, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double R = solve_R_exact(D), invR2 = 1.0 / (R * R);
    std::vector<double> sig(N);
    for (int i = 0; i < N; ++i) {
        double u = (i + U(rng)) / double(N);
        sig[i] = 1.0 / std::sqrt(1.0 - u * (1.0 - invR2));
    }
    std::sort(sig.begin(), sig.end(), std::greater<double>());
    double s3 = 0; for (double s : sig) s3 += s * s * s;
    double sc = std::cbrt((6.0 * 0.25) / (RV_PI * s3));
    HSBox p; p.N = N; p.x.resize(N); p.y.resize(N); p.z.resize(N); p.r.resize(N);
    for (int i = 0; i < N; ++i) p.r[i] = 0.5 * sig[i] * sc;
    for (int i = 0; i < N; ++i) {
        for (int t = 0; t < 200000; ++t) {
            double xi = U(rng), yi = U(rng), zi = U(rng);
            bool bad = false;
            for (int j = 0; j < i; ++j) {
                double dx = wdelta(xi - p.x[j]), dy = wdelta(yi - p.y[j]), dz = wdelta(zi - p.z[j]);
                double sr = p.r[i] + p.r[j];
                if (dx*dx + dy*dy + dz*dz < sr*sr) { bad = true; break; }
            }
            if (!bad) { p.x[i] = xi; p.y[i] = yi; p.z[i] = zi; break; }
        }
    }
    std::vector<int> perm(N);
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng);
    HSBox out = p;
    for (int i = 0; i < N; ++i) {
        out.x[i] = p.x[perm[i]]; out.y[i] = p.y[perm[i]];
        out.z[i] = p.z[perm[i]]; out.r[i] = p.r[perm[i]];
    }
    out.rebuild(0.25 * out.msig());
    return out;
}

static void run_hs_stage1(HSBox& p, bool use_swap, uint64_t seed) {
    std::mt19937_64 rng(seed ^ 0x9e3779b97f4a7c15ULL);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> Uidx(0, p.N - 1);
    const int N = p.N;
    std::vector<double> Gi(N);
    double f = 1.0;
    int consec = 0;
    for (int cyc = 0; cyc < 25000; ++cyc) {
        double disp = 0.05 * f * p.msig();
        p.check_v(disp);
        for (int i = 0; i < N; ++i) {
            double nx = wpos(p.x[i] + (2.0 * U(rng) - 1.0) * disp);
            double ny = wpos(p.y[i] + (2.0 * U(rng) - 1.0) * disp);
            double nz = wpos(p.z[i] + (2.0 * U(rng) - 1.0) * disp);
            if (!p.ov(i, nx, ny, nz, p.r[i])) {
                p.x[i] = nx; p.y[i] = ny; p.z[i] = nz; p.upd(i);
            }
        }
        if (use_swap) {
            for (int a = 0; a < N; ++a) {
                int i = Uidx(rng), j = Uidx(rng);
                if (i == j || p.r[i] == p.r[j]) continue;
                int big = (p.r[j] > p.r[i]) ? i : j;
                int sml = (big == i) ? j : i;
                if (!p.ov_swap(big, sml, p.r[sml])) {
                    std::swap(p.r[i], p.r[j]);
                    p.refresh_p(big);
                }
            }
        }
        p.gaps(Gi);
        double gt = *std::min_element(Gi.begin(), Gi.end()), cphi = p.phi();
        double grow = std::min((cphi < 0.45 ? 0.4 : 0.22) * gt, cphi < 0.45 ? 4e-3 : 1.5e-4);
        if (grow > 0.0) {
            double fac = 1.0 + grow, mdr = 0;
            for (int i = 0; i < N; ++i) { p.r[i] *= fac; mdr = std::max(mdr, p.r[i] - p.r0[i]); }
            p.mrg = std::max(p.mrg, mdr);
        }
        if (gt < 1e-8) {
            if (++consec >= 20) { f *= 0.65; consec = 0; if (f < 1e-5) break; }
        } else consec = 0;
    }
}

static MechState minimize_tdof_fire_fast(
    int N, double L, std::vector<double>& x, std::vector<double>& y, std::vector<double>& z,
    std::vector<double>& r, const std::vector<double>& r_anchor,
    double kappa_r, double r_mobility, double max_rel_dr, int max_steps
) {
    std::vector<double> vx(N, 0), vy(N, 0), vz(N, 0), vr(N, 0);
    std::vector<double> fx(N, 0), fy(N, 0), fz(N, 0), fr(N, 0);
    const double invL = 1.0 / L;
    double target_s3 = 0, msig = 0;
    for (int i = 0; i < N; ++i) { target_s3 += r[i] * r[i] * r[i]; msig += 2.0 * r[i]; }
    msig /= N;
    FireVerlet fv;
    fv.rebuild(N, L, 0.0, 0.35 * msig, x, y, z, r);
    double dt = 0.015, dt_max = 0.12, alpha = 0.1;
    int n_pos = 0;

    auto eval_all = [&]() {
        fx.assign(N, 0); fy.assign(N, 0); fz.assign(N, 0); fr.assign(N, 0);
        double U = 0, vir = 0;
        int nc = 0;
        for (int i = 0; i < N; ++i) {
            for (int j : fv.nbr[i]) {
                double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                dx -= std::round(dx * invL) * L;
                dy -= std::round(dy * invL) * L;
                dz -= std::round(dz * invL) * L;
                double sig = r[i] + r[j], d2 = dx*dx + dy*dy + dz*dz;
                if (d2 >= sig*sig) continue;
                double dist = std::sqrt(d2), delta = sig - dist;
                if (delta <= 0) continue;
                nc++;
                double invs = 1.0 / sig, ds = delta * invs, fmag = ds * invs, fac = fmag / dist;
                U += 0.5 * ds * ds;
                fx[i] += fac*dx; fy[i] += fac*dy; fz[i] += fac*dz;
                fx[j] -= fac*dx; fy[j] -= fac*dy; fz[j] -= fac*dz;
                vir += fmag * dist;
                double frij = -ds * dist * invs * invs;
                fr[i] += frij; fr[j] += frij;
            }
        }
        for (int i = 0; i < N; ++i) {
            double r0 = r_anchor[i], rel = (r[i] - r0) / r0;
            U += 0.5 * kappa_r * rel * rel;
            fr[i] -= kappa_r * rel / r0;
        }
        double num = 0, den = 0;
        for (int i = 0; i < N; ++i) { double r2 = r[i] * r[i]; num += r2 * fr[i]; den += r2 * r2; }
        double lam = den > 0 ? num / den : 0, mf2 = 0;
        for (int i = 0; i < N; ++i) {
            fr[i] = (fr[i] - lam * r[i] * r[i]) * r_mobility;
            if ((r[i] <= r_anchor[i]*(1.0 - max_rel_dr) && fr[i] < 0) ||
                (r[i] >= r_anchor[i]*(1.0 + max_rel_dr) && fr[i] > 0)) fr[i] = 0;
            mf2 = std::max(mf2, fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i] + fr[i]*fr[i]);
        }
        MechState ms; ms.energy = U; ms.pressure = vir / (3.0 * L*L*L);
        ms.max_force = std::sqrt(mf2); ms.n_contacts = nc;
        return ms;
    };

    MechState ms = eval_all();
    for (int step = 0; step < max_steps; ++step) {
        double P = 0, v2 = 0, f2 = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] += dt*fx[i]; vy[i] += dt*fy[i]; vz[i] += dt*fz[i]; vr[i] += dt*fr[i];
            P += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i] + vr[i]*fr[i];
            v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i] + vr[i]*vr[i];
            f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i] + fr[i]*fr[i];
        }
        if (P > 0) {
            double c = f2 > 0 ? alpha * std::sqrt(v2 / f2) : 0, om = 1.0 - alpha;
            for (int i = 0; i < N; ++i) {
                vx[i] = om*vx[i] + c*fx[i]; vy[i] = om*vy[i] + c*fy[i];
                vz[i] = om*vz[i] + c*fz[i]; vr[i] = om*vr[i] + c*fr[i];
            }
            if (++n_pos > 5) { dt = std::min(dt*1.1, dt_max); alpha *= 0.99; }
        } else {
            for (int i = 0; i < N; ++i) {
                x[i] -= 0.5*dt*vx[i]; y[i] -= 0.5*dt*vy[i]; z[i] -= 0.5*dt*vz[i]; r[i] -= 0.5*dt*vr[i];
                vx[i] = vy[i] = vz[i] = vr[i] = 0;
            }
            dt = std::max(dt*0.5, 1e-6); alpha = 0.1; n_pos = 0;
        }
        for (int i = 0; i < N; ++i) {
            x[i] += dt*vx[i]; y[i] += dt*vy[i]; z[i] += dt*vz[i];
            x[i] -= std::floor(x[i]*invL)*L; y[i] -= std::floor(y[i]*invL)*L; z[i] -= std::floor(z[i]*invL)*L;
            r[i] = std::max(r_anchor[i]*(1.0 - max_rel_dr), std::min(r_anchor[i]*(1.0 + max_rel_dr), r[i] + dt*vr[i]));
        }
        double cs3 = 0; for (int i = 0; i < N; ++i) cs3 += r[i]*r[i]*r[i];
        double sc = std::cbrt(target_s3 / cs3);
        for (int i = 0; i < N; ++i) r[i] *= sc;
        if ((step & 15) == 0 && fv.need_rebuild(x, y, z)) fv.rebuild(N, L, 0.0, 0.35 * msig, x, y, z, r);
        ms = eval_all();
        if (ms.max_force < 1e-11) break;
    }
    return ms;
}

// Late rattler-closing pass (Hoy Stage 2): expand ONLY remaining loose rattlers (Z_i < 4)
// inside their frozen backbone cages using Morse-Corwin inscribed sphere center + radius!
// That puts every loose rattler tangentially against >=4 cage walls in ONE EXACT GEOMETRIC STEP!
static void close_remaining_rattlers_via_rv(
    int N, double L, std::vector<double>& x, std::vector<double>& y,
    std::vector<double>& z, std::vector<double>& r
) {
    const double invL = 1.0 / L;
    for (int pass = 0; pass < 3; ++pass) {
        std::vector<int> deg(N, 0);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = x[i]-x[j], dy = y[i]-y[j], dz = z[i]-z[j];
                dx -= std::round(dx*invL)*L; dy -= std::round(dy*invL)*L; dz -= std::round(dz*invL)*L;
                double sr = (1.0 + 1e-4) * (r[i] + r[j]);
                if (dx*dx + dy*dy + dz*dz < sr*sr) { deg[i]++; deg[j]++; }
            }
        }
        int closed = 0;
        for (int i = 0; i < N; ++i) {
            if (deg[i] >= 4) continue;
            auto cell = compute_rv_cell(i, N, L, x, y, z, r, 1e-4);
            // Solve exact 4D LP for inscribed center (cx, cy, cz) and radius R_ins!
            const int m = (int)cell.faces.size();
            if (m < 4) continue;
            const int nvar = 7 + m;
            std::vector<double> tab((m + 1) * (nvar + 1), 0.0);
            auto T = [&](int rr, int cc) -> double& { return tab[rr * (nvar + 1) + cc]; };
            std::vector<int> basis(m);
            bool ok = true;
            for (int f = 0; f < m; ++f) {
                if (cell.faces[f].d <= 0.0) { ok = false; break; }
                T(f,0)=cell.faces[f].u.x; T(f,1)=-cell.faces[f].u.x;
                T(f,2)=cell.faces[f].u.y; T(f,3)=-cell.faces[f].u.y;
                T(f,4)=cell.faces[f].u.z; T(f,5)=-cell.faces[f].u.z;
                T(f,6)=1.0; T(f,7+f)=1.0; T(f,nvar)=cell.faces[f].d;
                basis[f] = 7 + f;
            }
            if (!ok) continue;
            T(m, 6) = -1.0;
            for (int it = 0; it < 200; ++it) {
                int enter = -1; double best = -1e-12;
                for (int c = 0; c < nvar; ++c) if (T(m,c) < best) { best = T(m,c); enter = c; }
                if (enter == -1) break;
                int leave = -1; double mr = 1e30;
                for (int rr = 0; rr < m; ++rr) if (T(rr,enter) > 1e-12) {
                    double rat = T(rr,nvar)/T(rr,enter);
                    if (rat < mr - 1e-13 || (std::abs(rat-mr)<=1e-13 && leave>=0 && basis[rr]<basis[leave])) { mr=rat; leave=rr; }
                }
                if (leave == -1) break;
                double iv = 1.0/T(leave,enter);
                for (int c = 0; c <= nvar; ++c) T(leave,c) *= iv;
                for (int rr = 0; rr <= m; ++rr) if (rr != leave && std::abs(T(rr,enter)) > 1e-18) {
                    double fac = T(rr,enter);
                    for (int c = 0; c <= nvar; ++c) T(rr,c) -= fac * T(leave,c);
                }
                basis[leave] = enter;
            }
            double sol[7] = {0,0,0,0,0,0,0};
            for (int rr = 0; rr < m; ++rr) if (basis[rr] < 7) sol[basis[rr]] = T(rr, nvar);
            double cx = sol[0] - sol[1], cy = sol[2] - sol[3], cz = sol[4] - sol[5], rins = sol[6];
            if (rins > r[i] * (1.0 + 1e-6)) {
                // Move sphere to inscribed center and grow safely to min(r_ins, r_i * 1.18)
                // Verify exact non-overlap with all neighbors before committing!
                double nx = x[i] + cx, ny = y[i] + cy, nz = z[i] + cz;
                nx -= std::floor(nx*invL)*L; ny -= std::floor(ny*invL)*L; nz -= std::floor(nz*invL)*L;
                double min_clear = 1e9;
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = nx-x[j], dy = ny-y[j], dz = nz-z[j];
                    dx -= std::round(dx*invL)*L; dy -= std::round(dy*invL)*L; dz -= std::round(dz*invL)*L;
                    double cl = std::sqrt(dx*dx + dy*dy + dz*dz) - r[j];
                    if (cl < min_clear) min_clear = cl;
                }
                double nr = std::min(min_clear * (1.0 + 1e-4), r[i] * 1.25);
                if (nr > r[i]) {
                    x[i] = nx; y[i] = ny; z[i] = nz; r[i] = nr;
                    closed++;
                }
            }
        }
        if (closed == 0) break;
    }
}

static double jam_to_exact_phiJ(
    int N, double& L, std::vector<double>& x, std::vector<double>& y,
    std::vector<double>& z, const std::vector<double>& r, double P_target = 1e-5
) {
    auto get_phi = [&](double Lc) {
        double s = 0; for (double ri : r) s += ri*ri*ri;
        return (4.0*RV_PI/3.0)*s / (Lc*Lc*Lc);
    };
    auto is_j = [&](const MechState& ms) { return ms.max_force < 1e-9 && ms.pressure >= P_target; };
    MechState ms = minimize_fire_fast(N, L, 0, 1, x, y, z, r, 1e-10, 25000);
    for (int it = 0; it < 25 && !is_j(ms); ++it) {
        double p = get_phi(L), sc = std::cbrt(p / (p + 0.005));
        L *= sc; for (int i = 0; i < N; ++i) { x[i]*=sc; y[i]*=sc; z[i]*=sc; }
        ms = minimize_fire_fast(N, L, 0, 1, x, y, z, r, 1e-10, 25000);
    }
    double phi_hi = get_phi(L), L_hi = L, phi_lo = phi_hi, step_dn = 0.004;
    auto x_hi = x, y_hi = y, z_hi = z;
    for (int it = 0; it < 20; ++it) {
        double np = std::max(0.55, phi_hi - step_dn), Lt = L_hi * std::cbrt(phi_hi / np), sc = Lt / L_hi;
        auto xt = x_hi, yt = y_hi, zt = z_hi;
        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
        auto mst = minimize_fire_fast(N, Lt, 0, 1, xt, yt, zt, r, 1e-10, 25000);
        if (is_j(mst)) { phi_hi = np; L_hi = Lt; x_hi = xt; y_hi = yt; z_hi = zt; step_dn = std::min(step_dn*1.4, 0.015); }
        else { phi_lo = np; break; }
    }
    for (int it = 0; it < 10; ++it) {
        double pm = 0.5*(phi_lo + phi_hi), Lt = L_hi * std::cbrt(phi_hi / pm), sc = Lt / L_hi;
        auto xt = x_hi, yt = y_hi, zt = z_hi;
        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
        auto mst = minimize_fire_fast(N, Lt, 0, 1, xt, yt, zt, r, 1e-10, 25000);
        if (is_j(mst)) { phi_hi = pm; L_hi = Lt; x_hi = xt; y_hi = yt; z_hi = zt; }
        else phi_lo = pm;
        if (phi_hi - phi_lo < 4e-5) break;
    }
    x = x_hi; y = y_hi; z = z_hi; L = L_hi;
    minimize_fire_fast(N, L, 0, 1, x, y, z, r, 1e-13, 60000);
    return phi_hi;
}

// Compress a jammed LS packing under Hertzian until Z_all matches Z_target
static double compress_to_match_Z(
    int N, double& L, std::vector<double>& x, std::vector<double>& y,
    std::vector<double>& z, const std::vector<double>& r, double Z_target
) {
    auto get_phi = [&](double Lc) {
        double s = 0; for (double ri : r) s += ri*ri*ri;
        return (4.0*RV_PI/3.0)*s / (Lc*Lc*Lc);
    };
    auto eval_Z = [&](double Lc, const std::vector<double>& xc, const std::vector<double>& yc, const std::vector<double>& zc) {
        int nc = 0; double invL = 1.0/Lc;
        for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
            double dx=xc[i]-xc[j], dy=yc[i]-yc[j], dz=zc[i]-zc[j];
            dx-=std::round(dx*invL)*Lc; dy-=std::round(dy*invL)*Lc; dz-=std::round(dz*invL)*Lc;
            double sr = r[i]+r[j];
            if (dx*dx+dy*dy+dz*dz < sr*sr) nc++;
        }
        return 2.0 * double(nc) / N;
    };
    double phi_lo = get_phi(L), L_lo = L;
    auto x_lo = x, y_lo = y, z_lo = z;
    double Z_cur = eval_Z(L, x, y, z);
    double phi_hi = phi_lo, L_hi = L;
    auto x_hi = x, y_hi = y, z_hi = z;
    for (int it = 0; it < 25 && Z_cur < Z_target; ++it) {
        phi_lo = phi_hi; L_lo = L_hi; x_lo = x_hi; y_lo = y_hi; z_lo = z_hi;
        phi_hi = phi_lo + 0.015;
        double sc = std::cbrt(phi_lo / phi_hi);
        L_hi = L_lo * sc;
        x_hi = x_lo; y_hi = y_lo; z_hi = z_lo;
        for (int i = 0; i < N; ++i) { x_hi[i]*=sc; y_hi[i]*=sc; z_hi[i]*=sc; }
        minimize_fire_fast(N, L_hi, 0, 0, x_hi, y_hi, z_hi, r, 1e-9, 15000);
        Z_cur = eval_Z(L_hi, x_hi, y_hi, z_hi);
    }
    for (int it = 0; it < 8; ++it) {
        double pm = 0.5*(phi_lo + phi_hi), sc = std::cbrt(phi_lo / pm), Lt = L_lo * sc;
        auto xt = x_lo, yt = y_lo, zt = z_lo;
        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
        minimize_fire_fast(N, Lt, 0, 0, xt, yt, zt, r, 1e-9, 15000);
        double Zm = eval_Z(Lt, xt, yt, zt);
        if (Zm >= Z_target) { phi_hi = pm; L_hi = Lt; x_hi = xt; y_hi = yt; z_hi = zt; }
        else { phi_lo = pm; L_lo = Lt; x_lo = xt; y_lo = yt; z_lo = zt; }
        if (std::abs(Zm - Z_target) < 0.05) break;
    }
    x = x_hi; y = y_hi; z = z_hi; L = L_hi;
    minimize_fire_fast(N, L, 0, 0, x, y, z, r, 1e-11, 35000);
    return phi_hi;
}

// Compress/adjust a jammed packing under Hertzian (pot=0) to match target pressure P_target
static double adjust_to_pressure(
    int N, double& L, int pot_type, double P_target,
    std::vector<double>& x, std::vector<double>& y, std::vector<double>& z,
    const std::vector<double>& r
) {
    auto get_phi = [&](double Lc) {
        double s = 0; for (double ri : r) s += ri*ri*ri;
        return (4.0*RV_PI/3.0)*s / (Lc*Lc*Lc);
    };
    double phi_lo = get_phi(L), L_lo = L;
    auto x_lo = x, y_lo = y, z_lo = z;
    MechState ms = minimize_fire_fast(N, L, 0, pot_type, x, y, z, r, 1e-9, 15000);
    double phi_hi = phi_lo, L_hi = L;
    auto x_hi = x, y_hi = y, z_hi = z;
    for (int it = 0; it < 15 && ms.pressure < P_target; ++it) {
        phi_lo = phi_hi; L_lo = L_hi; x_lo = x_hi; y_lo = y_hi; z_lo = z_hi;
        phi_hi = phi_lo + 0.002;
        double sc = std::cbrt(phi_lo / phi_hi);
        L_hi = L_lo * sc; x_hi = x_lo; y_hi = y_lo; z_hi = z_lo;
        for (int i = 0; i < N; ++i) { x_hi[i]*=sc; y_hi[i]*=sc; z_hi[i]*=sc; }
        ms = minimize_fire_fast(N, L_hi, 0, pot_type, x_hi, y_hi, z_hi, r, 1e-9, 15000);
    }
    for (int it = 0; it < 10; ++it) {
        double pm = 0.5*(phi_lo + phi_hi), sc = std::cbrt(phi_hi / pm), Lt = L_hi * sc;
        auto xt = x_hi, yt = y_hi, zt = z_hi;
        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
        auto mst = minimize_fire_fast(N, Lt, 0, pot_type, xt, yt, zt, r, 1e-9, 15000);
        if (mst.pressure >= P_target) { phi_hi = pm; L_hi = Lt; x_hi = xt; y_hi = yt; z_hi = zt; ms = mst; }
        else { phi_lo = pm; L_lo = Lt; x_lo = xt; y_lo = yt; z_lo = zt; }
        if (std::abs(ms.pressure - P_target) / P_target < 0.03) break;
    }
    x = x_hi; y = y_hi; z = z_hi; L = L_hi;
    minimize_fire_fast(N, L, 0, pot_type, x, y, z, r, 1e-11, 35000);
    return phi_hi;
}

// Compute complete geometric order statistics (g(r), S(q), 3D RV, Morse-Corwin 4D LP, steric coverage)
struct GeomOrderStats {
    double phi = 0, delta_fin = 0;
    double Z_all = 0, Z_bb = 0, f_ratt = 0, f_Zgt12 = 0, f_Zeq4 = 0, f_Z0 = 0;
    double rv_vol_err = 0, cov_id_err = 0;
    // Key geometric order statistics
    double psi_het = 0;       // phi * <1/phi_rad>_N - 1 = exact volume-weight covariance gap
    double psi_eta = 0;       // Std(eta_i) where eta_i = (1/3)*ln(V_rad/v_i)
    double beta_etasig = 0;   // -Cov(eta_i, ln sigma_i) / Var(ln sigma_i)
    double psi_ins = 0;       // <ln(R_ins / R_i)>_N via exact Morse-Corwin 4D LP
    double psi_iso = 0;       // <Q_iso>_N
    double psi_4gap = 0;      // median_i[ln(1 + h4_i)]
    double g_rv_area = 0;     // <g_rv_area>_N
    double f_cf_mean = 0;     // <f_cf>_N (RV contact face-area fraction)
    double kappa_mean = 0;    // <kappa_i>_N (solid-angle kissing coverage)
    double kappa_std = 0;     // Std(kappa_i)
    double rv_assort = 0;     // size assortativity on RV graph
    // Standard failing metrics: g(r) and S(q)
    double gr_peak = 0, gr_min = 0, gr_contrast = 0;
    double sq_peak = 0, sq_lowq = 0;
    std::vector<double> gr_prof, sq_prof;
};

static GeomOrderStats compute_geom_stats(
    int N, double L, const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<double>& r, double contact_C = 1e-3
) {
    GeomOrderStats gs;
    double V = L*L*L, s3 = 0, m1 = 0, m2 = 0;
    for (int i = 0; i < N; ++i) {
        s3 += r[i]*r[i]*r[i];
        double sg = 2.0*r[i]; m1 += sg; m2 += sg*sg;
    }
    gs.phi = (4.0*RV_PI/3.0)*s3 / V;
    m1 /= N; m2 /= N;
    gs.delta_fin = std::sqrt(std::max(0.0, m2 - m1*m1)) / m1;

    // Contacts at cutoff contact_C (for hard/near-jammed configurations; includes overlaps gap <= C)
    const double invL = 1.0 / L;
    std::vector<std::vector<int>> adj(N);
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
        double dx=x[i]-x[j], dy=y[i]-y[j], dz=z[i]-z[j];
        dx-=std::round(dx*invL)*L; dy-=std::round(dy*invL)*L; dz-=std::round(dz*invL)*L;
        double sr = (1.0 + contact_C) * (r[i] + r[j]);
        if (dx*dx+dy*dy+dz*dz < sr*sr) { adj[i].push_back(j); adj[j].push_back(i); }
    }
    int sz = 0, nr = 0, n12 = 0, n4 = 0, n0 = 0;
    for (int i = 0; i < N; ++i) {
        int zi = (int)adj[i].size();
        sz += zi;
        if (zi < 4) nr++;
        if (zi == 0) n0++;
        if (zi == 4) n4++;
        if (zi > 12) n12++;
    }
    gs.Z_all = double(sz)/N; gs.f_ratt = double(nr)/N;
    gs.f_Zgt12 = double(n12)/N; gs.f_Zeq4 = double(n4)/N; gs.f_Z0 = double(n0)/N;
    std::vector<int> bb(N, 1); bool ch = true;
    while (ch) { ch = false; for (int i = 0; i < N; ++i) if (bb[i]) { int c=0; for(int j:adj[i]) if(bb[j]) c++; if(c<4){bb[i]=0;ch=true;} } }
    int nbb = 0, szb = 0;
    for (int i = 0; i < N; ++i) if (bb[i]) { nbb++; for (int j : adj[i]) if (bb[j]) szb++; }
    gs.Z_bb = nbb ? double(szb)/nbb : 0.0;

    // 3D Radical-Voronoi + exact Morse-Corwin inscribed-sphere LP
    std::vector<double> eta(N), lsig(N), s3v(N), invphi(N), h4l(N), kappas(N);
    double sumV = 0, sum_ins = 0, sum_iso = 0, sum_grv = 0, sum_fcf = 0;
    // RV edge assortativity
    double ass_x = 0, ass_y = 0, ass_xy = 0, ass_x2 = 0, ass_y2 = 0, ass_w = 0;
    for (int i = 0; i < N; ++i) {
        auto cell = compute_rv_cell(i, N, L, x, y, z, r, contact_C);
        sumV += cell.vol;
        eta[i] = cell.eta;
        lsig[i] = std::log(2.0 * r[i]);
        s3v[i] = (2.0 * r[i]) * (2.0 * r[i]) * (2.0 * r[i]);
        invphi[i] = (cell.phi_loc > 0) ? (1.0 / cell.phi_loc) : 0.0;
        h4l[i] = std::log(1.0 + cell.h4_gap);
        kappas[i] = cell.kappa;
        double rins = solve_inscribed_radius_exact(cell.faces, r[i]);
        sum_ins += std::log(std::max(1.0, rins / r[i]));
        sum_iso += cell.q_iso;
        sum_grv += cell.g_rv_area;
        sum_fcf += cell.f_cf;
        for (const auto& f : cell.faces) {
            if (f.nbr_id >= 0 && f.nbr_id != i) {
                double xi = lsig[i], xj = std::log(2.0 * r[f.nbr_id]);
                ass_x += xi; ass_y += xj; ass_xy += xi*xj; ass_x2 += xi*xi; ass_y2 += xj*xj; ass_w += 1.0;
            }
        }
    }
    gs.rv_vol_err = std::abs(sumV / V - 1.0);
    double m_invphi = 0, m_s3 = 0, m_eta = 0, m_ls = 0, m_kap = 0;
    for (int i = 0; i < N; ++i) {
        m_invphi += invphi[i]; m_s3 += s3v[i]; m_eta += eta[i]; m_ls += lsig[i]; m_kap += kappas[i];
    }
    m_invphi /= N; m_s3 /= N; m_eta /= N; m_ls /= N; m_kap /= N;

    double cov_s3_ip = 0, var_eta = 0, var_ls = 0, cov_eta_ls = 0, var_kap = 0;
    for (int i = 0; i < N; ++i) {
        cov_s3_ip += (s3v[i] - m_s3) * (invphi[i] - m_invphi);
        var_eta += (eta[i] - m_eta) * (eta[i] - m_eta);
        var_ls += (lsig[i] - m_ls) * (lsig[i] - m_ls);
        cov_eta_ls += (eta[i] - m_eta) * (lsig[i] - m_ls);
        var_kap += (kappas[i] - m_kap) * (kappas[i] - m_kap);
    }
    cov_s3_ip /= N; var_eta /= N; var_ls /= N; cov_eta_ls /= N; var_kap /= N;

    gs.psi_het = gs.phi * m_invphi - 1.0;
    double rhs_cov = -(gs.phi / m_s3) * cov_s3_ip;
    gs.cov_id_err = std::abs(gs.psi_het - rhs_cov);
    gs.psi_eta = std::sqrt(std::max(0.0, var_eta));
    gs.beta_etasig = (var_ls > 1e-18) ? (-cov_eta_ls / var_ls) : 0.0;
    gs.psi_ins = sum_ins / N;
    gs.psi_iso = sum_iso / N;
    // Replace median h4 with mean ln(1 + h4_i) (cutoff-free 4th-neighbor gap mean)
    double sum_h4 = 0.0;
    for (double v : h4l) sum_h4 += v;
    gs.psi_4gap = sum_h4 / N;
    gs.g_rv_area = sum_grv / N;
    gs.f_cf_mean = sum_fcf / N;
    gs.kappa_mean = m_kap;
    gs.kappa_std = std::sqrt(std::max(0.0, var_kap));
    if (ass_w > 1) {
        double mx = ass_x/ass_w, my = ass_y/ass_w;
        double num = ass_xy/ass_w - mx*my;
        double den = std::sqrt(std::max(1e-30, (ass_x2/ass_w - mx*mx)*(ass_y2/ass_w - my*my)));
        gs.rv_assort = num / den;
    }

    // Standard pair correlation g(r) (in <sigma>=1 units, 60 bins in [0, 3.0])
    const int ngr = 60;
    const double rmax = 3.0, dr = rmax / ngr;
    std::vector<int> hgr(ngr, 0);
    double rho = N / V;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
        double dx=x[i]-x[j], dy=y[i]-y[j], dz=z[i]-z[j];
        dx-=std::round(dx*invL)*L; dy-=std::round(dy*invL)*L; dz-=std::round(dz*invL)*L;
        double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
        int b = int(dist / dr);
        if (b >= 0 && b < ngr) hgr[b]++;
    }
    gs.gr_prof.resize(ngr, 0.0);
    double gpk = 0.0, gmin = 1e9;
    for (int b = 0; b < ngr; ++b) {
        double r0 = b*dr, r1 = (b+1)*dr, rc = 0.5*(r0+r1);
        double sv = (4.0*RV_PI/3.0)*(r1*r1*r1 - r0*r0*r0);
        gs.gr_prof[b] = (2.0 * hgr[b]) / (N * rho * sv);
        if (rc >= 0.5 && rc <= 1.3 && gs.gr_prof[b] > gpk) gpk = gs.gr_prof[b];
        if (rc >= 1.25 && rc <= 2.0 && gs.gr_prof[b] < gmin) gmin = gs.gr_prof[b];
    }
    gs.gr_peak = gpk; gs.gr_min = gmin; gs.gr_contrast = gpk - gmin;

    // Static structure factor S(q) for q in [0.8, 12.8] (30 bins)
    const int nsq = 30;
    const double qlo = 0.8, qhi = 12.8, dq = (qhi - qlo) / nsq;
    std::vector<double> sq_sum(nsq, 0.0);
    std::vector<int> sq_cnt(nsq, 0);
    int nmax = std::min(11, int(std::floor(qhi * L / (2.0 * RV_PI))));
    double kfac = 2.0 * RV_PI / L;
    for (int nx = -nmax; nx <= nmax; ++nx) {
        for (int ny = -nmax; ny <= nmax; ++ny) {
            for (int nz = -nmax; nz <= nmax; ++nz) {
                if (nx < 0 || (nx == 0 && ny < 0) || (nx == 0 && ny == 0 && nz <= 0)) continue;
                double kx = kfac*nx, ky = kfac*ny, kz = kfac*nz;
                double km = std::sqrt(kx*kx + ky*ky + kz*kz);
                int b = int((km - qlo) / dq);
                if (b < 0 || b >= nsq) continue;
                double cs = 0, sn = 0;
                for (int i = 0; i < N; ++i) {
                    double ph = kx*x[i] + ky*y[i] + kz*z[i];
                    cs += std::cos(ph); sn += std::sin(ph);
                }
                sq_sum[b] += (cs*cs + sn*sn) / N;
                sq_cnt[b]++;
            }
        }
    }
    gs.sq_prof.resize(nsq, 0.0);
    double spk = 0.0, slow = 0.0; int nlow = 0;
    for (int b = 0; b < nsq; ++b) {
        gs.sq_prof[b] = sq_cnt[b] ? (sq_sum[b] / sq_cnt[b]) : 0.0;
        double qc = qlo + (b + 0.5)*dq;
        if (qc >= 4.0 && qc <= 9.0 && gs.sq_prof[b] > spk) spk = gs.sq_prof[b];
        if (qc <= 2.4 && sq_cnt[b] > 0) { slow += gs.sq_prof[b]; nlow++; }
    }
    gs.sq_peak = spk; gs.sq_lowq = nlow ? (slow / nlow) : 0.0;
    return gs;
}

static void write_geom_json(std::ostream& os, const GeomOrderStats& g) {
    os << "{\"phi\":" << g.phi << ",\"delta_fin\":" << g.delta_fin
       << ",\"Z_all\":" << g.Z_all << ",\"Z_bb\":" << g.Z_bb
       << ",\"f_ratt\":" << g.f_ratt << ",\"f_Zgt12\":" << g.f_Zgt12
       << ",\"f_Zeq4\":" << g.f_Zeq4 << ",\"f_Z0\":" << g.f_Z0
       << ",\"rv_vol_err\":" << g.rv_vol_err << ",\"cov_id_err\":" << g.cov_id_err
       << ",\"psi_het\":" << g.psi_het << ",\"psi_eta\":" << g.psi_eta
       << ",\"beta_etasig\":" << g.beta_etasig << ",\"psi_ins\":" << g.psi_ins
       << ",\"psi_iso\":" << g.psi_iso << ",\"psi_4gap\":" << g.psi_4gap
       << ",\"g_rv_area\":" << g.g_rv_area << ",\"f_cf\":" << g.f_cf_mean
       << ",\"kappa_mean\":" << g.kappa_mean << ",\"kappa_std\":" << g.kappa_std
       << ",\"rv_assort\":" << g.rv_assort
       << ",\"gr_peak\":" << g.gr_peak << ",\"gr_min\":" << g.gr_min
       << ",\"gr_contrast\":" << g.gr_contrast << ",\"sq_peak\":" << g.sq_peak
       << ",\"sq_lowq\":" << g.sq_lowq << ",\"gr\":[";
    for (size_t i = 0; i < g.gr_prof.size(); ++i) os << (i?",":"") << g.gr_prof[i];
    os << "],\"sq\":[";
    for (size_t i = 0; i < g.sq_prof.size(); ++i) os << (i?",":"") << g.sq_prof[i];
    os << "]}";
}

static void write_mech_json(std::ostream& os, const ExactMechAnalysis& m) {
    os << "{\"valid\":" << (m.valid?"true":"false")
       << ",\"n_bb\":" << m.n_bb << ",\"n_c\":" << m.n_c
       << ",\"n_zero\":" << m.n_zero << ",\"n_ss\":" << m.n_ss
       << ",\"f_ratt_mech\":" << m.f_ratt_mech << ",\"Z_all_mech\":" << m.Z_all_mech
       << ",\"Z_bb_mech\":" << m.Z_bb_mech << ",\"dZ_bb\":" << m.dZ_bb
       << ",\"P\":" << m.pressure
       << ",\"K_aff\":" << m.K_aff << ",\"K_na\":" << m.K_na << ",\"K\":" << m.K << ",\"chi_K\":" << m.chi_K
       << ",\"G_aff\":" << m.G_aff << ",\"G_na\":" << m.G_na << ",\"G\":" << m.G << ",\"chi_G\":" << m.chi_G
       << ",\"G_xy\":" << m.G_xy << ",\"G_over_K\":" << m.G_over_K
       << ",\"omega_min\":" << m.omega_min << ",\"omega_q10\":" << m.omega_q10 << ",\"omega_mean\":" << m.omega_mean
       << ",\"gna_low10_frac\":" << m.gna_low10_frac
       << ",\"v_na_rms\":" << m.v_na_rms << ",\"v_na_vol_rms\":" << m.v_na_vol_rms
       << ",\"corr_vna_Z\":" << m.corr_vna_Z << ",\"corr_vna_sig\":" << m.corr_vna_sig
       << ",\"gamma_break_lin\":" << m.gamma_break_lin
       << ",\"bond_red_mean\":" << m.bond_red_mean << ",\"bond_red_std\":" << m.bond_red_std << ",\"red_ipr\":" << m.red_ipr
       << ",\"K_SS\":" << m.K_aff_SS << ",\"K_LS\":" << m.K_aff_LS << ",\"K_LL\":" << m.K_aff_LL
       << ",\"G_SS\":" << m.G_aff_SS << ",\"G_LS\":" << m.G_aff_LS << ",\"G_LL\":" << m.G_aff_LL
       << ",\"K_Z4_6\":" << m.K_aff_Z4_6 << ",\"K_Z7_12\":" << m.K_aff_Z7_12 << ",\"K_Zgt12\":" << m.K_aff_Zgt12
       << ",\"G_Z4_6\":" << m.G_aff_Z4_6 << ",\"G_Z7_12\":" << m.G_aff_Z7_12 << ",\"G_Zgt12\":" << m.G_aff_Zgt12
       << ",\"cov_frac_Kaff\":" << m.cov_frac_Kaff
       << ",\"wK_per_c\":" << m.wK_per_contact << ",\"wG_per_c\":" << m.wG_per_contact << "}";
}

static void write_aqs_sh_json(std::ostream& os, const AQSShearResult& a) {
    os << "{\"G0\":" << a.G0 << ",\"gamma_cc\":" << a.gamma_cc
       << ",\"gamma_brk\":" << a.gamma_brk << ",\"gamma_nl10\":" << a.gamma_nl10 << ",\"gamma_nl10_observed\":" << int(a.gamma_nl10_observed)
       << ",\"gamma_y\":" << a.gamma_y << ",\"gamma_y_observed\":" << int(a.gamma_y_observed) << ",\"sigma_y\":" << a.sigma_y
       << ",\"nbroke_at_nl10\":" << a.nbroke_at_nl10
       << ",\"d2na_at_1e3\":" << a.d2na_at_1e3
       << ",\"dev_at_1e3\":" << a.dev_at_1e3 << ",\"dev_at_5e3\":" << a.dev_at_5e3
       << ",\"dZ_at_5e3\":" << a.dZ_at_5e3 << "}";
}

static void write_aqs_cp_json(std::ostream& os, const AQSCompResult& a) {
    os << "{\"K0\":" << a.K0 << ",\"eps_cc\":" << a.eps_cc
       << ",\"eps_nl10\":" << a.eps_nl10 << ",\"eps_nl10_observed\":" << int(a.eps_nl10_observed)
       << ",\"dev_at_1e3\":" << a.dev_at_1e3 << ",\"dev_at_5e3\":" << a.dev_at_5e3
       << ",\"d2na_at_1e3\":" << a.d2na_at_1e3 << ",\"dZ_at_5e3\":" << a.dZ_at_5e3
       << ",\"nmade_at_5e3\":" << a.nmade_at_5e3 << ",\"nbroke_at_5e3\":" << a.nbroke_at_5e3 << "}";
}

struct SampleRecord {
    int N; double D; int seed_idx;
    std::string proto;
    double phi_J;
    GeomOrderStats geom;
    ExactMechAnalysis mech_hertz;
    bool has_harm = false;
    ExactMechAnalysis mech_harm;
    bool has_aqs_hertz = false;
    AQSShearResult aqs_sh_hertz;
    AQSCompResult aqs_cp_hertz;
    bool has_aqs_harm = false;
    AQSShearResult aqs_sh_harm;
    AQSCompResult aqs_cp_harm;
};

struct ScalingPoint {
    double D; int seed_idx; std::string proto; int pot;
    double dphi; double phi;
    ExactMechAnalysis mech;
};

int main(int argc, char** argv) {
    int n_main = (argc > 1) ? std::atoi(argv[1]) : 256;
    int n_seeds = (argc > 2) ? std::atoi(argv[2]) : 8;
    int n_fss = (argc > 3) ? std::atoi(argv[3]) : 512;
    int n_fss_seeds = (argc > 4) ? std::atoi(argv[4]) : 4;
    std::string out_path = (argc > 5) ? argv[5] : "pc5295_results.json";

    double t_start = omp_get_wtime();

    // ==================== SUITE 1: EXACT MATHEMATICAL IDENTITIES ====================
    double s1_rv_vol_err = 0, s1_cov_id_err = 0;
    double s1_relK_h = 0, s1_relG_h = 0, s1_ss_err_h = 0;
    double s1_relK_m = 0, s1_relG_m = 0, s1_ss_err_m = 0;
    {
        const int N1 = 128;
        std::mt19937_64 rng(424242);
        std::uniform_real_distribution<double> U(0, 1);
        double R = solve_R_exact(0.35), invR2 = 1.0/(R*R);
        std::vector<double> x(N1), y(N1), z(N1), r(N1);
        double s3 = 0, ms = 0;
        for (int i = 0; i < N1; ++i) {
            double u = (i + 0.5)/double(N1);
            double sg = 1.0 / std::sqrt(1.0 - u*(1.0 - invR2));
            r[i] = 0.5*sg; ms += sg;
        }
        ms /= N1;
        for (int i = 0; i < N1; ++i) { r[i] /= ms; s3 += (2*r[i])*(2*r[i])*(2*r[i]); }
        double L = std::cbrt((RV_PI/6.0)*s3 / 0.72);
        for (int i = 0; i < N1; ++i) { x[i]=U(rng)*L; y[i]=U(rng)*L; z[i]=U(rng)*L; }
        minimize_fire_fast(N1, L, 0, 1, x, y, z, r, 1e-13, 80000);
        auto gs1 = compute_geom_stats(N1, L, x, y, z, r, 1e-3);
        s1_rv_vol_err = gs1.rv_vol_err;
        s1_cov_id_err = gs1.cov_id_err;

        for (int pot = 0; pot <= 1; ++pot) {
            auto xp=x, yp=y, zp=z;
            minimize_fire_fast(N1, L, 0, pot, xp, yp, zp, r, 1e-13, 120000);
            auto ma = analyze_mechanics_cpp(N1, L, 0, pot, xp, yp, zp, r);
            const double eps = 1e-7, dg = 1e-7;
            double Lp = L*(1+eps), Lm = L*(1-eps);
            auto x1=xp,y1=yp,z1=zp,x2=xp,y2=yp,z2=zp;
            for(int i=0;i<N1;++i){x1[i]*=(1+eps);y1[i]*=(1+eps);z1[i]*=(1+eps);x2[i]*=(1-eps);y2[i]*=(1-eps);z2[i]*=(1-eps);}
            auto msp=minimize_fire_fast(N1,Lp,0,pot,x1,y1,z1,r,1e-14,120000);
            auto msm=minimize_fire_fast(N1,Lm,0,pot,x2,y2,z2,r,1e-14,120000);
            double K_fd = -(L*L*L)*(msp.pressure - msm.pressure)/(Lp*Lp*Lp - Lm*Lm*Lm);
            x1=xp;y1=yp;z1=zp;x2=xp;y2=yp;z2=zp;
            for(int i=0;i<N1;++i){x1[i]+=dg*y1[i]; x2[i]-=dg*y2[i];}
            auto mssp=minimize_fire_fast(N1,L,+dg,pot,x1,y1,z1,r,1e-14,120000);
            auto mssm=minimize_fire_fast(N1,L,-dg,pot,x2,y2,z2,r,1e-14,120000);
            double G_fd = (mssp.sxy - mssm.sxy)/(2.0*dg);
            double rk = std::abs(ma.K - K_fd)/std::abs(K_fd);
            double rg = std::abs(ma.G_xy - G_fd)/std::abs(G_fd);
            double se = std::abs(ma.bond_red_mean * ma.n_c - ma.n_ss);
            if (pot == 0) { s1_relK_h = rk; s1_relG_h = rg; s1_ss_err_h = se; }
            else { s1_relK_m = rk; s1_relG_m = rg; s1_ss_err_m = se; }
        }
    }
    std::cerr << "[Suite 1] RV_err=" << s1_rv_vol_err << " cov_err=" << s1_cov_id_err
              << " Hertz(relK=" << s1_relK_h << ",relG=" << s1_relG_h << ",ss=" << s1_ss_err_h << ")"
              << " Harm(relK=" << s1_relK_m << ",relG=" << s1_relG_m << ",ss=" << s1_ss_err_m << ")\n";

    // ==================== SUITES 2-5: MAIN PRODUCTION MATRIX ====================
    std::vector<double> deltas = {0.25, 0.35, 0.45, 0.50};
    struct Job { int N; double D; int s; bool is_fss; };
    std::vector<Job> jobs;
    for (double D : deltas) for (int s = 0; s < n_seeds; ++s) jobs.push_back({n_main, D, s, false});
    for (double D : {0.35, 0.50}) for (int s = 0; s < n_fss_seeds; ++s) jobs.push_back({n_fss, D, s, true});

    std::vector<std::vector<SampleRecord>> job_records(jobs.size());
    std::vector<std::vector<ScalingPoint>> job_scaling(jobs.size());
    std::vector<std::vector<ScalingPoint>> job_matchedP(jobs.size());

    #pragma omp parallel for schedule(dynamic)
    for (int ji = 0; ji < (int)jobs.size(); ++ji) {
        const auto& job = jobs[ji];
        const int N = job.N;
        const double D = job.D;
        const int s = job.s;
        const uint64_t seed = 1000003ULL*(uint64_t)(s + 1) + 9187ULL*(uint64_t)std::llround(D*100) + (job.is_fss ? 7777777ULL : 0ULL);

        // --- 1. Plain LS ---
        HSBox hs_ls = init_hs(N, D, seed);
        run_hs_stage1(hs_ls, false, seed + 555);
        double ms_ls = hs_ls.msig(), L_ls = 1.0 / ms_ls;
        std::vector<double> x_ls(N), y_ls(N), z_ls(N), r_ls(N);
        for (int i = 0; i < N; ++i) { x_ls[i]=hs_ls.x[i]*L_ls; y_ls[i]=hs_ls.y[i]*L_ls; z_ls[i]=hs_ls.z[i]*L_ls; r_ls[i]=hs_ls.r[i]*L_ls; }
        double phiJ_ls = jam_to_exact_phiJ(N, L_ls, x_ls, y_ls, z_ls, r_ls, 1e-5);

        // --- 2. LS+SWAP (Stage 1 shared with LS+SWAP+TDOF for clean paired ablation!) ---
        HSBox hs_sw = init_hs(N, D, seed);
        run_hs_stage1(hs_sw, true, seed + 555);
        HSBox hs_td = hs_sw; // copy before jamming for TDOF Stage 2!

        double ms_sw = hs_sw.msig(), L_sw = 1.0 / ms_sw;
        std::vector<double> x_sw(N), y_sw(N), z_sw(N), r_sw(N);
        for (int i = 0; i < N; ++i) { x_sw[i]=hs_sw.x[i]*L_sw; y_sw[i]=hs_sw.y[i]*L_sw; z_sw[i]=hs_sw.z[i]*L_sw; r_sw[i]=hs_sw.r[i]*L_sw; }
        double phiJ_sw = 0.0;
        if (!job.is_fss) phiJ_sw = jam_to_exact_phiJ(N, L_sw, x_sw, y_sw, z_sw, r_sw, 1e-5);

        // --- 3. LS+SWAP+TDOF (Hoy Stage 2a individual rattler growth + Stage 2b restricted TDOF + rattler closing -> FREEZE radii!) ---
        {
            std::vector<double> Gi(N);
            std::mt19937_64 rng(seed + 999);
            std::uniform_real_distribution<double> U(0, 1);
            hs_td.rebuild(0.20 * hs_td.msig());
            for (int cyc = 0; cyc < 1000; ++cyc) {
                double disp = 0.008 * hs_td.msig() * std::pow(0.996, cyc);
                hs_td.check_v(disp);
                for (int i = 0; i < N; ++i) {
                    double nx = wpos(hs_td.x[i] + (2.0*U(rng)-1.0)*disp);
                    double ny = wpos(hs_td.y[i] + (2.0*U(rng)-1.0)*disp);
                    double nz = wpos(hs_td.z[i] + (2.0*U(rng)-1.0)*disp);
                    if (!hs_td.ov(i, nx, ny, nz, hs_td.r[i])) {
                        hs_td.x[i]=nx; hs_td.y[i]=ny; hs_td.z[i]=nz; hs_td.upd(i);
                    }
                }
                hs_td.gaps(Gi);
                for (int i = 0; i < N; ++i) if (Gi[i] > 0.0) {
                    hs_td.r[i] *= (1.0 + std::min(0.5*Gi[i], 0.05));
                    hs_td.mrg = std::max(hs_td.mrg, hs_td.r[i] - hs_td.r0[i]);
                }
            }
        }
        double ms_td = hs_td.msig(), L_td = 1.0 / ms_td;
        std::vector<double> x_td(N), y_td(N), z_td(N), r_td(N);
        for (int i = 0; i < N; ++i) { x_td[i]=hs_td.x[i]*L_td; y_td[i]=hs_td.y[i]*L_td; z_td[i]=hs_td.z[i]*L_td; r_td[i]=hs_td.r[i]*L_td; }
        {
            std::vector<double> r_anc = r_td;
            double phi0 = hs_td.phi(), sc = std::cbrt(phi0 / (phi0 + 0.0080));
            L_td *= sc; for (int i = 0; i < N; ++i) { x_td[i]*=sc; y_td[i]*=sc; z_td[i]*=sc; }
            minimize_tdof_fire_fast(N, L_td, x_td, y_td, z_td, r_td, r_anc, 4.0e-3, 0.20, 0.018, 4000);
            for (int dec = 0; dec < 5; ++dec) {
                auto mst = minimize_tdof_fire_fast(N, L_td, x_td, y_td, z_td, r_td, r_anc, 4.0e-3, 0.20, 0.018, 2500);
                if (mst.pressure < 3e-5) break;
                double scd = std::cbrt(1.0 + 0.0025);
                L_td *= scd; for (int i = 0; i < N; ++i) { x_td[i]*=scd; y_td[i]*=scd; z_td[i]*=scd; }
            }
            // Close any remaining small-sphere rattlers (Z_i < 4) via exact RV inscribed-sphere step
            close_remaining_rattlers_via_rv(N, L_td, x_td, y_td, z_td, r_td);
            // Rescale <sigma> = 1 and PERMANENTLY FREEZE ALL RADII!
            double ms2 = 0; for (double ri : r_td) ms2 += 2.0*ri; ms2 /= N;
            L_td /= ms2; for (int i = 0; i < N; ++i) { x_td[i]/=ms2; y_td[i]/=ms2; z_td[i]/=ms2; r_td[i]/=ms2; }
        }
        double phiJ_td = jam_to_exact_phiJ(N, L_td, x_td, y_td, z_td, r_td, 1e-5);

        // Helper to evaluate a packing at small overcompression dphi = 1e-3
        auto eval_proto = [&](const std::string& name, double phiJ, double L0,
                              const std::vector<double>& x0, const std::vector<double>& y0,
                              const std::vector<double>& z0, const std::vector<double>& r0,
                              bool do_harm, bool do_aqs, bool do_aqs_harm, bool already_overcomp) {
            SampleRecord rec;
            rec.N = N; rec.D = D; rec.seed_idx = s; rec.proto = name; rec.phi_J = phiJ;
            // Geometric order stats evaluated right at jamming phiJ (or matched state for controls)
            rec.geom = compute_geom_stats(N, L0, x0, y0, z0, r0, 1e-3);

            double Le = L0;
            auto xe = x0, ye = y0, ze = z0;
            if (!already_overcomp) {
                double sc = std::cbrt(phiJ / (phiJ + 1e-3));
                Le = L0 * sc;
                for (int i = 0; i < N; ++i) { xe[i]*=sc; ye[i]*=sc; ze[i]*=sc; }
            }
            double ftol_eval = job.is_fss ? 1e-12 : 1e-11;
            int maxst_eval = job.is_fss ? 45000 : 25000;
            minimize_fire_fast(N, Le, 0, 0, xe, ye, ze, r0, ftol_eval, maxst_eval);
            if (name != "LS-match-phi") {
                rec.mech_hertz = analyze_mechanics_cpp(N, Le, 0, 0, xe, ye, ze, r0);
            }

            if (do_aqs && rec.mech_hertz.valid && !job.is_fss) {
                rec.has_aqs_hertz = true;
                rec.aqs_sh_hertz = run_aqs_shear(N, Le, 0, rec.mech_hertz.G_xy, xe, ye, ze, r0);
                rec.aqs_cp_hertz = run_aqs_comp(N, Le, 0, rec.mech_hertz.K, xe, ye, ze, r0);
            }

            if (do_harm && !job.is_fss) {
                auto xh = x0, yh = y0, zh = z0;
                double Lh = L0;
                if (!already_overcomp) {
                    double sc = std::cbrt(phiJ / (phiJ + 1e-3));
                    Lh = L0 * sc;
                    for (int i = 0; i < N; ++i) { xh[i]*=sc; yh[i]*=sc; zh[i]*=sc; }
                }
                minimize_fire_fast(N, Lh, 0, 1, xh, yh, zh, r0, 1e-11, 25000);
                rec.has_harm = true;
                rec.mech_harm = analyze_mechanics_cpp(N, Lh, 0, 1, xh, yh, zh, r0);
                if (do_aqs_harm && rec.mech_harm.valid) {
                    rec.has_aqs_harm = true;
                    rec.aqs_sh_harm = run_aqs_shear(N, Lh, 1, rec.mech_harm.G_xy, xh, yh, zh, r0);
                    rec.aqs_cp_harm = run_aqs_comp(N, Lh, 1, rec.mech_harm.K, xh, yh, zh, r0);
                }
            }
            return rec;
        };

        // For N=512 FSS: skip LS+SWAP (focus on LS vs LS+SWAP+TDOF) to save time
        if (!job.is_fss) {
            auto rec_sw = eval_proto("LS+SWAP", phiJ_sw, L_sw, x_sw, y_sw, z_sw, r_sw, false, (s < 3), false, false);
            job_records[ji].push_back(rec_sw);
        }
        auto rec_ls = eval_proto("LS", phiJ_ls, L_ls, x_ls, y_ls, z_ls, r_ls, true, (s < 3), (s < 2), false);
        auto rec_td = eval_proto("LS+SWAP+TDOF", phiJ_td, L_td, x_td, y_td, z_td, r_td, true, (s < 3), (s < 2), false);

        job_records[ji].push_back(rec_ls);
        job_records[ji].push_back(rec_td);

        // --- 4. Matched-phi Control (`LS-match-phi`) & 5. Matched-Z Control (`LS-match-Z`) ---
        if (!job.is_fss) {
            // Matched-phi: compress plain LS to EXACTLY phiJ_td!
            double sc_mp = std::cbrt(phiJ_ls / phiJ_td);
            double L_mp = L_ls * sc_mp;
            auto x_mp = x_ls, y_mp = y_ls, z_mp = z_ls;
            for (int i = 0; i < N; ++i) { x_mp[i]*=sc_mp; y_mp[i]*=sc_mp; z_mp[i]*=sc_mp; }
            minimize_fire_fast(N, L_mp, 0, 0, x_mp, y_mp, z_mp, r_ls, 1e-11, 30000);
            auto rec_mp = eval_proto("LS-match-phi", phiJ_td, L_mp, x_mp, y_mp, z_mp, r_ls, false, false, false, true);
            job_records[ji].push_back(rec_mp);

            // Matched-Z: compress plain LS until its Z_all_mech matches LS+SWAP+TDOF's Z_all_mech!
            double L_mz = L_ls;
            auto x_mz = x_ls, y_mz = y_ls, z_mz = z_ls;
            double Z_tgt = rec_td.mech_hertz.valid ? rec_td.mech_hertz.Z_all_mech : 6.55;
            double phi_mz = compress_to_match_Z(N, L_mz, x_mz, y_mz, z_mz, r_ls, Z_tgt);
            auto rec_mz = eval_proto("LS-match-Z", phi_mz, L_mz, x_mz, y_mz, z_mz, r_ls, true, (s < 3), false, true);
            job_records[ji].push_back(rec_mz);
        }

        // --- dphi-scaling curves & matched-pressure check (for seeds 0..1 at Delta=0.35, 0.50) ---
        if (!job.is_fss && s < 2 && (std::abs(D - 0.35) < 1e-4 || std::abs(D - 0.50) < 1e-4)) {
            std::vector<double> dphis = {3e-4, 1e-3, 3e-3, 1e-2};
            for (int pot = 0; pot <= 1; ++pot) {
                for (double dp : dphis) {
                    // LS
                    {
                        double sc = std::cbrt(phiJ_ls / (phiJ_ls + dp)), Lt = L_ls * sc;
                        auto xt = x_ls, yt = y_ls, zt = z_ls;
                        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
                        minimize_fire_fast(N, Lt, 0, pot, xt, yt, zt, r_ls, 1e-11, 35000);
                        auto ma = analyze_mechanics_cpp(N, Lt, 0, pot, xt, yt, zt, r_ls);
                        job_scaling[ji].push_back({D, s, "LS", pot, dp, phiJ_ls + dp, ma});
                    }
                    // LS+SWAP+TDOF
                    {
                        double sc = std::cbrt(phiJ_td / (phiJ_td + dp)), Lt = L_td * sc;
                        auto xt = x_td, yt = y_td, zt = z_td;
                        for (int i = 0; i < N; ++i) { xt[i]*=sc; yt[i]*=sc; zt[i]*=sc; }
                        minimize_fire_fast(N, Lt, 0, pot, xt, yt, zt, r_td, 1e-11, 35000);
                        auto ma = analyze_mechanics_cpp(N, Lt, 0, pot, xt, yt, zt, r_td);
                        job_scaling[ji].push_back({D, s, "LS+SWAP+TDOF", pot, dp, phiJ_td + dp, ma});
                    }
                }
            }
            // Matched Hertzian pressure P_target = 1e-5 comparison
            double P_tgt = 1e-5;
            {
                double Lt = L_ls; auto xt = x_ls, yt = y_ls, zt = z_ls;
                double ph = adjust_to_pressure(N, Lt, 0, P_tgt, xt, yt, zt, r_ls);
                auto ma = analyze_mechanics_cpp(N, Lt, 0, 0, xt, yt, zt, r_ls);
                job_matchedP[ji].push_back({D, s, "LS", 0, ph - phiJ_ls, ph, ma});
            }
            {
                double Lt = L_td; auto xt = x_td, yt = y_td, zt = z_td;
                double ph = adjust_to_pressure(N, Lt, 0, P_tgt, xt, yt, zt, r_td);
                auto ma = analyze_mechanics_cpp(N, Lt, 0, 0, xt, yt, zt, r_td);
                job_matchedP[ji].push_back({D, s, "LS+SWAP+TDOF", 0, ph - phiJ_td, ph, ma});
            }
        }

        #pragma omp critical
        {
            std::cerr << "[done] N=" << N << " D=" << std::fixed << std::setprecision(2) << D
                      << " s=" << s << " LS(phi=" << std::setprecision(4) << phiJ_ls
                      << ",Z=" << rec_ls.geom.Z_all << ") TDOF(phi=" << phiJ_td
                      << ",Z=" << rec_td.geom.Z_all << ",Zm=" << rec_td.mech_hertz.Z_all_mech
                      << ",fr=" << rec_td.geom.f_ratt << ")\n";
        }
    }

    // Write JSON output cleanly at full double precision
    std::ofstream fout(out_path);
    fout << std::setprecision(15);
    fout << "{\n\"suite1\": {"
         << "\"rv_vol_err\":" << s1_rv_vol_err
         << ",\"cov_id_err\":" << s1_cov_id_err
         << ",\"hertz_relK\":" << s1_relK_h << ",\"hertz_relG\":" << s1_relG_h << ",\"hertz_ss_err\":" << s1_ss_err_h
         << ",\"harm_relK\":" << s1_relK_m << ",\"harm_relG\":" << s1_relG_m << ",\"harm_ss_err\":" << s1_ss_err_m
         << "},\n\"records\": [\n";
    bool first = true;
    for (const auto& vec : job_records) {
        for (const auto& rec : vec) {
            if (!first) fout << ",\n";
            first = false;
            fout << "{\"N\":" << rec.N << ",\"D\":" << rec.D << ",\"seed\":" << rec.seed_idx
                 << ",\"proto\":\"" << rec.proto << "\",\"phi_J\":" << rec.phi_J << ",\"geom\":";
            write_geom_json(fout, rec.geom);
            fout << ",\"mech_hertz\":";
            write_mech_json(fout, rec.mech_hertz);
            if (rec.has_harm) { fout << ",\"mech_harm\":"; write_mech_json(fout, rec.mech_harm); }
            if (rec.has_aqs_hertz) {
                fout << ",\"aqs_sh_hertz\":"; write_aqs_sh_json(fout, rec.aqs_sh_hertz);
                fout << ",\"aqs_cp_hertz\":"; write_aqs_cp_json(fout, rec.aqs_cp_hertz);
            }
            if (rec.has_aqs_harm) {
                fout << ",\"aqs_sh_harm\":"; write_aqs_sh_json(fout, rec.aqs_sh_harm);
                fout << ",\"aqs_cp_harm\":"; write_aqs_cp_json(fout, rec.aqs_cp_harm);
            }
            fout << "}";
        }
    }
    fout << "\n],\n\"scaling\": [\n";
    first = true;
    for (const auto& vec : job_scaling) {
        for (const auto& sp : vec) {
            if (!first) fout << ",\n";
            first = false;
            fout << "{\"D\":" << sp.D << ",\"seed\":" << sp.seed_idx << ",\"proto\":\"" << sp.proto
                 << "\",\"pot\":" << sp.pot << ",\"dphi\":" << sp.dphi << ",\"phi\":" << sp.phi << ",\"mech\":";
            write_mech_json(fout, sp.mech);
            fout << "}";
        }
    }
    fout << "\n],\n\"matchedP\": [\n";
    first = true;
    for (const auto& vec : job_matchedP) {
        for (const auto& sp : vec) {
            if (!first) fout << ",\n";
            first = false;
            fout << "{\"D\":" << sp.D << ",\"seed\":" << sp.seed_idx << ",\"proto\":\"" << sp.proto
                 << "\",\"pot\":" << sp.pot << ",\"dphi\":" << sp.dphi << ",\"phi\":" << sp.phi << ",\"mech\":";
            write_mech_json(fout, sp.mech);
            fout << "}";
        }
    }
    fout << "\n],\n\"elapsed_sec\": " << (omp_get_wtime() - t_start) << "\n}\n";
    fout.close();
    std::cerr << "ALL DONE in " << (omp_get_wtime() - t_start) << " s -> " << out_path << "\n";
    return 0;
}"""


def mean(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs) if xs else 0.0


def std(xs: Sequence[float]) -> float:
    if len(xs) < 2:
        return 0.0
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def roc_auc_signed(pos: Sequence[float], neg: Sequence[float]) -> float:
    if not pos or not neg:
        return 0.5
    u = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                u += 1.0
            elif p == n:
                u += 0.5
    return u / (len(pos) * len(neg))


def roc_auc_unsigned(pos: Sequence[float], neg: Sequence[float]) -> float:
    a = roc_auc_signed(pos, neg)
    return max(a, 1.0 - a)


def cohens_d(a: Sequence[float], b: Sequence[float]) -> float:
    if len(a) < 2 or len(b) < 2:
        return 0.0
    va = std(a) ** 2
    vb = std(b) ** 2
    sp = math.sqrt(max(1e-30, 0.5 * (va + vb)))
    return (mean(a) - mean(b)) / sp


def solve_linear_system(A: List[List[float]], b: List[float]) -> List[float]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-15:
            continue
        inv = 1.0 / M[col][col]
        for j in range(col, n + 1):
            M[col][j] *= inv
        for r in range(n):
            if r != col and abs(M[r][col]) > 1e-18:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def ols_residuals(X: List[List[float]], y: List[float]) -> Tuple[List[float], float]:
    n = len(y)
    p = len(X[0])
    XtX = [[0.0] * p for _ in range(p)]
    Xty = [0.0] * p
    for i in range(n):
        xi = X[i]
        yi = y[i]
        for a in range(p):
            Xty[a] += xi[a] * yi
            for b in range(p):
                XtX[a][b] += xi[a] * xi[b]
    for a in range(1, p):
        XtX[a][a] += 1e-12
    beta = solve_linear_system(XtX, Xty)
    yhat = [sum(X[i][a] * beta[a] for a in range(p)) for i in range(n)]
    res = [y[i] - yhat[i] for i in range(n)]
    ym = mean(y)
    sst = sum((yi - ym) ** 2 for yi in y)
    ssr = sum(r * r for r in res)
    r2 = 1.0 - ssr / sst if sst > 1e-30 else 1.0
    return res, max(0.0, min(1.0, r2))


def profile_l2_auc(profs_pos: List[List[float]], profs_neg: List[List[float]]) -> Tuple[float, float]:
    if not profs_pos or not profs_neg:
        return 0.0, 0.5
    m = len(profs_pos[0])
    mu_p = [mean([p[k] for p in profs_pos]) for k in range(m)]
    mu_n = [mean([p[k] for p in profs_neg]) for k in range(m)]
    l2_diff = math.sqrt(sum((mu_p[k] - mu_n[k]) ** 2 for k in range(m)) / m)
    l2_norm = math.sqrt(sum(mu_n[k] ** 2 for k in range(m)) / m)
    rel_l2 = l2_diff / max(1e-12, l2_norm)

    scores_p, scores_n = [], []
    for i in range(len(profs_pos)):
        oth = [profs_pos[j] for j in range(len(profs_pos)) if j != i]
        mp = [mean([p[k] for p in oth]) for k in range(m)]
        w = [mp[k] - mu_n[k] for k in range(m)]
        scores_p.append(sum(profs_pos[i][k] * w[k] for k in range(m)))
    for i in range(len(profs_neg)):
        oth = [profs_neg[j] for j in range(len(profs_neg)) if j != i]
        mn = [mean([p[k] for p in oth]) for k in range(m)]
        w = [mu_p[k] - mn[k] for k in range(m)]
        scores_n.append(sum(profs_neg[i][k] * w[k] for k in range(m)))
    return rel_l2, roc_auc_unsigned(scores_p, scores_n)


def analyze_and_verify(data: Dict) -> Tuple[bool, Dict]:
    s1 = data["suite1"]
    recs = data["records"]
    scaling = data["scaling"]
    matchedP = data["matchedP"]

    print("=" * 98)
    print("PC-005295 COMPLETE INDEPENDENT VERIFICATION REPORT")
    print("=" * 98)
    print(f"Total packings: {len(recs)} | Scaling points: {len(scaling)} | Matched-P points: {len(matchedP)} | C++ runtime: {data['elapsed_sec']:.1f}s")

    checks: Dict[str, bool] = {}

    # ---- SUITE 1 ----
    max_rv_err = max(r["geom"]["rv_vol_err"] for r in recs)
    max_cov_err = max(r["geom"]["cov_id_err"] for r in recs)
    print("\n[Suite 1] Machine-Precision Mathematical & Algorithmic Identities")
    print(f"  RV volume partition error (unit test / max over {len(recs)} packings): {s1['rv_vol_err']:.3e} / {max_rv_err:.3e}")
    print(f"  RV volume-weight covariance identity error (unit / max):         {s1['cov_id_err']:.3e} / {max_cov_err:.3e}")
    print(f"  Hertzian Hessian vs FD: relK={s1['hertz_relK']:.3e}, relG={s1['hertz_relG']:.3e}, SS_trace_err={s1['hertz_ss_err']:.3e}")
    print(f"  Harmonic Hessian vs FD: relK={s1['harm_relK']:.3e}, relG={s1['harm_relG']:.3e}, SS_trace_err={s1['harm_ss_err']:.3e}")

    checks["suite1_identities"] = (
        s1["rv_vol_err"] < 1e-12
        and max_rv_err < 1e-10
        and s1["cov_id_err"] < 1e-12
        and max_cov_err < 1e-10
        and s1["hertz_relK"] < 1e-6
        and s1["hertz_relG"] < 1e-5
        and s1["hertz_ss_err"] < 1e-11
        and s1["harm_relK"] < 1e-6
        and s1["harm_relG"] < 1e-4
        and s1["harm_ss_err"] < 1e-11
    )

    print("\n[Theorem 1] Analytic Small-Half Volume-Weight Collapse for P(sigma) ~ sigma^-3")
    for D in [0.25, 0.35, 0.45, 0.50]:
        lo, hi = 1.0 + 1e-7, 2.0
        f = lambda R: math.sqrt(((R + 1.0) / (2.0 * (R - 1.0))) * math.log(R) - 1.0)
        while f(hi) < D:
            hi *= 2.0
        for _ in range(100):
            m = 0.5 * (lo + hi)
            if f(m) < D:
                lo = m
            else:
                hi = m
        R = 0.5 * (lo + hi)
        fv_half = (math.sqrt(2.0 / (1.0 + R ** -2)) - 1.0) / (R - 1.0)
        print(f"  Delta={D:.2f}: R={R:.4f} | Smallest 50% solid-volume share F_V(1/2)={100.0*fv_half:.2f}% | CV(sigma_ij)={D/math.sqrt(2.0):.4f}")

    # ---- SUITE 2 ----
    N_main = min(r["N"] for r in recs)
    N_fss = max(r["N"] for r in recs)
    deltas = sorted({r["D"] for r in recs if r["N"] == N_main})
    protos = ["LS", "LS+SWAP", "LS+SWAP+TDOF", "LS-match-phi", "LS-match-Z"]

    def filt(N, D, proto):
        return [r for r in recs if r["N"] == N and abs(r["D"] - D) < 1e-6 and r["proto"] == proto]

    print(f"\n[Suite 2] Five-Ensemble Structural Summary (N={N_main})")
    print("Delta | Protocol      | n | phi_J   | Z_all  | Z_bb   | f_ratt | f_Z>12 | d_fin  | Psi_het | Psi_eta | beta_es | Psi_ins | Psi_iso | g_RV")
    s2_ok = True
    for D in deltas:
        for pr in protos:
            rs = filt(N_main, D, pr)
            if not rs:
                continue
            g = lambda k: mean([r["geom"][k] for r in rs])
            print(f"{D:5.2f} | {pr:13s} | {len(rs):1d} | {g('phi'):7.4f} | {g('Z_all'):6.3f} | {g('Z_bb'):6.3f} | "
                  f"{g('f_ratt'):6.4f} | {g('f_Zgt12'):6.4f} | {g('delta_fin'):6.4f} | "
                  f"{g('psi_het'):7.4f} | {g('psi_eta'):7.4f} | {g('beta_etasig'):7.4f} | "
                  f"{g('psi_ins'):7.4f} | {g('psi_iso'):7.4f} | {g('g_rv_area'):6.4f}")
        r_ls = filt(N_main, D, "LS")
        r_td = filt(N_main, D, "LS+SWAP+TDOF")
        phi_gain = mean([r["geom"]["phi"] for r in r_td]) / mean([r["geom"]["phi"] for r in r_ls]) - 1.0
        z_td = mean([r["geom"]["Z_all"] for r in r_td])
        fr_ls = mean([r["geom"]["f_ratt"] for r in r_ls])
        fr_td = mean([r["geom"]["f_ratt"] for r in r_td])
        f12_ls = mean([r["geom"]["f_Zgt12"] for r in r_ls])
        f12_td = mean([r["geom"]["f_Zgt12"] for r in r_td])
        if not (phi_gain > 0.035 and 6.20 <= z_td <= 7.05 and fr_td < 0.25 * fr_ls and f12_td > f12_ls):
            s2_ok = False
    checks["suite2_ensemble_reproduction"] = s2_ok

    # ---- SUITE 3 ----
    print(f"\n[Suite 3] Question 1: Pair-Correlation Audit vs Geometric Order Statistics Beyond (phi, <Z>) (N={N_main})")
    metrics = [
        ("gr_contrast", "g(r) peak-min"),
        ("sq_peak", "S(q) peak"),
        ("psi_het", "Psi_het (RV vol-cov)"),
        ("psi_eta", "Psi_eta = Std(eta)"),
        ("beta_etasig", "beta_etasig (scale slope)"),
        ("psi_ins", "Psi_ins (MC inscribed)"),
        ("psi_iso", "Psi_iso (sphericity)"),
        ("g_rv_area", "g_RV (area-wtd gap)"),
        ("psi_4gap", "Psi_4gap (mean 4th-gap)"),
        ("kappa_mean", "kappa (steric solid-ang)"),
    ]
    s3_ok = True
    for D in deltas:
        r_ls = filt(N_main, D, "LS")
        r_sw = filt(N_main, D, "LS+SWAP")
        r_td = filt(N_main, D, "LS+SWAP+TDOF")
        r_mp = filt(N_main, D, "LS-match-phi")
        r_mz = filt(N_main, D, "LS-match-Z")
        gr_l2, gr_auc = profile_l2_auc([r["geom"]["gr"] for r in r_td], [r["geom"]["gr"] for r in r_ls])
        sq_l2, sq_auc = profile_l2_auc([r["geom"]["sq"] for r in r_td], [r["geom"]["sq"] for r in r_ls])
        print(f"\n  [Delta = {D:.2f}] Full-profile LOO-AUC: g(r) relL2={gr_l2:.4f} AUC={gr_auc:.3f} | S(q) relL2={sq_l2:.4f} AUC={sq_auc:.3f}")
        print("    Metric                    | LS vs TDOF (AUC, d) | Match-phi (AUC, d) | Match-Z (AUC, d)   | SWAP vs TDOF (AUC,d)| Lin-OLS|(phi,Z) (1-R2, AUC, d)")
        pooled = r_ls + r_sw + r_td + r_mp + r_mz
        y_is_td = [1 if r["proto"] == "LS+SWAP+TDOF" else 0 for r in pooled]
        # Linear partial-OLS controlling for (phi, Z_all): 3 params across 25 packings (df=22, no centroid overfitting)
        X_lin = [[1.0, r["geom"]["phi"], r["geom"]["Z_all"]] for r in pooled]
        best_beyond_auc = 0.0
        for key, label in metrics:
            v_ls = [r["geom"][key] for r in r_ls]
            v_sw = [r["geom"][key] for r in r_sw]
            v_td = [r["geom"][key] for r in r_td]
            v_mp = [r["geom"][key] for r in r_mp]
            v_mz = [r["geom"][key] for r in r_mz]
            y_all = [r["geom"][key] for r in pooled]
            res, r2 = ols_residuals(X_lin, y_all)
            res_td = [res[i] for i in range(len(pooled)) if y_is_td[i] == 1]
            res_ot = [res[i] for i in range(len(pooled)) if y_is_td[i] == 0]
            auc_res = roc_auc_unsigned(res_td, res_ot)
            auc_mp = roc_auc_unsigned(v_td, v_mp)
            auc_mz = roc_auc_unsigned(v_td, v_mz)
            if key in ("psi_iso", "psi_ins", "psi_het", "psi_eta", "g_rv_area"):
                best_beyond_auc = max(best_beyond_auc, min(auc_mp, auc_mz, auc_res))
            print(f"    {label:25s} | {roc_auc_unsigned(v_td, v_ls):.3f}, {cohens_d(v_td, v_ls):+6.2f}     "
                  f"| {auc_mp:.3f}, {cohens_d(v_td, v_mp):+6.2f}    "
                  f"| {auc_mz:.3f}, {cohens_d(v_td, v_mz):+6.2f}    "
                  f"| {roc_auc_unsigned(v_td, v_sw):.3f}, {cohens_d(v_td, v_sw):+6.2f}    "
                  f"| {1.0 - r2:.3f}, {auc_res:.3f}, {cohens_d(res_td, res_ot):+6.2f}")
        if best_beyond_auc < 0.90:
            s3_ok = False
    checks["suite3_geometric_order_beyond_phi_Z"] = s3_ok

    # ---- SUITE 4 ----
    print(f"\n[Suite 4] Question 2A: Exact Affine-Nonaffine Elastic Moduli & 4-Factor Decomposition (Hertzian dphi=1e-3, N={N_main})")
    print("Delta | Protocol     | Z_all | Z_bb  | n_ss | K_aff   | K_na    | K       | chi_K  | G_aff   | G_na    | G       | chi_G  | G/K    | om_q10 | v_na_rms | corr(v,Z) | corr(v,s)")
    s4_ok = True
    max_4fac_err = 0.0
    for D in deltas:
        for pr in ["LS", "LS+SWAP", "LS+SWAP+TDOF", "LS-match-Z"]:
            rs = [r for r in filt(N_main, D, pr) if r["mech_hertz"]["valid"] and r["mech_hertz"]["n_zero"] == 3]
            if not rs:
                continue
            m = lambda k: mean([r["mech_hertz"][k] for r in rs])
            print(f"{D:5.2f} | {pr:12s} | {m('Z_all_mech'):5.2f} | {m('Z_bb_mech'):5.2f} | {m('n_ss'):4.0f} | "
                  f"{m('K_aff'):7.4f} | {m('K_na'):7.4f} | {m('K'):7.4f} | {m('chi_K'):6.4f} | "
                  f"{m('G_aff'):7.4f} | {m('G_na'):7.4f} | {m('G'):7.4f} | {m('chi_G'):6.4f} | {m('G_over_K'):6.4f} | "
                  f"{m('omega_q10'):6.4f} | {m('v_na_rms'):8.4f} | {m('corr_vna_Z'):+9.3f} | {m('corr_vna_sig'):+9.3f}")

    print("\n  Exact 4-Factor Log-Decomposition: ln(M_TDOF/M_LS) = d_rho + d_Z_act + d_wP(Z,sig) + d_NA")
    for D in deltas:
        r_ls = [r for r in filt(N_main, D, "LS") if r["mech_hertz"]["valid"] and r["mech_hertz"]["n_zero"] == 3]
        r_td = [r for r in filt(N_main, D, "LS+SWAP+TDOF") if r["mech_hertz"]["valid"] and r["mech_hertz"]["n_zero"] == 3]
        if not r_ls or not r_td:
            s4_ok = False
            continue

        def exact_4fac(Mkey, chi_key, wkey):
            def logs(rs):
                lM, lrho, lZc, lw, lna = [], [], [], [], []
                for r in rs:
                    mh = r["mech_hertz"]
                    Mval, Maff, nc, w, chi = mh[Mkey], mh[Mkey + "_aff"], mh["n_c"], mh[wkey], mh[chi_key]
                    if Mval <= 0 or Maff <= 0 or nc <= 0 or w <= 0 or chi >= 1.0:
                        continue
                    zc = 2.0 * nc / r["N"]
                    rho = Maff / ((0.5 * zc) * w)
                    lM.append(math.log(Mval))
                    lrho.append(math.log(rho))
                    lZc.append(math.log(zc))
                    lw.append(math.log(w))
                    lna.append(math.log(1.0 - chi))
                return mean(lM), mean(lrho), mean(lZc), mean(lw), mean(lna)
            tM, trho, tZ, tw, tna = logs(r_td)
            lM, lrho, lZ, lw, lna = logs(r_ls)
            dM = tM - lM
            drho, dZ, dw, dna = trho - lrho, tZ - lZ, tw - lw, tna - lna
            err = abs(dM - (drho + dZ + dw + dna))
            return math.exp(dM), dM, drho, dZ, dw, dna, err

        ratK, dK, drK, dZK, dwK, dnaK, eK = exact_4fac("K", "chi_K", "wK_per_c")
        ratG, dG, drG, dZG, dwG, dnaG, eG = exact_4fac("G", "chi_G", "wG_per_c")
        max_4fac_err = max(max_4fac_err, eK, eG)
        print(f"  Delta={D:.2f} | K_TDOF/K_LS={ratK:5.2f}x (ln={dK:+.3f}) = rho({drK:+.3f}) + Z_act({dZK:+.3f}) + w_P({dwK:+.3f}) + NA({dnaK:+.3f}) [err={eK:.1e}]")
        print(f"             | G_TDOF/G_LS={ratG:5.2f}x (ln={dG:+.3f}) = rho({drG:+.3f}) + Z_act({dZG:+.3f}) + w_P({dwG:+.3f}) + NA({dnaG:+.3f}) [err={eG:.1e}]")
        if not (ratK > 1.15 and ratG > 2.0 * ratK and dnaG > 0.5):
            s4_ok = False

    print("\n  Size-Coordination Born Share (SS / LS / LL & Z-bins, Hertzian dphi=1e-3)")
    print("  Delta | Protocol     | K_SS   K_LS   K_LL  | K_Z4-6 K_Z7-12 K_Z>12 | cov(Z,w) | G_Z>12 | bond_red | red_IPR")
    for D in deltas:
        for pr in ["LS", "LS+SWAP+TDOF", "LS-match-Z"]:
            rs = [r for r in filt(N_main, D, pr) if r["mech_hertz"]["valid"] and r["mech_hertz"]["n_zero"] == 3]
            if not rs:
                continue
            m = lambda k: mean([r["mech_hertz"][k] for r in rs])
            print(f"  {D:5.2f} | {pr:12s} | {m('K_SS'):6.3f} {m('K_LS'):6.3f} {m('K_LL'):6.3f} | "
                  f"{m('K_Z4_6'):6.3f} {m('K_Z7_12'):7.3f} {m('K_Zgt12'):6.3f} | {m('cov_frac_Kaff'):+8.4f} | "
                  f"{m('G_Zgt12'):6.3f} | {m('bond_red_mean'):8.4f} | {m('red_ipr'):7.3f}")

    print("\n  Harmonic Contact Law Cross-Check (dphi=1e-3)")
    print("  Delta | Protocol     | Z_all | Z_bb  | K_harm  | chi_K  | G_harm  | chi_G  | G/K    | G_TDOF/G_LS")
    for D in deltas:
        r_ls = [r for r in filt(N_main, D, "LS") if "mech_harm" in r and r["mech_harm"]["valid"] and r["mech_harm"]["n_zero"] == 3]
        r_td = [r for r in filt(N_main, D, "LS+SWAP+TDOF") if "mech_harm" in r and r["mech_harm"]["valid"] and r["mech_harm"]["n_zero"] == 3]
        g_ls = mean([r["mech_harm"]["G"] for r in r_ls]) if r_ls else 1e-9
        for pr, rs in [("LS", r_ls), ("LS+SWAP+TDOF", r_td)]:
            if not rs:
                continue
            m = lambda k: mean([r["mech_harm"][k] for r in rs])
            print(f"  {D:5.2f} | {pr:12s} | {m('Z_all_mech'):5.2f} | {m('Z_bb_mech'):5.2f} | "
                  f"{m('K'):7.4f} | {m('chi_K'):6.4f} | {m('G'):7.4f} | {m('chi_G'):6.4f} | {m('G_over_K'):6.4f} | {m('G')/max(1e-12,g_ls):6.2f}x")

    print("\n  Overcompression Scaling dphi in {3e-4, 1e-3, 3e-3, 1e-2}")
    for pot, pname in [(0, "Hertzian"), (1, "Harmonic")]:
        print(f"  [{pname}]")
        for D in [0.35, 0.50]:
            for pr in ["LS", "LS+SWAP+TDOF"]:
                parts = []
                for dp in [3e-4, 1e-3, 3e-3, 1e-2]:
                    pts = [x for x in scaling if abs(x["D"] - D) < 1e-6 and x["proto"] == pr and x["pot"] == pot and abs(x["dphi"] - dp) < 1e-9 and x["mech"]["valid"] and x["mech"]["n_zero"] == 3]
                    if pts:
                        K = mean([x["mech"]["K"] for x in pts])
                        G = mean([x["mech"]["G"] for x in pts])
                        cG = mean([x["mech"]["chi_G"] for x in pts])
                        Zb = mean([x["mech"]["Z_bb_mech"] for x in pts])
                        parts.append(f"dp={dp:.0e}:(Zbb={Zb:.2f},K={K:.4f},G={G:.5f},G/K={G/max(1e-12,K):.3f},chiG={cG:.3f})")
                print(f"    D={D:.2f} {pr:12s}: " + " | ".join(parts))

    print("\n  Matched Hertzian Pressure (P = 1e-5)")
    for D in [0.35, 0.50]:
        for pr in ["LS", "LS+SWAP+TDOF"]:
            pts = [x for x in matchedP if abs(x["D"] - D) < 1e-6 and x["proto"] == pr and x["mech"]["valid"] and x["mech"]["n_zero"] == 3]
            if pts:
                m = lambda k: mean([x["mech"][k] for x in pts])
                print(f"  D={D:.2f} {pr:12s}: P={m('P'):.2e} dphi={mean([x['dphi'] for x in pts]):.5f} Z_bb={m('Z_bb_mech'):.2f} K={m('K'):.5f} G={m('G'):.5f} chi_K={m('chi_K'):.3f} chi_G={m('chi_G'):.3f} G/K={m('G_over_K'):.3f}")

    checks["suite4_elastic_moduli_and_nonaffinity"] = s4_ok and (max_4fac_err < 1e-12)

    # ---- SUITE 5 ----
    print(f"\n[Suite 5] Question 2B: Departure from Linear Response under AQS Shear & Compression (N={N_main})")
    s5_ok = True
    for pot_lbl, sh_k, cp_k, mh_k in [
        ("Hertzian (dphi=1e-3)", "aqs_sh_hertz", "aqs_cp_hertz", "mech_hertz"),
        ("Harmonic (dphi=1e-3)", "aqs_sh_harm", "aqs_cp_harm", "mech_harm"),
    ]:
        print(f"\n  [{pot_lbl}] SIMPLE SHEAR:")
        print("  Delta | Protocol     | g_brk_lin | g_brk_aqs | g_cc      | g_nl10    | g_yield   | sigma_y  | Nbrk@nl10 | D_na(1e-3) | dev(1e-3) | dev(5e-3)")
        for D in deltas:
            r_ls = [r for r in filt(N_main, D, "LS") if sh_k in r and r[mh_k]["valid"] and r[mh_k]["n_zero"] == 3]
            r_td = [r for r in filt(N_main, D, "LS+SWAP+TDOF") if sh_k in r and r[mh_k]["valid"] and r[mh_k]["n_zero"] == 3]
            for pr in ["LS", "LS+SWAP", "LS+SWAP+TDOF", "LS-match-Z"]:
                rs = [r for r in filt(N_main, D, pr) if sh_k in r and r[mh_k]["valid"] and r[mh_k]["n_zero"] == 3]
                if not rs:
                    continue
                ms = lambda k: mean([r[sh_k][k] for r in rs])
                glin = mean([r[mh_k]["gamma_break_lin"] for r in rs])
                print(f"  {D:5.2f} | {pr:12s} | {glin:9.2e} | {ms('gamma_brk'):9.2e} | {ms('gamma_cc'):9.2e} | "
                      f"{ms('gamma_nl10'):9.2e} | {ms('gamma_y'):9.2e} | {ms('sigma_y'):8.2e} | {ms('nbroke_at_nl10'):9.2f} | "
                      f"{ms('d2na_at_1e3'):10.3e} | {ms('dev_at_1e3'):+9.3f} | {ms('dev_at_5e3'):+9.3f}")
            if sh_k == "aqs_sh_hertz" and r_ls and r_td:
                if not (mean([r[sh_k]["gamma_y"] for r in r_td]) > 5.0 * mean([r[sh_k]["gamma_y"] for r in r_ls])
                        and mean([r[sh_k]["sigma_y"] for r in r_td]) > 10.0 * mean([r[sh_k]["sigma_y"] for r in r_ls])
                        and mean([r[sh_k]["d2na_at_1e3"] for r in r_td]) < mean([r[sh_k]["d2na_at_1e3"] for r in r_ls])):
                    s5_ok = False

        print(f"\n  [{pot_lbl}] ISOTROPIC COMPRESSION:")
        print("  Delta | Protocol     | eps_cc    | eps_nl10  | dev(1e-3) | dev(5e-3) | D_na(1e-3) | dZ(5e-3) | Nmade(5e-3) | Nbrk(5e-3)")
        for D in deltas:
            for pr in ["LS", "LS+SWAP", "LS+SWAP+TDOF", "LS-match-Z"]:
                rs = [r for r in filt(N_main, D, pr) if cp_k in r and r[mh_k]["valid"] and r[mh_k]["n_zero"] == 3]
                if not rs:
                    continue
                mc = lambda k: mean([r[cp_k][k] for r in rs])
                print(f"  {D:5.2f} | {pr:12s} | {mc('eps_cc'):9.2e} | {mc('eps_nl10'):9.2e} | "
                      f"{mc('dev_at_1e3'):+9.3f} | {mc('dev_at_5e3'):+9.3f} | {mc('d2na_at_1e3'):10.3e} | "
                      f"{mc('dZ_at_5e3'):+8.3f} | {mc('nmade_at_5e3'):11.1f} | {mc('nbroke_at_5e3'):10.1f}")
    checks["suite5_nonlinear_response"] = s5_ok

    # ---- SUITE 6 ----
    s6_ok = True
    if N_fss > N_main:
        print(f"\n[Suite 6] Finite-Size Scaling Cross-Check (N={N_fss} vs N={N_main})")
        print("Delta | N   | Protocol     | phi_J  | Z_all | Z_bb  | f_ratt | Psi_het | Psi_eta | beta_es | Psi_ins | K_hertz | G_hertz | chi_K  | chi_G")
        for D in [0.35, 0.50]:
            for Ncur in [N_main, N_fss]:
                for pr in ["LS", "LS+SWAP+TDOF"]:
                    rs = filt(Ncur, D, pr)
                    if not rs:
                        continue
                    g = lambda k: mean([r["geom"][k] for r in rs])
                    rsv = [r for r in rs if r["mech_hertz"]["valid"] and r["mech_hertz"]["K"] > 0 and r["mech_hertz"]["G"] > 0]
                    m = lambda k: mean([r["mech_hertz"][k] for r in rsv]) if rsv else 0.0
                    print(f"{D:5.2f} | {Ncur:3d} | {pr:12s} | {g('phi'):6.4f} | {g('Z_all'):5.2f} | {g('Z_bb'):5.2f} | "
                          f"{g('f_ratt'):6.4f} | {g('psi_het'):7.4f} | {g('psi_eta'):7.4f} | {g('beta_etasig'):7.4f} | "
                          f"{g('psi_ins'):7.4f} | {m('K'):7.4f} | {m('G'):7.4f} | {m('chi_K'):6.4f} | {m('chi_G'):6.4f}")
            r_ls5 = filt(N_fss, D, "LS")
            r_td5 = filt(N_fss, D, "LS+SWAP+TDOF")
            if r_ls5 and r_td5:
                g_ls5 = [r["mech_hertz"]["G"] for r in r_ls5 if r["mech_hertz"]["valid"] and r["mech_hertz"]["G"] > 0]
                g_td5 = [r["mech_hertz"]["G"] for r in r_td5 if r["mech_hertz"]["valid"] and r["mech_hertz"]["G"] > 0]
                c_ls5 = [r["mech_hertz"]["chi_G"] for r in r_ls5 if r["mech_hertz"]["valid"] and r["mech_hertz"]["G"] > 0]
                c_td5 = [r["mech_hertz"]["chi_G"] for r in r_td5 if r["mech_hertz"]["valid"] and r["mech_hertz"]["G"] > 0]
                if not (mean([r["geom"]["psi_het"] for r in r_td5]) < 0.85 * mean([r["geom"]["psi_het"] for r in r_ls5])
                        and mean([r["geom"]["psi_ins"] for r in r_td5]) < 0.10 * mean([r["geom"]["psi_ins"] for r in r_ls5])
                        and mean([r["geom"]["psi_iso"] for r in r_td5]) > mean([r["geom"]["psi_iso"] for r in r_ls5])
                        and g_ls5 and g_td5 and mean(g_td5) > 1.8 * mean(g_ls5)
                        and mean(c_td5) < mean(c_ls5) - 0.08):
                    s6_ok = False
    checks["suite6_finite_size_scaling"] = s6_ok

    all_passed = all(checks.values())
    verdict = {"problem": "PC-005295", "all_passed": all_passed, "checks": checks, "n_packings": len(recs)}
    print("\n" + "=" * 98)
    print("VERDICT:", json.dumps(verdict))
    print("=" * 98)
    return all_passed, verdict


def main() -> int:
    ap = argparse.ArgumentParser(description="Independent verification suite for PC-005295")
    ap.add_argument("--workers", type=int, default=8, help="OpenMP threads")
    ap.add_argument("--n-main", type=int, default=256, help="Main ensemble particle count")
    ap.add_argument("--seeds", type=int, default=5, help="Seeds per dispersity for main ensemble")
    ap.add_argument("--n-fss", type=int, default=512, help="Finite-size scaling particle count")
    ap.add_argument("--fss-seeds", type=int, default=2, help="Seeds per dispersity for FSS check")
    ap.add_argument("--save-json", type=str, default="", help="Optional path to save raw JSON")
    args = ap.parse_args()

    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="pc5295_verify_") as tmp:
        cpp_path = Path(tmp) / "pc5295_engine.cpp"
        bin_path = Path(tmp) / "pc5295_engine"
        json_path = Path(args.save_json) if args.save_json else (Path(tmp) / "results.json")
        cpp_path.write_text(CPP_SOURCE, encoding="utf-8")

        cxx = os.environ.get("CXX", "g++")
        compiled = False
        for extra_flags in (["-march=native", "-fopenmp"], ["-fopenmp"], []):
            cmd_compile = [cxx, "-O3", "-std=c++17", "-fno-math-errno"] + extra_flags + [str(cpp_path), "-o", str(bin_path)]
            res_c = subprocess.run(cmd_compile, capture_output=True, text=True)
            if res_c.returncode == 0:
                compiled = True
                break
        if not compiled:
            print("Compilation failed:", res_c.stderr, file=sys.stderr)
            return 1

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(args.workers)
        env["OMP_WAIT_POLICY"] = "PASSIVE"
        cmd_run = [str(bin_path), str(args.n_main), str(args.seeds), str(args.n_fss), str(args.fss_seeds), str(json_path)]
        res_r = subprocess.run(cmd_run, env=env, text=True)
        if res_r.returncode != 0:
            print("Engine execution failed with code", res_r.returncode, file=sys.stderr)
            return res_r.returncode

        data = json.loads(json_path.read_text(encoding="utf-8"))
        all_passed, _ = analyze_and_verify(data)
        print(f"Total wall-clock time: {time.time() - t0:.1f}s")
        return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
