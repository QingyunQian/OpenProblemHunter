#!/usr/bin/env python3
"""
Self-contained verification suite for Physics Commons PC-007125:
"Finite-guide-field effects on ion-acoustic instability during cold-ion reconnection"

Verifies:
  Suite 1: Exact 3x3 magnetized Vlasov-Maxwell tensor identities & Li, Liu & Loureiro (2026) benchmarks.
  Suite 2: Theorem 1A -- Strictly perpendicular (k_par = 0) 3-regime transition (IA -> ECDI -> ion-Landau quench).
  Suite 3: Theorem 1B/1C -- Oblique cross-field MTSI/OMIA, finite-beta_e EM stabilization, and LLL26 spatial bifurcation.
  Suite 4: Theorem 2 -- Out-of-plane parallel-driven IAI (exact B_g-invariance at theta=0 & oblique-wing broadening).
  Suite 5: Theorem 3 & Corollary 4 -- Sub-ion-scale turbulent eddy validity audit of Appendix E across 6 regimes.
  Suite 6: Live compiled C++17 PIC simulations (1D/2D spectral-Poisson magnetized-drift + 2D3V EM sub-ion eddy coalescence).

Dependencies: Python 3, NumPy, SciPy, and a C++17 compiler (g++ or clang++).
"""

from __future__ import annotations

import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import numpy as np
from scipy.optimize import root
from scipy.special import ive, wofz

SQRT_PI = np.sqrt(np.pi)
SQRT2 = np.sqrt(2.0)


# =============================================================================
# PART 1: EXACT MAGNETIZED ELECTROSTATIC & 3x3 ELECTROMAGNETIC SOLVERS
# =============================================================================

def Z_func(z):
    """Fried-Conte plasma dispersion function Z(z) = i * sqrt(pi) * w(z)."""
    if np.ndim(z) == 0:
        if not (np.isfinite(np.real(z)) and np.isfinite(np.imag(z))) or np.imag(z) < -20.0:
            return 1e30 + 1e30j
        return 1j * SQRT_PI * wofz(z)
    z_arr = np.asarray(z, dtype=np.complex128)
    z_clip = np.where(np.imag(z_arr) < -20.0, np.real(z_arr) - 20.0j, z_arr)
    return 1j * SQRT_PI * wofz(z_clip)


def chi_unmag(w, k, u_dot_k, vth, wp):
    k_ld = k * vth / wp
    zeta = (w - u_dot_k) / (SQRT2 * k * vth)
    return (1.0 + zeta * Z_func(zeta)) / (k_ld * k_ld)


def precompute_bessel(b, n_max_cap=1500):
    n_max = min(int(np.ceil(7.0 * np.sqrt(max(b, 1.0)) + 16)), n_max_cap)
    ns_pos = np.arange(0, n_max + 1, dtype=np.float64)
    gn_pos = ive(ns_pos, b)
    keep = gn_pos > 1e-15
    ns_p = ns_pos[keep]
    gn_p = gn_pos[keep]
    if len(ns_p) > 0 and ns_p[0] == 0.0:
        ns_full = np.concatenate([-ns_p[1:][::-1], ns_p])
        gn_full = np.concatenate([gn_p[1:][::-1], gn_p])
        ns_gt0 = ns_p[1:]
        gn_gt0 = gn_p[1:]
    else:
        ns_full = np.concatenate([-ns_p[::-1], ns_p])
        gn_full = np.concatenate([gn_p[::-1], gn_p])
        ns_gt0 = ns_p
        gn_gt0 = gn_p
    return ns_gt0, gn_gt0, ns_full, gn_full


def make_eps_es(k_perp, k_par, u_perp, u_par, Oc_e, Te_Ti, mi_me,
                cos_phi=1.0, mag_ions=False):
    """Exact magnetized electrostatic dielectric function (units: wpe=1, vth_e=1, lDe=1)."""
    k = np.hypot(k_perp, k_par)
    k2 = k * k
    wpi = 1.0 / np.sqrt(mi_me)
    vthi = 1.0 / np.sqrt(mi_me * Te_Ti)
    k_ldi2 = k2 * (vthi * vthi) / (wpi * wpi)
    u_dot_k = k_perp * u_perp * cos_phi + k_par * u_par

    e_unmag = (Oc_e <= 1e-12) or (abs(k_par) / Oc_e >= 3.0)
    e_perp_only = (not e_unmag) and (abs(k_par) < 1e-12 * max(k_perp, Oc_e, 1e-12))
    if not e_unmag:
        be = (k_perp / Oc_e) ** 2
        e_ns_gt0, e_gn_gt0, e_ns_full, e_gn_full = precompute_bessel(be)
        e_nOc2 = (e_ns_gt0 * Oc_e) ** 2
        e_nOc = e_ns_full * Oc_e
        e_denom_z = SQRT2 * abs(k_par)

    i_mag = mag_ions and (Oc_e > 1e-12)
    if i_mag:
        Oc_i = Oc_e / mi_me
        i_perp_only = abs(k_par) * vthi < 1e-12 * max(k_perp * vthi, Oc_i, 1e-12)
        bi = (k_perp * vthi / Oc_i) ** 2
        i_ns_gt0, i_gn_gt0, i_ns_full, i_gn_full = precompute_bessel(bi)
        i_nOc2 = (i_ns_gt0 * Oc_i) ** 2
        i_nOc = i_ns_full * Oc_i
        i_denom_z = SQRT2 * abs(k_par) * vthi

    def eps(w):
        if i_mag:
            if i_perp_only:
                chi_i = -np.sum((2.0 * i_nOc2 / (w * w - i_nOc2)) * i_gn_gt0) / k_ldi2
            else:
                z0 = w / i_denom_z
                zn = (w - i_nOc) / i_denom_z
                chi_i = (1.0 + z0 * np.sum(i_gn_full * Z_func(zn))) / k_ldi2
        else:
            zi = w / (SQRT2 * k * vthi)
            chi_i = (1.0 + zi * Z_func(zi)) / k_ldi2

        wt = w - u_dot_k
        if e_unmag:
            ze = wt / (SQRT2 * k)
            chi_e = (1.0 + ze * Z_func(ze)) / k2
        elif e_perp_only:
            chi_e = -np.sum((2.0 * e_nOc2 / (wt * wt - e_nOc2)) * e_gn_gt0) / k2
        else:
            z0 = wt / e_denom_z
            zn = (wt - e_nOc) / e_denom_z
            chi_e = (1.0 + z0 * np.sum(e_gn_full * Z_func(zn))) / k2

        return 1.0 + chi_i + chi_e

    return eps


def make_em_det(k_perp, k_par, u_perp, u_par, Oc_e, Te_Ti, mi_me, beta_e):
    """Exact Galilean-boosted 3x3 Stix magnetized Vlasov-Maxwell dispersion determinant."""
    c_vthe = (1.0 / Oc_e) * np.sqrt(2.0 / beta_e)
    k = np.hypot(k_perp, k_par)
    k_vec = np.array([k_perp, 0.0, k_par])
    khat = k_vec / k
    P_L = np.outer(khat, khat)
    P_T = np.eye(3) - P_L
    u_vec = np.array([u_perp, 0.0, u_par])
    u_dot_k = k_perp * u_perp + k_par * u_par
    wpi = 1.0 / np.sqrt(mi_me)
    vthi = 1.0 / np.sqrt(mi_me * Te_Ti)

    Oc_signed = -abs(Oc_e)
    rho = 1.0 / abs(Oc_e)
    b = (k_perp * rho) ** 2
    use_unmag = abs(k_par) * rho >= 3.0
    perp_only = (not use_unmag) and (abs(k_par) < 1e-11 * max(k_perp, abs(Oc_e), 1e-12))

    if not use_unmag:
        n_max = min(int(np.ceil(7.0 * np.sqrt(max(b, 1.0)) + 16)), 1200)
        ns = np.arange(-n_max, n_max + 1, dtype=np.float64)
        gn = ive(np.abs(ns), b)
        gpn = 0.5 * (ive(np.abs(ns - 1.0), b) + ive(np.abs(ns + 1.0), b)) - gn
        mask = (gn > 1e-15) | (np.abs(gpn) > 1e-15)
        ns = ns[mask]
        gn = gn[mask]
        gpn = gpn[mask]
        n2_b_gn = np.where(np.abs(ns) == 1.0, 0.5, 0.0) if b < 1e-12 else (ns * ns / b) * gn
        nOc = ns * Oc_signed
        sgn_kz = 1.0 if k_par >= 0 else -1.0
        denom_z = SQRT2 * abs(k_par)

    def em_eval(w):
        we = w - u_dot_k
        zi = w / (SQRT2 * k * vthi)
        Zi = Z_func(zi)
        chi_iL = (wpi * wpi) / (k * k * vthi * vthi) * (1.0 + zi * Zi)
        chi_iT = (wpi * wpi) / (w * w) * (zi * Zi)
        chi_i = chi_iT * P_T + chi_iL * P_L

        if use_unmag:
            ze = we / (SQRT2 * k)
            Ze = Z_func(ze)
            chi_e_p = (1.0 / (we * we)) * (ze * Ze) * P_T + (1.0 / (k * k)) * (1.0 + ze * Ze) * P_L
        elif perp_only:
            fac = -we / (we - nOc)
            pref = 1.0 / (we * we)
            chi_e_p = np.zeros((3, 3), dtype=np.complex128)
            chi_e_p[0, 0] = pref * np.sum(n2_b_gn * fac)
            chi_e_p[1, 1] = pref * np.sum((n2_b_gn - 2.0 * b * gpn) * fac)
            chi_e_p[0, 1] = 1j * pref * np.sum(ns * gpn * fac)
            chi_e_p[1, 0] = -chi_e_p[0, 1]
            chi_e_p[2, 2] = pref * np.sum(gn * fac)
        else:
            z0 = we / denom_z
            zn = (we - nOc) / denom_z
            Zn = Z_func(zn)
            Y = 1.0 + zn * Zn
            pref = 1.0 / (we * we)
            chi_e_p = np.zeros((3, 3), dtype=np.complex128)
            chi_e_p[0, 0] = pref * z0 * np.sum(n2_b_gn * Zn)
            chi_e_p[1, 1] = pref * z0 * np.sum((n2_b_gn - 2.0 * b * gpn) * Zn)
            chi_e_p[0, 1] = 1j * pref * z0 * np.sum(ns * gpn * Zn)
            chi_e_p[1, 0] = -chi_e_p[0, 1]
            if b >= 1e-12:
                chi_e_p[0, 2] = -pref * sgn_kz * np.sqrt(2.0 / b) * z0 * np.sum(ns * gn * Y)
                chi_e_p[1, 2] = +1j * pref * sgn_kz * np.sqrt(2.0 * b) * z0 * np.sum(gpn * Y)
            chi_e_p[2, 0] = chi_e_p[0, 2]
            chi_e_p[2, 1] = -chi_e_p[1, 2]
            chi_e_p[2, 2] = pref * 2.0 * z0 * np.sum(gn * zn * Y)

        A = np.eye(3, dtype=np.complex128) + np.outer(u_vec, k_vec) / we
        chi_e = ((we / w) ** 2) * (A @ chi_e_p @ A.T)
        N2 = (c_vthe * k / w) ** 2
        D = np.eye(3, dtype=np.complex128) - N2 * P_T + chi_e + chi_i
        with np.errstate(over="ignore", invalid="ignore"):
            ndet = np.linalg.det(D) / ((1.0 - N2) ** 2)
        return ndet, D, chi_e

    return em_eval


def solve_root(func, w0, tol=1e-11, min_im=-0.12):
    def fvec(xy):
        if not (np.isfinite(xy[0]) and np.isfinite(xy[1])) or xy[1] < min_im or abs(xy[0]) > 20.0 or xy[1] > 5.0:
            return [1e10, 1e10]
        val = func(xy[0] + 1j * xy[1])
        if not (np.isfinite(np.real(val)) and np.isfinite(np.imag(val))):
            return [1e10, 1e10]
        return [np.real(val), np.imag(val)]
    sol = root(fvec, [np.real(w0), np.imag(w0)], method="hybr", tol=tol)
    if sol.success:
        w = sol.x[0] + 1j * sol.x[1]
        if w.imag >= min_im and np.isfinite(w.real) and np.isfinite(w.imag) and abs(func(w)) < 1e-7:
            return w
    return None


def max_unmag_ia(ud, Te_Ti, mi_me):
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
    best = (0.0, 0.0, 0.0)
    for k in np.geomspace(0.03, 2.5, 65):
        ef = make_eps_es(0.0, k, 0.0, ud, 0.0, Te_Ti, mi_me)
        w = solve_root(ef, k * cs / np.sqrt(1.0 + k * k) + 0.03j * wpi, min_im=-0.05)
        if w is not None and w.real > 0 and w.imag > best[0]:
            best = (w.imag, k, w.real)
    return best


def max_ecdi(ud, Oc_e, Te_Ti, mi_me):
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
    vthi = 1.0 / np.sqrt(mi_me * Te_Ti)
    if Oc_e <= 1e-12:
        return max_unmag_ia(ud, Te_Ti, mi_me)
    ks = list(np.linspace(0.10, 1.8, 30)) if Oc_e < 0.8 else []
    n_hi = 10 if Oc_e < 0.25 else (4 if Oc_e < 1.5 else 2)
    for n in range(1, n_hi + 1):
        k_approx = n * Oc_e / ud
        vphi = max(cs / np.sqrt(1.0 + k_approx * k_approx), 1.5 * vthi)
        kn = n * Oc_e / max(ud - vphi, 0.02)
        if 0.02 < kn < 20.0:
            ks.extend(np.linspace(0.92 * kn, 1.08 * kn, 28))
            ks.extend(np.linspace(0.78 * kn, 1.22 * kn, 10))
    best = (0.0, 0.0, 0.0)
    for k in np.unique(ks):
        ef = make_eps_es(k, 0.0, ud, 0.0, Oc_e, Te_Ti, mi_me)
        w_ia = k * cs / np.sqrt(1.0 + k * k)
        w_b = max(k * ud - Oc_e, w_ia)
        for w_re, gi in [(w_ia, 0.05 * wpi), (w_b, 0.005 * wpi)]:
            w = solve_root(ef, w_re + 1j * gi, min_im=-0.04)
            if w is not None and w.real > 0 and w.imag > best[0]:
                best = (w.imag, k, w.real)
                break
    return best


def max_oblique_cross(ud, Oc_e, Te_Ti, mi_me, ratio, beta_e=None):
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
    best_es = (0.0, 0.0, 0.0)
    for kp in np.geomspace(0.03, 2.5, 45):
        kz = kp * ratio
        k = np.hypot(kp, kz)
        ef = make_eps_es(kp, kz, ud, 0.0, Oc_e, Te_Ti, mi_me)
        w_ia = k * cs / np.sqrt(1.0 + k * k)
        for w0 in [w_ia + 0.05j * wpi, 0.5 * kp * ud + 0.1j * wpi, w_ia + 0.005j * wpi]:
            w = solve_root(ef, w0, min_im=-0.04)
            if w is not None and w.real > 0 and w.imag > best_es[0]:
                best_es = (w.imag, kp, w.real)
    if beta_e is None:
        return best_es
    best_em = (0.0, 0.0, 0.0)
    for kp in np.unique(np.concatenate([np.geomspace(0.04, 2.0, 26), [max(best_es[1], 0.05)]])):
        kz = kp * ratio
        k = np.hypot(kp, kz)
        emf = make_em_det(kp, kz, ud, 0.0, Oc_e, Te_Ti, mi_me, beta_e)
        w0 = (best_es[2] + 1j * best_es[0]) if (best_es[0] > 0 and abs(kp - best_es[1]) < 0.1) else (k * cs / np.sqrt(1.0 + k * k) + 0.03j * wpi)
        w = solve_root(lambda z: emf(z)[0], w0, min_im=-0.04)
        if w is not None and w.real > 0 and w.imag > best_em[0] and w.imag < 3.0 * wpi:
            best_em = (w.imag, kp, w.real)
    return best_es, best_em


# =============================================================================
# PART 2: EMBEDDED C++17 PIC CODES (SPECTRAL-POISSON DRIFT + 2D3V EM EDDY)
# =============================================================================

CPP_ES_DRIFT = r"""
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
using cplx = std::complex<double>;

struct Particle { double x, y, vx, vy, vz; };

inline void tsc_weights(double pos, int &i0, double s[3]) {
    i0 = static_cast<int>(std::floor(pos + 0.5));
    double d = pos - static_cast<double>(i0);
    s[0] = 0.5 * (0.5 - d) * (0.5 - d);
    s[1] = 0.75 - d * d;
    s[2] = 0.5 * (0.5 + d) * (0.5 + d);
}

inline int wrap_idx(int i, int N) {
    int r = i % N;
    return (r < 0) ? (r + N) : r;
}

static void fft1d(std::vector<cplx> &a, bool invert) {
    int n = static_cast<int>(a.size());
    if (n <= 1) return;
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        cplx wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            cplx w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                cplx u = a[i + j], v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        double inv_n = 1.0 / n;
        for (auto &x : a) x *= inv_n;
    }
}

static void fft2d(std::vector<cplx> &grid, int Nx, int Ny, bool invert) {
    std::vector<cplx> row(Nx);
    for (int j = 0; j < Ny; ++j) {
        for (int i = 0; i < Nx; ++i) row[i] = grid[j * Nx + i];
        fft1d(row, invert);
        for (int i = 0; i < Nx; ++i) grid[j * Nx + i] = row[i];
    }
    if (Ny > 1) {
        std::vector<cplx> col(Ny);
        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) col[j] = grid[j * Nx + i];
            fft1d(col, invert);
            for (int j = 0; j < Ny; ++j) grid[j * Nx + i] = col[j];
        }
    }
}

int main(int argc, char **argv) {
    std::string dir = "perp";
    double Oce = 0.0, ud = 0.8, Te_Ti = 50.0, mi_me = 25.0;
    int Nx = 128, Ny = 1, ppc = 128, seed = 101;
    double dx = 0.25, dy = 0.5, dt = 0.15, t_end_wpi = 40.0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--dir" && i + 1 < argc) dir = argv[++i];
        else if (a == "--oce" && i + 1 < argc) Oce = std::atof(argv[++i]);
        else if (a == "--ud" && i + 1 < argc) ud = std::atof(argv[++i]);
        else if (a == "--teti" && i + 1 < argc) Te_Ti = std::atof(argv[++i]);
        else if (a == "--mime" && i + 1 < argc) mi_me = std::atof(argv[++i]);
        else if (a == "--nx" && i + 1 < argc) Nx = std::atoi(argv[++i]);
        else if (a == "--ny" && i + 1 < argc) Ny = std::atoi(argv[++i]);
        else if (a == "--dx" && i + 1 < argc) dx = std::atof(argv[++i]);
        else if (a == "--dy" && i + 1 < argc) dy = std::atof(argv[++i]);
        else if (a == "--dt" && i + 1 < argc) dt = std::atof(argv[++i]);
        else if (a == "--ppc" && i + 1 < argc) ppc = std::atoi(argv[++i]);
        else if (a == "--tend" && i + 1 < argc) t_end_wpi = std::atof(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = std::atoi(argv[++i]);
    }
    if (Oce > 0.0 && Oce * dt > 0.25) dt = 0.25 / Oce;

    double wpi = 1.0 / std::sqrt(mi_me);
    double vthi = 1.0 / std::sqrt(mi_me * Te_Ti);
    int nsteps = static_cast<int>(std::ceil(t_end_wpi / (dt * wpi)));
    double Lx = Nx * dx, Ly = Ny * dy;
    int ncells = Nx * Ny;
    double wp = 1.0 / ppc;
    bool is_1d = (Ny == 1);

    std::vector<Particle> elec, ions;
    elec.reserve(static_cast<size_t>(ppc) * ncells);
    ions.reserve(static_cast<size_t>(ppc) * ncells);

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);

    double svex = 0, svey = 0, svez = 0, svix = 0, sviy = 0, sviz = 0;
    for (int j = 0; j < Ny; ++j) {
        for (int i = 0; i < Nx; ++i) {
            for (int k = 0; k < ppc; ++k) {
                double px = (i + uni(rng)) * dx;
                double py = is_1d ? 0.0 : ((j + uni(rng)) * dy);
                double vex = norm(rng), vey = norm(rng), vez = norm(rng);
                double vix = vthi * norm(rng), viy = vthi * norm(rng), viz = vthi * norm(rng);
                elec.push_back({px, py, vex, vey, vez});
                ions.push_back({px, py, vix, viy, viz});
                svex += vex; svey += vey; svez += vez;
                svix += vix; sviy += viy; sviz += viz;
            }
        }
    }
    size_t Np = elec.size();
    svex /= Np; svey /= Np; svez /= Np; svix /= Np; sviy /= Np; sviz /= Np;
    for (size_t p = 0; p < Np; ++p) {
        elec[p].vx -= svex; elec[p].vy -= svey; elec[p].vz -= svez;
        ions[p].vx -= svix; ions[p].vy -= sviy; ions[p].vz -= sviz;
        if (dir == "perp") ions[p].vx -= ud;
        else elec[p].vy += ud;
    }

    std::vector<double> rho(ncells, 0.0), Ex(ncells, 0.0), Ey(ncells, 0.0);
    std::vector<cplx> rho_k(ncells), Ex_k(ncells), Ey_k(ncells);
    std::vector<double> kx_arr(Nx), ky_arr(Ny);
    for (int i = 0; i < Nx; ++i) kx_arr[i] = 2.0 * PI * ((i <= Nx / 2) ? i : (i - Nx)) / Lx;
    for (int j = 0; j < Ny; ++j) ky_arr[j] = is_1d ? 0.0 : (2.0 * PI * ((j <= Ny / 2) ? j : (j - Ny)) / Ly);

    auto solve_fields = [&]() {
        std::fill(rho.begin(), rho.end(), 0.0);
        auto dep = [&](const std::vector<Particle> &pts, double q) {
            double qw = q * wp, inv_dx = 1.0 / dx, inv_dy = 1.0 / dy;
            for (size_t p = 0; p < Np; ++p) {
                int ix0; double sx[3];
                tsc_weights(pts[p].x * inv_dx, ix0, sx);
                if (is_1d) {
                    for (int a = 0; a < 3; ++a) rho[wrap_idx(ix0 - 1 + a, Nx)] += qw * sx[a];
                } else {
                    int iy0; double sy[3];
                    tsc_weights(pts[p].y * inv_dy, iy0, sy);
                    for (int b = 0; b < 3; ++b) {
                        int row = wrap_idx(iy0 - 1 + b, Ny) * Nx;
                        double qwy = qw * sy[b];
                        for (int a = 0; a < 3; ++a) rho[row + wrap_idx(ix0 - 1 + a, Nx)] += qwy * sx[a];
                    }
                }
            }
        };
        dep(elec, -1.0); dep(ions, +1.0);
        for (int c = 0; c < ncells; ++c) rho_k[c] = cplx(rho[c], 0.0);
        fft2d(rho_k, Nx, Ny, false);
        for (int j = 0; j < Ny; ++j) {
            double ky = ky_arr[j];
            for (int i = 0; i < Nx; ++i) {
                int c = j * Nx + i;
                double kx = kx_arr[i], k2 = kx * kx + ky * ky;
                if (k2 < 1e-16) { Ex_k[c] = Ey_k[c] = cplx(0.0, 0.0); }
                else {
                    cplx phi_k = rho_k[c] / k2;
                    Ex_k[c] = cplx(0.0, -kx) * phi_k;
                    Ey_k[c] = cplx(0.0, -ky) * phi_k;
                }
            }
        }
        fft2d(Ex_k, Nx, Ny, true);
        if (!is_1d) fft2d(Ey_k, Nx, Ny, true);
        for (int c = 0; c < ncells; ++c) {
            Ex[c] = Ex_k[c].real();
            Ey[c] = is_1d ? 0.0 : Ey_k[c].real();
        }
    };

    auto push_species = [&](std::vector<Particle> &pts, double q, double m, double B_y) {
        double qm_hdt = 0.5 * (q / m) * dt;
        double ty = qm_hdt * B_y, sy_b = 2.0 * ty / (1.0 + ty * ty);
        double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy;
        for (size_t p = 0; p < Np; ++p) {
            Particle &pt = pts[p];
            int ix0; double sx[3];
            tsc_weights(pt.x * inv_dx, ix0, sx);
            double ex = 0.0, ey = 0.0;
            if (is_1d) {
                for (int a = 0; a < 3; ++a) ex += sx[a] * Ex[wrap_idx(ix0 - 1 + a, Nx)];
            } else {
                int iy0; double sy[3];
                tsc_weights(pt.y * inv_dy, iy0, sy);
                for (int b = 0; b < 3; ++b) {
                    int row = wrap_idx(iy0 - 1 + b, Ny) * Nx;
                    for (int a = 0; a < 3; ++a) {
                        double w = sx[a] * sy[b];
                        int c = row + wrap_idx(ix0 - 1 + a, Nx);
                        ex += w * Ex[c]; ey += w * Ey[c];
                    }
                }
            }
            double vxm = pt.vx + qm_hdt * ex, vym = pt.vy + qm_hdt * ey, vzm = pt.vz;
            double vxp = vxm, vzp = vzm;
            if (B_y != 0.0) {
                double vpx = vxm - vzm * ty, vpz = vzm + vxm * ty;
                vxp = vxm - vpz * sy_b; vzp = vzm + vpx * sy_b;
            }
            pt.vx = vxp + qm_hdt * ex; pt.vy = vym + qm_hdt * ey; pt.vz = vzp;
            double xn = pt.x + pt.vx * dt;
            while (xn >= Lx) xn -= Lx; while (xn < 0.0) xn += Lx;
            pt.x = xn;
            if (!is_1d) {
                double yn = pt.y + pt.vy * dt;
                while (yn >= Ly) yn -= Ly; while (yn < 0.0) yn += Ly;
                pt.y = yn;
            }
        }
    };

    solve_fields();
    int diag_every = std::max(1, nsteps / 25);
    double init_Ees = 0.0, peak_Ees = 0.0, peak_Tix = 0.0, peak_Tiy = 0.0;
    double peak_fpar = 0.0, peak_fobl = 0.0, peak_fperp = 0.0;
    std::vector<double> ts, es;

    for (int st = 1; st <= nsteps; ++st) {
        push_species(elec, -1.0, 1.0, Oce);
        push_species(ions, +1.0, mi_me, 0.0);
        solve_fields();
        if (st % diag_every == 0 || st == nsteps) {
            double t_wpi = st * dt * wpi;
            double ex2 = 0.0, ey2 = 0.0;
            for (int c = 0; c < ncells; ++c) { ex2 += 0.5 * Ex[c] * Ex[c]; ey2 += 0.5 * Ey[c] * Ey[c]; }
            ex2 /= ncells; ey2 /= ncells;
            double ees = ex2 + ey2;

            double e_kpar = 0.0, e_kobl = 0.0, e_kperp = 0.0;
            double norm_fft = 1.0 / (static_cast<double>(ncells) * ncells);
            for (int j = 0; j < Ny; ++j) {
                double ky = std::abs(ky_arr[j]);
                for (int i = 0; i < Nx; ++i) {
                    double kx = std::abs(kx_arr[i]), k2 = kx * kx + ky * ky;
                    if (k2 < 1e-16) continue;
                    double pwr = 0.5 * (std::norm(rho_k[j * Nx + i]) / k2) * norm_fft;
                    double th_deg = std::atan2(kx, ky) * 180.0 / PI;
                    if (th_deg < 30.0) e_kpar += pwr;
                    else if (th_deg <= 70.0) e_kobl += pwr;
                    else e_kperp += pwr;
                }
            }
            double etot_k = std::max(e_kpar + e_kobl + e_kperp, 1e-30);
            double vix_m = 0, viy_m = 0;
            for (size_t p = 0; p < Np; ++p) { vix_m += ions[p].vx; viy_m += ions[p].vy; }
            vix_m /= Np; viy_m /= Np;
            double tix = 0.0, tiy = 0.0;
            for (size_t p = 0; p < Np; ++p) {
                double dxv = ions[p].vx - vix_m, dyv = ions[p].vy - viy_m;
                tix += mi_me * dxv * dxv; tiy += mi_me * dyv * dyv;
            }
            tix /= Np; tiy /= Np;
            if (ts.empty()) init_Ees = ees;
            if (ees > peak_Ees) {
                peak_Ees = ees;
                peak_fpar = e_kpar / etot_k; peak_fobl = e_kobl / etot_k; peak_fperp = e_kperp / etot_k;
            }
            peak_Tix = std::max(peak_Tix, tix);
            peak_Tiy = std::max(peak_Tiy, tiy);
            ts.push_back(t_wpi); es.push_back(ees);
        }
    }
    double est_g = 0.0;
    for (size_t a = 0; a + 2 < ts.size(); ++a) {
        if (es[a + 2] > 3.0 * init_Ees && es[a] > 1.2 * init_Ees && es[a + 2] < 0.75 * peak_Ees) {
            double g = 0.5 * std::log(es[a + 2] / es[a]) / (ts[a + 2] - ts[a]);
            if (g > est_g) est_g = g;
        }
    }
    std::printf("SUMMARY dir=%s Oce=%.4f Nx=%d Ny=%d init_Ees=%.4e peak_Ees=%.4e gain=%.2f est_g=%.4f peak_Tix=%.5f peak_Tiy=%.5f fpar=%.3f fobl=%.3f fperp=%.3f\n",
                dir.c_str(), Oce, Nx, Ny, init_Ees, peak_Ees, peak_Ees / std::max(init_Ees, 1e-30),
                est_g, peak_Tix, peak_Tiy, peak_fpar, peak_fobl, peak_fperp);
    return 0;
}
"""

CPP_EM_EDDY = r"""
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

struct Particle { double x, y, ux, uy, uz, w; };

inline void tsc_weights(double pos, int &i0, double s[3]) {
    i0 = static_cast<int>(std::floor(pos + 0.5));
    double d = pos - static_cast<double>(i0);
    s[0] = 0.5 * (0.5 - d) * (0.5 - d);
    s[1] = 0.75 - d * d;
    s[2] = 0.5 * (0.5 + d) * (0.5 + d);
}

inline int wrap_idx(int i, int N) {
    int r = i % N;
    return (r < 0) ? (r + N) : r;
}

int main(int argc, char **argv) {
    double Bg_dB = 4.0, beta_e = 0.15, Ti_Te = 0.02, mi_me = 25.0, R_de = 2.5;
    int Nx = 48, Ny = 48, ppc = 12, nsteps = 700, seed = 77;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--bgdb" && i + 1 < argc) Bg_dB = std::atof(argv[++i]);
        else if (a == "--betae" && i + 1 < argc) beta_e = std::atof(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) nsteps = std::atoi(argv[++i]);
    }
    double Bg = 1.0, dB = Bg / Bg_dB;
    double Te0 = 0.5 * beta_e * Bg * Bg, Ti0 = Te0 * Ti_Te;
    double vthe = std::sqrt(Te0), vthi = std::sqrt(Ti0 / mi_me);
    double cs0 = std::sqrt((Te0 + 3.0 * Ti0) / mi_me);
    double Lx = 8.0 * R_de, Ly = 8.0 * R_de, dx = Lx / Nx, dt = 0.45 * dx / std::sqrt(2.0);
    int nc = Nx * Ny;
    std::vector<double> Ex(nc, 0), Ey(nc, 0), Ez(nc, 0), Bx(nc, 0), By(nc, 0), Bz(nc, Bg);
    std::vector<double> Jx(nc, 0), Jy(nc, 0), Jz(nc, 0), Az(nc, 0), Jz_eq(nc, 0);

    double A0 = dB * R_de / std::sqrt(2.0 / std::exp(1.0));
    double xc1 = 0.25 * Lx, xc2 = 0.75 * Lx, yc = 0.5 * Ly;
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            double x = i * dx, y = j * dx, val = 0.0;
            for (int ox = -1; ox <= 1; ++ox)
                for (int oy = -1; oy <= 1; ++oy) {
                    double dx1 = x - xc1 + ox * Lx, dy1 = y - yc + oy * Ly;
                    double dx2 = x - xc2 + ox * Lx, dy2 = y - yc + oy * Ly;
                    val += A0 * std::exp(-(dx1 * dx1 + dy1 * dy1) / (R_de * R_de));
                    val += A0 * std::exp(-(dx2 * dx2 + dy2 * dy2) / (R_de * R_de));
                }
            Az[j * Nx + i] = val;
        }
    for (int j = 0; j < Ny; ++j) {
        int jp = (j + 1 == Ny) ? 0 : (j + 1), jm = (j == 0) ? (Ny - 1) : (j - 1);
        for (int i = 0; i < Nx; ++i) {
            int ip = (i + 1 == Nx) ? 0 : (i + 1), im = (i == 0) ? (Nx - 1) : (i - 1);
            int c = j * Nx + i;
            Bx[c] = (Az[jp * Nx + i] - Az[c]) / dx;
            By[c] = -(Az[j * Nx + ip] - Az[c]) / dx;
            Jz_eq[c] = -(Az[j * Nx + ip] + Az[j * Nx + im] + Az[jp * Nx + i] + Az[jm * Nx + i] - 4.0 * Az[c]) / (dx * dx);
        }
    }

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);
    double wp = dx * dx / ppc;
    std::vector<Particle> elec, ions;
    elec.reserve(static_cast<size_t>(ppc) * nc);
    ions.reserve(static_cast<size_t>(ppc) * nc);
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            double x0 = i * dx, y0 = j * dx, uze = -Jz_eq[j * Nx + i];
            for (int k = 0; k < ppc; ++k) {
                double px = x0 + uni(rng) * dx, py = y0 + uni(rng) * dx;
                elec.push_back({px, py, vthe * norm(rng), vthe * norm(rng), uze + vthe * norm(rng), wp});
                ions.push_back({px, py, vthi * norm(rng), vthi * norm(rng), vthi * norm(rng), wp});
            }
        }

    auto adv_B = [&](double hdt) {
        double r = hdt / dx;
        for (int j = 0; j < Ny; ++j) {
            int jp = (j + 1 == Ny) ? 0 : (j + 1);
            for (int i = 0; i < Nx; ++i) {
                int ip = (i + 1 == Nx) ? 0 : (i + 1), c = j * Nx + i;
                Bx[c] -= r * (Ez[jp * Nx + i] - Ez[c]);
                By[c] += r * (Ez[j * Nx + ip] - Ez[c]);
                Bz[c] += r * ((Ex[jp * Nx + i] - Ex[c]) - (Ey[j * Nx + ip] - Ey[c]));
            }
        }
    };
    auto adv_E = [&](double fdt) {
        double r = fdt / dx;
        for (int j = 0; j < Ny; ++j) {
            int jm = (j == 0) ? (Ny - 1) : (j - 1);
            for (int i = 0; i < Nx; ++i) {
                int im = (i == 0) ? (Nx - 1) : (i - 1), c = j * Nx + i;
                Ex[c] += r * (Bz[c] - Bz[jm * Nx + i]) - fdt * Jx[c];
                Ey[c] += -r * (Bz[c] - Bz[j * Nx + im]) - fdt * Jy[c];
                Ez[c] += r * ((By[c] - By[j * Nx + im]) - (Bx[c] - Bx[jm * Nx + i])) - fdt * Jz[c];
            }
        }
    };
    auto push_dep = [&](std::vector<Particle> &pts, double q, double m) {
        double qm_h = 0.5 * (q / m) * dt, inv_dx = 1.0 / dx;
        double cj = q / (dt * dx), cjz = q / (dx * dx);
        for (auto &pt : pts) {
            double px = pt.x * inv_dx, py = pt.y * inv_dx;
            int ix0, iy0, ixh, iyh;
            double sx0[3], sy0[3], sxh[3], syh[3];
            tsc_weights(px, ix0, sx0); tsc_weights(py, iy0, sy0);
            tsc_weights(px - 0.5, ixh, sxh); tsc_weights(py - 0.5, iyh, syh);
            int i0w[3], j0w[3], ihw[3], jhw[3];
            for (int k = 0; k < 3; ++k) {
                i0w[k] = wrap_idx(ix0 - 1 + k, Nx); j0w[k] = wrap_idx(iy0 - 1 + k, Ny);
                ihw[k] = wrap_idx(ixh - 1 + k, Nx); jhw[k] = wrap_idx(iyh - 1 + k, Ny);
            }
            double ex = 0, ey = 0, ez = 0, bx = 0, by = 0, bz = 0;
            for (int b = 0; b < 3; ++b) {
                int r0 = j0w[b] * Nx, rh = jhw[b] * Nx;
                for (int a = 0; a < 3; ++a) {
                    double wh0 = sxh[a] * sy0[b], w0h = sx0[a] * syh[b], w00 = sx0[a] * sy0[b], whh = sxh[a] * syh[b];
                    ex += wh0 * Ex[r0 + ihw[a]]; by += wh0 * By[r0 + ihw[a]];
                    ey += w0h * Ey[rh + i0w[a]]; bx += w0h * Bx[rh + i0w[a]];
                    ez += w00 * Ez[r0 + i0w[a]]; bz += whh * Bz[rh + ihw[a]];
                }
            }
            double uxm = pt.ux + qm_h * ex, uym = pt.uy + qm_h * ey, uzm = pt.uz + qm_h * ez;
            double inv_g = qm_h / std::sqrt(1.0 + uxm * uxm + uym * uym + uzm * uzm);
            double tx = bx * inv_g, ty = by * inv_g, tz = bz * inv_g;
            double sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz);
            double sx_b = tx * sf, sy_b = ty * sf, sz_b = tz * sf;
            double upx = uxm + (uym * tz - uzm * ty), upy = uym + (uzm * tx - uxm * tz), upz = uzm + (uxm * ty - uym * tx);
            pt.ux = uxm + (upy * sz_b - upz * sy_b) + qm_h * ex;
            pt.uy = uym + (upz * sx_b - upx * sz_b) + qm_h * ey;
            pt.uz = uzm + (upx * sy_b - upy * sx_b) + qm_h * ez;
            double ig = 1.0 / std::sqrt(1.0 + pt.ux * pt.ux + pt.uy * pt.uy + pt.uz * pt.uz);
            double xn = pt.x + pt.ux * ig * dt, yn = pt.y + pt.uy * ig * dt, vz = pt.uz * ig;
            int ix1, iy1; double s1x[3], s1y[3];
            tsc_weights(xn * inv_dx, ix1, s1x); tsc_weights(yn * inv_dx, iy1, s1y);
            double S0x[5] = {0, sx0[0], sx0[1], sx0[2], 0}, S0y[5] = {0, sy0[0], sy0[1], sy0[2], 0};
            double S1x[5] = {0, 0, 0, 0, 0}, S1y[5] = {0, 0, 0, 0, 0};
            for (int k = 0; k < 3; ++k) {
                int kx = 1 + k + (ix1 - ix0), ky = 1 + k + (iy1 - iy0);
                if (kx >= 0 && kx < 5) S1x[kx] = s1x[k];
                if (ky >= 0 && ky < 5) S1y[ky] = s1y[k];
            }
            int iw[5], jw[5];
            double dSx[5], dSy[5], aSx[5], aSy[5];
            for (int k = 0; k < 5; ++k) {
                iw[k] = wrap_idx(ix0 - 2 + k, Nx); jw[k] = wrap_idx(iy0 - 2 + k, Ny);
                dSx[k] = S1x[k] - S0x[k]; dSy[k] = S1y[k] - S0y[k];
                aSx[k] = 0.5 * (S0x[k] + S1x[k]); aSy[k] = 0.5 * (S0y[k] + S1y[k]);
            }
            double fw = cj * pt.w, fwz = cjz * pt.w * vz;
            for (int b = 0; b < 5; ++b) {
                if (aSy[b] == 0.0) continue;
                int row = jw[b] * Nx; double rj = 0.0;
                for (int a = 0; a < 4; ++a) { rj -= fw * dSx[a] * aSy[b]; Jx[row + iw[a]] += rj; }
            }
            for (int a = 0; a < 5; ++a) {
                if (aSx[a] == 0.0) continue;
                int col = iw[a]; double rj = 0.0;
                for (int b = 0; b < 4; ++b) { rj -= fw * dSy[b] * aSx[a]; Jy[jw[b] * Nx + col] += rj; }
            }
            for (int b = 0; b < 5; ++b) {
                int row = jw[b] * Nx;
                for (int a = 0; a < 5; ++a) Jz[row + iw[a]] += fwz * 0.5 * (S0x[a] * S0y[b] + S1x[a] * S1y[b]);
            }
            if (xn >= Lx) xn -= Lx; else if (xn < 0.0) xn += Lx;
            if (yn >= Ly) yn -= Ly; else if (yn < 0.0) yn += Ly;
            pt.x = xn; pt.y = yn;
        }
    };

    double max_Tiyy_Te = 0.0, max_Tizz_Te = 0.0, peak_upar_cs = 0.0;
    for (int st = 1; st <= nsteps; ++st) {
        adv_B(0.5 * dt);
        std::fill(Jx.begin(), Jx.end(), 0.0); std::fill(Jy.begin(), Jy.end(), 0.0); std::fill(Jz.begin(), Jz.end(), 0.0);
        push_dep(elec, -1.0, 1.0); push_dep(ions, +1.0, mi_me);
        adv_B(0.5 * dt); adv_E(dt);
        if (st % 200 == 0 || st == nsteps) {
            // Spatially averaged ion temperature & out-of-plane electron drift inside current sheet |x-Lx/2|<=1.5de, |y-Ly/2|<=R_de
            double ni = 0, viy_m = 0, viz_m = 0, viy2 = 0, viz2 = 0;
            double ne = 0, vez_m = 0;
            for (const auto &p : ions) {
                if (std::abs(p.x - 0.5 * Lx) <= 1.5 && std::abs(p.y - 0.5 * Ly) <= R_de) {
                    double g = std::sqrt(1.0 + p.ux * p.ux + p.uy * p.uy + p.uz * p.uz);
                    double vy = p.uy / g, vz = p.uz / g;
                    ni += p.w; viy_m += p.w * vy; viz_m += p.w * vz;
                    viy2 += p.w * vy * vy; viz2 += p.w * vz * vz;
                }
            }
            for (const auto &p : elec) {
                if (std::abs(p.x - 0.5 * Lx) <= 1.0 && std::abs(p.y - 0.5 * Ly) <= 0.5 * R_de) {
                    double g = std::sqrt(1.0 + p.ux * p.ux + p.uy * p.uy + p.uz * p.uz);
                    ne += p.w; vez_m += p.w * (p.uz / g);
                }
            }
            double tiyy = mi_me * (viy2 / ni - (viy_m / ni) * (viy_m / ni)) / Te0;
            double tizz = mi_me * (viz2 / ni - (viz_m / ni) * (viz_m / ni)) / Te0;
            double upar = std::abs(vez_m / ne - viz_m / ni) / cs0;
            max_Tiyy_Te = std::max(max_Tiyy_Te, tiyy);
            max_Tizz_Te = std::max(max_Tizz_Te, tizz);
            peak_upar_cs = std::max(peak_upar_cs, upar);
        }
    }
    // Exact Gauss's law & div(B) audit
    std::vector<double> rho(nc, 0.0);
    auto dep_rho = [&](const std::vector<Particle> &pts, double q) {
        double fac = q / (dx * dx), inv_dx = 1.0 / dx;
        for (const auto &p : pts) {
            int ix0, iy0; double sx[3], sy[3];
            tsc_weights(p.x * inv_dx, ix0, sx); tsc_weights(p.y * inv_dx, iy0, sy);
            for (int b = 0; b < 3; ++b)
                for (int a = 0; a < 3; ++a)
                    rho[wrap_idx(iy0 - 1 + b, Ny) * Nx + wrap_idx(ix0 - 1 + a, Nx)] += fac * p.w * sx[a] * sy[b];
        }
    };
    dep_rho(elec, -1.0); dep_rho(ions, +1.0);
    double max_divE = 0.0, max_divB = 0.0;
    for (int j = 0; j < Ny; ++j) {
        int jm = (j == 0) ? (Ny - 1) : (j - 1), jp = (j + 1 == Ny) ? 0 : (j + 1);
        for (int i = 0; i < Nx; ++i) {
            int im = (i == 0) ? (Nx - 1) : (i - 1), ip = (i + 1 == Nx) ? 0 : (i + 1), c = j * Nx + i;
            max_divE = std::max(max_divE, std::abs((Ex[c] - Ex[j * Nx + im]) / dx + (Ey[c] - Ey[jm * Nx + i]) / dx - rho[c]));
            max_divB = std::max(max_divB, std::abs((Bx[j * Nx + ip] - Bx[c]) / dx + (By[jp * Nx + i] - By[c]) / dx));
        }
    }
    std::printf("EDDY_SUMMARY Bg_dB=%.2f beta_e=%.3f peak_upar_sheet/cs=%.2f max_Tiyy/Te=%.5f max_Tizz/Te=%.5f max_divE=%.3e max_divB=%.3e\n",
                Bg_dB, beta_e, peak_upar_cs, max_Tiyy_Te, max_Tizz_Te, max_divE, max_divB);
    return 0;
}
"""


def parse_kv(line):
    return {k: v for k, v in re.findall(r"([A-Za-z0-9_/]+)=([^\s]+)", line)}


# =============================================================================
# PART 3: VERIFICATION SUITES (ALL QUANTITATIVE ASSERTIONS)
# =============================================================================

def suite_1_benchmarks():
    print("=" * 80)
    print("SUITE 1: EXACT KINETIC IDENTITIES & LI-LIU-LOUREIRO (2026) BENCHMARKS")
    print("=" * 80)
    w_test = 0.08 + 0.015j
    emf = make_em_det(0.4, 0.15, 0.4, 0.2, 0.5, 50.0, 100.0, 1e-4)
    _, _, chi_e_lab = emf(w_test)
    k_vec = np.array([0.4, 0.0, 0.15])
    chi_L = (k_vec @ chi_e_lab @ k_vec) / np.dot(k_vec, k_vec)
    eps_f = make_eps_es(0.4, 0.15, 0.4, 0.2, 0.5, 50.0, 100.0)
    chi_e_dir = eps_f(w_test) - 1.0 - chi_unmag(w_test, np.hypot(0.4, 0.15), 0.0, 1.0 / np.sqrt(5000.0), 0.1)
    rel_L = abs(chi_L - chi_e_dir) / abs(chi_e_dir)
    print(f"  Exact 3x3 EM longitudinal identity |k.chi_e.k/k^2 - chi_es|/|chi_es| = {rel_L:.3e}")
    assert rel_L < 1e-13

    w_es = solve_root(make_eps_es(0.4, 0.05, 0.4, 0.0, 0.5, 50.0, 100.0), 0.05 + 0.01j)
    emf4 = make_em_det(0.4, 0.05, 0.4, 0.0, 0.5, 50.0, 100.0, 1e-4)
    w_em = solve_root(lambda z: emf4(z)[0], w_es)
    rel_em = abs(w_es - w_em) / abs(w_es)
    print(f"  EM(beta_e=1e-4) -> ES root convergence rel_diff                      = {rel_em:.3e}")
    assert rel_em < 1e-4

    # Exact marginal thresholds Phi_IA(Te/Ti, mi/me) = Ud_IAI / cs
    lll26_ref = {50.0: 0.68, 10.0: 1.36, 1.0: 7.19}
    for mi_me in [100.0, 1836.0]:
        vals = {}
        for Te_Ti in [1.0, 10.0, 20.0, 50.0]:
            cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
            best_ud = 1e9
            for k in np.geomspace(1e-4, 3.0, 100):
                def ms(x):
                    wr, ud = x
                    if wr <= 1e-9 or ud <= 0:
                        return [1e6, 1e6]
                    v = make_eps_es(0.0, k, 0.0, ud, 0.0, Te_Ti, mi_me)(wr + 0j)
                    return [np.real(v), np.imag(v)]
                guess = cs * (7.2 if Te_Ti == 1 else (1.5 if Te_Ti == 10 else (1.0 if Te_Ti == 20 else 0.7)))
                sol = root(ms, [k * cs / np.sqrt(1.0 + k * k), guess], tol=1e-11)
                if sol.success and sol.x[0] > 0 and sol.x[1] > 0 and np.linalg.norm(ms(sol.x)) < 1e-7:
                    best_ud = min(best_ud, sol.x[1])
            vals[Te_Ti] = best_ud / cs
        print(f"  Exact Ud_IAI/cs (mi/me={mi_me:4.0f}): Te/Ti=1:{vals[1.0]:.3f}, 10:{vals[10.0]:.3f}, 20:{vals[20.0]:.3f}, 50:{vals[50.0]:.3f}")
        if mi_me == 100.0:
            for r, ref in lll26_ref.items():
                assert abs(vals[r] - ref) < 0.015, f"Mismatch at Te/Ti={r}: {vals[r]} vs {ref}"
    print("  [PASS] Suite 1\n")


def suite_2_strictly_perp():
    print("=" * 80)
    print("SUITE 2: THEOREM 1A -- STRICTLY PERP (k_par=0): IA -> ECDI -> ION-LANDAU QUENCH")
    print("=" * 80)
    Te_Ti, mi_me, ud = 50.0, 100.0, 0.5
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
    g_ia, k_ia, _ = max_unmag_ia(ud, Te_Ti, mi_me)
    print(f"  Unmagnetized IA (ud=0.5 vth_e = {ud/cs:.2f} cs): g_IA/wpi = {g_ia/wpi:.4f}, k_max*lDe = {k_ia:.3f}")
    print(f"  {'Oc_e/wpe':>9} {'g_IA/Oce':>9} {'g_max/wpi':>10} {'g_ECDI_an':>10} {'k_max':>8} {'k1*lDi':>8} {'band_frac':>10}")

    results = {}
    grid_k = np.linspace(0.1, 1.5, 80)
    for Oc_e in [0.005, 0.02, 0.15, 0.30, 0.50, 1.00, 2.00, 3.00, 4.00, 6.00]:
        g_m, k_m, _ = max_ecdi(ud, Oc_e, Te_Ti, mi_me)
        n_unst = 0
        for k in grid_k:
            ef = make_eps_es(k, 0.0, ud, 0.0, Oc_e, Te_Ti, mi_me)
            w = solve_root(ef, k * cs / np.sqrt(1.0 + k * k) + 0.01j * wpi, min_im=-0.04)
            if w is not None and w.real > 0 and w.imag > 1e-5:
                n_unst += 1
        k1 = Oc_e / (ud - cs / np.sqrt(1.0 + (Oc_e / ud) ** 2))
        k1_lDi = k1 / np.sqrt(Te_Ti)
        w0_1 = k1 * cs / np.sqrt(1.0 + k1 * k1)
        g_an = np.sqrt(w0_1 * Oc_e * ive(1, (k1 / Oc_e) ** 2) / (2.0 * (1.0 + k1 * k1))) / wpi
        bfrac = n_unst / len(grid_k)
        results[Oc_e] = (g_m / wpi, g_an, k_m, k1_lDi, bfrac)
        print(f"  {Oc_e:9.4f} {g_ia/Oc_e:9.3f} {g_m/wpi:10.4f} {g_an:10.4f} {k_m:8.3f} {k1_lDi:8.3f} {bfrac:10.3f}")

    # Regime I: weak guide field recovers unmagnetized IA
    assert abs(results[0.005][0] - g_ia / wpi) / (g_ia / wpi) < 0.02
    # Regime II: reactive ECDI peaks > 3.5x unmagnetized IA & matches analytic formula within 5% at Oc_e=0.5
    assert results[0.50][0] > 3.5 * (g_ia / wpi)
    assert abs(results[0.50][0] - results[0.50][1]) / results[0.50][0] < 0.05
    # Broadband filling fraction collapses to 0 at Oc_e >= 1.0
    assert results[1.00][4] == 0.0
    # Regime III: reactive ECDI quenched above k1*lDi ~ 0.8, leaving only a tiny B_g^-3 dissipative tail
    # Verify >25x drop from peak ECDI by Oc_e=6.0 and ~2^-3 scaling between Oc_e=3.0 and 6.0
    assert results[6.00][0] < results[0.50][0] / 25.0
    ratio_3_to_6 = results[6.00][0] / results[3.00][0]
    print(f"  Dissipative tail B_g^-3 check: g(Oc=6)/g(Oc=3) = {ratio_3_to_6:.3f} (analytic 2^-3 = 0.125)")
    assert 0.08 < ratio_3_to_6 < 0.22
    print("  [PASS] Suite 2\n")


def suite_3_oblique_em_and_lll26():
    print("=" * 80)
    print("SUITE 3: THEOREM 1B/1C -- OBLIQUE EM STABILIZATION & LLL26 SPATIAL BIFURCATION")
    print("=" * 80)
    Te_Ti, mi_me, ud = 50.0, 100.0, 0.5
    wpi = 1.0 / np.sqrt(mi_me)
    Oc_e = 1.0
    print(f"  Oblique cross-field (u_perp=0.5, Oc_e/wpe=1.0, mi/me=100, Te/Ti=50):")
    print(f"  {'kz/kp':>8} {'g_ES/wpi':>10} {'g_EM(0.2)':>10} {'g_EM(1.0)':>10} {'g_EM(4.0)':>10}")
    em_table = {}
    for ratio in [0.02, 0.05, 0.10, 0.20, 0.50, 1.00]:
        es_r, em02 = max_oblique_cross(ud, Oc_e, Te_Ti, mi_me, ratio, 0.2)
        _, em10 = max_oblique_cross(ud, Oc_e, Te_Ti, mi_me, ratio, 1.0)
        _, em40 = max_oblique_cross(ud, Oc_e, Te_Ti, mi_me, ratio, 4.0)
        em_table[ratio] = (es_r[0] / wpi, em02[0] / wpi, em10[0] / wpi, em40[0] / wpi)
        print(f"  {ratio:8.2f} {es_r[0]/wpi:10.4f} {em02[0]/wpi:10.4f} {em10[0]/wpi:10.4f} {em40[0]/wpi:10.4f}")

    # Verify strong EM suppression of low-obliquity MTSI (kz/kp = 0.05, 0.10) at beta_e = 1.0
    assert em_table[0.10][0] > 0.25 and em_table[0.10][2] < 0.25 * em_table[0.10][0]
    # Verify electrostatic polarization of finite-beta oblique mode at kz/kp=0.5, beta=1.0 is >= 94%
    kp, kz = 0.35, 0.175
    emf = make_em_det(kp, kz, ud, 0.0, Oc_e, Te_Ti, mi_me, 1.0)
    w_es = solve_root(make_eps_es(kp, kz, ud, 0.0, Oc_e, Te_Ti, mi_me), 0.04 + 0.015j)
    w_em = solve_root(lambda z: emf(z)[0], w_es)
    _, D_mat, _ = emf(w_em)
    _, _, Vh = np.linalg.svd(D_mat)
    Evec = Vh[-1].conj()
    khat = np.array([kp, 0.0, kz]) / np.hypot(kp, kz)
    es_pol = abs(np.dot(khat, Evec)) ** 2 / np.vdot(Evec, Evec).real
    print(f"  Finite-beta EM oblique mode ES polarization (kz/kp=0.5, beta=1.0): {es_pol:.4f}")
    assert es_pol > 0.94

    # LLL26 spatial bifurcation across Bg/B0
    wpe_b_over_Oce0 = 2.0 * np.sqrt(0.2)
    beta_eb0 = 0.2 * (50.0 / 51.0)
    print(f"\n  LLL26 spatial bifurcation (wpe0/Oce0=2, nb/n0=0.2, mi/me=100, Te/Ti=50, ud=0.5):")
    print(f"  {'Bg/B0':>6} {'Oce_X/wpe':>10} {'g_X_ECDI':>10} {'g_flank_EM':>11} {'g_sep_EM':>10}")
    lll_res = {}
    for bg in [0.0, 0.5, 1.0, 2.0, 4.0, 6.0]:
        if bg == 0.0:
            gu = max_unmag_ia(ud, Te_Ti, mi_me)[0] / wpi
            lll_res[bg] = (gu, gu, gu)
            print(f"  {bg:6.2f} {0.0:10.3f} {gu:10.4f} {gu:11.4f} {gu:10.4f}")
            continue
        Oce_X = bg / wpe_b_over_Oce0
        gX = max_ecdi(ud, Oce_X, Te_Ti, mi_me)[0] / wpi
        B_fl = np.hypot(0.5, bg)
        _, gfl = max_oblique_cross(ud, B_fl / wpe_b_over_Oce0, Te_Ti, mi_me, 0.5 / bg, beta_eb0 / (B_fl * B_fl))
        B_sp = np.hypot(1.0, bg)
        _, gsp = max_oblique_cross(ud, B_sp / wpe_b_over_Oce0, Te_Ti, mi_me, 1.0 / bg, beta_eb0 / (B_sp * B_sp))
        lll_res[bg] = (gX, gfl[0] / wpi, gsp[0] / wpi)
        print(f"  {bg:6.2f} {Oce_X:10.3f} {gX:10.4f} {gfl[0]/wpi:11.4f} {gsp[0]/wpi:10.4f}")

    # X-point persists strongly at Bg/B0 = 1.0 (explaining LLL26 preliminary run) & collapses >10x (Bg=4) and >25x (Bg=6) into dissipative tail
    assert lll_res[1.0][0] > 0.25 and lll_res[4.0][0] < lll_res[0.5][0] / 10.0 and lll_res[6.0][0] < lll_res[0.5][0] / 25.0
    print("  [PASS] Suite 3\n")


def suite_4_parallel_driven():
    print("=" * 80)
    print("SUITE 4: THEOREM 2 -- PARALLEL-DRIVEN (OUT-OF-PLANE) IAI INVARIANCE & BROADENING")
    print("=" * 80)
    mi_me, Te_Ti, ud = 100.0, 50.0, 0.5
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)

    # Exact B_g-invariance at theta=0 (both unmagnetized and magnetized ions)
    w_ref = solve_root(make_eps_es(0.0, 0.5, 0.0, ud, 0.0, Te_Ti, mi_me), 0.05 + 0.01j)
    w_mag = solve_root(make_eps_es(0.0, 0.5, 0.0, ud, 5.0, Te_Ti, mi_me, mag_ions=True), w_ref)
    diff_par = abs(w_ref - w_mag) / abs(w_ref)
    print(f"  Exact theta=0 invariance (Oc_e=0 vs Oc_e=5, mag_ions=True) rel_diff = {diff_par:.3e}")
    assert diff_par < 1e-12

    th_grid = np.linspace(0.0, np.radians(85.0), 18)
    print(f"  {'Oc_e/wpe':>9} {'g(0d)/wpi':>10} {'g(60d)/wpi':>11} {'SolidInt':>10} {'<theta>':>9}")
    stats = {}
    for Oc_e in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0]:
        gs = []
        for th in th_grid:
            best_g = 0.0
            for k in np.geomspace(0.05, 2.0, 35):
                ef = make_eps_es(k * np.sin(th), k * np.cos(th), 0.0, ud, Oc_e, Te_Ti, mi_me)
                w = solve_root(ef, k * cs / np.sqrt(1.0 + k * k) + 0.02j * wpi, min_im=-0.04)
                if w is not None and w.real > 0 and w.imag > best_g:
                    best_g = w.imag
            gs.append(best_g / wpi)
        gs = np.array(gs)
        W_solid = float(np.trapezoid(gs * np.sin(th_grid), th_grid))
        th_mean = float(np.degrees(np.trapezoid(th_grid * gs * np.sin(th_grid), th_grid) / max(W_solid, 1e-12)))
        stats[Oc_e] = (gs[0], gs[12], W_solid, th_mean)
        print(f"  {Oc_e:9.2f} {gs[0]:10.4f} {gs[12]:11.4f} {W_solid:10.4f} {th_mean:8.2f}d")

    assert abs(stats[0.0][0] - stats[5.0][0]) < 1e-6
    assert abs(stats[0.1][2] - stats[0.0][2]) / stats[0.0][2] < 1e-3  # solar-wind regime unmagnetized inside cone
    assert stats[5.0][1] > 1.9 * stats[0.0][1]  # g(60d) nearly doubles at Oc_e=5
    assert stats[5.0][2] > 1.5 * stats[0.0][2]  # solid-angle weight grows > 50%
    print("  [PASS] Suite 4\n")


def suite_5_subion_eddy_audit():
    print("=" * 80)
    print("SUITE 5: THEOREM 3 & COROLLARY 4 -- SUB-ION EDDY VALIDITY AUDIT (APPENDIX E)")
    print("=" * 80)
    mi_me, Te_Ti = 1836.0, 20.0
    wpi = 1.0 / np.sqrt(mi_me)
    cs = np.sqrt((1.0 + 3.0 / Te_Ti) / mi_me)
    regimes = [
        ("1AU Solar Wind (mod)",   1.0,  100.0, 0.05, 3.0),
        ("1AU Solar Wind (small)", 1.0,  100.0, 0.02, 2.0),
        ("1AU Solar Wind (large)", 1.0,  100.0, 0.08, 5.0),
        ("PSP Inner Hel. (low-b)", 0.1,   30.0, 0.05, 3.0),
        ("Solar Corona (v.low-b)", 0.01,   3.0, 0.05, 3.0),
        ("Magnetosheath (b~1)",    1.0,   30.0, 0.10, 3.0),
    ]
    print(f"  {'Environment':23s} {'upar/c':>6} {'uout/c':>6} {'naive':>6} {'M_e':>7} {'Ptlt':>5} "
          f"{'g_par':>6} {'g_2D':>6} {'Ne_par':>6} {'Ne_in':>6} {'dTi/Ti':>8}")
    out = {}
    for name, beta_e, wpe_Oce, dB_Bg, lam_de in regimes:
        Oc = 1.0 / wpe_Oce
        u_par = np.sqrt(2.0 / beta_e) * dB_Bg
        u_out = np.sqrt(2.0 / (2.0 + beta_e)) * dB_Bg
        g_par = max_unmag_ia(u_par, Te_Ti, mi_me)[0]
        g_unm_out = max_unmag_ia(u_out, Te_Ti, mi_me)[0]
        _, g2d_em = max_oblique_cross(u_out, Oc, Te_Ti, mi_me, dB_Bg, beta_e)
        g_2d = g2d_em[0]
        M_e = Oc / (np.pi * g_unm_out) if g_unm_out > 1e-12 else float("inf")
        P_tilt = 0.5 * dB_Bg * wpe_Oce
        wpi_tau_rec = np.sqrt((2.0 + beta_e) / beta_e) * (lam_de ** 2) * np.sqrt(1.0 / mi_me) * (wpe_Oce / dB_Bg)
        wpi_tau_conv = lam_de * np.sqrt(2.0 / beta_e) * wpe_Oce
        Ne_par = (g_par / wpi) * wpi_tau_rec
        Ne_in = (g_2d / wpi) * min(wpi_tau_conv, wpi_tau_rec)
        rho_i_de = np.sqrt(0.5 * beta_e * (1.0 / Te_Ti) * mi_me)
        dTi_Ti = ((lam_de / rho_i_de) * dB_Bg) ** 2
        out[name] = (u_par / cs, u_out / cs, M_e, Ne_par, Ne_in, dTi_Ti)
        me_str = f"{M_e:7.1f}" if np.isfinite(M_e) else "    inf"
        print(f"  {name:23s} {u_par/cs:6.2f} {u_out/cs:6.2f} {u_par/cs:6.2f} {me_str} {P_tilt:5.2f} "
              f"{g_par/wpi:6.4f} {g_2d/wpi:6.4f} {Ne_par:6.2f} {Ne_in:6.2f} {dTi_Ti:8.2e}")

    # Quantitative assertions proving all 4 breakdown/dominance regimes
    assert out["1AU Solar Wind (small)"][0] > 1.0 and out["1AU Solar Wind (small)"][1] < 0.8 and out["1AU Solar Wind (small)"][4] < 1e-3
    assert out["1AU Solar Wind (mod)"][1] > 1.5 and out["1AU Solar Wind (mod)"][4] < 2.0  # in-plane gain-starved despite u_out > 1.6 cs
    assert out["1AU Solar Wind (large)"][3] > 18.0 and out["1AU Solar Wind (large)"][4] < 6.0  # parallel wins, in-plane starved
    assert out["PSP Inner Hel. (low-b)"][0] / out["PSP Inner Hel. (low-b)"][1] > 4.0  # low-beta outflow suppression > 4x
    assert out["Solar Corona (v.low-b)"][0] / out["Solar Corona (v.low-b)"][1] > 14.0
    assert out["Magnetosheath (b~1)"][3] < 4.0 and out["Magnetosheath (b~1)"][4] < 2.0  # both starved at lam=3de
    for name, tup in out.items():
        assert tup[5] < 0.06, f"Parallel ion heating not small in {name}: {tup[5]}"
    print("  [PASS] Suite 5\n")


def suite_6_live_pic():
    print("=" * 80)
    print("SUITE 6: LIVE COMPILED C++17 PIC VERIFICATION (1D/2D DRIFT + 2D3V EM EDDY)")
    print("=" * 80)
    cxx = shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None, "C++17 compiler (g++ or clang++) required"

    with tempfile.TemporaryDirectory(prefix="pc7125_verify_") as tmp:
        src_es = os.path.join(tmp, "es_drift.cpp")
        bin_es = os.path.join(tmp, "es_drift")
        src_em = os.path.join(tmp, "em_eddy.cpp")
        bin_em = os.path.join(tmp, "em_eddy")
        with open(src_es, "w", encoding="utf-8") as f:
            f.write(CPP_ES_DRIFT)
        with open(src_em, "w", encoding="utf-8") as f:
            f.write(CPP_EM_EDDY)

        subprocess.run([cxx, "-O3", "-std=c++17", src_es, "-o", bin_es], check=True)
        subprocess.run([cxx, "-O3", "-std=c++17", src_em, "-o", bin_em], check=True)

        jobs = {
            # 6A: Strictly perpendicular (k_par=0) sweep
            "6a_0.02": [bin_es, "--dir", "perp", "--oce", "0.02", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "128", "--ny", "1", "--dx", "0.25", "--dt", "0.15", "--ppc", "64", "--tend", "40"],
            "6a_0.40": [bin_es, "--dir", "perp", "--oce", "0.40", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "128", "--ny", "1", "--dx", "0.25", "--dt", "0.15", "--ppc", "64", "--tend", "40"],
            "6a_1.00": [bin_es, "--dir", "perp", "--oce", "1.00", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "128", "--ny", "1", "--dx", "0.25", "--dt", "0.15", "--ppc", "64", "--tend", "40"],
            "6a_2.00": [bin_es, "--dir", "perp", "--oce", "2.00", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "128", "--ny", "1", "--dx", "0.25", "--dt", "0.15", "--ppc", "64", "--tend", "40"],
            "6a_5.00": [bin_es, "--dir", "perp", "--oce", "5.00", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "128", "--ny", "1", "--dx", "0.25", "--dt", "0.15", "--ppc", "64", "--tend", "40"],
            # 6B: Oblique recovery & finite-L_par cutoff at Oc_e/wpe = 3.5
            "6b_shortL": [bin_es, "--dir", "perp", "--oce", "3.5", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "64", "--ny", "4", "--dx", "0.5", "--dy", "0.5", "--dt", "0.15", "--ppc", "20", "--tend", "35"],
            "6b_longL":  [bin_es, "--dir", "perp", "--oce", "3.5", "--ud", "0.8", "--teti", "50", "--mime", "25", "--nx", "64", "--ny", "32", "--dx", "0.5", "--dy", "1.0", "--dt", "0.15", "--ppc", "12", "--tend", "35"],
            # 6C: Parallel-driven (out-of-plane) oblique-wing broadening & heating flip
            "6c_0.0": [bin_es, "--dir", "par", "--oce", "0.0", "--ud", "1.2", "--teti", "50", "--mime", "25", "--nx", "32", "--ny", "32", "--dx", "0.75", "--dy", "0.75", "--dt", "0.15", "--ppc", "16", "--tend", "28"],
            "6c_5.0": [bin_es, "--dir", "par", "--oce", "5.0", "--ud", "1.2", "--teti", "50", "--mime", "25", "--nx", "32", "--ny", "32", "--dx", "0.75", "--dy", "0.75", "--dt", "0.05", "--ppc", "16", "--tend", "28"],
            # 6D: Full 2D3V electromagnetic sub-ion eddy coalescence (strong B_g = 4 dB, low beta_e = 0.15)
            "6d_eddy": [bin_em, "--bgdb", "4.0", "--betae", "0.15", "--steps", "700"],
        }

        def run_one(item):
            tag, cmd = item
            env = dict(os.environ)
            env["OMP_NUM_THREADS"] = "1"
            p = subprocess.run(cmd, capture_output=True, text=True, check=True, env=env)
            return tag, p.stdout.strip()

        results = {}
        max_workers = min(6, os.cpu_count() or 1)
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
            for tag, out_s in ex.map(run_one, jobs.items()):
                results[tag] = out_s

        for tag in sorted(results.keys()):
            print(f"  {tag:10s}: {results[tag]}")

        kv = {tag: parse_kv(s) for tag, s in results.items()}
        # 6A assertions: non-monotonic ECDI peak at 0.40 -> strong decline at 2.00 -> complete quench at 5.00
        assert float(kv["6a_0.40"]["peak_Ees"]) > 3.0 * float(kv["6a_0.02"]["peak_Ees"])
        assert float(kv["6a_0.40"]["peak_Tix"]) > 0.35
        assert float(kv["6a_5.00"]["gain"]) < 1.5 and float(kv["6a_5.00"]["peak_Tix"]) < 0.025
        # 6B assertions: short L_par quenched, long L_par recovers oblique MTSI/OMIA (>10x energy, strong ion heating)
        assert float(kv["6b_shortL"]["gain"]) < 3.0 and float(kv["6b_shortL"]["peak_Tix"]) < 0.03
        assert float(kv["6b_longL"]["gain"]) > 15.0 and float(kv["6b_longL"]["peak_Tix"]) > 0.40
        # 6C assertions: parallel-driven oblique+perp wave fraction surges & ion heating anisotropy flips at Oce=5
        f_ob_0 = float(kv["6c_0.0"]["fobl"]) + float(kv["6c_0.0"]["fperp"])
        f_ob_5 = float(kv["6c_5.0"]["fobl"]) + float(kv["6c_5.0"]["fperp"])
        assert f_ob_5 > f_ob_0 + 0.20
        assert float(kv["6c_0.0"]["peak_Tiy"]) > float(kv["6c_0.0"]["peak_Tix"])
        assert float(kv["6c_5.0"]["peak_Tix"]) > float(kv["6c_5.0"]["peak_Tiy"])
        # 6D assertions: exact Gauss & div(B) conservation + super-threshold sheet current (> Phi_IA=0.682) + cold parallel ion preservation
        assert float(kv["6d_eddy"]["max_divE"]) < 1e-12
        assert float(kv["6d_eddy"]["max_divB"]) < 1e-13
        assert float(kv["6d_eddy"]["peak_upar_sheet/cs"]) > 0.75
        assert float(kv["6d_eddy"]["max_Tizz/Te"]) < 0.025
        assert float(kv["6d_eddy"]["max_Tiyy/Te"]) < 0.035
    print("  [PASS] Suite 6\n")


def main():
    t0 = time.time()
    suite_1_benchmarks()
    suite_2_strictly_perp()
    suite_3_oblique_em_and_lll26()
    suite_4_parallel_driven()
    suite_5_subion_eddy_audit()
    suite_6_live_pic()
    dt = time.time() - t0
    print("=" * 80)
    print(f"ALL 6 VERIFICATION SUITES PASSED ({dt:.1f}s)")
    print("=" * 80)


if __name__ == "__main__":
    main()
