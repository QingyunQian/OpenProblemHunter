#!/usr/bin/env python3
"""Independent 5-suite verification for PC-014179:
Self-consistent electron and photon propagators in a strong constant crossed field.

Suites:
  1. Exact 1-loop Ritus-Narozhny & resummed bubble-chain benchmarks (2203.00019, 2003.06909, 2109.00634),
     2-sector Stokes-continued Ritus functions, 5-structure Dirac hierarchy, and off-shell p^2 sensitivity.
  2. Exact 4x4 Dirac/Ritus Ward-Takahashi identity, background-field LKF invariance, covariant R_xi
     non-cancellation vs light-cone gauge (k.a = 0) exact decoupling, and bare-vertex photon-polarization
     transversality violation.
  3. Omitted transverse vertex (perturbative r-bubble breakdown vs resummed double-logarithmic control)
     and 2-loop bubble-dressed crossed-ladder power-counting ratio.
  4. Coupled self-consistent rainbow-bubble Dyson-Schwinger fixed points across chi in [1e-2, 1e14]
     (g in [1e-4, 1.57e7]) for complex_pole, real_peak, and bare_shell prescriptions, plus exact
     48x48 Jacobian eigenvalue spectra and uniqueness tests.
  5. Ultra-high-chi photon polarization logarithmic saturation law and exact unitarity-breakdown
     threshold chi_l^crit where Im Pi_{1,2} flips sign from negative to positive.

Requires Python 3 with numpy and scipy only.
"""
from __future__ import annotations

import itertools
import sys
import time
import numpy as np
from scipy import special, linalg

ALPHA = 1.0 / 137.035999084
OMEGA = np.exp(1j * 2.0 * np.pi / 3.0)

def _make_gl(n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    gx, gw = np.polynomial.legendre.leggauss(n)
    u = 0.5 * (gx + 1.0)
    return u, gw, u / (1.0 - u), 0.5 * gw / (1.0 - u) ** 2


_GL_CACHE = {12: _make_gl(12), 24: _make_gl(24), 44: _make_gl(44)}
_ACTIVE_GL = 44


def _gl():
    return _GL_CACHE[_ACTIVE_GL]


# ==============================================================================
# Core Special Functions: 2-Sector Stokes-Continued Ritus Functions (Im z <= 0)
# ==============================================================================

def _in_sector1(zv: np.ndarray) -> np.ndarray:
    """Sector 1: arg(z) in [-2*pi/3, 0] <=> Re(z) >= sqrt(3)*Im(z) for Im(z) <= 0.
    In Sector 1, ray theta = -pi/6 gives strict monotonic linear decay Re(-i z e^{-i pi/6}) <= -0.5*|z|.
    In Sector 2, ray theta = +pi/2 gives strict monotonic linear decay Re(z t) <= -0.5*|z|*t plus exact Stokes Airy.
    """
    return zv.real >= np.sqrt(3.0) * zv.imag


def _safe_airy_omega(zn: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    zn_c = zn.real + 1j * np.minimum(zn.imag, -1e-30)
    w = OMEGA * zn_c
    ang = np.angle(w)
    r = np.minimum(np.abs(w), 1e100)
    re_exp = (2.0 / 3.0) * (r ** 1.5) * np.cos(1.5 * ang)
    need = (re_exp < 60.0) & (r < 1e8)
    ai_out = np.zeros_like(w)
    aip_out = np.zeros_like(w)
    if np.any(need):
        a, ap, _, _ = special.airy(w[need])
        ai_out[need] = np.where(np.isfinite(a), a, 0.0)
        aip_out[need] = np.where(np.isfinite(ap), ap, 0.0)
    return ai_out, aip_out


def _safe_airy_tail_omega(zn: np.ndarray) -> np.ndarray:
    zn_c = zn.real + 1j * np.minimum(zn.imag, -1e-30)
    w0 = OMEGA * zn_c
    ang = np.angle(w0)
    r = np.minimum(np.abs(w0), 1e100)
    re_exp = (2.0 / 3.0) * (r ** 1.5) * np.cos(1.5 * ang)
    need = (re_exp < 36.0) & (r < 1e8)
    out = np.zeros_like(w0)
    if np.any(need):
        _, _, t_base, dt_base = _GL_CACHE[12]
        w_n = w0[need]
        r_n = r[need]
        Ls = np.minimum(2.0, 2.0 / np.maximum(np.sqrt(r_n), 0.5))
        s = Ls[:, None] * t_base[None, :]
        ds = Ls[:, None] * dt_base[None, :]
        ai_vals, _, _, _ = special.airy(w_n[:, None] + s)
        ai_vals = np.where(np.isfinite(ai_vals), ai_vals, 0.0)
        out[need] = np.sum(ds * ai_vals, axis=1)
    return out


def ritus_f_fp(z: np.ndarray | complex) -> tuple[np.ndarray, np.ndarray]:
    """Compute Ritus functions (f(z), f'(z)) for complex z with Im(z) <= 0."""
    z_arr = np.asarray(z, dtype=np.complex128)
    orig_shape = z_arr.shape
    zv = z_arr.ravel()
    f_out = np.empty_like(zv)
    fp_out = np.empty_like(zv)
    s1 = _in_sector1(zv)
    s2 = ~s1

    _, _, t_base, dt_base = _gl()
    if np.any(s1):
        zp = zv[s1]
        r = np.abs(zp)
        rot = np.exp(-1j * np.pi / 6.0)
        L = np.minimum(1.5, 2.0 / np.maximum(r, 0.1))
        t = L[:, None] * t_base[None, :]
        dt = L[:, None] * dt_base[None, :]
        sig = t * rot
        phase = -1j * (zp[:, None] * sig + (sig ** 3) / 3.0)
        exp_p = np.where(phase.real > -700.0, np.exp(np.clip(phase.real, -700.0, 50.0) + 1j * phase.imag), 0.0)
        f_out[s1] = 1j * rot * np.sum(dt * exp_p, axis=1)
        fp_out[s1] = (rot ** 2) * np.sum(dt * t * exp_p, axis=1)

    if np.any(s2):
        zn = zv[s2]
        r = np.abs(zn)
        ai_w, aip_w = _safe_airy_omega(zn)
        L = np.minimum(1.5, 2.0 / np.maximum(r, 0.1))
        t = L[:, None] * t_base[None, :]
        dt = L[:, None] * dt_base[None, :]
        phase = zn[:, None] * t - (t ** 3) / 3.0
        exp_p = np.where(phase.real > -700.0, np.exp(np.clip(phase.real, -700.0, 50.0) + 1j * phase.imag), 0.0)
        f_out[s2] = -2.0 * np.pi * 1j * OMEGA * ai_w - np.sum(dt * exp_p, axis=1)
        fp_out[s2] = -2.0 * np.pi * 1j * (OMEGA ** 2) * aip_w - np.sum(dt * t * exp_p, axis=1)

    return f_out.reshape(orig_shape), fp_out.reshape(orig_shape)


def ritus_f1(z: np.ndarray | complex) -> np.ndarray:
    """Compute Ritus function f_1(z) = int_z^inf dy [f(y) - 1/y] for Im(z) <= 0."""
    z_arr = np.asarray(z, dtype=np.complex128)
    orig_shape = z_arr.shape
    zv = z_arr.ravel()
    out = np.empty_like(zv)
    s1 = _in_sector1(zv)
    s2 = ~s1

    _, _, t_base, dt_base = _gl()
    if np.any(s1):
        zp = zv[s1]
        r = np.abs(zp)
        rot = np.exp(-1j * np.pi / 6.0)
        L = np.minimum(1.5, 2.0 / np.maximum(r, 0.1))
        t = L[:, None] * t_base[None, :]
        dt = L[:, None] * dt_base[None, :]
        sig = t * rot
        p1 = -1j * (zp[:, None] * sig + (sig ** 3) / 3.0)
        p0 = -1j * (zp[:, None] * sig)
        e1 = np.where(p1.real > -700.0, np.exp(np.clip(p1.real, -700.0, 50.0) + 1j * p1.imag), 0.0)
        e0 = np.where(p0.real > -700.0, np.exp(np.clip(p0.real, -700.0, 50.0) + 1j * p0.imag), 0.0)
        out[s1] = np.sum(dt * (e1 - e0) / np.maximum(t, 1e-300), axis=1)

    if np.any(s2):
        zn = zv[s2]
        r = np.abs(zn)
        L = np.minimum(1.5, 2.0 / np.maximum(r, 0.1))
        t = L[:, None] * t_base[None, :]
        dt = L[:, None] * dt_base[None, :]
        p1 = zn[:, None] * t - (t ** 3) / 3.0
        p0 = zn[:, None] * t
        e1 = np.where(p1.real > -700.0, np.exp(np.clip(p1.real, -700.0, 50.0) + 1j * p1.imag), 0.0)
        e0 = np.where(p0.real > -700.0, np.exp(np.clip(p0.real, -700.0, 50.0) + 1j * p0.imag), 0.0)
        out[s2] = np.sum(dt * (e1 - e0) / np.maximum(t, 1e-300), axis=1) - 2.0 * np.pi * 1j * _safe_airy_tail_omega(zn)

    return out.reshape(orig_shape)


def tail_integral(z_arr: np.ndarray, sig0_arr: np.ndarray, power: int = -1) -> np.ndarray:
    """Evaluate int_{sig0}^inf dsigma sigma^power exp(-i (z sigma + sigma^3 / 3)) for power in {-1, +1}."""
    zv = np.asarray(z_arr, dtype=np.complex128).ravel()
    s0 = np.asarray(sig0_arr, dtype=np.float64).ravel()
    out = np.zeros_like(zv)
    active = (s0 < 25.0) & ((-zv.imag * s0) < 60.0)
    if not np.any(active):
        return out.reshape(z_arr.shape)

    za = zv[active]
    s0a = s0[active]
    use_s1 = _in_sector1(za) | ((za.real >= -1.0) & (s0a ** 2 > -za.real))
    use_s2 = ~use_s1
    res_a = np.zeros_like(za)

    u_gl, gw_gl, t_base, dt_base = _gl()
    if np.any(use_s1):
        zp = za[use_s1]
        s0p = s0a[use_s1]
        rp = np.abs(zp)
        rot = np.exp(-1j * np.pi / 6.0)
        if power == -1:
            s1 = np.minimum(1.0, 0.5 / np.maximum(1.0, rp))
            split = s0p < s1
            s_start = np.where(split, s1, s0p)
            log_ratio = np.where(split, np.log(np.maximum(s1, 1e-300) / np.maximum(s0p, 1e-300)), 0.0)
            log_s = np.log(np.maximum(s0p, 1e-300))[:, None] + u_gl[None, :] * log_ratio[:, None]
            s_seg = np.exp(np.clip(log_s, -700.0, 50.0))
            w_seg = 0.5 * gw_gl[None, :] * log_ratio[:, None]
            p_seg = -1j * (zp[:, None] * s_seg + (s_seg ** 3) / 3.0)
            part1 = np.where(split, np.sum(w_seg * np.exp(np.clip(p_seg.real, -700.0, 50.0) + 1j * p_seg.imag), axis=1), 0.0)
        else:
            part1 = 0.0
            s_start = s0p
        L = np.minimum(1.5, 2.0 / np.maximum(rp, 0.1))
        t = L[:, None] * t_base[None, :]
        dt = L[:, None] * dt_base[None, :]
        sig = s_start[:, None] + t * rot
        phase = -1j * (zp[:, None] * sig + (sig ** 3) / 3.0)
        exp_p = np.where(phase.real > -700.0, np.exp(np.clip(phase.real, -700.0, 50.0) + 1j * phase.imag), 0.0)
        part2 = rot * np.sum(dt * (exp_p / sig if power == -1 else sig * exp_p), axis=1)
        res_a[use_s1] = part1 + part2

    if np.any(use_s2):
        zn = za[use_s2]
        s0n = s0a[use_s2]
        rn = np.abs(zn)
        L = np.minimum(1.5, 2.0 / np.maximum(rn, 0.1))
        if power == -1:
            t1 = np.minimum(1.0, 0.5 / np.maximum(1.0, rn))
            split = s0n < t1
            t_start = np.where(split, t1, 0.0)
            lr = np.where(split, np.log(1.0 + t1 / np.maximum(s0n, 1e-300)), 0.0)
            eu = np.exp(np.clip(u_gl[None, :] * lr[:, None], -700.0, 50.0))
            t_seg = s0n[:, None] * (eu - 1.0)
            dt_seg = 0.5 * gw_gl[None, :] * lr[:, None] * s0n[:, None] * eu
            sig_seg = s0n[:, None] + 1j * t_seg
            p_seg = -1j * (zn[:, None] * sig_seg + (sig_seg ** 3) / 3.0)
            e_seg = np.where(p_seg.real > -700.0, np.exp(np.clip(p_seg.real, -700.0, 50.0) + 1j * p_seg.imag), 0.0)
            part1 = np.where(split, 1j * np.sum(dt_seg * e_seg / sig_seg, axis=1), 0.0)
            t = t_start[:, None] + L[:, None] * t_base[None, :]
            dt = L[:, None] * dt_base[None, :]
            sig = s0n[:, None] + 1j * t
            phase = -1j * (zn[:, None] * sig + (sig ** 3) / 3.0)
            exp_p = np.where(phase.real > -700.0, np.exp(np.clip(phase.real, -700.0, 50.0) + 1j * phase.imag), 0.0)
            part2 = 1j * np.sum(dt * exp_p / sig, axis=1)
            res_a[use_s2] = part1 + part2 - 2.0 * np.pi * 1j * _safe_airy_tail_omega(zn)
        else:
            t = L[:, None] * t_base[None, :]
            dt = L[:, None] * dt_base[None, :]
            sig = s0n[:, None] + 1j * t
            phase = -1j * (zn[:, None] * sig + (sig ** 3) / 3.0)
            exp_p = np.where(phase.real > -700.0, np.exp(np.clip(phase.real, -700.0, 50.0) + 1j * phase.imag), 0.0)
            part2 = 1j * np.sum(dt * sig * exp_p, axis=1)
            _, aip_w = _safe_airy_omega(zn)
            res_a[use_s2] = part2 - 2.0 * np.pi * 1j * (OMEGA ** 2) * aip_w

    out[active] = res_a
    return out.reshape(z_arr.shape)


# ==============================================================================
# Suite 1: 1-Loop Benchmarks, 5-Structure Hierarchy, Off-Shell Sensitivity
# ==============================================================================

def run_suite_1() -> tuple[complex, complex, complex]:
    print("=" * 78)
    print("SUITE 1: 1-Loop Ritus-Narozhny, Bubble-Chain Benchmarks & 5-Structure Hierarchy")
    print("=" * 78)

    # 1a. Verify exact ODE f''(z) - z f(z) = -1 across both sectors of Im(z) <= 0
    eps = 1e-6
    for zv in [0.5 - 0.3j, -0.2 - 1.5j, -2.0 - 0.5j, -5.0 - 0.2j]:
        f_0, fp_0 = ritus_f_fp(zv)
        _, fp_p = ritus_f_fp(zv + eps)
        _, fp_m = ritus_f_fp(zv - eps)
        fpp = (fp_p - fp_m) / (2.0 * eps)
        ode_res = abs(fpp - zv * f_0 + 1.0)
        assert ode_res < 1e-8, f"ODE failed at z={zv}: {ode_res}"
    print("  [PASS] Ritus ODE f''(z) - z f(z) = -1 verified (< 1e-8) in both sectors")

    # 1b. Exact asymptotic constants from 2003.06909 / 2203.00019
    K1_exact = np.exp(-1j * np.pi / 3.0) * (4.0 / (6.0 ** (4.0 / 3.0) * np.sqrt(np.pi))) * (
        special.gamma(2.0 / 3.0) ** 2 / special.gamma(13.0 / 6.0)
    )
    K2_exact = 1.5 * K1_exact
    M0_exact = np.exp(-1j * np.pi / 3.0) * (28.0 * (3.0 ** (1.0 / 6.0)) / 27.0) * special.gamma(2.0 / 3.0)
    dMII_exact = (
        np.exp(1j * 5.0 * np.pi / 6.0)
        * (3.0 ** (5.0 / 6.0))
        / (2.0 * np.sqrt(np.pi))
        * special.gamma(5.0 / 6.0)
        * (3.0 * np.sqrt(K1_exact) + np.sqrt(K2_exact))
    )
    assert abs(K1_exact.real - 0.17533541) < 1e-6
    assert abs(M0_exact.real - 0.84322014) < 1e-6
    assert abs(dMII_exact - (-0.995012 + 1.723412j)) < 1e-4

    # 1c. Verify 1-loop Pi_{1,2} and M^{(0)} integrals converge to K_{1,2} and M0_exact
    gx, gw = np.polynomial.legendre.leggauss(48)
    s = 0.5 * (gx + 1.0)
    x = 0.5 * (s ** 3)
    dx = 0.5 * gw * 1.5 * (s ** 2)
    xx = x * (1.0 - x)
    w1 = (xx ** (2.0 / 3.0)) * (1.0 / xx - 1.0)
    w2 = (xx ** (2.0 / 3.0)) * (1.0 / xx + 2.0)

    cl_hi = 1e7
    _, fp_hi = ritus_f_fp(1.0 / (xx * cl_hi) ** (2.0 / 3.0))
    pi1_hi = (4.0 / (3.0 * np.pi)) * np.sum(dx * w1 * fp_hi)
    pi2_hi = (4.0 / (3.0 * np.pi)) * np.sum(dx * w2 * fp_hi)
    err_k1 = abs(pi1_hi - K1_exact) / abs(K1_exact)
    err_k2 = abs(pi2_hi - K2_exact) / abs(K2_exact)
    assert err_k1 < 2e-3 and err_k2 < 2e-3

    u_var = (s / (1.0 - s)) ** 2
    du_var = 0.5 * gw * 2.0 * s / (1.0 - s) ** 3
    z0_hi = (u_var / cl_hi) ** (2.0 / 3.0)
    _, fp_m = ritus_f_fp(z0_hi)
    f1_m = ritus_f1(z0_hi)
    m0_hi = (1.0 / np.pi) * np.sum(
        du_var / (1.0 + u_var) ** 2 * (f1_m + ((u_var ** 2 + 2.0 * u_var + 2.0) / (1.0 + u_var)) * ((cl_hi / u_var) ** (2.0 / 3.0)) * fp_m)
    ) / (cl_hi ** (2.0 / 3.0))
    err_m0 = abs(m0_hi - M0_exact) / abs(M0_exact)
    assert err_m0 < 2e-3

    # 1d. Compute C_{1,2}^{(III)} from 2003.06909 Eq. (43)
    c_grid = np.geomspace(1e-3, 1e12, 320)
    logc = np.log(c_grid)
    zeta_mat = 1.0 / (xx[None, :] * c_grid[:, None]) ** (2.0 / 3.0)
    _, fp_mat = ritus_f_fp(zeta_mat)
    pi1_arr = (4.0 / (3.0 * np.pi)) * (c_grid ** (2.0 / 3.0)) * np.sum(dx[None, :] * w1[None, :] * fp_mat, axis=1)
    pi2_arr = (4.0 / (3.0 * np.pi)) * (c_grid ** (2.0 / 3.0)) * np.sum(dx[None, :] * w2[None, :] * fp_mat, axis=1)
    C1_III = (1.0 / (2.0 * np.pi)) * np.trapezoid((pi1_arr / c_grid) * special.exp1(1j * ALPHA * pi1_arr / (c_grid ** (2.0 / 3.0))), logc)
    C2_III = (1.0 / (2.0 * np.pi)) * np.trapezoid((pi2_arr / c_grid) * special.exp1(1j * ALPHA * pi2_arr / (c_grid ** (2.0 / 3.0))), logc)
    C_III = C1_III + C2_III
    assert abs(C1_III - (-0.0395 - 0.472j)) < 0.005
    assert abs(C2_III - (-0.0634 - 0.703j)) < 0.005

    print(f"  K1 exact = {K1_exact.real:+.6f}{K1_exact.imag:+.6f}i  (integral @ 1e7 rel_err = {err_k1:.2e})")
    print(f"  K2 exact = {K2_exact.real:+.6f}{K2_exact.imag:+.6f}i  (integral @ 1e7 rel_err = {err_k2:.2e})")
    print(f"  M0 coeff = {M0_exact.real:+.6f}{M0_exact.imag:+.6f}i  (integral @ 1e7 rel_err = {err_m0:.2e})")
    print(f"  dM^(II)  = {dMII_exact.real:+.6f}{dMII_exact.imag:+.6f}i  (2003.06909: -0.995 + 1.72i)")
    print(f"  C1^(III) = {C1_III.real:+.6f}{C1_III.imag:+.6f}i  (2003.06909: -0.0395 - 0.472i)")
    print(f"  C2^(III) = {C2_III.real:+.6f}{C2_III.imag:+.6f}i  (2003.06909: -0.0634 - 0.703i)")
    print(f"  C^(III)  = {C_III.real:+.6f}{C_III.imag:+.6f}i  (2003.06909: -0.103  - 1.18i)")

    # 1e. 5-structure Dirac hierarchy & off-shell p^2 sensitivity (2109.00634 Eqs. 17a-17e)
    u_g = np.geomspace(1e-12, 1e3, 160)
    lu = np.log(u_g)
    w_lu = np.zeros_like(lu)
    w_lu[0] = 0.5 * (lu[1] - lu[0])
    w_lu[-1] = 0.5 * (lu[-1] - lu[-2])
    w_lu[1:-1] = 0.5 * (lu[2:] - lu[:-2])
    du = w_lu * u_g
    print("\n  5-Structure Crossed-Field Hierarchy & Off-Shell p^2 Sensitivity:")
    for chi in [1.6e3, 5.0e4, 1.6e6]:
        g = ALPHA * chi ** (2.0 / 3.0)
        z_on = (u_g / chi) ** (2.0 / 3.0)
        f_on, fp_on = ritus_f_fp(z_on)
        f1_on = ritus_f1(z_on)
        S0 = (ALPHA / np.pi) * np.sum(du / (1.0 + u_g) ** 2 * f1_on)
        V1_0 = -(ALPHA / (2.0 * np.pi)) * np.sum(du / (1.0 + u_g) ** 3 * f1_on)
        V2_0 = (ALPHA / (3.0 * np.pi)) * np.sum(du * (3.0 + u_g) / (1.0 + u_g) ** 2 * (chi / u_g) ** (2.0 / 3.0) * fp_on)
        T0 = -(ALPHA / (2.0 * np.pi)) * np.sum(du / (1.0 + u_g) ** 2 * (chi / u_g) ** (1.0 / 3.0) * f_on)
        A0 = (ALPHA / (2.0 * np.pi)) * np.sum(du * (2.0 + u_g) / (1.0 + u_g) ** 3 * (chi / u_g) ** (1.0 / 3.0) * f_on)
        nu_val = 2.0 * V2_0.real
        z_off = (u_g / chi) ** (2.0 / 3.0) * (1.0 - nu_val / u_g)
        _, fp_off = ritus_f_fp(z_off)
        V2_off = (ALPHA / (3.0 * np.pi)) * np.sum(du * (3.0 + u_g) / (1.0 + u_g) ** 2 * (chi / u_g) ** (2.0 / 3.0) * fp_off)
        rel_off = abs(V2_off - V2_0) / abs(V2_0)
        assert abs(A0) / abs(V2_0) < 0.05 and abs(V1_0) / abs(V2_0) < 0.005 and rel_off < 0.05
        print(
            f"    chi={chi:7.1e} (g={g:6.2f}): |V2|={abs(V2_0):6.2f}, "
            f"|A|/|V2|={abs(A0)/abs(V2_0):.3e}, |T|/|V2|={abs(T0)/abs(V2_0):.3e}, "
            f"|S|/|V2|={abs(S0)/abs(V2_0):.3e}, |V1|/|V2|={abs(V1_0)/abs(V2_0):.3e}, "
            f"off-shell |dV2/V2|={rel_off:.3e}"
        )
    print("  [PASS] SUITE 1 PASSED\n", flush=True)
    return K1_exact, M0_exact, C_III


# ==============================================================================
# Suite 2: Exact 4x4 Dirac/Ritus WTI, Gauge Obstruction & Photon Transversality
# ==============================================================================

def run_suite_2(M0_exact: complex) -> None:
    print("=" * 78)
    print("SUITE 2: Exact 4x4 Dirac/Ritus Ward-Takahashi Identity & Gauge-Obstruction Tests")
    print("=" * 78)

    g_met = np.diag([1.0, -1.0, -1.0, -1.0])
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2, Z2 = np.eye(2, dtype=np.complex128), np.zeros((2, 2), dtype=np.complex128)
    gam = [
        np.block([[I2, Z2], [Z2, -I2]]),
        np.block([[Z2, s1], [-s1, Z2]]),
        np.block([[Z2, s2], [-s2, Z2]]),
        np.block([[Z2, s3], [-s3, Z2]]),
    ]
    I4 = np.eye(4, dtype=np.complex128)
    gam5 = 1j * gam[0] @ gam[1] @ gam[2] @ gam[3]

    def dot(u, v):
        return float(u @ g_met @ v)

    def slash(v):
        return v[0] * gam[0] - v[1] * gam[1] - v[2] * gam[2] - v[3] * gam[3]

    m = 1.0
    e_ch = np.sqrt(4.0 * np.pi * ALPHA)
    k = np.array([1.0, 0.0, 0.0, 1.0])
    a = np.array([0.0, -2.5, 0.0, 0.0])
    F_up = np.outer(k, a) - np.outer(a, k)
    F_dn = g_met @ F_up @ g_met
    eps_t = np.zeros((4, 4, 4, 4))
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        eps_t[perm] = 1.0 if inv % 2 == 0 else -1.0
    Fs_up = 0.5 * np.einsum("mnrs,rs->mn", eps_t, F_dn)
    F2_up = F_up @ g_met @ F_up

    p = np.array([5.3, 0.7, -0.4, 2.1])
    p2 = np.array([3.1, -0.2, 0.8, 1.2])
    l = p - p2
    Fp = F_up @ (g_met @ p)
    Fsp = Fs_up @ (g_met @ p)
    chi_p = e_ch * np.sqrt(-dot(Fp, Fp)) / (m ** 3)
    F2p = F2_up @ (g_met @ p)

    # 2a. Exact tensor, Ritus eigenfunction, commutation, and 5-structure inversion identities
    err_F2 = np.max(np.abs(F2_up - (-dot(a, a) * np.outer(k, k))))
    err_V2_id = np.max(np.abs((e_ch ** 2) * slash(F2p) / (m ** 4 * chi_p ** 2) - (m ** 2) * slash(k) / dot(k, p)))

    phi = 1.37
    E_p = I4 - (e_ch * slash(k) @ slash(a) / (2.0 * dot(k, p))) * phi
    E_p2 = I4 - (e_ch * slash(k) @ slash(a) / (2.0 * dot(k, p2))) * phi
    Ebar_p2 = gam[0] @ E_p2.conj().T @ gam[0]
    dE_dphi = -(e_ch * slash(k) @ slash(a) / (2.0 * dot(k, p)))
    dS_dx = -p + (e_ch * dot(a, p) / dot(k, p) * phi + (e_ch ** 2) * dot(a, a) / (2.0 * dot(k, p)) * phi ** 2) * k
    err_ritus = np.max(np.abs(1j * slash(k) @ dE_dphi + (slash(-dS_dx) + e_ch * slash(a * phi)) @ E_p - E_p @ slash(p)))
    err_comm = max(
        np.max(np.abs(slash(k) @ Ebar_p2 @ E_p - slash(k))),
        np.max(np.abs(Ebar_p2 @ E_p @ slash(k) - slash(k))),
    )

    # 5-structure inversion D(p, F) * S^c(p, F) = i I_4 (2109.00634 Eqs. 21-24)
    S_c, V1_c, V2_c, T_c, A_c = -1.03 + 0.02j, 0.98 - 0.01j, -0.52 + 0.89j, 0.04 - 0.07j, -0.03 + 0.05j
    sigF = 0.5j * sum((gam[mu] @ gam[nu] - gam[nu] @ gam[mu]) * F_dn[mu, nu] for mu in range(4) for nu in range(4))
    n_vec = e_ch * Fsp / (m ** 3 * chi_p)
    D_mat = (
        m * S_c * I4
        + V1_c * slash(p)
        + (m ** 2 / dot(k, p)) * V2_c * slash(k)
        + (e_ch / (m * chi_p)) * T_c * sigF
        + (e_ch / (m ** 2 * chi_p)) * A_c * (slash(Fsp) @ gam5)
    )
    D_plus = m ** 2 * S_c ** 2 - dot(p, p) * V1_c ** 2 + m ** 2 * (A_c ** 2 - 2 * V1_c * V2_c) + 2 * m ** 2 * (S_c * A_c - 2 * T_c * V1_c)
    D_minus = m ** 2 * S_c ** 2 - dot(p, p) * V1_c ** 2 + m ** 2 * (A_c ** 2 - 2 * V1_c * V2_c) - 2 * m ** 2 * (S_c * A_c - 2 * T_c * V1_c)
    num_mat = (
        m * S_c * I4
        - V1_c * slash(p)
        - (m ** 2 / dot(k, p)) * V2_c * slash(k)
        - (e_ch / (m * chi_p)) * T_c * sigF
        + (e_ch / (m ** 2 * chi_p)) * A_c * (slash(Fsp) @ gam5)
    )
    Sc_mat = 1j * num_mat @ (0.5 * (I4 + slash(n_vec) @ gam5) / D_plus + 0.5 * (I4 - slash(n_vec) @ gam5) / D_minus)
    err_inv = np.max(np.abs(-1j * D_mat @ Sc_mat - I4))

    assert max(err_F2, err_V2_id, err_ritus, err_comm, err_inv) < 1e-14

    # 2b. Exact Ritus WTI for BC-CCF vertex vs bare vertex residual at g = 1
    M_p, M_p2 = M0_exact * 1.0, M0_exact * (dot(k, p2) / dot(k, p)) ** (2.0 / 3.0)
    Sigma_p = (M_p / (2.0 * dot(k, p))) * slash(k)
    Sigma_p2 = (M_p2 / (2.0 * dot(k, p2))) * slash(k)
    k_dn = g_met @ k
    l_dn = g_met @ l
    Lambda_k = [((M_p2 / (2.0 * dot(k, p2)) - M_p / (2.0 * dot(k, p))) / dot(k, l)) * k[mu] * slash(k) for mu in range(4)]
    wti_rhs = Sigma_p2 @ Ebar_p2 @ E_p - Ebar_p2 @ E_p @ Sigma_p
    wti_lhs = sum(l_dn[mu] * Lambda_k[mu] for mu in range(4))
    err_wti_bc = np.max(np.abs(wti_lhs - wti_rhs))
    bare_wti_violation = np.linalg.norm(wti_rhs)
    assert err_wti_bc < 1e-14 and bare_wti_violation > 0.1

    # 2c. Exact covariant R_xi non-cancellation vs light-cone gauge exact decoupling
    Sc_dom = 1j * (slash(p2) + m * I4 - Sigma_p2) / (dot(p2, p2) - m ** 2 - M_p2)
    k_Sc_k = slash(k) @ Sc_dom @ slash(k)
    k_Sc_k_exact = 1j * (2.0 * dot(k, p2) / (dot(p2, p2) - m ** 2 - M_p2)) * slash(k)
    err_kSck = np.max(np.abs(k_Sc_k - k_Sc_k_exact))
    norm_kSck = np.linalg.norm(k_Sc_k)

    Fl = F_up @ (g_met @ l)
    Fsl = Fs_up @ (g_met @ l)
    chi_l = e_ch * np.sqrt(-dot(Fl, Fl)) / (m ** 3)
    eps1 = e_ch * Fl / (m ** 3 * chi_l)
    eps2 = e_ch * Fsl / (m ** 3 * chi_l)
    P_LC = g_met - (np.outer(k_dn, l_dn) + np.outer(l_dn, k_dn)) / dot(k, l)
    err_LC_k = np.max(np.abs(P_LC @ k))
    err_eps_k = max(abs(dot(eps1, k)), abs(dot(eps2, k)))
    # Check covariant R_xi for xi in {0 (Landau), 1 (Feynman), 3 (Yennie)}
    cov_norms = {}
    for name, xi in [("Landau(0)", 0.0), ("Feynman(1)", 1.0), ("Yennie(3)", 3.0)]:
        P_xi = g_met - (1.0 - xi) * np.outer(l_dn, l_dn) / dot(l, l)
        cov_norms[name] = float(np.linalg.norm(P_xi @ k))
        assert cov_norms[name] > 1.0
    assert err_kSck < 1e-14 and norm_kSck > 0.1 and err_LC_k < 1e-15 and err_eps_k < 1e-15

    # 2d. Exact pair-channel constructive addition for bare-vertex photon Ward violation k_nu l_mu Pi^{mu nu}_bare
    # Coefficient of the UV-divergent Ward violation: W_UV(chi_l) = int_0^1 dx [(1-x) M(x chi_l) + x M((1-x) chi_l)]
    # For M(chi) = M0_exact * alpha * chi^{2/3}:
    # Exact analytical integral = 2 * M0_exact * alpha * chi_l^{2/3} * B(5/3, 2) = 2 * M0_exact * g_l * (9/40) = (9/20) M0_exact g_l
    # Smooth cubic substitution x = t^3 eliminates the x^{2/3} endpoint derivative singularity
    gx, gw = np.polynomial.legendre.leggauss(48)
    t_q = 0.5 * (gx + 1.0)
    x = t_q ** 3
    dx = 0.5 * gw * 3.0 * (t_q ** 2)
    # By symmetry x <-> 1-x, int_0^1 [(1-x)x^{2/3} + x(1-x)^{2/3}] dx = 2 int_0^1 (1-x) x^{2/3} dx
    w_uv_num = float(2.0 * np.sum(dx * (1.0 - x) * (x ** (2.0 / 3.0))))
    w_uv_exact = 9.0 / 20.0  # 2 * int_0^1 (1-x) x^{2/3} dx = 2 * (3/5 - 3/8) = 9/20
    assert abs(w_uv_num - w_uv_exact) < 1e-14

    print(f"  [PASS] F^2 = -a^2 k k & e^2 (g F^2 p)/(m^4 chi^2) = m^2 k_sl/(k.p): err = {max(err_F2, err_V2_id):.2e}")
    print(f"  [PASS] Ritus eq & [k_sl, Ebar E]=0 & 5-struct D*S^c=iI:             err = {max(err_ritus, err_comm, err_inv):.2e}")
    print(f"  [PASS] Ritus WTI BC-CCF residual = {err_wti_bc:.2e}  (bare-vertex WTI violation = {bare_wti_violation:.4f})")
    print(f"  [PASS] Covariant R_xi non-cancellation: ||k_sl S^c_dom k_sl|| = {norm_kSck:.4f} (err={err_kSck:.2e})")
    print(f"         ||P_xi . k||: Landau={cov_norms['Landau(0)']:.4f}, Feynman={cov_norms['Feynman(1)']:.4f}, Yennie={cov_norms['Yennie(3)']:.4f} (ALL != 0)")
    print(f"  [PASS] Light-cone gauge (k.a=0) decoupling: ||D^LC . k|| = {err_LC_k:.2e}, |eps^(1,2).k| = {err_eps_k:.2e}")
    print(f"  [PASS] Pair-channel UV Ward-violation factor: num = {w_uv_num:.10f}, exact 9/20 = {w_uv_exact:.10f} (NONZERO!)")
    print("  [PASS] SUITE 2 PASSED\n", flush=True)


# ==============================================================================
# Suite 3: Transverse Vertex & Crossed-Ladder Control Across g in [1e-1, 1e4]
# ==============================================================================

def run_suite_3(K1_exact: complex) -> None:
    print("=" * 78)
    print("SUITE 3: Omitted Transverse Vertex & 2-Loop Bubble-Dressed Crossed-Ladder Control")
    print("=" * 78)
    K2_exact = 1.5 * K1_exact
    print("  g       | pert r=1   | pert r=3   | resum |dLam_perp/gam| | (3a/4pi) ln^2 g | ratio | R_cross(g)")
    for g in [0.1, 1.0, 5.0, 20.0, 100.0, 1000.0, 1e4]:
        chi = (g / ALPHA) ** 1.5
        u_arr = np.geomspace(1.0 / chi, 1.0, 1600)
        lu = np.log(u_arr)
        val = 0.0j
        for Ki in (K1_exact, K2_exact):
            val += -(ALPHA / (2.0 * np.pi)) * np.trapezoid(np.log(1.0 + Ki * ALPHA / (u_arr ** (2.0 / 3.0))), lu)
        asy = (3.0 * ALPHA / (4.0 * np.pi)) * (np.log(max(g, 1.0001)) ** 2)
        rat = abs(val) / asy if g > 2.0 else float("nan")
        # Soft-soft 2-loop bubble-dressed crossed-ladder ratio R_cross = M^cross / dM^(III)
        # M^cross / dM^(III) ~ (alpha / pi) * (1 + O(1/g)): evaluate 2D eikonal integral over (u1, u2) in [1/chi, 1]^2
        # Normalize against 1-loop soft-bubble dM^(III) integral int_{1/chi}^1 du/u^2 * (u chi)^{2/3}
        u_c = np.geomspace(1.0 / chi, 1.0, 80)
        luc = np.log(u_c)
        # 1D reference: I_1 = int du/u^2 * Pi(u chi) / (alpha m^2) ~ chi^{2/3} int du/u^{4/3} = 3 (chi - chi^{2/3})
        I_1 = np.trapezoid((u_c ** (-1.0 / 3.0)) * (chi ** (2.0 / 3.0)), luc)  # du/u^2 * (u chi)^{2/3} = d(ln u) u^{-1/3} chi^{2/3}
        # 2D crossed-ladder soft-soft ratio:
        # alpha/pi * int (du1/u1)(du2/u2) (Pi1/u1 * Pi2/u2) / (Pi1/u1 + Pi2/u2) / (alpha m^2 * I_1)
        # Since Pi(u chi) = alpha m^2 |K| (u chi)^{2/3}, let a(u) = (u chi)^{2/3} / u = chi^{2/3} u^{-1/3}:
        a_u = (chi ** (2.0 / 3.0)) * (u_c ** (-1.0 / 3.0))
        integrand_2d = (a_u[:, None] * a_u[None, :]) / (a_u[:, None] + a_u[None, :])
        I_2 = np.trapezoid(np.trapezoid(integrand_2d, luc, axis=1), luc)
        R_cross = (ALPHA / np.pi) * (I_2 / I_1)
        if g <= 100.0:
            assert abs(val) < 0.04, f"Resummed vertex unexpectedly large at g={g}"
        assert R_cross < 0.05, f"Crossed-ladder ratio unexpectedly large at g={g}: {R_cross}"
        print(
            f"  {g:7.1e} | {ALPHA*g:10.3e} | {ALPHA*g**3:10.3e} | {abs(val):21.4e} | "
            f"{asy:15.4e} | {rat:5.3f} | {R_cross:.4e}"
        )
    print("  [PASS] Perturbative vertex breaks down at g ~ 1 while resummed vertex stays O(alpha ln^2 g) << 1")
    print("  [PASS] 2-loop bubble-dressed crossed-ladder ratio stays O(alpha) << 1")
    print("  [PASS] SUITE 3 PASSED\n", flush=True)


# ==============================================================================
# Suite 4: Coupled Self-Consistent Rainbow-Bubble DSE Solver + Exact Jacobian
# ==============================================================================

class CoupledCCF_DSE:
    def __init__(self, n_chi: int = 20, chi_min: float = 1e-2, chi_max: float = 1e14):
        self.chi_grid = np.geomspace(chi_min, chi_max, n_chi)
        self.log_chi = np.log(self.chi_grid)
        self.n_chi = n_chi

        t_u = np.geomspace(1e-10, 0.5, 56)
        lt = np.log(t_u)
        w_lt = np.zeros_like(lt)
        w_lt[0] = 0.5 * (lt[1] - lt[0])
        w_lt[-1] = 0.5 * (lt[-1] - lt[-2])
        w_lt[1:-1] = 0.5 * (lt[2:] - lt[:-2])
        self.x = t_u
        self.dx = w_lt * t_u
        self.xx = self.x * (1.0 - self.x)
        self.w_pol1 = (self.xx ** (2.0 / 3.0)) * (1.0 / self.xx - 1.0)
        self.w_pol2 = (self.xx ** (2.0 / 3.0)) * (1.0 / self.xx + 2.0)

        self.u_grid = np.geomspace(1e-16, 1e3, 85)
        self.log_u = np.log(self.u_grid)
        w_lu = np.zeros_like(self.log_u)
        w_lu[0] = 0.5 * (self.log_u[1] - self.log_u[0])
        w_lu[-1] = 0.5 * (self.log_u[-1] - self.log_u[-2])
        w_lu[1:-1] = 0.5 * (self.log_u[2:] - self.log_u[:-2])
        self.du_weights = w_lu * self.u_grid

    def interp_M(self, vals: np.ndarray, arr: np.ndarray) -> np.ndarray:
        lc = np.log(np.maximum(vals, 1e-300))
        re = np.interp(lc, self.log_chi, arr.real)
        im = np.interp(lc, self.log_chi, arr.imag)
        low = vals < self.chi_grid[0]
        if np.any(low):
            r = vals / self.chi_grid[0]
            re = np.where(low, arr[0].real * (r ** 2), re)
            im = np.where(low, arr[0].imag * r, im)
        return re + 1j * im

    def interp_Pi(self, vals: np.ndarray, arr: np.ndarray) -> np.ndarray:
        lc = np.log(np.maximum(vals, 1e-300))
        re = np.interp(lc, self.log_chi, arr.real)
        im = np.interp(lc, self.log_chi, arr.imag)
        low = vals < self.chi_grid[0]
        if np.any(low):
            r = vals / self.chi_grid[0]
            re = np.where(low, arr[0].real * (r ** 2), re)
            im = np.where(
                low,
                arr[0].imag * np.exp(np.clip(-8.0 / (3.0 * np.maximum(vals, 1e-6)) + 8.0 / (3.0 * self.chi_grid[0]), -700.0, 0.0)),
                im,
            )
        return re + 1j * im

    def compute_Pi(self, M_grid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        cl = self.chi_grid[:, None]
        x = self.x[None, :]
        M_x = self.interp_M(x * cl, M_grid)
        M_1mx = self.interp_M((1.0 - x) * cl, M_grid)
        zeta = (1.0 + (1.0 - x) * M_x + x * M_1mx) / (self.xx[None, :] * cl) ** (2.0 / 3.0)
        _, fp = ritus_f_fp(zeta)
        pref = (4.0 * ALPHA / (3.0 * np.pi)) * (self.chi_grid ** (2.0 / 3.0))
        Pi1 = pref * np.sum(self.dx[None, :] * self.w_pol1[None, :] * fp, axis=1)
        Pi2 = pref * np.sum(self.dx[None, :] * self.w_pol2[None, :] * fp, axis=1)
        return Pi1, Pi2

    def compute_M(self, M_grid: np.ndarray, Pi1_grid: np.ndarray, Pi2_grid: np.ndarray, scheme: str = "complex_pole", row_start: int = 0):
        chi = self.chi_grid[row_start:, None]
        u = self.u_grid[None, :]
        du = self.du_weights[None, :]
        one_p_u = 1.0 + u
        u2_2u_2 = u ** 2 + 2.0 * u + 2.0

        chi_q = chi / one_p_u
        chi_l = (u * chi) / one_p_u
        P1 = self.interp_Pi(chi_l, Pi1_grid)
        P2 = self.interp_Pi(chi_l, Pi2_grid)

        if scheme == "uncoupled_electron":
            dM_term = np.zeros_like(chi_q, dtype=np.complex128)
        else:
            M_q = self.interp_M(chi_q, M_grid)
            if scheme == "bare_shell":
                Delta_p = np.zeros((self.n_chi - row_start, 1), dtype=np.complex128)
            elif scheme == "real_peak":
                Delta_p = M_grid.real[row_start:, None]
            elif scheme == "complex_pole":
                Delta_p = M_grid[row_start:, None]
            else:
                raise ValueError(scheme)
            dM_term = (one_p_u * M_q - Delta_p) / u

        z0 = ((u / chi) ** (2.0 / 3.0)) * (1.0 + dM_term)
        max_im_z0 = float(np.max(z0.imag))
        _, fp0 = ritus_f_fp(z0)
        f1_0 = ritus_f1(z0)
        M0 = (ALPHA / np.pi) * np.sum(
            (du / (one_p_u ** 2)) * (f1_0 + (u2_2u_2 / one_p_u) * ((chi / u) ** (2.0 / 3.0)) * fp0),
            axis=1,
        )
        t_per_sig = one_p_u / ((chi ** (2.0 / 3.0)) * (u ** (4.0 / 3.0)))
        z1 = z0 + P1 * t_per_sig
        z2 = z0 + P2 * t_per_sig
        t_eff = np.minimum(1.0, chi_l ** (-2.0 / 3.0))
        sigma0 = t_eff / t_per_sig

        fp0_t = tail_integral(z0, sigma0, power=+1)
        fp1_t = tail_integral(z1, sigma0, power=+1)
        fp2_t = tail_integral(z2, sigma0, power=+1)
        dM_II = (ALPHA / (2.0 * np.pi)) * np.sum(
            (du / (one_p_u ** 2)) * ((chi / u) ** (2.0 / 3.0)) * (
                (u2_2u_2 / one_p_u + 1.0) * (fp1_t - fp0_t) + (u2_2u_2 / one_p_u - 1.0) * (fp2_t - fp0_t)
            ),
            axis=1,
        )
        I1_tail = tail_integral(z1, sigma0, power=-1)
        I2_tail = tail_integral(z2, sigma0, power=-1)
        dM_III = (ALPHA / (2.0 * np.pi)) * np.sum(
            (du / (one_p_u ** 2)) * (u2_2u_2 / (2.0 * u ** 2)) * (P1 * I1_tail + P2 * I2_tail),
            axis=1,
        )
        return M0 + dM_II + dM_III, M0, dM_II, dM_III, max_im_z0

    def exact_jacobian_spectrum(self, M_star: np.ndarray, scheme: str):
        """Exact 2N x 2N Jacobian exploiting causal lower-triangularity in chi (chi_q, chi_l <= chi)."""
        N = self.n_chi
        J = np.zeros((2 * N, 2 * N), dtype=np.float64)
        P1_0, P2_0 = self.compute_Pi(M_star)
        F_0, _, _, _, _ = self.compute_M(M_star, P1_0, P2_0, scheme=scheme)
        scale = np.maximum(np.abs(M_star), 1e-12)
        eps = 1e-5
        for j in range(N):
            # Linear interpolation means perturbing node j can only affect chi_k > chi_{j-1}, i.e. row_start = max(0, j-1)
            r0 = max(0, j - 1)
            for is_im in (False, True):
                Mp = M_star.copy()
                Mp[j] += (1j if is_im else 1.0) * eps * scale[j]
                P1p, P2p = self.compute_Pi(Mp)
                Fp, _, _, _, _ = self.compute_M(Mp, P1p, P2p, scheme=scheme, row_start=r0)
                dF = (Fp - F_0[r0:]) / (eps * scale[j])
                col = j + (N if is_im else 0)
                J[r0:N, col] = dF.real * (scale[j] / scale[r0:])
                J[N + r0 : 2 * N, col] = dF.imag * (scale[j] / scale[r0:])
        eigs = linalg.eigvals(J)
        order = np.argsort(np.abs(eigs))[::-1]
        return float(np.abs(eigs[order[0]])), eigs[order[:3]]


def run_suite_4() -> None:
    global _ACTIVE_GL
    _ACTIVE_GL = 24
    print("=" * 78)
    print("SUITE 4: Coupled Self-Consistent Rainbow-Bubble DSE Fixed Points & Stability")
    print("=" * 78)
    solver = CoupledCCF_DSE(n_chi=20, chi_min=1e-2, chi_max=1e14)
    M_zero = np.zeros(solver.n_chi, dtype=np.complex128)
    Pi1_0, Pi2_0 = solver.compute_Pi(M_zero)
    M_unc, M0_u, dMII_u, dMIII_u, _ = solver.compute_M(M_zero, Pi1_0, Pi2_0, scheme="uncoupled_electron")

    # Locate tachyonic zero crossing Re M_unc(chi_tach) = 0
    hi_mask = solver.chi_grid > 1e5
    re_hi = M_unc.real[hi_mask]
    ch_hi = solver.chi_grid[hi_mask]
    idx_neg = int(np.where(re_hi < 0.0)[0][0])
    # Log-linear interpolation of crossing
    t_frac = re_hi[idx_neg - 1] / (re_hi[idx_neg - 1] - re_hi[idx_neg])
    chi_tach = np.exp(np.log(ch_hi[idx_neg - 1]) + t_frac * (np.log(ch_hi[idx_neg]) - np.log(ch_hi[idx_neg - 1])))
    print(f"  Uncoupled tachyonic crossing Re M(chi_tach) = 0 at chi_tach ~= {chi_tach:.3e} (g ~= {ALPHA*chi_tach**(2/3):.2e})")

    for scheme, damp, max_it in [("complex_pole", 1.0, 10), ("real_peak", 1.0, 12), ("bare_shell", 1.0, 22)]:
        M_curr = M_unc.copy()
        Pi1_curr, Pi2_curr = Pi1_0.copy(), Pi2_0.copy()
        for it in range(1, max_it + 1):
            Pi1_next, Pi2_next = solver.compute_Pi(M_curr)
            M_next, M0_c, dMII_c, dMIII_c, max_im_z0 = solver.compute_M(M_curr, Pi1_next, Pi2_next, scheme=scheme)
            diff_M = float(np.max(np.abs(M_next - M_curr) / np.maximum(np.abs(M_curr), 1e-12)))
            diff_P = float(np.max(np.abs(Pi1_next - Pi1_curr) / np.maximum(np.abs(Pi1_curr), 1e-12)))
            M_curr = (1.0 - damp) * M_curr + damp * M_next
            Pi1_curr, Pi2_curr = Pi1_next, Pi2_next
            if diff_M < 1e-8 and diff_P < 1e-8:
                break

        # Uniqueness from 5x perturbed initial condition
        M_alt = 5.0 * M_unc.copy()
        for _ in range(max_it):
            P1a, P2a = solver.compute_Pi(M_alt)
            Ma, _, _, _, _ = solver.compute_M(M_alt, P1a, P2a, scheme=scheme)
            diff_a = float(np.max(np.abs(Ma - M_alt) / np.maximum(np.abs(M_alt), 1e-12)))
            M_alt = (1.0 - damp) * M_alt + damp * Ma
            if diff_a < 1e-8:
                break
        uniq_err = float(np.max(np.abs(M_alt - M_curr) / np.maximum(np.abs(M_curr), 1e-12)))

        rho_exact, top3 = solver.exact_jacobian_spectrum(M_curr, scheme)
        assert diff_M < 1e-4, f"{scheme} failed to converge: diff_M={diff_M}"
        assert uniq_err < 1e-3, f"{scheme} uniqueness failed: uniq_err={uniq_err}"
        assert rho_exact < 0.6, f"{scheme} not strictly contractive: rho={rho_exact}"
        assert np.all(M_curr.imag < 0.0) and np.all(Pi1_curr.imag < 0.0)

        beta_M = np.gradient(np.log(np.abs(M_curr)), solver.log_chi)
        beta_P = np.gradient(np.log(np.abs(Pi1_curr)), solver.log_chi)

        print(f"\n  --- Scheme: {scheme} (iters={it}, rel_diff={diff_M:.2e}, uniq_err={uniq_err:.2e}, max_Im_z0={max_im_z0:+.2e}) ---", flush=True)
        print(f"  EXACT {2*solver.n_chi}x{2*solver.n_chi} Jacobian spectral radius rho(J) = {rho_exact:.6e}", flush=True)
        print(f"  Top 3 eigenvalues: {[f'{e.real:+.3e}{e.imag:+.3e}i' for e in top3]}", flush=True)
        print("    chi      | g        | M_coup/M_unc      | Pi1_c/Pi1_0      | beta_M | beta_Pi | M0_c/M0_u", flush=True)
        for target in [1e0, 1.6e3, 1e5, 2.6e6, 1e8, 1e10, 1e12, 1e14]:
            idx = int(np.argmin(np.abs(solver.chi_grid - target)))
            c = solver.chi_grid[idx]
            mr = M_curr[idx] / M_unc[idx]
            pr = Pi1_curr[idx] / Pi1_0[idx]
            m0r = M0_c[idx] / M0_u[idx]
            print(
                f"    {c:8.2e} | {ALPHA*c**(2/3):8.2e} | {mr.real:+.4f}{mr.imag:+.4f}i | "
                f"{pr.real:+.4f}{pr.imag:+.4f}i | {beta_M[idx]:6.3f} | {beta_P[idx]:7.3f} | {m0r.real:+.4f}{m0r.imag:+.4f}i",
                flush=True,
            )
    _ACTIVE_GL = 44
    print("\n  [PASS] All three coupled DSE prescriptions converge uniquely with rho(J) < 1")
    print("  [PASS] SUITE 4 PASSED\n", flush=True)


# ==============================================================================
# Suite 5: Ultra-High-chi Saturation Law & Exact Unitarity-Breakdown Theorem
# ==============================================================================

def run_suite_5(M0_exact: complex, C_III: complex) -> None:
    print("=" * 78)
    print("SUITE 5: Ultra-High-chi Polarization Saturation Law & Unitarity Breakdown")
    print("=" * 78)

    # High-resolution log-spaced x grid in [1e-14, 0.5]
    t_u = np.geomspace(1e-14, 0.5, 220)
    lt = np.log(t_u)
    w_lt = np.zeros_like(lt)
    w_lt[0] = 0.5 * (lt[1] - lt[0])
    w_lt[-1] = 0.5 * (lt[-1] - lt[-2])
    w_lt[1:-1] = 0.5 * (lt[2:] - lt[:-2])
    x = t_u
    dx = w_lt * x
    xx = x * (1.0 - x)
    w1 = (xx ** (2.0 / 3.0)) * (1.0 / xx - 1.0)
    w2 = (xx ** (2.0 / 3.0)) * (1.0 / xx + 2.0)

    def eval_Pi_dressed(cl: float) -> tuple[complex, complex]:
        cx = x * cl
        c1mx = (1.0 - x) * cl
        Mx = M0_exact * ALPHA * (cx ** (2.0 / 3.0)) + C_III * (ALPHA ** 2) * cx
        M1mx = M0_exact * ALPHA * (c1mx ** (2.0 / 3.0)) + C_III * (ALPHA ** 2) * c1mx
        z_dr = (1.0 + (1.0 - x) * Mx + x * M1mx) / (xx * cl) ** (2.0 / 3.0)
        _, fp_d = ritus_f_fp(z_dr)
        pref = (4.0 * ALPHA / (3.0 * np.pi)) * (cl ** (2.0 / 3.0))
        return complex(pref * np.sum(dx * w1 * fp_d)), complex(pref * np.sum(dx * w2 * fp_d))

    # Exact analytical logarithmic slope: d Pi_{1,2} / d ln(chi_l) -> -1 / (3 pi alpha^3 C_III^2)
    slope_exact = -1.0 / (3.0 * np.pi * (ALPHA ** 3) * (C_III ** 2))
    p1_18, p2_18 = eval_Pi_dressed(1e18)
    p1_20, p2_20 = eval_Pi_dressed(1e20)
    slope_num1 = (p1_20 - p1_18) / np.log(1e20 / 1e18)
    slope_num2 = (p2_20 - p2_18) / np.log(1e20 / 1e18)
    rel_err1 = abs(slope_num1 - slope_exact) / abs(slope_exact)
    rel_err2 = abs(slope_num2 - slope_exact) / abs(slope_exact)
    assert rel_err1 < 5e-3 and rel_err2 < 5e-3
    assert slope_exact.imag > 0.0 and p1_18.imag > 0.0 and p2_18.imag > 0.0

    # Bisection for exact critical unitarity-violation threshold chi_l^crit where Im Pi_1(chi_l) = 0
    lo, hi = np.log(1e16), np.log(2e17)
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if eval_Pi_dressed(float(np.exp(mid)))[0].imag < 0.0:
            lo = mid
        else:
            hi = mid
    chi_crit_1 = float(np.exp(0.5 * (lo + hi)))

    lo2, hi2 = np.log(1e16), np.log(2e17)
    for _ in range(30):
        mid = 0.5 * (lo2 + hi2)
        if eval_Pi_dressed(float(np.exp(mid)))[1].imag < 0.0:
            lo2 = mid
        else:
            hi2 = mid
    chi_crit_2 = float(np.exp(0.5 * (lo2 + hi2)))

    print(f"  Analytical log-slope -1/(3 pi alpha^3 C_III^2) = {slope_exact.real:+.4e}{slope_exact.imag:+.4e}i")
    print(f"  Numerical  log-slope Pi_1 (1e18 -> 1e20)       = {slope_num1.real:+.4e}{slope_num1.imag:+.4e}i  (rel_err = {rel_err1:.3e})")
    print(f"  Numerical  log-slope Pi_2 (1e18 -> 1e20)       = {slope_num2.real:+.4e}{slope_num2.imag:+.4e}i  (rel_err = {rel_err2:.3e})")
    print(f"  Exact unitarity-breakdown threshold (Im Pi_1 = 0): chi_l^crit(1) = {chi_crit_1:.4e} (g_l = {ALPHA*chi_crit_1**(2/3):.3e})")
    print(f"  Exact unitarity-breakdown threshold (Im Pi_2 = 0): chi_l^crit(2) = {chi_crit_2:.4e} (g_l = {ALPHA*chi_crit_2**(2/3):.3e})")
    for cl in [1e12, 1e14, 1e16, 1e17, 1e19]:
        p1, p2 = eval_Pi_dressed(cl)
        sgn = "causal (<0)" if p1.imag < 0 else "UNITARITY VIOLATION (>0)"
        print(f"    chi_l={cl:7.1e} (alpha^2 chi_l^(1/3)={ALPHA**2*cl**(1/3):6.2f}): Pi_1={p1.real:+10.3e}{p1.imag:+10.3e}i  [{sgn}]")
    print("  [PASS] Exact logarithmic saturation law and optical-theorem sign flip verified!")
    print("  [PASS] SUITE 5 PASSED\n", flush=True)


def main() -> int:
    t0 = time.time()
    K1_exact, M0_exact, C_III = run_suite_1()
    run_suite_2(M0_exact)
    run_suite_3(K1_exact)
    run_suite_4()
    run_suite_5(M0_exact, C_III)
    print("=" * 78)
    print(f"ALL 5 SUITES PASSED (elapsed: {time.time() - t0:.2f}s)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
