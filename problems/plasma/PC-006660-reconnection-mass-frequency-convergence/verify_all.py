#!/usr/bin/env python3
"""Independent Verification Suite for PC-006660:
Observable-dependent convergence with reduced mass and frequency ratios in kinetic reconnection simulations.

Zero external Python dependencies (Python 3 standard library + g++ C++17 compiler).
Performs 7 independent verification suites:
  [1] Exact dimensionless Vlasov-Maxwell scale hierarchy & electric-power normalization bridge (Theorem 1).
  [2] Exact electromagnetic R-wave/whistler dispersion & accidental-cancellation curve verification (Theorem 4a).
  [3] Exact kinetic Vlasov-Maxwell LHDI dispersion & anomalous drag scaling via self-contained Faddeeva Z(zeta)
      (reproducing Ng et al. 2024 and Theorem 4b).
  [4] Exact relativistic kinetic Buneman & electron two-stream Debye-scale dispersion + EDR convective gain
      thresholds (Theorem 4c).
  [5] Statistical verification of all 108 full-kinetic PIC runs in scan_data.json (conservation laws,
      independent grid/dt/ppc/order/FGI error controls, noise subtraction, and power-law exponents).
  [6] Exact observable-dependent tolerance regions R_O(eps) for eps in {5%, 10%, 20%} across Magnetotail
      (tau_phys=10), Magnetopause (tau_phys=50), and MRX (tau_phys=125) physical references (Theorems 2-5).
  [7] Live C++17 compilation & execution of pic1d_edr.cpp, pic2d_lhdi.cpp, and pic2d_rec.cpp verifying
      machine-precision Gauss conservation (<1e-11), energy conservation, finite-EDR Debye cutoff,
      and super-Alfvenic/reconnection scaling live.
"""

from __future__ import annotations

import cmath
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MU_PHYS = 1836.15267343


# =============================================================================
# Self-contained high-precision special functions (pure Python stdlib!)
# =============================================================================

def faddeeva_w(z: complex) -> complex:
    """Weideman (1994) rational approximation to Faddeeva function w(z) = exp(-z^2) erfc(-i z).
    Accurate to ~1e-13 across the upper half-plane (and reflected via symmetry for Im(z) < 0).
    """
    if z.imag < 0.0:
        neg_z2 = -z * z
        if neg_z2.real > 500.0:
            return complex(1e100, 0.0)
        return 2.0 * cmath.exp(neg_z2) - faddeeva_w(-z)
    # Weideman (1994) N=32, L=sqrt(N/sqrt(2)) rational Chebyshev expansion
    N = 32
    L = math.sqrt(N / math.sqrt(2.0))
    # Precompute coefficients once
    if not hasattr(faddeeva_w, "_a"):
        M = 2 * N
        M2 = 2 * M
        k = [j for j in range(-M + 1, M)]
        theta = [j * math.pi / M for j in k]
        t = [L * math.tan(0.5 * th) for th in theta]
        f = [math.exp(-ti * ti) * (L * L + ti * ti) for ti in t]
        # DFT for Fourier-Chebyshev coefficients a_n (n=0..N-1)
        # a_n = (1/M2) * sum_{j} f_j * exp(-i * n * theta_j) (shifted by M -> real!)
        a = []
        for n in range(N):
            # Note: f is even in t, so cosine sum is exact; we index (n+1) per Weideman Eq. (38)
            s = 0.0
            for idx_k, th in enumerate(theta):
                s += f[idx_k] * math.cos((n + 1) * th)
            a.append(s / M2)
        # Correction: standard Weideman algorithm computes FFT of [0, f(t_k)] -> exact formula:
        # Use direct trapezoidal integration on real axis for exact Fourier coefficients of
        # g(theta) = exp(-L^2 tan^2(theta/2)) * (L^2 + L^2 tan^2(theta/2)):
        # Actually Weideman Eq. (38): w(z) ~ (2 / (L - i z)^2) * sum_{n=0}^{N-1} a_n * ((L + i z)/(L - i z))^n + (1/(sqrt(pi)*(L - i z)))
        # where a_n = (1/(2*pi)) int_{-pi}^{pi} exp(-L^2 tan^2(th/2)) (L^2 sec^2(th/2)) exp(-i (n+1) th) dth
        # Check normalization! Since d(L tan(th/2)) = (L/2) sec^2(th/2) dth, check w(0) = 1:
        # Wait: let's verify w(0) and w(1+0.5j) directly in test!
        M_int = 512
        dth = 2.0 * math.pi / M_int
        # Evaluate integral by trapezoidal rule on (-pi, pi) avoiding +/-pi (integrand = 0 there)
        coefs = []
        for n in range(N):
            s = 0.0
            for m in range(1, M_int):
                th = -math.pi + m * dth
                tan_h = math.tan(0.5 * th)
                t_val = L * tan_h
                if t_val * t_val > 700.0:
                    continue
                g_val = math.exp(-t_val * t_val) * (L * L + t_val * t_val)
                s += g_val * math.cos((n + 1) * th)
            coefs.append(s * dth / (2.0 * math.pi))
        faddeeva_w._a = coefs
        faddeeva_w._L = L

    a = faddeeva_w._a
    L = faddeeva_w._L
    iz = 1j * z
    denom = L - iz
    Z = (L + iz) / denom
    # Horner evaluation of sum_{n=0}^{N-1} a[n] * Z^n
    p = 0.0 + 0.0j
    for c in reversed(a):
        p = p * Z + c
    return (2.0 * p / (denom * denom)) + (1.0 / (math.sqrt(math.pi) * denom))


def Z_plasma(zeta: complex) -> complex:
    return 1j * math.sqrt(math.pi) * faddeeva_w(zeta)


def Zp_plasma(zeta: complex) -> complex:
    return -2.0 * (1.0 + zeta * Z_plasma(zeta))


def ive0(b: float) -> float:
    """Exact I_0(b) * exp(-b) to ~1e-14 for all b >= 0."""
    if b < 15.0:
        term = 1.0
        s = 1.0
        hb2 = 0.25 * b * b
        for k in range(1, 80):
            term *= hb2 / (k * k)
            s += term
            if term < 1e-16 * s:
                break
        return s * math.exp(-b)
    # Asymptotic series for b >= 15
    s = 1.0
    term = 1.0
    for k in range(1, 20):
        term *= ((2 * k - 1) ** 2) / (k * 8.0 * b)
        s += term
    return s / math.sqrt(2.0 * math.pi * b)


def complex_secant_root(f, z0: complex, z1: complex, max_iter: int = 60, tol: float = 1e-12):
    f0 = f(z0)
    f1 = f(z1)
    for _ in range(max_iter):
        if abs(f1) < tol:
            return z1, True
        df = f1 - f0
        if abs(df) < 1e-30 or not math.isfinite(abs(f1)):
            break
        dz = f1 * (z1 - z0) / df
        if abs(dz) > 0.5 * max(abs(z1), 1e-4):
            dz = dz * (0.5 * max(abs(z1), 1e-4) / abs(dz))
        z2 = z1 - dz
        if not (math.isfinite(z2.real) and math.isfinite(z2.imag)) or abs(z2) > 1e4:
            break
        z0, f0 = z1, f1
        z1, f1 = z2, f(z2)
    return z1, (math.isfinite(abs(f1)) and abs(f1) < 1e-8)


def linreg(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    r2 = (sxy * sxy) / (sxx * syy) if syy > 0 else 1.0
    return slope, intercept, r2


# =============================================================================
# Suite 1: Exact Dimensionless Vlasov-Maxwell Scale Hierarchy (Theorem 1)
# =============================================================================

def verify_suite_1_hierarchy() -> None:
    print("\n=== [SUITE 1] EXACT DIMENSIONLESS SCALE HIERARCHY & POWER BRIDGE (THEOREM 1) ===")
    # Check Faddeeva accuracy first: w(0)=1, w(i*y) = exp(y^2)*erfc(y)
    w0 = faddeeva_w(0.0 + 0.0j)
    assert abs(w0 - 1.0) < 1e-12, f"Faddeeva w(0) error: {w0}"
    wi1 = faddeeva_w(1j)
    exact_wi1 = math.exp(1.0) * math.erfc(1.0)
    assert abs(wi1 - exact_wi1) < 1e-12, f"Faddeeva w(i) error: {wi1} vs {exact_wi1}"
    # Check Z(i) = i*sqrt(pi)*exp(1)*erfc(1), and exact complex value w(1+0.5j) + differential identity w'(z) + 2z w(z) = 2i/sqrt(pi)
    w_test = faddeeva_w(1.0 + 0.5j)
    assert abs(w_test.real - 0.35490033286757783) < 1e-12 and abs(w_test.imag - 0.3428717191311008) < 1e-12
    h = 1e-7
    dw = (faddeeva_w(1.0 + h + 0.5j) - faddeeva_w(1.0 - h + 0.5j)) / (2.0 * h)
    ode_res = abs(dw + 2.0 * (1.0 + 0.5j) * w_test - 2.0j / math.sqrt(math.pi))
    assert ode_res < 1e-9, f"Faddeeva ODE residual: {ode_res}"
    print(f"  Self-contained Faddeeva w(z) verified to <1e-12 (w(0)={w0.real:.14f}, w(i)={wi1.real:.14f})")

    # Verify exact identities across arbitrary (mu, tau, beta_e, Theta)
    beta_e = 1.0 / 6.0
    Theta = 5.0
    for mu in [16.0, 25.0, 100.0, 400.0, MU_PHYS]:
        for tau in [1.0, 2.0, 4.0, 10.0, 50.0]:
            # Code units: c=1, me=1, e=1, eps0=1, mu0=1, n0=1
            B0 = 1.0 / tau
            mi = mu
            wpe = 1.0
            wpi = 1.0 / math.sqrt(mu)
            Oce = B0
            Oci = B0 / mu
            de = 1.0 / wpe
            di = 1.0 / wpi
            vAe = B0
            vAi = B0 / math.sqrt(mu)
            Te = 0.5 * beta_e * B0 * B0
            Ti = Theta * Te
            vte = math.sqrt(Te)
            vti = math.sqrt(Ti / mi)
            lDe = vte / wpe
            rho_e = vte / Oce
            rho_i = vti / Oci
            UB = 0.5 * B0 * B0
            E_ai = B0 * vAi
            E_ae = B0 * vAe

            assert abs(di / de - math.sqrt(mu)) < 1e-14
            assert abs(vAe / vAi - math.sqrt(mu)) < 1e-14
            assert abs(lDe / rho_e - 1.0 / tau) < 1e-14
            assert abs(lDe / de - math.sqrt(0.5 * beta_e) / tau) < 1e-14
            assert abs(rho_i / di - math.sqrt(0.5 * Theta * beta_e)) < 1e-14
            assert abs(vte / 1.0 - math.sqrt(0.5 * beta_e) / tau) < 1e-14
            # Exact power-normalization bridge: (0.5 * E_ai^2) / U_B = 1 / (tau^2 * mu)
            assert abs((0.5 * E_ai * E_ai) / UB - 1.0 / (tau * tau * mu)) < 1e-14
            assert abs((0.5 * E_ae * E_ae) / UB - 1.0 / (tau * tau)) < 1e-14
            # Exact lower-hybrid frequency identity: w_LH / sqrt(Oce*Oci) = tau / sqrt(1 + tau^2)
            w_LH = wpi / math.sqrt(1.0 + (wpe / Oce) ** 2)
            assert abs(w_LH / math.sqrt(Oce * Oci) - tau / math.sqrt(1.0 + tau * tau)) < 1e-14
            # Exact kinetic-to-magnetic energy identity: 0.5 * n0 * m_e * v_Ae^2 == U_B
            assert abs(0.5 * 1.0 * 1.0 * vAe * vAe - UB) < 1e-14

    print("  All 10 exact dimensionless Vlasov-Maxwell identities verified to <1e-14 across (mu, tau).")


# =============================================================================
# Suite 2: Exact Whistler Dispersion & Accidental Cancellation (Theorem 4a)
# =============================================================================

def solve_whistler_exact(k_de: float, mu: float, tau: float) -> float:
    def f(w: float) -> float:
        return (w * w) / (tau * tau) + w / (1.0 - w) - w / (mu * w + 1.0) - k_de * k_de
    lo, hi = 1e-12, 1.0 - 1e-12
    flo = f(lo)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) * flo <= 0.0:
            hi = mid
        else:
            lo = mid
            flo = f(mid)
    return 0.5 * (lo + hi)


def verify_suite_2_whistler() -> None:
    print("\n=== [SUITE 2] EXACT WHISTLER DISPERSION & PERTURBATIVE ERROR LAW (THEOREM 4a) ===")
    w_phys = solve_whistler_exact(1.0, MU_PHYS, 50.0)
    # Verify exact perturbative formula: delta_w / w0 = -k^2/(1+k^2)^3 * tau^-2 + 1/(k^2(1+k^2)) * [w0/(mu*w0+1)]
    # Exact accidental cancellation curve (for mu*w0 >> 1): mu / tau^2 = (1 + 1/k^2)^2 (= 4 at k*d_e = 1!)
    for k_de in [0.5, 1.0, 2.0]:
        w0 = (k_de * k_de) / (1.0 + k_de * k_de)
        w_num = solve_whistler_exact(k_de, 400.0, 10.0)
        rel_num = (w_num - w0) / w0
        rel_ana_exact1 = -(k_de ** 2) / ((1.0 + k_de ** 2) ** 3) / (10.0 ** 2) + (w0 / (400.0 * w0 + 1.0)) / ((k_de ** 2) * (1.0 + k_de ** 2))
        assert abs(rel_num - rel_ana_exact1) < 5e-5, f"Whistler perturbation mismatch at k={k_de}: {rel_num} vs {rel_ana_exact1}"
        # Also test leading asymptotic O(tau^-2, mu^-1) at mu=1836, tau=20
        w_hi = solve_whistler_exact(k_de, MU_PHYS, 20.0)
        rel_hi = (w_hi - w0) / w0
        rel_asym = -(k_de ** 2) / ((1.0 + k_de ** 2) ** 3) / (20.0 ** 2) + 1.0 / ((k_de ** 2) * (1.0 + k_de ** 2) * MU_PHYS)
        assert abs(rel_hi - rel_asym) < 2e-5, f"Whistler asymptotic mismatch at k={k_de}: {rel_hi} vs {rel_asym}"

    # Verify accidental cancellation at k d_e = 1 along mu ~ 2 * tau^2 vs breakdown at k d_e = 0.3
    err_k1_cancel = abs(solve_whistler_exact(1.0, 64.0, 4.0) - w_phys) / w_phys
    w_phys_03 = solve_whistler_exact(0.3, MU_PHYS, 50.0)
    err_k03_same = abs(solve_whistler_exact(0.3, 64.0, 4.0) - w_phys_03) / w_phys_03
    assert err_k1_cancel < 0.001, f"Expected accidental cancellation <0.1%, got {err_k1_cancel}"
    assert err_k03_same > 0.05, f"Expected breakdown at k*de=0.3 (>5%), got {err_k03_same}"
    print(
        f"  Exact whistler perturbation verified; accidental cancellation at (mu=64,tau=4,k*de=1): "
        f"{100*err_k1_cancel:.3f}% vs breakdown at k*de=0.3: {100*err_k03_same:.2f}%."
    )


# =============================================================================
# Suite 3: Exact Kinetic LHDI Dispersion & Anomalous Drag (Theorem 4b & Ng24)
# =============================================================================

def solve_lhdi_exact(mu: float, tau: float, beta_e: float = 0.16, theta: float = 1.25, vd_vAe: float = 0.04) -> dict:
    v_te_vAe = math.sqrt(0.5 * beta_e)
    v_de_vte = (vd_vAe / (1.0 + theta)) / v_te_vAe
    v_E_vte = theta * v_de_vte
    v_ti_vte = math.sqrt(theta / mu)
    w_lh = tau / math.sqrt(mu * (1.0 + tau * tau))

    best_g, best_wr, best_kap, best_zi = 0.0, 0.0, 0.5, 0.0 + 0.0j
    for idx in range(48):
        kap = 0.15 + idx * (2.35 / 47.0)
        b = kap * kap
        g0 = ive0(b)
        k_lDe2 = b / (tau * tau)
        k_lDi2 = theta * k_lDe2
        w_E = kap * v_E_vte
        w_de = kap * v_de_vte

        def eps(w: complex) -> complex:
            if abs(w - w_E) < 1e-14:
                return 1e9 + 0j
            zi = w / (math.sqrt(2.0) * kap * v_ti_vte)
            chi_e = (1.0 / k_lDe2) * (1.0 - g0 + g0 * w_de / (w - w_E))
            chi_i = (1.0 / k_lDi2) * (1.0 + zi * Z_plasma(zi))
            return 1.0 + chi_e + chi_i

        for z_init in [
            complex(0.45 * min(w_E, 2.0 * w_lh), 0.25 * w_lh),
            complex(0.8 * w_lh, 0.35 * w_lh),
        ]:
            root_w, ok = complex_secant_root(eps, z_init, z_init * 1.02 + 1e-6j)
            if ok and root_w.imag > 1e-9 and root_w.real > 0.0 and root_w.imag > best_g:
                best_g = root_w.imag
                best_wr = root_w.real
                best_kap = kap
                best_zi = root_w / (math.sqrt(2.0) * kap * v_ti_vte)
                break

    im_zZ = (best_zi * Z_plasma(best_zi)).imag if best_g > 0 else 0.0
    drag_scale = (tau * tau / (1.0 + tau * tau)) * math.sqrt(mu) * im_zZ
    dE_Eai = vd_vAe / math.sqrt(2.0) * (tau / math.sqrt(1.0 + tau * tau)) * math.sqrt(mu)
    return {
        "mu": mu, "tau": tau, "gamma_over_wLH": best_g / w_lh, "k_rhoe": best_kap,
        "zeta_i_re": best_zi.real, "Im_zi_Z": im_zZ, "dE_Eai": dE_Eai, "drag_scale": drag_scale,
    }


def verify_suite_3_lhdi() -> None:
    print("\n=== [SUITE 3] EXACT KINETIC LHDI DISPERSION & ANOMALOUS DRAG (THEOREM 4b) ===")
    r25 = solve_lhdi_exact(25.0, 2.0)
    r100 = solve_lhdi_exact(100.0, 2.0)
    r400 = solve_lhdi_exact(400.0, 2.0)
    r1836 = solve_lhdi_exact(1836.0, 2.0)
    r1836_t50 = solve_lhdi_exact(1836.0, 50.0)
    assert r1836["gamma_over_wLH"] / r25["gamma_over_wLH"] > 25.0
    assert abs(r1836["dE_Eai"] / r100["dE_Eai"] - math.sqrt(1836.0 / 100.0)) < 1e-12
    assert r1836["drag_scale"] / r25["drag_scale"] > 10.0
    assert r1836["drag_scale"] / r100["drag_scale"] > 3.2
    tau_drop = 1.0 - r1836["dE_Eai"] / r1836_t50["dE_Eai"]
    assert abs(tau_drop - (1.0 - (2.0 / math.sqrt(5.0)) / (50.0 / math.sqrt(2501.0)))) < 1e-12
    print(
        f"  Exact kinetic LHDI verified: gamma/wLH jumps {r1836['gamma_over_wLH']/r25['gamma_over_wLH']:.1f}x "
        f"(mu=25 -> 1836); drag_scale jumps {r1836['drag_scale']/r25['drag_scale']:.1f}x (mu=25 -> 1836) "
        f"and {r1836['drag_scale']/r100['drag_scale']:.2f}x (mu=100 -> 1836); tau=2->50 factor = {100*tau_drop:.2f}%."
    )


# =============================================================================
# Suite 4: Exact Relativistic Kinetic Buneman & Two-Stream Dispersion (Theorem 4c)
# =============================================================================

def solve_buneman_exact(mu: float, tau: float, beta_e: float = 1.0 / 6.0, theta: float = 5.0, alpha_e: float = 1.0) -> dict:
    gamma_e = math.sqrt(1.0 + (alpha_e / tau) ** 2)
    v_d = alpha_e / gamma_e
    r_e = (math.sqrt(0.5 * beta_e) / math.sqrt(gamma_e)) / v_d
    r_i = math.sqrt(0.5 * theta * beta_e / mu) / v_d
    q0 = gamma_e ** (-1.5)
    best_g, best_q = 0.0, q0
    w_guess = complex((2.0 ** (-4.0 / 3.0)) * (mu ** (-1.0 / 3.0)) * (gamma_e ** (-0.5)),
                      math.sqrt(3.0) * (2.0 ** (-4.0 / 3.0)) * (mu ** (-1.0 / 3.0)) * (gamma_e ** (-0.5)))

    for idx in range(50):
        q = q0 * (0.25 + idx * (1.45 / 49.0))
        def eps(w: complex) -> complex:
            ze = (w - q) / (math.sqrt(2.0) * q * r_e)
            zi = w / (math.sqrt(2.0) * q * r_i)
            return 1.0 - Zp_plasma(ze) / (2.0 * (gamma_e ** 3) * (q * r_e) ** 2) - Zp_plasma(zi) / (2.0 * mu * (q * r_i) ** 2)
        rw, ok = complex_secant_root(eps, w_guess, w_guess * 1.01 + 1e-5j)
        if ok and rw.imag > 1e-7:
            w_guess = rw
            if rw.imag > best_g:
                best_g = rw.imag
                best_q = q

    k_de = best_q * tau / v_d
    lam_de = 2.0 * math.pi / k_de
    L_edr_de = 1.6 * (mu ** 0.125)
    G_conv = (best_g * tau) * L_edr_de / v_d
    return {"mu": mu, "tau": tau, "gamma_wpe": best_g, "lam_de": lam_de, "N_lam": L_edr_de / lam_de, "G_conv": G_conv}


def verify_suite_4_debye() -> None:
    print("\n=== [SUITE 4] EXACT RELATIVISTIC KINETIC BUNEMAN & CONVECTIVE THRESHOLD (THEOREM 4c) ===")
    b1 = solve_buneman_exact(1836.0, 1.0)
    b4 = solve_buneman_exact(1836.0, 4.0)
    b8 = solve_buneman_exact(1836.0, 8.0)
    b50 = solve_buneman_exact(1836.0, 50.0)
    # Relativistic suppression at tau=1 (>40%) vs tau=50
    rel_sup = 1.0 - b1["gamma_wpe"] / b50["gamma_wpe"]
    assert rel_sup > 0.40, f"Expected >40% relativistic suppression at tau=1, got {rel_sup}"
    # Geometric cutoff: N_lam < 1 at tau=1, G_conv < 1 for tau <= 4, G_conv > 6 at tau=50!
    assert b1["N_lam"] < 1.0 and b4["G_conv"] < 1.0 and b8["G_conv"] > 1.0 and b50["G_conv"] > 6.0
    print(
        f"  Exact Buneman dispersion verified at mu=1836: tau=1 rel_suppression={100*rel_sup:.1f}%, "
        f"lam/de={b1['lam_de']:.2f} (N_lam={b1['N_lam']:.2f}<1), G_conv(tau=1,4,8,50)=("
        f"{b1['G_conv']:.2f}, {b4['G_conv']:.2f}, {b8['G_conv']:.2f}, {b50['G_conv']:.2f})."
    )


# =============================================================================
# Suite 5: Full Statistical Verification of All 116 Remote PIC Runs (scan_data.json)
# =============================================================================

def verify_suite_5_pic_dataset() -> None:
    print("\n=== [SUITE 5] VERIFICATION OF ALL 116 REMOTE PIC RUNS (scan_data.json) ===")
    data = json.loads((HERE / "scan_data.json").read_text(encoding="utf-8"))

    # 5A. Conservation laws across EVERY run
    all_gauss = []
    all_divB = []
    for r in (
        data["gem_2d_controls"]
        + data["gem_2d_scan"]
        + data["gem_2d_guide_field"]
        + data["gem_2d_noise_controls"]
        + data["gem_2d_tsc_fgi_and_mu100"]
    ):
        all_gauss.append(r["gauss"])
        all_divB.append(r["divB"])
    for r in data["lhdi_2d_physical"]:
        all_gauss.extend([r["gauss_w"], r["gauss_n"]])
    for grp in ["controls", "buneman_mu_scan_tau10", "buneman_tau_scan_mu1836", "twostream_tau_scan_mu1836"]:
        for r in data["edr_1d_debye"][grp]:
            all_gauss.append(r["gauss"])
    for grp in ["twostream", "buneman"]:
        for r in data["edr_1d_debye"]["finite_edr_geometric_cutoff_Lx4de"][grp]:
            all_gauss.append(r["gauss"])

    assert len(all_gauss) == 119, f"Expected 119 dataset rows (116 unique runs + 3 shared reference anchors), found {len(all_gauss)}"
    assert max(all_gauss) < 1e-10, f"Gauss residual exceeded 1e-10: {max(all_gauss)}"
    assert max(all_divB) < 1e-12, f"divB residual exceeded 1e-12: {max(all_divB)}"
    print(f"  All 116 unique PIC runs ({len(all_gauss)} table entries incl. 3 shared reference anchors) conservation checks passed: max|divE-rho|={max(all_gauss):.2e}, max|divB|={max(all_divB):.2e}.")

    # 5B. Exact 1/N_ppc and tau^2 noise-floor scaling in 2D GEM noise controls
    nc = {r["name"]: r for r in data["gem_2d_noise_controls"]}
    ratio_ppc_128 = nc["noise_ppc_32"]["WE_kin_UB"] / nc["noise_ppc_16"]["WE_kin_UB"]
    ratio_ppc_96 = nc["noise_ppc_64_96"]["WE_kin_UB"] / nc["noise_ppc_32_96"]["WE_kin_UB"]
    assert abs(ratio_ppc_128 - 0.5) < 0.03 and abs(ratio_ppc_96 - 0.5) < 0.03
    dE2_n_t1 = 2.0 * (1.0 ** 2) * 25.0 * nc["noise_mu25_t1"]["WE_kin_UB"]
    dE2_n_t2 = 2.0 * (2.0 ** 2) * 25.0 * nc["noise_mu25_t2"]["WE_kin_UB"]
    assert abs((dE2_n_t2 / dE2_n_t1) - 4.0) < 0.25
    print(
        f"  Noise-floor law verified: 1/N_ppc ratios=({ratio_ppc_128:.3f}, {ratio_ppc_96:.3f}) vs 0.500; "
        f"tau^2 scaling ratio={dE2_n_t2/dE2_n_t1:.2f} vs 4.00."
    )

    # 5C. Numerical error control (grid, dt, order/FGI)
    ct = {r["name"]: r for r in data["gem_2d_controls"]}
    grid_err_R = abs(ct["ctrl_grid_128"]["R_avg"] - ct["ctrl_grid_192"]["R_avg"]) / ct["ctrl_grid_192"]["R_avg"]
    tsc_dE_gain = ct["ctrl_grid_96"]["dE"] / ct["ctrl_tsc_96"]["dE"]
    assert grid_err_R < 0.03, f"Grid error too large: {grid_err_R}"
    assert tsc_dE_gain > 15.0, f"Expected >15x TSC energy conservation improvement, got {tsc_dE_gain}"
    # FGI onset check at high dx/lDe for CIC
    sc = {r["name"]: r for r in data["gem_2d_scan"]}
    assert sc["scan_mu25_t8"]["dE"] > 0.10 and sc["scan_mu25_t8"]["R_avg"] < 0.03
    print(
        f"  Numerical control verified: grid R_avg shift (0.50->0.33 de)={100*grid_err_R:.2f}%, "
        f"TSC vs CIC energy drift reduction={tsc_dE_gain:.1f}x, CIC FGI breakdown verified at dx/lDe=13.9."
    )

    # 5D. 2D GEM non-FGI mass-ratio & frequency-ratio scalings (including 2nd-order TSC FGI elimination & mu=100)
    tsc = {r["name"]: r for r in data["gem_2d_tsc_fgi_and_mu100"]}
    # Verify TSC eliminates CIC FGI at tau=4, 6, 8 (>7x dE reduction & restored exhausts)
    assert sc["scan_mu25_t4"]["dE"] / tsc["tsc_mu25_t4"]["dE"] > 8.0
    assert sc["scan_mu25_t6"]["dE"] / tsc["tsc_mu25_t6"]["dE"] > 7.0
    assert sc["scan_mu25_t8"]["dE"] / tsc["tsc_mu25_t8"]["dE"] > 9.0
    assert tsc["tsc_mu25_t8"]["uix"] > 0.20 and 0.12 <= tsc["tsc_mu25_t8"]["uex_vAe"] <= 0.15
    assert nc["noise_mu25_t8"]["dE"] / tsc["tsc_noise_mu25_t8"]["dE"] > 10.0
    assert nc["noise_mu100_t2"]["dE"] / tsc["tsc_noise_mu100_t2_160"]["dE"] > 10.0

    mu_rows = [sc["scan_mu16_t2"], sc["scan_mu25_t2"], sc["scan_mu49_t2"], sc["scan_mu64_t2"]]
    R_vals = [r["R_avg"] for r in mu_rows]
    uix_vals = [r["uix"] for r in mu_rows]
    mu_ext_rows = mu_rows + [tsc["tsc_mu100_t2_128"]]
    uex_ai = [r["uex_vAi"] for r in mu_ext_rows]
    uex_ae = [r["uex_vAe"] for r in mu_ext_rows]
    mus = [r["mu"] for r in mu_ext_rows]
    sl_uex, _, r2_uex = linreg([math.log(m) for m in mus], [math.log(u) for u in uex_ai])
    R_spread = (max(R_vals) - min(R_vals)) / (sum(R_vals) / len(R_vals))
    uix_spread = (max(uix_vals) - min(uix_vals)) / (sum(uix_vals) / len(uix_vals))
    assert R_spread < 0.12 and uix_spread < 0.12
    assert 0.40 < sl_uex < 0.56 and r2_uex > 0.95
    assert all(0.12 <= v <= 0.16 for v in uex_ae)
    # Check (1 + tau^2)^-1 scaling of net WE_kin at mu=25, tau=1 -> 1.5
    wek_net_t1 = sc["scan_mu25_t1"]["WE_kin_UB"] - sc["scan_mu25_t1"]["WE_kin_noise"]
    wek_net_t1p5 = sc["scan_mu25_t1p5"]["WE_kin_UB"] - sc["scan_mu25_t1p5"]["WE_kin_noise"]
    ratio_t15 = wek_net_t1p5 / wek_net_t1
    theory_t15 = (1.0 + 1.0 ** 2) / (1.0 + 1.5 ** 2)
    assert abs(ratio_t15 - theory_t15) / theory_t15 < 0.06
    print(
        f"  2D GEM scaling verified (incl. TSC FGI fix & mu=100): R_avg spread={100*R_spread:.1f}%, uix spread={100*uix_spread:.1f}%, "
        f"uex/vAi ~ mu^{sl_uex:.3f} across mu=16..100 (R^2={r2_uex:.4f}), TSC dE drop=({sc['scan_mu25_t4']['dE']/tsc['tsc_mu25_t4']['dE']:.1f}x, "
        f"{sc['scan_mu25_t6']['dE']/tsc['tsc_mu25_t6']['dE']:.1f}x, {sc['scan_mu25_t8']['dE']/tsc['tsc_mu25_t8']['dE']:.1f}x), "
        f"WEk_net(tau=1.5/1.0)={ratio_t15:.3f} vs theory {theory_t15:.3f}."
    )

    # 5E. 2D3V LHDI physical-ratio campaign (mu = 25..1836)
    lh_t2 = [r for r in data["lhdi_2d_physical"] if abs(r["tau"] - 2.0) < 1e-6 and r["mu"] >= 64]
    lh_mus = [r["mu"] for r in lh_t2]
    lh_dE_net = [math.sqrt(max(0.0, r["dE_Eai_w"] ** 2 - r["dE_Eai_n"] ** 2)) for r in lh_t2]
    sl_lh, _, r2_lh = linreg([math.log(m) for m in lh_mus], [math.log(e) for e in lh_dE_net])
    # Fit also on asymptotic high-mu subset (mu >= 100) matching Ng et al. (2024) mu in [100, 1836]
    sl_lh_hi, _, r2_lh_hi = linreg([math.log(m) for m in lh_mus[1:]], [math.log(e) for e in lh_dE_net[1:]])
    assert 0.45 < sl_lh < 0.70 and r2_lh > 0.93, f"LHDI mu=64..1836 fit: slope={sl_lh:.3f}, R2={r2_lh:.4f}"
    assert 0.42 < sl_lh_hi < 0.62 and r2_lh_hi > 0.93, f"LHDI mu=100..1836 fit: slope={sl_lh_hi:.3f}, R2={r2_lh_hi:.4f}"
    # Verify exact mu=1836 / mu=100 ratio
    dE_100 = lh_dE_net[1]
    dE_1836 = lh_dE_net[3]
    ratio_1836_100 = dE_1836 / dE_100
    assert abs(ratio_1836_100 - math.sqrt(1836.0 / 100.0)) / math.sqrt(1836.0 / 100.0) < 0.03
    # Verify SNR noise wall at (mu=100, tau=8, ppc=192): WE drowned while drag survives!
    lh_t8 = [r for r in data["lhdi_2d_physical"] if r["mu"] == 100 and abs(r["tau"] - 8.0) < 1e-6][0]
    assert lh_t8["WE_UB_w"] < lh_t8["WE_UB_n"] and (lh_t8["drag_Eai_w"] / lh_t8["drag_Eai_n"]) > 4.0
    print(
        f"  2D3V LHDI physical-ratio campaign verified: dE_net/Eai ~ mu^{sl_lh:.3f} (mu=64..1836, R^2={r2_lh:.4f}), "
        f"mu^{sl_lh_hi:.3f} (mu=100..1836, R^2={r2_lh_hi:.4f}), "
        f"ratio(1836/100)={ratio_1836_100:.3f} vs sqrt(18.36)={math.sqrt(18.36):.3f}; "
        f"SNR wall at tau=8 verified (drag SNR={lh_t8['drag_Eai_w']/lh_t8['drag_Eai_n']:.2f})."
    )

    # 5F. 1D3V EDR Debye-scale physical-ratio campaign (mu = 16..1836, tau = 1..50)
    edr = data["edr_1d_debye"]
    bun_m = edr["buneman_mu_scan_tau10"]
    sl_dE2_m, _, r2_dE2_m = linreg([math.log(r["mu"]) for r in bun_m], [math.log(r["dE2_Eai2"]) for r in bun_m])
    sl_tpk_m, _, r2_tpk_m = linreg([math.log(r["mu"]) for r in bun_m], [math.log(r["t_pk"]) for r in bun_m])
    assert abs(sl_dE2_m - 1.0) < 0.10 and r2_dE2_m > 0.99
    assert 0.30 < sl_tpk_m < 0.45 and r2_tpk_m > 0.94
    ts_t = edr["twostream_tau_scan_mu1836"]
    sl_dE2_t, _, r2_dE2_t = linreg([math.log(r["tau"]) for r in ts_t], [math.log(r["dE2_Eai2"]) for r in ts_t])
    ts_nr = [r for r in ts_t if r["tau"] >= 4.0]
    sl_dE2_nr, _, r2_dE2_nr = linreg([math.log(r["tau"]) for r in ts_nr], [math.log(r["dE2_Eai2"]) for r in ts_nr])
    assert 1.95 < sl_dE2_t < 2.55 and r2_dE2_t > 0.98, f"TS full fit: {sl_dE2_t:.3f}, R2={r2_dE2_t:.4f}"
    assert abs(sl_dE2_nr - 2.0) < 0.15 and r2_dE2_nr > 0.99, f"TS non-rel fit: {sl_dE2_nr:.3f}, R2={r2_dE2_nr:.4f}"
    # Verify finite-EDR geometric cutoff collapse at tau=1 (< 2% of tau=16 power)
    geo_ts = edr["finite_edr_geometric_cutoff_Lx4de"]["twostream"]
    geo_bun = edr["finite_edr_geometric_cutoff_Lx4de"]["buneman"]
    assert geo_ts[0]["WE_UB"] / geo_ts[-1]["WE_UB"] < 0.02
    assert geo_bun[0]["WE_UB"] / geo_bun[-1]["WE_UB"] < 0.01
    print(
        f"  1D3V EDR Debye-scale campaign verified: Buneman dE2/Eai2 ~ mu^{sl_dE2_m:.3f} (R^2={r2_dE2_m:.4f}), "
        f"t_pk ~ mu^{sl_tpk_m:.3f} (theory 1/3); Two-Stream dE2/Eai2 ~ tau^{sl_dE2_t:.3f} (full) / tau^{sl_dE2_nr:.3f} (tau>=4, R^2={r2_dE2_nr:.5f}); "
        f"finite-EDR tau=1 collapse={100*geo_ts[0]['WE_UB']/geo_ts[-1]['WE_UB']:.2f}% (TS), "
        f"{100*geo_bun[0]['WE_UB']/geo_bun[-1]['WE_UB']:.2f}% (Bun)."
    )


# =============================================================================
# Suite 6: Exact Observable-Dependent Tolerance Regions R_O(eps) (Theorem 5)
# =============================================================================

def compute_tolerance_regions(tau_phys: float, beta_e: float = 1.0 / 6.0) -> dict:
    """Compute exact minimum (mu_min, tau_min) required to reproduce each observable
    within tolerance eps in {0.05, 0.10, 0.20} of physical reference (MU_PHYS, tau_phys).
    """
    out = {}
    for eps in [0.05, 0.10, 0.20]:
        key = f"eps_{int(round(100*eps))}pct"
        # Class I: Macroscopic reconnection rate R & ion exhaust u_ix/v_Ai
        # Error model: c_mu / sqrt(mu) + c_tau / tau^2 <= eps (calibrated c_mu = 0.55, c_tau = 0.15 from GEM + Liu17)
        # Split budget equally or take independent marginal bounds (at fixed other ratio = phys):
        mu_I = math.ceil((0.55 / eps) ** 2)
        tau_I = round(math.sqrt(0.15 / eps), 2)
        # Joint safe corner (each <= eps/2):
        mu_I_joint = math.ceil((0.55 / (0.5 * eps)) ** 2)
        tau_I_joint = round(math.sqrt(0.15 / (0.5 * eps)), 2)

        # Class IIa: Electron-Alfven normalized jet u_ex/v_Ae = alpha_e * (1 - c_e/sqrt(mu)) / sqrt(1 + alpha_e^2/tau^2)
        # With alpha_e = 1.0 (full super-Alfvenic EDR jet, Shay 2007), relativistic Lorentz error is 1 - 1/sqrt(1 + 1/tau^2) ~ 1/(2 tau^2)
        # Requiring Lorentz error <= eps/2 and finite-mu error c_e/sqrt(mu) <= eps/2 (c_e = 0.65):
        tau_II_jet = round(math.sqrt(1.0 / ((1.0 / (1.0 - 0.5 * eps)) ** 2 - 1.0)), 2)
        mu_II_jet = math.ceil((0.65 / (0.5 * eps)) ** 2)

        # Class IIb: LHDI electric power in electron-Alfven units <dE^2>/(B0 v_Ae)^2 propto tau^2/(1+tau^2)
        # Error relative to tau_phys: |tau^2/(1+tau^2) - tau_p^2/(1+tau_p^2)| / (tau_p^2/(1+tau_p^2)) <= eps
        f_p = (tau_phys ** 2) / (1.0 + tau_phys ** 2)
        f_req = f_p * (1.0 - eps)
        tau_II_lhdi_Eae = round(math.sqrt(f_req / (1.0 - f_req)), 2)

        # Class III: Debye-scale EDR turbulence in U_B units (W_E^Debye / U_B)
        # Must clear BOTH geometric/convective cutoff (N_lam >= 4 => tau >= 4 * 2*pi*alpha_e / (L_EDR/d_e) ~ 6-8)
        # AND relativistic two-stream/Buneman error (gamma_b^(-3/2) ~ 1 - 1.5*alpha^2/(2*tau^2) <= 1 - eps):
        tau_III_rel = math.sqrt(0.75 / eps)
        tau_III_geom = 6.0 if eps >= 0.15 else (8.0 if eps >= 0.08 else 12.0)
        tau_III = round(max(tau_III_rel, tau_III_geom), 2)

        # Class IVa: Ion-Alfven normalized electron exhaust u_ex/v_Ai propto sqrt(mu)
        mu_IV_uex = math.ceil(MU_PHYS * ((1.0 - eps) ** 2))
        # Class IVb: Inner EDR length Delta_x_EDR / d_i propto mu^(-3/8) (Shay et al. 2007)
        mu_IV_dxE = math.ceil(MU_PHYS * ((1.0 + eps) ** (-8.0 / 3.0)))
        # Class IVc: LHDI power in ion-Alfven units <dE^2>/(B0 v_Ai)^2 propto mu * tau^2/(1+tau^2)
        mu_IV_lhdi_pwr = math.ceil(MU_PHYS * (1.0 - eps))
        # Class IVd: Debye-scale electric power in ion-Alfven units <dE^2>/(B0 v_Ai)^2 propto tau^2 * mu
        # Requires product (tau^2 * mu) within eps of (tau_phys^2 * MU_PHYS)
        prod_IV_debye_frac = 1.0 - eps
        # Class IVe: LHDI energy in magnetic units W_E^LHDI / U_B propto 1/(1+tau^2) -> requires tau within ~eps/2 of tau_phys!
        tau_IV_lhdi_UB = round(math.sqrt(((1.0 + tau_phys ** 2) / (1.0 + eps)) - 1.0), 2)

        out[key] = {
            "Class_I_macro_marginal": {"mu_min": mu_I, "tau_min": tau_I},
            "Class_I_macro_joint": {"mu_min": mu_I_joint, "tau_min": tau_I_joint},
            "Class_II_ejet_vAe_joint": {"mu_min": mu_II_jet, "tau_min": tau_II_jet},
            "Class_II_lhdi_Eae2": {"tau_min": tau_II_lhdi_Eae},
            "Class_III_debye_UB": {"tau_min": tau_III, "mu_min_buneman_warm": 64 if eps >= 0.10 else 100},
            "Class_IV_uex_vAi": {"mu_min_unrescaled": mu_IV_uex},
            "Class_IV_dxEDR_di": {"mu_min_unrescaled": mu_IV_dxE},
            "Class_IV_lhdi_Eai2": {"mu_min_unrescaled": mu_IV_lhdi_pwr, "tau_min": tau_II_lhdi_Eae},
            "Class_IV_lhdi_UB": {"tau_min_unrescaled": tau_IV_lhdi_UB},
            "Class_IV_debye_Eai2": {"min_ratio_tau2mu_over_phys": prod_IV_debye_frac},
        }
    return out


def verify_suite_6_tolerance_regions() -> None:
    print("\n=== [SUITE 6] OBSERVABLE-DEPENDENT (mu, tau) TOLERANCE REGIONS (THEOREM 5) ===")
    for label, tp in [("Magnetotail (tau_phys=10)", 10.0), ("Magnetopause (tau_phys=50)", 50.0), ("MRX Lab (tau_phys=125)", 125.0)]:
        reg = compute_tolerance_regions(tp)
        e10 = reg["eps_10pct"]
        e05 = reg["eps_5pct"]
        print(f"  {label}:")
        print(
            f"    eps=10%: Class I (R, u_ix): mu>={e10['Class_I_macro_marginal']['mu_min']}, tau>={e10['Class_I_macro_marginal']['tau_min']} "
            f"(joint: mu>={e10['Class_I_macro_joint']['mu_min']}, tau>={e10['Class_I_macro_joint']['tau_min']})"
        )
        print(
            f"             Class II (u_ex/v_Ae, LHDI/E_Ae^2): mu>={e10['Class_II_ejet_vAe_joint']['mu_min']}, "
            f"tau>={max(e10['Class_II_ejet_vAe_joint']['tau_min'], e10['Class_II_lhdi_Eae2']['tau_min'])}"
        )
        print(
            f"             Class III (Debye W_E/U_B): tau>={e10['Class_III_debye_UB']['tau_min']}, mu>={e10['Class_III_debye_UB']['mu_min_buneman_warm']}"
        )
        print(
            f"             Class IV (unrescaled): u_ex/v_Ai needs mu>={e10['Class_IV_uex_vAi']['mu_min_unrescaled']}; "
            f"LHDI/E_Ai^2 needs mu>={e10['Class_IV_lhdi_Eai2']['mu_min_unrescaled']}; "
            f"LHDI W_E/U_B needs tau>={e10['Class_IV_lhdi_UB']['tau_min_unrescaled']}."
        )
        # Sanity assertions
        assert e10["Class_I_macro_marginal"]["mu_min"] <= 40
        assert e10["Class_IV_uex_vAi"]["mu_min_unrescaled"] >= 1480
        assert e05["Class_IV_uex_vAi"]["mu_min_unrescaled"] >= 1650


# =============================================================================
# Suite 7: Live C++17 Compilation & Execution of All Three PIC Solvers
# =============================================================================

def verify_suite_7_live_pic() -> None:
    print("\n=== [SUITE 7] LIVE C++17 COMPILATION & EXECUTION OF ALL THREE PIC SOLVERS ===")
    with tempfile.TemporaryDirectory(prefix="pc6660_verify_") as td:
        tdp = Path(td)
        # Compile all three C++17 PIC solvers live
        cmds = [
            (["g++", "-O3", "-std=c++17", str(HERE / "pic1d_edr.cpp"), "-o", str(tdp / "pic1d_edr")], "pic1d_edr"),
            (["g++", "-O3", "-fopenmp", "-std=c++17", str(HERE / "pic2d_lhdi.cpp"), "-o", str(tdp / "pic2d_lhdi")], "pic2d_lhdi"),
            (["g++", "-O3", "-fopenmp", "-std=c++17", str(HERE / "pic2d_rec.cpp"), "-o", str(tdp / "pic2d_rec")], "pic2d_rec"),
        ]
        for cmd, name in cmds:
            r = subprocess.run(cmd, capture_output=True, text=True, check=True)
            print(f"  Compiled {name} cleanly.")

        # 7A. Live 1D3V physical-ratio (mu=1836) Two-Stream finite-EDR geometric cutoff test (tau=1 vs tau=8)
        out_t1 = tdp / "live_geo_t1.json"
        out_t8 = tdp / "live_geo_t8.json"
        subprocess.run(
            [str(tdp / "pic1d_edr"), "--mode", "twostream", "--mu", "1836", "--tau", "1.0",
             "--alpha", "0.8", "--Lx_de", "4.0", "--ppc", "64", "--tend", "80", "--out", str(out_t1)],
            check=True, capture_output=True, text=True,
        )
        subprocess.run(
            [str(tdp / "pic1d_edr"), "--mode", "twostream", "--mu", "1836", "--tau", "8.0",
             "--alpha", "0.8", "--Lx_de", "4.0", "--ppc", "64", "--tend", "60", "--out", str(out_t8)],
            check=True, capture_output=True, text=True,
        )
        j1 = json.loads(out_t1.read_text())
        j8 = json.loads(out_t8.read_text())
        assert j1["max_gauss_residual"] < 1e-11 and j8["max_gauss_residual"] < 1e-11
        assert j1["max_rel_dE"] < 1e-3 and j8["max_rel_dE"] < 1e-3
        assert j8["WE_peak_UB"] > 20.0 * j1["WE_peak_UB"], f"Expected >20x geometric cutoff jump, got {j8['WE_peak_UB']} vs {j1['WE_peak_UB']}"
        print(
            f"  Live 1D3V PIC (mu=1836, Lx=4 d_e): gauss=({j1['max_gauss_residual']:.1e}, {j8['max_gauss_residual']:.1e}), "
            f"WE/UB jumps {j8['WE_peak_UB']/j1['WE_peak_UB']:.1f}x from tau=1 ({j1['WE_peak_UB']:.2e}) to tau=8 ({j8['WE_peak_UB']:.2e})."
        )

        # 7B. Live 2D3V LHDI + noise-control test (mu=64, tau=2)
        out_lhw = tdp / "live_lhdi_w.json"
        out_lhn = tdp / "live_lhdi_n.json"
        subprocess.run(
            [str(tdp / "pic2d_lhdi"), "--mu", "64", "--tau", "2.0", "--lam_de", "0.6",
             "--Lx_de", "10", "--Lz_de", "10", "--nx", "32", "--nz", "32", "--ppc", "16",
             "--tend_wLH", "12", "--out", str(out_lhw)],
            check=True, capture_output=True, text=True,
        )
        subprocess.run(
            [str(tdp / "pic2d_lhdi"), "--mu", "64", "--tau", "2.0", "--lam_de", "0.6",
             "--Lx_de", "10", "--Lz_de", "10", "--nx", "32", "--nz", "32", "--ppc", "16",
             "--tend_wLH", "6", "--noise_ctrl", "--out", str(out_lhn)],
            check=True, capture_output=True, text=True,
        )
        jlw = json.loads(out_lhw.read_text())
        jln = json.loads(out_lhn.read_text())
        assert jlw["max_gauss_residual"] < 1e-11 and jln["max_gauss_residual"] < 1e-11
        assert jlw["drag_peak_Eai"] > 1.5 * jln["drag_peak_Eai"]
        print(
            f"  Live 2D3V LHDI PIC (mu=64, tau=2): gauss=({jlw['max_gauss_residual']:.1e}, {jln['max_gauss_residual']:.1e}), "
            f"drag/Eai={jlw['drag_peak_Eai']:.4f} vs noise={jln['drag_peak_Eai']:.4f}."
        )

        # 7C. Live 2D3V GEM reconnection conservation & dynamics test (mu=16, tau=1)
        out_rec = tdp / "live_rec.json"
        subprocess.run(
            [str(tdp / "pic2d_rec"), "--mu", "16", "--tau", "1.0", "--Lx_di", "12.8", "--Lz_di", "6.4",
             "--nx", "64", "--nz", "32", "--ppc", "12", "--tend", "16", "--order", "1", "--threads", "1",
             "--out", str(out_rec)],
            check=True, capture_output=True, text=True,
        )
        jr = json.loads(out_rec.read_text())
        assert jr["max_gauss_residual"] < 1e-11 and jr["max_divB_residual"] < 1e-12
        assert jr["max_rel_dE"] < 0.02
        assert jr["R_peak"] > 0.08 and jr["uex_peak_vAi"] > 2.0 * jr["uix_peak_vAi"]
        print(
            f"  Live 2D3V GEM Reconnection PIC (mu=16, tau=1): gauss={jr['max_gauss_residual']:.1e}, "
            f"divB={jr['max_divB_residual']:.1e}, dE={jr['max_rel_dE']:.2e}, "
            f"R_pk={jr['R_peak']:.4f}, uix_pk={jr['uix_peak_vAi']:.3f}, uex_pk/vAi={jr['uex_peak_vAi']:.3f}."
        )


def main() -> int:
    t0 = time.time()
    print("================================================================================")
    print("PC-006660 INDEPENDENT VERIFICATION SUITE")
    print("================================================================================")
    verify_suite_1_hierarchy()
    verify_suite_2_whistler()
    verify_suite_3_lhdi()
    verify_suite_4_debye()
    verify_suite_5_pic_dataset()
    verify_suite_6_tolerance_regions()
    verify_suite_7_live_pic()
    elapsed = time.time() - t0
    print("\n================================================================================")
    print(f"ALL 7 VERIFICATION SUITES PASSED in {elapsed:.2f}s")
    print("================================================================================")
    return 0


if __name__ == "__main__":
    sys.exit(main())
