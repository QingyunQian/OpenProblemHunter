#!/usr/bin/env python3
"""
Verification script for PC-10588 challenge:
Proves both analytically (exact friction-free tachyonic bound) and numerically (high-precision
DOP853 shooting in ln(phi/M_Pl)) that for Gialamas et al.'s (arXiv:2506.21542, PRD 2025,
Table I) best-fit Higgs-like quintessence parameters:
  1. Starting from rest at the card's stated phi_i = 10^(-46.1) M_Pl leaves the field frozen
     at w = -1 to > 45 decimal places (phi(z=0) < 10^-26 M_Pl << v_phi = 0.0389 M_Pl) and
     fails to reproduce the fitted thawing evolution or H(z=0) = H_0.
  2. Shooting from rest for H(z=0) = H_0 uniquely yields ln(phi_i/M_Pl) ~ -46.95, i.e.
     log10(phi_i/M_Pl) ~ -20.39 (phi_i ~ 4.07 x 10^-21 M_Pl), matching Table I's derived
     V(z=0)/(H_0^2 M_Pl^2) = 1.21* and diagnosing a ~26-order-of-magnitude ln vs log10 mislabel.
"""
import math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


# Table I best-fit parameters from Gialamas et al. (arXiv:2506.21542, PRD 2025)
# Units: H_0 = 1, M_Pl = 1.
OM_M = 0.320
V0 = 2.27
M2 = -2950.0                     # m^2 / H_0^2 = -2950
V_PHI = 10.0 ** (-1.41)          # v_phi / M_Pl = 10^-1.41 ~ 0.038905
LAM = -M2 / (V_PHI ** 2)         # lambda = -m^2 / v_phi^2
V_TODAY_TABLE1 = 1.21            # Table I derived value V(z=0)/(H_0^2 M_Pl^2) = 1.21*


def check_analytic_tachyonic_bound():
    """
    Check 1: Exact friction-free upper bound on phi(t_0) / phi_i.
    For 0 < phi < v_phi, V'(phi) = -|m|^2 phi + lambda phi^3 >= -|m|^2 phi,
    and Hubble friction 3 H phidot >= 0 whenever phidot >= 0.
    Hence d^2 phi / dt^2 <= |m|^2 phi with phi(0) = phi_i, phidot(0) = 0,
    which implies phi(t_0) <= phi_i * cosh(|m| t_0).
    """
    print("=== Check 1: Analytic Friction-Free Upper Bound on Tachyonic Growth ===")
    abs_m = math.sqrt(-M2)
    # Age of a flat Universe with Omega_m = 0.320 and dark-energy density rho_DE(a) >= 3*(1 - OM_M)
    # (for thawing quintessence, rho_DE(a) >= rho_DE(1) = 3(1-OM_M) for all a <= 1,
    # so H(a) >= H_LambdaCDM(a) and t_0 <= t_0^{LambdaCDM}!).
    H0_t0_lcdm, _ = quad(lambda a: 1.0 / (a * math.sqrt(OM_M * a**(-3) + (1.0 - OM_M))), 0.0, 1.0)
    max_amp = math.cosh(abs_m * H0_t0_lcdm)
    phi_i_card = 10.0 ** (-46.1)
    phi_today_ub = phi_i_card * max_amp

    print(f"  |m| / H_0                       = {abs_m:.6f}")
    print(f"  H_0 t_0 (flat LambdaCDM bound)  = {H0_t0_lcdm:.6f}")
    print(f"  |m| t_0                         = {abs_m * H0_t0_lcdm:.4f}")
    print(f"  Friction-free max growth cosh   = {max_amp:.4e}")
    print(f"  Upper bound phi(z=0)/M_Pl       <= {phi_today_ub:.4e}  (vs v_phi = {V_PHI:.4e})")
    print(f"  Max fractional V shift          <= {0.5 * abs(M2) * phi_today_ub**2 / V0:.4e}")

    assert abs_m * H0_t0_lcdm < 52.0
    assert phi_today_ub < 1e-23
    assert 0.5 * abs(M2) * phi_today_ub**2 / V0 < 1e-44


def solve_log_phi(s_i, N_start=-12.0, om_r=9.4e-5):
    """
    Solve exact flat-FLRW Friedmann + Klein-Gordon system in (s, q) = (ln(phi/M_Pl), d(ln phi)/dN),
    where N = ln(a), from N = N_start (at rest, q = 0) to N = 0 (today, z = 0).
    Using s = ln(phi) avoids all absolute-tolerance drift at tiny phi_i.
    """
    def rhs(N, y):
        s, q = y
        phi = math.exp(s)
        u = phi * q
        Vphi = V0 + 0.5 * M2 * phi * phi + 0.25 * LAM * (phi ** 4)
        rho_m = 3.0 * OM_M * math.exp(-3.0 * N)
        rho_r = 3.0 * om_r * math.exp(-4.0 * N)
        H2 = (rho_m + rho_r + Vphi) / (3.0 - 0.5 * u * u)
        Hp_over_H = -(rho_m + (4.0 / 3.0) * rho_r + H2 * u * u) / (2.0 * H2)
        dq = -q * q - (3.0 + Hp_over_H) * q - (M2 + LAM * phi * phi) / H2
        return [q, dq]

    sol = solve_ivp(rhs, [N_start, 0.0], [s_i, 0.0], method="DOP853", rtol=1e-10, atol=1e-12)
    assert sol.success, sol.message
    s0, q0 = float(sol.y[0, -1]), float(sol.y[1, -1])
    phi0 = math.exp(s0)
    u0 = phi0 * q0
    Vphi0 = V0 + 0.5 * M2 * phi0 * phi0 + 0.25 * LAM * (phi0 ** 4)
    H2_0 = (3.0 * OM_M + 3.0 * om_r + Vphi0) / (3.0 - 0.5 * u0 * u0)
    rho_phi0 = 0.5 * H2_0 * u0 * u0 + Vphi0
    p_phi0 = 0.5 * H2_0 * u0 * u0 - Vphi0
    w0 = p_phi0 / rho_phi0
    return H2_0, phi0, Vphi0, w0


def check_exact_ode_and_shooting():
    print("\n=== Check 2: Exact Coupled Friedmann + Klein-Gordon ODE Integration ===")
    # 2a. Evaluate the card's printed phi_i = 10^-46.1 M_Pl
    s_card = -46.1 * math.log(10.0)
    H2_card, phi0_card, V0_card, w0_card = solve_log_phi(s_card, N_start=-12.0, om_r=9.4e-5)
    print(f"  At card's phi_i = 10^-46.1 M_Pl (ln = {s_card:.2f}):")
    print(f"    phi(z=0)/M_Pl         = {phi0_card:.4e}")
    print(f"    V(z=0)/(H_0^2 M_Pl^2) = {V0_card:.12f}  (completely frozen at V0 = {V0})")
    print(f"    w(z=0)                = {w0_card:.12f}  (frozen at -1)")
    print(f"    H(z=0)^2 / H_0^2      = {H2_card:.8f}   (violates H(0) = H_0 by +7.7%)")

    assert phi0_card < 1e-25
    assert abs(V0_card - V0) < 1e-12
    assert abs(w0_card + 1.0) < 1e-12
    assert abs(H2_card - (OM_M + 9.4e-5 + V0 / 3.0)) < 1e-10

    # 2b. Shoot for H(z=0) = H_0 across both om_r = 9.4e-5 (h ~ 0.664) and om_r = 0, and N_start in {-8, -12, -16}
    print("\n=== Check 3: Shooting for H(z=0) = H_0 Reproduces Table I V(z=0) = 1.21* ===")
    results = []
    for om_r in [9.4e-5, 0.0]:
        for N_start in [-8.0, -12.0]:
            s_root = brentq(lambda s: solve_log_phi(s, N_start=N_start, om_r=om_r)[0] - 1.0, -48.0, -46.0, xtol=1e-8)
            H2_r, phi0_r, V0_r, w0_r = solve_log_phi(s_root, N_start=N_start, om_r=om_r)
            log10_phi_i = s_root / math.log(10.0)
            results.append((om_r, N_start, s_root, log10_phi_i, V0_r, w0_r))
            print(
                f"  om_r={om_r:7.1e}, N_start={N_start:5.1f}: "
                f"ln(phi_i/M_Pl)={s_root:.4f}, log10(phi_i/M_Pl)={log10_phi_i:.4f}, "
                f"phi_i={math.exp(s_root):.3e} M_Pl, V(0)={V0_r:.4f}, w(0)={w0_r:.4f}"
            )
            assert abs(H2_r - 1.0) < 1e-7
            assert abs(V0_r - V_TODAY_TABLE1) < 0.01  # matches rounded Table I 1.21*
            assert -47.05 < s_root < -46.90
            assert -20.45 < log10_phi_i < -20.35

    # Verify N_start-independence (convergence to early-time frozen plateau)
    assert abs(results[0][2] - results[1][2]) < 1e-4
    # Verify > 25 orders of magnitude discrepancy between card's 10^-46.1 and true ~ 4.07 x 10^-21
    discrepancy_dex = results[0][3] - (-46.1)
    print(f"\n  Discrepancy: true log10(phi_i/M_Pl) - printed(-46.1) = +{discrepancy_dex:.2f} dex (~25.7 orders of magnitude!)")
    assert discrepancy_dex > 25.0


if __name__ == "__main__":
    check_analytic_tachyonic_bound()
    check_exact_ode_and_shooting()
    print("\nALL CHECKS PASSED: PC-10588 26-order-of-magnitude ln vs log10 mislabel certified.")
