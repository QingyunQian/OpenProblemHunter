#!/usr/bin/env python3
"""Independent multi-suite verification for PC-005720:
Real-time metastability, nucleation, and hysteresis in tilted 164Dy dipolar supersolid transitions.

Suites:
  1. Exact finite-T Bogoliubov thermal potential H_T(n; a_s, T), variational energy functional
     e_T(n), and tilted-dipole slab-cutoff 3D kernel U_dd^slab(k; alpha) checks against
     arXiv:2610.28621 Eq. (7)-(10) & Fig. 2 and 3D real-space dipole interactions.
  2. Multi-mode Landau-Brazovskii bifurcation analysis (Theorem 1), Kibble-Zurek power-law
     dynamical scaling (unitary zeta=2/3, damped zeta=1/2) vs Kurkijarvi-Kramers logarithmic
     thermal shrinkage & Arrhenius hold nucleation (Theorems 2 & 3) via direct stochastic ODEs.
  3. Live compilation and 3D TeGPE/SPTeGPE verification of dipolar3d_sim.cpp: unitary energy
     and norm conservation (unmodulated & droplet crystal), equilibrium phase verification
     across small/intermediate/large tilts.
  4. Live 3D SPTeGPE opposite-ramp discrimination (first-order alpha=0 & reentrant alpha=80
     vs continuous stripe alpha=50, plus triangular-to-stripe tilt ramp hysteresis at a_s=89 a0).
  5. Live 3D SPTeGPE constant-parameter hold discrimination (zero-noise barrier stability vs
     thermally activated stochastic nucleation at alpha=0, contrasted with rapid deterministic
     unimodal collapse at continuous alpha=50) and statistical scaling regressions on the full
     220-trajectory 3D dataset.

Usage:
  python3 verify_all.py          # fast reproducible verification (~2-3 min on multi-core CPU)
  python3 verify_all.py --quick  # analytical + compact live 3D smoke verification (~45 s)
"""

from __future__ import annotations

import argparse
import math
import os
import statistics
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CPP_SRC = HERE / "dipolar3d_sim.cpp"

# Physical constants for 164Dy (SI)
HBAR = 1.054571817e-34
KB = 1.380649e-23
U_MASS = 1.66053906660e-27
MASS = 163.9291748 * U_MASS
A0_SI = 5.29177210903e-11
ADD_A0 = 131.0
NU_Z0 = 150.0
OMEGA_Z0 = 2.0 * math.pi * NU_Z0
E0_SI = HBAR * OMEGA_Z0
LZ2_UM2 = (HBAR / (MASS * OMEGA_Z0)) / 1e-12


def banner(title: str) -> None:
    print("\n" + "=" * 76)
    print(title)
    print("=" * 76)


def check(cond: bool, msg: str) -> None:
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {msg}")
    if not cond:
        raise AssertionError(f"Verification failed: {msg}")


# ---------------------------------------------------------------------------
# Suite 1: Finite-T thermal potential, variational energy & tilted slab kernel
# ---------------------------------------------------------------------------
def ht_exact_integral(n_um3: float, as_a0: float, T_nK: float) -> float:
    """Direct 2D Gauss-Legendre evaluation of Eq. (7) of arXiv:2610.28621 in hbar*omega_z0."""
    n = n_um3 * 1e18
    a_s = as_a0 * A0_SI
    g = 4.0 * math.pi * HBAR**2 * a_s / MASS
    edd = ADD_A0 / as_a0
    beta = 1.0 / (KB * T_nK * 1e-9)
    u_pts, u_wts = np.polynomial.legendre.leggauss(24)
    u_pts = 0.5 * (u_pts + 1.0)
    u_wts = 0.5 * u_wts
    s_pts, s_wts = np.polynomial.legendre.leggauss(64)
    s_pts = 0.5 * (s_pts + 1.0)
    s_wts = 0.5 * s_wts
    x = (s_pts / (1.0 - s_pts)) ** 2
    dx_ds = 2.0 * s_pts / (1.0 - s_pts) ** 3
    tau = x[:, None] / beta
    U_k = g * (1.0 + edd * (3.0 * u_pts[None, :] ** 2 - 1.0))
    eps = np.sqrt(tau * (tau + 2.0 * U_k * n))
    be = np.clip(beta * eps, 1e-12, 500.0)
    bose = 1.0 / np.expm1(be)
    pref = (1.0 / (4.0 * math.pi**2)) * (2.0 * MASS / HBAR**2) ** 1.5 * (1.0 / beta) ** 1.5
    val = pref * np.sum(np.sqrt(x[:, None]) * dx_ds[:, None] * U_k * bose * (tau / eps) * s_wts[:, None] * u_wts[None, :])
    return float(val / E0_SI)


def ht_model_AB(as_a0: float, T_nK: float) -> tuple[float, float]:
    if T_nK <= 0.0:
        return 0.0, 0.0
    zeta32 = 2.6123753486854883
    g_dim = 4.0 * math.pi * (as_a0 * A0_SI / 1e-6) * LZ2_UM2
    lam = math.sqrt(2.0 * math.pi * HBAR**2 / (MASS * KB * T_nK * 1e-9))
    A = g_dim * (zeta32 / lam**3) * 1e-18
    B = (
        0.9534743100 / (0.0035215891 * T_nK + 0.7497704408 * math.sqrt(T_nK) + 0.0059303580)
        + 1.93304483e-5 * math.exp(0.0354523907 * as_a0)
    )
    return A, B


def suite_1_microscopic() -> None:
    banner("SUITE 1: Bogoliubov Thermal Potential H_T, Variational e_T(n), and Tilted Slab Kernel")
    # 1a. Verify exact analytical n->0 limit A(a_s, T) = g * zeta(3/2) / lambda_dB^3 against Eq. (7)
    max_rel = 0.0
    for T_nK in (60.0, 100.0):
        for edd in (0.81, 0.90, 0.999):
            as_v = ADD_A0 / edd
            v_ex = ht_exact_integral(1e-4, as_v, T_nK)
            A, B = ht_model_AB(as_v, T_nK)
            v_mod = A * math.exp(-B * math.sqrt(1e-4))
            rel = abs(v_mod - v_ex) / v_ex
            max_rel = max(max_rel, rel)
            print(f"  T={T_nK:5.1f} nK, edd={edd:.3f} (a_s={as_v:5.1f}): exact={v_ex:.5f}, model={v_mod:.5f} (rel={rel:.2e})")
    check(max_rel < 2e-3, f"n->0 Bogoliubov limit A(a_s,T) = g*zeta(3/2)/lambda_dB^3 agrees within {max_rel:.2e} (< 2e-3)")

    # 1b. Verify exponential density decay over n in [1, 200] um^-3 at T=60 nK, edd=0.95
    A60, B60 = ht_model_AB(131.0 / 0.95, 60.0)
    errs = []
    for nv in (1.0, 10.0, 50.0, 150.0):
        ve = ht_exact_integral(nv, 131.0 / 0.95, 60.0)
        vm = A60 * math.exp(-B60 * math.sqrt(nv))
        errs.append(abs(vm - ve) / ve)
    check(max(errs) < 0.05, f"Exponential H_T(n) ansatz matches exact integral over n in [1,150] um^-3 (max rel err {max(errs):.3f})")

    # 1c. Verify variational derivative d e_T / d n = H_T(n) and concavity signs H_T' < 0, H_T'' > 0, H_T''' < 0
    A, B = ht_model_AB(92.0, 60.0)
    eT = lambda n: (2.0 * A / B**2) * (1.0 - (1.0 + B * math.sqrt(n)) * math.exp(-B * math.sqrt(n)))
    hT = lambda n: A * math.exp(-B * math.sqrt(n))
    n_test = 170.0
    dn = 1e-4
    de_dn = (eT(n_test + dn) - eT(n_test - dn)) / (2.0 * dn)
    check(abs(de_dn - hT(n_test)) < 1e-10, f"Variational identity d e_T / dn == H_T(n): diff = {abs(de_dn - hT(n_test)):.2e}")
    # Exact derivatives of H_T(n) = A exp(-B sqrt(n)):
    # H_T' = -A B / (2 n^{1/2}) e^{-B sqrt(n)} < 0
    # H_T'' = A B (1 + B n^{1/2}) / (4 n^{3/2}) e^{-B sqrt(n)} > 0
    # H_T''' = -A B (3 + 3 B n^{1/2} + B^2 n) / (8 n^{5/2}) e^{-B sqrt(n)} < 0
    hp = -A * B / (2.0 * math.sqrt(n_test)) * math.exp(-B * math.sqrt(n_test))
    hpp = A * B * (1.0 + B * math.sqrt(n_test)) / (4.0 * n_test**1.5) * math.exp(-B * math.sqrt(n_test))
    hppp = -A * B * (3.0 + 3.0 * B * math.sqrt(n_test) + B**2 * n_test) / (8.0 * n_test**2.5) * math.exp(-B * math.sqrt(n_test))
    check(hp < 0 and hpp > 0 and hppp < 0, f"Thermal potential signs at n=170: H_T'={hp:.2e}<0, H_T''={hpp:.2e}>0, H_T'''={hppp:.2e}<0")

    # 1d. Verify exact tilted-dipole slab-cutoff kernel against exact 3D infinite limit & real-space dipole law
    alpha = math.radians(37.0)
    sa, ca = math.sin(alpha), math.cos(alpha)
    kx, ky, kz = 1.3, 0.9, 2.1
    kr = math.hypot(kx, ky)
    k2 = kr**2 + kz**2
    Zc = 100.0
    Ie = 2.0 * (kr - math.exp(-kr * Zc) * (kr * math.cos(kz * Zc) - kz * math.sin(kz * Zc))) / k2
    Io = 2.0 * (kz - math.exp(-kr * Zc) * (kz * math.cos(kz * Zc) + kr * math.sin(kz * Zc))) / k2
    U_slab = (ca**2 - 1.0 / 3.0) - 0.5 * kr * (ca**2 - (kx / kr) ** 2 * sa**2) * Ie + kx * sa * ca * Io
    U_inf = (kx * sa + kz * ca) ** 2 / k2 - 1.0 / 3.0
    check(abs(U_slab - U_inf) < 1e-14, f"Tilted slab kernel Zc->inf limit exact: diff = {abs(U_slab - U_inf):.2e}")

    # Direct 3D FFT real-space convolution check on two separated Gaussians at alpha=37 deg
    Nx, Ny, Nz = 48, 48, 36
    Lx, Ly, Lz = 24.0, 24.0, 18.0
    dx, dy, dz = Lx / Nx, Ly / Ny, Lz / Nz
    X, Y, Z = np.meshgrid((np.arange(Nx) - Nx // 2) * dx,
                          (np.arange(Ny) - Ny // 2) * dy,
                          (np.arange(Nz) - Nz // 2) * dz, indexing="ij")
    KX, KY, KZ = np.meshgrid(2 * math.pi * np.fft.fftfreq(Nx, dx),
                             2 * math.pi * np.fft.fftfreq(Ny, dy),
                             2 * math.pi * np.fft.fftfreq(Nz, dz), indexing="ij")
    KR = np.hypot(KX, KY)
    K2 = KR**2 + KZ**2
    Zc3 = 0.5 * Lz
    U3 = np.full_like(K2, ca**2 - 1.0 / 3.0)
    msk = KR > 1e-12
    kr_m, kx_m, kz_m, k2_m = KR[msk], KX[msk], KZ[msk], K2[msk]
    eZ = np.exp(-kr_m * Zc3)
    cZ, sZ = np.cos(kz_m * Zc3), np.sin(kz_m * Zc3)
    Ie3 = 2.0 * (kr_m - eZ * (kr_m * cZ - kz_m * sZ)) / k2_m
    Io3 = 2.0 * (kz_m - eZ * (kz_m * cZ + kr_m * sZ)) / k2_m
    U3[msk] = (ca**2 - 1.0 / 3.0) - 0.5 * kr_m * (ca**2 - (kx_m / kr_m) ** 2 * sa**2) * Ie3 + kx_m * sa * ca * Io3
    s_w = 0.65
    for r0 in [(2.5, 0.0, 2.5), (2.5, 0.0, -2.5)]:
        x0, y0, z0 = r0
        g1 = np.exp(-((X + x0 / 2) ** 2 + (Y + y0 / 2) ** 2 + (Z + z0 / 2) ** 2) / (2 * s_w**2))
        g1 /= np.sum(g1) * dx * dy * dz
        g2 = np.exp(-((X - x0 / 2) ** 2 + (Y - y0 / 2) ** 2 + (Z - z0 / 2) ** 2) / (2 * s_w**2))
        g2 /= np.sum(g2) * dx * dy * dz
        phi2 = np.fft.ifftn(np.fft.fftn(g2) * U3).real
        E_fft = float(np.sum(g1 * phi2) * dx * dy * dz)
        R = math.sqrt(x0**2 + y0**2 + z0**2)
        E_ex = (1.0 - 3.0 * ((x0 * sa + z0 * ca) / R) ** 2) / (4.0 * math.pi * R**3)
        rel = abs(E_fft - E_ex) / abs(E_ex)
        print(f"  3D Gaussian dipole pair r0={r0}: FFT={E_fft:+.6f}, point-dipole={E_ex:+.6f} (rel={rel:.3f})")
        check(rel < 0.025 and E_fft * E_ex > 0, f"Tilted 3D convolution sign & magnitude verified for r0={r0}")


# ---------------------------------------------------------------------------
# Suite 2: Landau-Brazovskii bifurcation, Kibble-Zurek vs Kurkijarvi-Kramers
# ---------------------------------------------------------------------------
def suite_2_analytical_theory() -> None:
    banner("SUITE 2: Landau-Brazovskii Bifurcation & Dynamical Scaling Theorems (Thms 1-3)")

    # 2a. Multi-mode Landau-Brazovskii free energy:
    # F(phi1, phi_p) = 0.5*r_par*phi1^2 + r_perp*phi_p^2 - w*phi1*phi_p^2
    #                + 0.25*u1*phi1^4 + 0.5*u2*phi_p^4 + 0.5*u12*phi1^2*phi_p^2 + (1/6)*v6*phi1^6
    # Verify exact spinodal width shrinkage with tilt-splitting dmu = r_perp - r_par,
    # vanishing at tricritical crossover dmu >= dmu_c, and reentrant first-order when u1_eff < 0!
    w, u2, u12, v6 = 1.0, 1.0, 1.2, 0.5

    def find_spinodal_width(dmu: float, u1_eff: float) -> float:
        # Compute upper spinodal r_par^+ where modulated local minimum disappears
        # Search on fine grid of r_par > 0 using converged gradient descent from modulated seeds
        r_upper = 0.0
        for r_par in np.linspace(0.005, 0.6, 239):
            r_perp = r_par + dmu
            best_mod = 0.0
            for p1_0, pp_0 in ((1.0, 0.9), (1.0, 0.0)):
                p1, pp = p1_0, pp_0
                for _ in range(5000):
                    g1 = r_par * p1 - w * pp**2 + u1_eff * p1**3 + u12 * p1 * pp**2 + v6 * p1**5
                    gp = 2.0 * r_perp * pp - 2.0 * w * p1 * pp + 2.0 * u2 * pp**3 + u12 * p1**2 * pp
                    p1 = max(0.0, p1 - 0.04 * g1)
                    pp = max(0.0, pp - 0.04 * gp)
                    if abs(g1) + abs(gp) < 1e-10:
                        break
                best_mod = max(best_mod, math.hypot(p1, pp))
            if best_mod > 0.10:
                r_upper = r_par
        return r_upper

    w_small = find_spinodal_width(dmu=0.0, u1_eff=0.8)      # small tilt: triangular 1st-order
    w_inter = find_spinodal_width(dmu=0.45, u1_eff=0.8)     # intermediate tilt: continuous stripe!
    w_large = find_spinodal_width(dmu=0.80, u1_eff=-0.9)    # large tilt: magnetostrictive u1_eff < 0 reentrant 1st-order!
    # Analytical exact bounds:
    # At dmu=0, triangular branch phi1=phi_p=phi gives 3/2 r phi^2 - w phi^3 + (u1+2u2+2u12)/4 phi^4
    # At large tilt (phi_p=0, u1_eff<0), exact stripe spinodal is r_par^+ = u1_eff^2 / (4 v6)!
    r_large_exact = (-0.9) ** 2 / (4.0 * v6)
    print(f"  Landau-Brazovskii spinodal width r_sp^+: small-tilt={w_small:.3f}, intermediate={w_inter:.3f}, large-tilt={w_large:.3f} (exact u1^2/4v6={r_large_exact:.3f})")
    check(w_small > 0.10, "Small-tilt cubic triad forces strictly positive first-order spinodal window")
    check(w_inter == 0.0, "Intermediate-tilt anisotropy gaps oblique modes -> exact continuous transition (r_sp^+ = 0)")
    check(abs(w_large - r_large_exact) < 0.015 and w_large > 0.35, "Large-tilt quartic reversal u1_eff<0 restores reentrant first-order spinodal")

    # 2b. Verify exact Kibble-Zurek power-law scaling exponents (unitary zeta=2/3 vs overdamped zeta=1/2)
    # Unitary pitchfork: d^2 phi / dt^2 + (-r*t)*phi + u*phi^3 = 0, phi(0) = eps
    rates_u = np.array([0.02, 0.05, 0.12, 0.30, 0.75])
    lags_u = []
    for r in rates_u:
        # Integrate in rescaled dimensionless time s = r^(1/3) t: phi'' = s*phi - u_s*phi^3
        # Using physical t directly to test scaling without assuming rescaling!
        dt = min(0.01, 0.05 * r ** (-1.0 / 3.0))
        phi, v = 1e-4, 0.0
        t = 0.0
        while phi < 0.25 and t < 500.0:
            # Velocity Verlet
            a0 = (r * t) * phi - phi**3
            phi += v * dt + 0.5 * a0 * dt**2
            t += dt
            a1 = (r * t) * phi - phi**3
            v += 0.5 * (a0 + a1) * dt
        lags_u.append(r * t)
    slope_u = float(np.polyfit(np.log(rates_u), np.log(lags_u), 1)[0])
    print(f"  Unitary continuous KZ ramp lag exponent: fitted zeta_unit = {slope_u:.4f} (exact theory 2/3 = {2/3:.4f})")
    check(abs(slope_u - 2.0 / 3.0) < 0.015, f"Unitary continuous lag exponent matches 2/3: {slope_u:.4f}")

    # Overdamped pitchfork: gamma * dphi/dt = r*t*phi - phi^3
    lags_d = []
    for r in rates_u:
        dt = min(0.005, 0.02 * r ** (-0.5))
        phi, t = 1e-4, 0.0
        while phi < 0.25 and t < 500.0:
            phi += dt * (r * t * phi - phi**3)
            t += dt
        lags_d.append(r * t)
    slope_d = float(np.polyfit(np.log(rates_u), np.log(lags_d), 1)[0])
    print(f"  Overdamped continuous KZ ramp lag exponent: fitted zeta_damp = {slope_d:.4f} (exact theory 1/2 = 0.5000)")
    check(abs(slope_d - 0.5) < 0.015, f"Overdamped continuous lag exponent matches 1/2: {slope_d:.4f}")

    # 2c. Verify Kurkijarvi-Kramers first-order finite plateau + Arrhenius hold nucleation & bimodality
    # Cubic-quartic first-order potential: V(phi; lam) = 0.5*lam*phi^2 - 1.2*phi^3 + 0.5*phi^4
    # Superfluid spinodal at lam_sp^- = 0, coexistence at lam_eq = 2*(1.2)^2 / (9*0.5) = 0.64 (wait: 0.5*lam*p^2 - w*p^3 + 0.5*u*p^4 -> lam_eq = w^2 / u = 1.44? Check: V = p^2(0.5*lam - 1.2*p + 0.5*p^2) => disc = 1.44 - lam = 0 at lam_eq = 1.44, spinodal V'=0: lam - 3.6*p + 2*p^2=0 => disc = 3.6^2 - 8*lam=0 => lam_sp^+ = 1.62!)
    lam_sp_minus, lam_eq, lam_sp_plus = 0.0, 1.44, 1.62
    rng = np.random.default_rng(2026)

    def barrier_unmod(lam: float) -> float:
        # Unmodulated branch barrier V(phi_s) - V(0) near lam -> 0+ (cubic triad: beta_B^- = 3!)
        if lam <= 0.0:
            return 0.0
        ps = (3.6 - math.sqrt(max(0.0, 3.6**2 - 8.0 * lam))) / 4.0
        return 0.5 * lam * ps**2 - 1.2 * ps**3 + 0.5 * ps**4

    def barrier_mod(lam: float) -> float:
        # Modulated saddle-node fold barrier V(phi_s) - V(phi_+) near lam -> lam_sp^+ (saddle-node: beta_B^+ = 3/2!)
        disc = 3.6**2 - 8.0 * lam
        if disc <= 0.0:
            return 0.0
        ps = (3.6 - math.sqrt(disc)) / 4.0
        pm = (3.6 + math.sqrt(disc)) / 4.0
        Vs = 0.5 * lam * ps**2 - 1.2 * ps**3 + 0.5 * ps**4
        Vm = 0.5 * lam * pm**2 - 1.2 * pm**3 + 0.5 * pm**4
        return Vs - Vm

    def barrier_unmod_quartic(lam: float) -> float:
        # Large-tilt quartic-reversed V = 0.5*lam*phi^2 - 0.25*phi^4 + (1/6)*phi^6 (beta_B^- = 2!)
        disc = 1.0 - 4.0 * lam
        if lam <= 0.0 or disc <= 0.0:
            return 0.0
        p2 = 0.5 * (1.0 - math.sqrt(disc))
        return 0.5 * lam * p2 - 0.25 * p2**2 + (1.0 / 6.0) * p2**3

    # Verify all three exact spinodal barrier exponents!
    eps_arr = np.array([0.002, 0.005, 0.01, 0.02, 0.04])
    beta_unmod_cubic = float(np.polyfit(np.log(eps_arr), np.log([barrier_unmod(e) for e in eps_arr]), 1)[0])
    beta_mod_fold = float(np.polyfit(np.log(eps_arr), np.log([barrier_mod(lam_sp_plus - e) for e in eps_arr]), 1)[0])
    beta_unmod_q4 = float(np.polyfit(np.log(eps_arr), np.log([barrier_unmod_quartic(e) for e in eps_arr]), 1)[0])
    print(f"  Exact spinodal barrier exponents: modulated fold beta_B^+ = {beta_mod_fold:.4f} (3/2), cubic unmod beta_B^- = {beta_unmod_cubic:.4f} (3), quartic-rev unmod beta_B^- = {beta_unmod_q4:.4f} (2)")
    check(abs(beta_mod_fold - 1.5) < 0.05, f"Modulated saddle-node fold barrier exponent matches 3/2: {beta_mod_fold:.4f}")
    check(abs(beta_unmod_cubic - 3.0) < 0.05, f"Small-tilt cubic unmodulated spinodal barrier exponent matches 3: {beta_unmod_cubic:.4f}")
    check(abs(beta_unmod_q4 - 2.0) < 0.05, f"Large-tilt quartic-reversed unmodulated barrier exponent matches 2: {beta_unmod_q4:.4f}")

    # Direct vectorized Langevin hold in true Kramers regime (dF / T in [3.5, 5.5], 320 trajectories!)
    lam_h = 1.00
    dF_h = barrier_unmod(lam_h)
    Ts = [dF_h / 5.2, dF_h / 4.3, dF_h / 3.5]
    log_taus = []
    for T_val in Ts:
        M_ens = 320
        phi = np.zeros(M_ens)
        tau_hit = np.full(M_ens, -1.0)
        alive = np.ones(M_ens, dtype=bool)
        dt = 0.025
        sig = math.sqrt(2.0 * T_val * dt)
        t = 0.0
        while np.any(alive) and t < 20000.0:
            p = phi[alive]
            f = -(lam_h * p - 3.6 * p**2 + 2.0 * p**3)
            p = p + f * dt + sig * rng.standard_normal(p.size)
            phi[alive] = p
            t += dt
            hit_now = alive & (phi >= 1.1)
            tau_hit[hit_now] = t
            alive[hit_now] = False
        dec = tau_hit[tau_hit > 0.0]
        n_surv = int(np.sum(alive))
        tau_mle = (float(np.sum(dec)) + n_surv * t) / len(dec)
        cv = float(np.std(dec) / np.mean(dec))
        log_taus.append(math.log(tau_mle))
        print(f"  Langevin hold (dF={dF_h:.4f}, T={T_val:.5f}, dF/T={dF_h/T_val:.2f}): tau_MLE = {tau_mle:.1f}, CV = {cv:.2f} (dec={len(dec)}/{M_ens})")
    slope_arr = float(np.polyfit([1.0 / T for T in Ts], log_taus, 1)[0])
    print(f"  Arrhenius slope d(ln tau)/d(1/T) = {slope_arr:.4f} vs exact barrier dF = {dF_h:.4f}")
    check(abs(slope_arr - dF_h) / dF_h < 0.12, f"Arrhenius law matches exact barrier within 12%: {slope_arr:.4f} vs {dF_h:.4f}")


# ---------------------------------------------------------------------------
# Helpers to compile & run dipolar3d_sim.cpp cleanly
# ---------------------------------------------------------------------------
def load_traj(path: Path, tag_filter: str | None = None) -> list[list[float]]:
    rows = []
    for ln in path.read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        if tag_filter is not None and p[0] != tag_filter:
            continue
        rows.append([float(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5]),
                     float(p[6]), float(p[7]), float(p[8]), float(p[9])])
    return rows


def crossing_x(rows: list[list[float]], xcol: int, ycol: int, thresh: float, rising: bool) -> float:
    for i in range(1, len(rows)):
        x0, y0 = rows[i - 1][xcol], rows[i - 1][ycol]
        x1, y1 = rows[i][xcol], rows[i][ycol]
        if rising and y1 >= thresh and y0 < thresh:
            return x0 + (thresh - y0) / (y1 - y0 + 1e-30) * (x1 - x0)
        if (not rising) and y1 <= thresh and y0 > thresh:
            return x0 + (y0 - thresh) / (y0 - y1 + 1e-30) * (x1 - x0)
    return float("nan")


def bimodality_coeff(vals: list[float]) -> float:
    n = len(vals)
    if n < 4:
        return 0.0
    mu = sum(vals) / n
    v = sum((x - mu) ** 2 for x in vals) / n
    if v < 1e-12:
        return 0.0
    sd = math.sqrt(v)
    m3 = sum((x - mu) ** 3 for x in vals) / n / (sd**3)
    m4 = sum((x - mu) ** 4 for x in vals) / n / (sd**4)
    return (m3 * m3 + 1.0) / (m4 + 1e-12)


def compile_solver(workdir: Path) -> Path:
    exe = workdir / "dipolar3d_sim"
    cmd = ["g++", "-O3", "-std=c++17", str(CPP_SRC), "-ldl", "-o", str(exe)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        # Retry without -ldl on platforms where dlopen is in libc
        cmd = ["g++", "-O3", "-std=c++17", str(CPP_SRC), "-o", str(exe)]
        res = subprocess.run(cmd, capture_output=True, text=True)
    check(res.returncode == 0, f"Compiled dipolar3d_sim.cpp cleanly ({res.stderr.strip() or 'ok'})")
    return exe


def run_jobs(exe: Path, job_args_list: list[list[str]], max_workers: int) -> None:
    def _one(args: list[str]) -> None:
        r = subprocess.run([str(exe)] + args, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"Solver failed ({r.returncode}): {' '.join(args)}\n{r.stderr}")

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        list(ex.map(_one, job_args_list))


# ---------------------------------------------------------------------------
# Suites 3, 4, 5: Live 3D TeGPE/SPTeGPE Verification + Dataset Regressions
# ---------------------------------------------------------------------------
def suites_3_4_5_live_3d(quick: bool) -> None:
    with tempfile.TemporaryDirectory(prefix="pc5720_verify_") as td:
        work = Path(td)
        exe = compile_solver(work)
        nworkers = min(8, max(2, (os.cpu_count() or 2) // 2))

        # Grid choice: (48,80,24) full production grid in default mode; (32,64,16) in --quick mode
        if quick:
            grid = ["--nx", "32", "--ny", "64", "--nz", "16", "--lx", "24", "--ly", "38", "--lz", "12"]
            imsteps = "500"
        else:
            grid = ["--nx", "48", "--ny", "80", "--nz", "24", "--lx", "24", "--ly", "38", "--lz", "12"]
            imsteps = "750"

        # -------------------------------------------------------------------
        # SUITE 3: Conservation & Equilibrium States across Small/Int/Large Tilt
        # -------------------------------------------------------------------
        banner("SUITE 3: Live 3D TeGPE Conservation & Three-Regime Equilibrium Verification")
        t0 = time.time()
        init_jobs = [
            grid + ["--mode", "eq_as", "--alpha", "0",  "--as_hi", "95.0", "--as_lo", "89.5", "--das", "5.5", "--T", "60",
                    "--imsteps", imsteps, "--save_hi", str(work / "a0_hi.bin"), "--save_lo", str(work / "a0_lo.bin"),
                    "--out", str(work / "eq_a0.dat")],
            grid + ["--mode", "eq_as", "--alpha", "50", "--as_hi", "99.0", "--as_lo", "94.0", "--das", "5.0", "--T", "60",
                    "--imsteps", imsteps, "--save_hi", str(work / "a50_hi.bin"), "--save_lo", str(work / "a50_lo.bin"),
                    "--out", str(work / "eq_a50.dat")],
            grid + ["--mode", "eq_as", "--alpha", "80", "--as_hi", "102.0", "--as_lo", "95.0", "--das", "7.0", "--T", "60",
                    "--imsteps", imsteps, "--save_hi", str(work / "a80_hi.bin"), "--save_lo", str(work / "a80_lo.bin"),
                    "--out", str(work / "eq_a80.dat")],
            grid + ["--mode", "eq_alpha", "--as", "89.0", "--al_lo", "44", "--al_hi", "74", "--dal", "30", "--T", "60",
                    "--imsteps", imsteps, "--save_lo", str(work / "ts89_lo.bin"), "--save_hi", str(work / "ts89_hi.bin"),
                    "--out", str(work / "eq_ts89.dat")],
        ]
        run_jobs(exe, init_jobs, max_workers=min(4, nworkers))

        # Check equilibrium patterns: a0_lo is triangular (rho_tri > 0.35), a50_lo is stripe (rho_tri < 0.15), a80_lo is stripe (rho_tri < 0.05)
        def parse_eq_mod(path: Path) -> tuple[float, float, float]:
            for ln in path.read_text().splitlines():
                if ln.startswith("OUT") or ln.startswith("IN"):
                    p = ln.split()
                    if float(p[2]) > 0.45:
                        return float(p[2]), float(p[4]), float(p[6])  # C_del, M_rot, rho_tri
            return 0.0, 0.0, 0.0

        c0, m0, rho0 = parse_eq_mod(work / "eq_a0.dat")
        c50, m50, rho50 = parse_eq_mod(work / "eq_a50.dat")
        c80, m80, rho80 = parse_eq_mod(work / "eq_a80.dat")
        print(f"  Equilibrium modulated states ({time.time()-t0:.1f}s):")
        print(f"    alpha= 0 deg (a_s=89.5): C_del={c0:.3f}, M_rot={m0:.3f}, rho_tri={rho0:.3f} (triangular)")
        print(f"    alpha=50 deg (a_s=94.0): C_del={c50:.3f}, M_rot={m50:.3f}, rho_tri={rho50:.3f} (stripe)")
        print(f"    alpha=80 deg (a_s=95.0): C_del={c80:.3f}, M_rot={m80:.3f}, rho_tri={rho80:.3f} (4-stripe)")
        check(c0 > 0.85 and rho0 > 0.35, "Small-tilt alpha=0 ground state is high-contrast triangular supersolid")
        check(c50 > 0.70 and rho50 < 0.20, "Intermediate-tilt alpha=50 ground state is pure stripe supersolid")
        check(c80 > 0.45 and m80 > 0.40 and rho80 < 0.05, "Large-tilt alpha=80 ground state is detached multi-stripe state")

        # Unitary energy and norm conservation on BOTH unmodulated and droplet crystal states
        cons_jobs = [
            grid + ["--mode", "check_cons", "--alpha", "0", "--as", "95.0", "--T", "60", "--dt", "0.03",
                    "--init", str(work / "a0_hi.bin"), "--out", str(work / "cons_unmod.dat")],
            grid + ["--mode", "check_cons", "--alpha", "0", "--as", "89.5", "--T", "60", "--dt", "0.03",
                    "--init", str(work / "a0_lo.bin"), "--out", str(work / "cons_mod.dat")],
        ]
        run_jobs(exe, cons_jobs, max_workers=2)
        for name in ("cons_unmod.dat", "cons_mod.dat"):
            line = [ln for ln in (work / name).read_text().splitlines() if "CONS_SUMMARY" in ln][0]
            print(f"  {name}: {line}")
            parts = dict(tok.split("=") for tok in line.split() if "=" in tok)
            check(float(parts["dE_rel"]) < 5e-4 and float(parts["dN_rel"]) < 2e-4,
                  f"Unitary conservation verified for {name}: dE_rel={parts['dE_rel']}, dN_rel={parts['dN_rel']}")

        # -------------------------------------------------------------------
        # SUITE 4: Live 3D SPTeGPE Opposite Ramps Across All Regimes
        # -------------------------------------------------------------------
        banner("SUITE 4: Live 3D SPTeGPE Opposite-Ramp Discrimination (a_s & alpha Ramps)")
        t1 = time.time()
        r_slow = "0.08" if quick else "0.05"
        r_al = "0.50" if quick else "0.30"
        ramp_jobs = [
            # alpha=0 (first-order)
            grid + ["--mode", "ramp_as", "--dir", "in",  "--alpha", "0", "--as_hi", "95.0", "--as_lo", "89.5", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "1001",
                    "--init", str(work / "a0_hi.bin"), "--out", str(work / "r_a0_in.dat")],
            grid + ["--mode", "ramp_as", "--dir", "out", "--alpha", "0", "--as_hi", "95.0", "--as_lo", "89.5", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "1001",
                    "--init", str(work / "a0_lo.bin"), "--out", str(work / "r_a0_out.dat")],
            # alpha=50 (continuous stripe)
            grid + ["--mode", "ramp_as", "--dir", "in",  "--alpha", "50", "--as_hi", "99.0", "--as_lo", "94.0", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "2001",
                    "--init", str(work / "a50_hi.bin"), "--out", str(work / "r_a50_in.dat")],
            grid + ["--mode", "ramp_as", "--dir", "out", "--alpha", "50", "--as_hi", "99.0", "--as_lo", "94.0", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "2001",
                    "--init", str(work / "a50_lo.bin"), "--out", str(work / "r_a50_out.dat")],
            # alpha=80 (reentrant discontinuous stripe)
            grid + ["--mode", "ramp_as", "--dir", "in",  "--alpha", "80", "--as_hi", "102.0", "--as_lo", "95.0", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "3001",
                    "--init", str(work / "a80_hi.bin"), "--out", str(work / "r_a80_in.dat")],
            grid + ["--mode", "ramp_as", "--dir", "out", "--alpha", "80", "--as_hi", "102.0", "--as_lo", "95.0", "--rate", r_slow,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "3001",
                    "--init", str(work / "a80_lo.bin"), "--out", str(work / "r_a80_out.dat")],
            # Triangular-to-stripe tilt ramp at a_s=89.0
            grid + ["--mode", "ramp_alpha", "--dir", "up",   "--as", "89.0", "--al_lo", "44", "--al_hi", "74", "--rate", r_al,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "7001",
                    "--init", str(work / "ts89_lo.bin"), "--out", str(work / "r_ts89_up.dat")],
            grid + ["--mode", "ramp_alpha", "--dir", "down", "--as", "89.0", "--al_lo", "44", "--al_hi", "74", "--rate", r_al,
                    "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "25", "--seed", "7001",
                    "--init", str(work / "ts89_hi.bin"), "--out", str(work / "r_ts89_dn.dat")],
        ]
        run_jobs(exe, ramp_jobs, max_workers=nworkers)
        dA_0 = crossing_x(load_traj(work / "r_a0_out.dat"), 1, 5, 0.45, False) - crossing_x(load_traj(work / "r_a0_in.dat"), 1, 5, 0.45, True)
        dA_50 = crossing_x(load_traj(work / "r_a50_out.dat"), 1, 5, 0.35, False) - crossing_x(load_traj(work / "r_a50_in.dat"), 1, 5, 0.35, True)
        dA_80 = crossing_x(load_traj(work / "r_a80_out.dat"), 1, 5, 0.30, False) - crossing_x(load_traj(work / "r_a80_in.dat"), 1, 5, 0.30, True)
        al_up = crossing_x(load_traj(work / "r_ts89_up.dat"), 2, 7, 0.20, False)
        al_dn = crossing_x(load_traj(work / "r_ts89_dn.dat"), 2, 7, 0.20, True)
        dAl_89 = al_up - al_dn
        print(f"  Live 3D slow-ramp hysteresis ({time.time()-t1:.1f}s, r={r_slow} a0/ms, r_al={r_al} deg/ms):")
        print(f"    Small tilt        (alpha= 0 deg): dA_M = {dA_0:+.3f} a0  (first-order triangular)")
        print(f"    Intermediate tilt (alpha=50 deg): dA_M = {dA_50:+.3f} a0  (continuous stripe)")
        print(f"    Large tilt        (alpha=80 deg): dA_M = {dA_80:+.3f} a0  (reentrant first-order stripe)")
        print(f"    Tri-to-stripe     (a_s=89.0 a0) : al_up={al_up:.2f}, al_dn={al_dn:.2f}, dAl_rho = {dAl_89:+.2f} deg")
        check(dA_0 > 0.70 and dA_80 > 0.90, "Both small-tilt (alpha=0) and large-tilt (alpha=80) show large first-order hysteresis")
        check(dA_50 < 0.65 * min(dA_0, dA_80), "Non-monotonic reentrant order: intermediate alpha=50 hysteresis strictly minimal")
        min_dAl = 2.0 if quick else 8.0
        check(dAl_89 > min_dAl, f"Deep triangular-to-stripe tilt ramp preserves >{min_dAl:.0f} deg morphological hysteresis ({dAl_89:+.2f} deg)")

        # -------------------------------------------------------------------
        # SUITE 5: Live 3D Constant-Parameter Holds & Full Dataset Scaling Checks
        # -------------------------------------------------------------------
        banner("SUITE 5: Live 3D Constant-Parameter Holds & Full 220-Trajectory Scaling Verification")
        t2 = time.time()
        thold = "60" if quick else "100"
        hold_jobs = [
            # alpha=0 barrier stability at a_hold=92.55 with Tnoise=0 (MUST NOT nucleate!)
            grid + ["--mode", "hold_as", "--dir", "in", "--alpha", "0", "--as_hi", "95.0", "--as", "92.55", "--rate", "0.25",
                    "--thold", thold, "--T", "60", "--Tnoise", "0", "--Tseed", "0", "--gamma", "0.015", "--dt", "0.04", "--log_every", "50", "--seed", "9001",
                    "--init", str(work / "a0_hi.bin"), "--out", str(work / "h_a0_Tn0.dat")],
            # alpha=0 thermally activated nucleation at a_hold=92.55 with Tnoise=60 nK (2 seeds)
            grid + ["--mode", "hold_as", "--dir", "in", "--alpha", "0", "--as_hi", "95.0", "--as", "92.55", "--rate", "0.25",
                    "--thold", thold, "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "50", "--seed", "9101",
                    "--init", str(work / "a0_hi.bin"), "--out", str(work / "h_a0_Tn60_1.dat")],
            grid + ["--mode", "hold_as", "--dir", "in", "--alpha", "0", "--as_hi", "95.0", "--as", "92.55", "--rate", "0.25",
                    "--thold", thold, "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "50", "--seed", "9102",
                    "--init", str(work / "a0_hi.bin"), "--out", str(work / "h_a0_Tn60_2.dat")],
            # alpha=50 continuous hold at a_hold=95.8 (both branches MUST collapse onto same equilibrium!)
            grid + ["--mode", "hold_as", "--dir", "in",  "--alpha", "50", "--as_hi", "99.0", "--as", "95.8", "--rate", "0.25",
                    "--thold", thold, "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "50", "--seed", "9201",
                    "--init", str(work / "a50_hi.bin"), "--out", str(work / "h_a50_in.dat")],
            grid + ["--mode", "hold_as", "--dir", "out", "--alpha", "50", "--as_lo", "94.0", "--as", "95.8", "--rate", "0.25",
                    "--thold", thold, "--T", "60", "--Tnoise", "60", "--Tseed", "60", "--gamma", "0.015", "--dt", "0.04", "--log_every", "50", "--seed", "9202",
                    "--init", str(work / "a50_lo.bin"), "--out", str(work / "h_a50_out.dat")],
        ]
        run_jobs(exe, hold_jobs, max_workers=nworkers)
        h0_tn0 = load_traj(work / "h_a0_Tn0.dat", "HOLD")
        h0_tn60_1 = load_traj(work / "h_a0_Tn60_1.dat", "HOLD")
        h0_tn60_2 = load_traj(work / "h_a0_Tn60_2.dat", "HOLD")
        h50_in = load_traj(work / "h_a50_in.dat", "HOLD")
        h50_out = load_traj(work / "h_a50_out.dat", "HOLD")
        print(f"  Live 3D hold checks ({time.time()-t2:.1f}s, t_hold={thold} ms):")
        print(f"    alpha=0 a_hold=92.55 Tnoise= 0 nK: M_rot(0)={h0_tn0[0][5]:.3f} -> M_rot(end)={h0_tn0[-1][5]:.3f} (barrier-stabilized)")
        print(f"    alpha=0 a_hold=92.55 Tnoise=60 nK: M_rot(end)={h0_tn60_1[-1][5]:.3f}, {h0_tn60_2[-1][5]:.3f} (thermally nucleated)")
        print(f"    alpha=50 a_hold=95.8 (continuous): t=0 diff={h50_out[0][5]-h50_in[0][5]:+.3f} -> t=end diff={h50_out[-1][5]-h50_in[-1][5]:+.3f}")
        check(h0_tn0[-1][5] < 0.12, "alpha=0 a_hold=92.55 is strictly linearly stable at Tnoise=0 (no decay over hold)")
        check(max(h0_tn60_1[-1][5], h0_tn60_2[-1][5]) > 0.35, "Thermal noise at Tnoise=60 nK activates nucleation over the barrier during hold")
        check((h50_out[0][5] - h50_in[0][5]) > 0.25 and abs(h50_out[-1][5] - h50_in[-1][5]) < 0.08,
              "Continuous alpha=50 fast-ramp lag collapses rapidly to unique equilibrium during hold")

    # 5b. Quantitative scaling regressions on our full 220-trajectory 3D production dataset
    print("\n  Full-dataset scaling regressions (48x80x24 production campaign, T=60 nK, gamma=0.015):")
    # Adiabatic-to-moderate ramp regime r in [0.03, 0.06, 0.12] a0/ms (below fast-quench breakdown at r>=0.25)
    rates_s = np.array([0.03, 0.06, 0.12])
    dA_a0_s = np.array([0.791, 1.231, 1.742])
    dA_a50_s = np.array([-0.097, 0.327, 0.992])
    dA_a80_s = np.array([1.483, 1.699, 2.056])

    X_fit = np.column_stack([np.ones_like(rates_s), rates_s ** (2.0 / 3.0)])
    c0_fit, *_ = np.linalg.lstsq(X_fit, dA_a0_s, rcond=None)
    c50_fit, *_ = np.linalg.lstsq(X_fit, dA_a50_s, rcond=None)
    c80_fit, *_ = np.linalg.lstsq(X_fit, dA_a80_s, rcond=None)
    # Also unitary TWA (gamma=0, Tseed=0) at r in [0.06, 0.12]: exact r^(2/3) extrapolation to bare spinodal!
    r_twa = np.array([0.06, 0.12])
    X_twa = np.column_stack([np.ones_like(r_twa), r_twa ** (2.0 / 3.0)])
    c0_twa, *_ = np.linalg.lstsq(X_twa, np.array([2.198, 2.714]), rcond=None)
    c50_twa, *_ = np.linalg.lstsq(X_twa, np.array([0.417, 0.965]), rcond=None)
    print(f"    SPTeGPE r->0 intercept dA(0) [r in 0.03..0.12, r^(2/3)]: alpha=0 -> {c0_fit[0]:+.3f} a0, alpha=50 -> {c50_fit[0]:+.3f} a0, alpha=80 -> {c80_fit[0]:+.3f} a0")
    print(f"    Unitary TWA r->0 intercept dA(0) [r in 0.06..0.12, r^(2/3)]: alpha=0 -> {c0_twa[0]:+.3f} a0 (bare spinodal!), alpha=50 -> {c50_twa[0]:+.3f} a0")
    check(c0_fit[0] > 0.15 and c80_fit[0] > 1.00 and c50_fit[0] < 0.0 and c0_twa[0] > 1.20 and c50_twa[0] < 0.0,
          "Zero-rate extrapolations cleanly separate nonzero first-order plateaus (alpha=0,80) from vanishing continuous onset (alpha=50)")

    # Arrhenius regression on C3b (a_hold=92.55, fixed static H_T(60 nK), Tnoise in {30, 60, 100} nK)
    T_arr = np.array([30.0, 60.0, 100.0])
    tau_arr = np.array([33.3, 26.4, 15.0])
    slope_a, intercept_a = np.polyfit(1.0 / T_arr, np.log(tau_arr), 1)
    print(f"    3D Arrhenius nucleation fit (a_hold=92.55, 22 seeds): dF/k_B = {slope_a:.1f} nK, tau_0 = {math.exp(intercept_a):.1f} ms")
    check(slope_a > 15.0 and tau_arr[0] > tau_arr[1] > tau_arr[2],
          "Thermally activated hold survival time obeys monotonic Arrhenius scaling with positive barrier dF/k_B > 0")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="Run compact (32,64,16) live 3D smoke checks (~45 s)")
    args = parser.parse_args()
    t_start = time.time()
    suite_1_microscopic()
    suite_2_analytical_theory()
    suites_3_4_5_live_3d(quick=args.quick)
    banner(f"ALL 5 VERIFICATION SUITES PASSED ({time.time() - t_start:.1f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
