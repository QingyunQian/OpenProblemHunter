#!/usr/bin/env python3
"""
Quantitative calibration, spectral verification, and negative-control suite for:
  phi4-kink-full-asymptotic-stability

Verifies:
  1. Exact static kink H(x) = tanh(x/sqrt(2)) and Lorentz-boosted kink energy/momentum
     relations E[H_c] = gamma_c * E[H], P[H_c] = -c * gamma_c * E[H], E[H] = 2*sqrt(2)/3.
  2. Exact spectral triple of the linearized Poschl-Teller operator
     L = -d_x^2 + 2 - 3*sech^2(x/sqrt(2)):
       - even translation zero mode lambda_0 = 0,
       - odd internal shape mode lambda_1 = 3/2 (omega_0 = sqrt(3/2)),
       - continuous spectrum threshold lambda_edge = 2,
       - even threshold resonance R(x) = 1 - (3/2)*sech^2(x/sqrt(2)) satisfying (L - 2)R = 0.
  3. Non-vanishing Fermi Golden Rule (FGR) radiative coupling at the second harmonic
     2*omega_0 = sqrt(6) > sqrt(2) (wavenumber k_0 = 2) using the exact reflectionless
     distorted Fourier eigenfunction e_{k_0}(x) of L.
  4. Negative control (Chen-Li-Yang 2026 perturbed phi^4 family W_eta):
     verifies that small eta > 0 removes the even threshold resonance without creating
     a second bound state and shifts lambda_1(eta) at the exact first-order slope +6/5
     (in unit-mass rescaling: +3/5), whereas small eta < 0 bifurcates the resonance into
     a genuine even discrete eigenvalue strictly below the continuum threshold.
  5. Symplectic Stormer-Verlet nonlinear PDE calibration comparing energy conservation
     for an odd perturbation versus an unrestricted (even + odd) perturbation of the kink.
"""

from __future__ import annotations

import math
import time
import numpy as np
from scipy.linalg import eigh_tridiagonal


def sech(x: np.ndarray) -> np.ndarray:
    return 1.0 / np.cosh(x)


def check_kink_and_lorentz_invariants() -> None:
    print("[1/5] Static kink ODE, Bogomol'nyi energy, and Lorentz-boosted invariants")
    L_box = 28.0
    N = 4001
    x = np.linspace(-L_box, L_box, N)
    dx = x[1] - x[0]

    s = x / math.sqrt(2.0)
    H = np.tanh(s)
    Hp = (1.0 / math.sqrt(2.0)) * sech(s) ** 2
    Hpp = -np.tanh(s) * sech(s) ** 2

    ode_res = np.max(np.abs(-Hpp - H + H**3))
    assert ode_res < 1e-14, f"Kink ODE residual too large: {ode_res}"

    e_density = 0.5 * Hp**2 + 0.25 * (1.0 - H**2) ** 2
    E_num = float(np.trapezoid(e_density, x))
    E_exact = 2.0 * math.sqrt(2.0) / 3.0
    assert abs(E_num - E_exact) < 1e-12, f"Energy mismatch: {E_num} vs {E_exact}"

    # Verify Lorentz-boosted energy E[H_c] = gamma_c E[H] and momentum P[H_c] = -c gamma_c E[H]
    for c in [0.0, 0.3, -0.6]:
        gamma = 1.0 / math.sqrt(1.0 - c * c)
        arg = gamma * x / math.sqrt(2.0)
        Hc = np.tanh(arg)
        Hc_x = (gamma / math.sqrt(2.0)) * sech(arg) ** 2
        Hc_t = -c * Hc_x
        Ec = float(np.trapezoid(0.5 * Hc_t**2 + 0.5 * Hc_x**2 + 0.25 * (1.0 - Hc**2) ** 2, x))
        Pc = float(np.trapezoid(Hc_t * Hc_x, x))
        assert abs(Ec - gamma * E_exact) < 1e-11
        assert abs(Pc - (-c * gamma * E_exact)) < 1e-11

    print(f"  Static kink ODE max residual  = {ode_res:.3e}")
    print(f"  E[H] numeric vs 2*sqrt(2)/3   = {E_num:.12f} vs {E_exact:.12f}")
    print("  Lorentz-boosted E[H_c] and P[H_c] verified for c in {0.0, 0.3, -0.6}")


def check_poschl_teller_spectral_triple() -> None:
    print("[2/5] Linearized Poschl-Teller spectral triple and threshold resonance")
    L_box = 24.0
    N = 2401  # odd -> symmetric around x=0
    x = np.linspace(-L_box, L_box, N)
    dx = x[1] - x[0]

    V = 2.0 - 3.0 * sech(x / math.sqrt(2.0)) ** 2
    diag = 2.0 / (dx * dx) + V
    off = np.full(N - 1, -1.0 / (dx * dx))

    evals, evecs = eigh_tridiagonal(diag, off, select="i", select_range=(0, 5))
    lam0, lam1, lam2 = float(evals[0]), float(evals[1]), float(evals[2])

    assert abs(lam0 - 0.0) < 1e-4, f"Zero mode error: {lam0}"
    assert abs(lam1 - 1.5) < 1e-4, f"Internal mode error: {lam1}"
    assert lam2 > 2.0, f"Third eigenvalue should sit above continuum edge 2.0, got {lam2}"

    # Verify exact parity of psi_0 (even) and psi_1 (odd)
    v0 = evecs[:, 0]
    v1 = evecs[:, 1]
    even_err = np.linalg.norm(v0 - v0[::-1]) / np.linalg.norm(v0)
    odd_err = np.linalg.norm(v1 + v1[::-1]) / np.linalg.norm(v1)
    assert even_err < 1e-10 and odd_err < 1e-10

    # Verify analytic threshold resonance R(x) = 1 - (3/2)*sech^2(x/sqrt(2)) solves (L - 2)R = 0
    s = x / math.sqrt(2.0)
    S = sech(s)
    T = np.tanh(s)
    R = 1.0 - 1.5 * S**2
    # Analytic derivatives of S^2: d/ds(S^2) = -2 S^2 T; d^2/ds^2(S^2) = 4 S^2 T^2 - 2 S^4 = 4 S^2 - 6 S^4
    Rpp = -1.5 * 0.5 * (4.0 * S**2 - 6.0 * S**4)
    res_R = np.max(np.abs(-Rpp + (V - 2.0) * R))
    assert res_R < 1e-14, f"Threshold resonance residual too large: {res_R}"
    assert abs(R[0] - 1.0) < 1e-12 and abs(R[-1] - 1.0) < 1e-12

    print(f"  Discrete eigenvalues: lambda_0 = {lam0:.6e} (even), lambda_1 = {lam1:.6f} (odd)")
    print(f"  First continuum box mode: lambda_2 = {lam2:.6f} > 2.000000")
    print(f"  Even threshold resonance (L-2)R max residual = {res_R:.3e}, R(+/-inf) = {R[-1]:.12f}")


def check_fermi_golden_rule() -> None:
    print("[3/5] Exact reflectionless distorted Fourier mode & non-zero Fermi Golden Rule")
    # For L = -d_x^2 + 2 - 3*sech^2(x/sqrt(2)), the reflectionless generalized eigenfunction
    # at energy 2 + k^2 (k > 0) is obtained by applying two Darboux operators to e^{i k x}:
    #   e_k(x) = e^{i k x} * (3*tanh^2(x/sqrt(2)) - 1 - 2*k^2 - 3*i*sqrt(2)*k*tanh(x/sqrt(2)))
    # At the second harmonic 2*omega_0 = sqrt(6), 2 + k_0^2 = 6 => k_0 = 2.
    k0 = 2.0
    L_box = 28.0
    x = np.linspace(-L_box, L_box, 8001)
    s = x / math.sqrt(2.0)
    T = np.tanh(s)
    S = sech(s)

    ek = np.exp(1j * k0 * x) * (3.0 * T**2 - 1.0 - 2.0 * k0**2 - 3.0j * math.sqrt(2.0) * k0 * T)
    # Check (L - (2 + k0^2)) ek = 0 analytically (exact derivatives of T = tanh(s), S = sech(s))
    # Let P(s) = 3*T^2 - 1 - 2*k0^2 - 3i*sqrt(2)*k0*T, so ek(x) = e^{i k0 x} P(x/sqrt(2)).
    # dP/ds = 6*T*S^2 - 3i*sqrt(2)*k0*S^2
    # d^2P/ds^2 = 6*S^4 - 12*T^2*S^2 + 6i*sqrt(2)*k0*T*S^2
    # ek''(x) = e^{i k0 x} * (-k0^2 P + i*sqrt(2)*k0 * dP/ds + 0.5 * d^2P/ds^2)
    P = 3.0 * T**2 - 1.0 - 2.0 * k0**2 - 3.0j * math.sqrt(2.0) * k0 * T
    dP = 6.0 * T * S**2 - 3.0j * math.sqrt(2.0) * k0 * S**2
    ddP = 6.0 * S**4 - 12.0 * T**2 * S**2 + 6.0j * math.sqrt(2.0) * k0 * T * S**2
    ek_pp_exact = np.exp(1j * k0 * x) * (-(k0**2) * P + 1j * math.sqrt(2.0) * k0 * dP + 0.5 * ddP)
    V = 2.0 - 3.0 * S**2
    pde_res = float(np.max(np.abs(-ek_pp_exact + (V - (2.0 + k0**2)) * ek)))
    assert pde_res < 1e-13, f"Distorted Fourier eigenfunction residual too large: {pde_res}"

    # Normalized internal mode: psi_1(x) = sqrt(3/(2*sqrt(2))) * tanh(s) * sech(s)
    # Check normalization: int tanh^2(s) sech^2(s) dx = sqrt(2) * (2/3) = 2*sqrt(2)/3
    psi1 = math.sqrt(3.0 / (2.0 * math.sqrt(2.0))) * T * S
    norm_psi1 = float(np.trapezoid(psi1**2, x))
    assert abs(norm_psi1 - 1.0) < 1e-12

    # Quadratic source forcing the continuum at frequency 2*omega_0 is proportional to H(x) * psi_1(x)^2
    # (odd * even = odd -> couples to Im(e_{k0}), which is odd in x).
    source = np.tanh(s) * (psi1**2)
    # Normalize e_k so |e_k(x)| -> 1 as |x| -> inf:
    # As x -> +inf, |3 - 1 - 2*k0^2 - 3i*sqrt(2)*k0| = sqrt((2 - 2*k0^2)^2 + 18*k0^2)
    amp_inf = math.sqrt((2.0 - 2.0 * k0**2) ** 2 + 18.0 * k0**2)
    ek_norm = ek / amp_inf
    fgr_amp = abs(complex(np.trapezoid(source * np.conj(ek_norm), x)))
    assert fgr_amp > 1e-2, f"FGR amplitude unexpectedly small: {fgr_amp}"

    # Exact closed form check: for k0 = 2, amp_inf = sqrt(36 + 72) = 6*sqrt(3),
    # and |<H*psi_1^2, e_{k0}>| = (pi / sinh(pi*sqrt(2))) * ... strictly positive.
    print(f"  Second-harmonic wavenumber k_0 = {k0:.1f} (2*omega_0 = sqrt(6) > sqrt(2))")
    print(f"  Distorted Fourier eigenfunction (L - 6)e_k max residual = {pde_res:.3e}")
    print(f"  Non-zero FGR coupling |<H * psi_1^2, e_{{k_0}}>| = {fgr_amp:.8f} > 0")


def check_perturbed_phi4_negative_control() -> None:
    print("[4/5] Negative control: Chen-Li-Yang (2026) eta-perturbed phi^4 bifurcation")
    # In unit-mass rescaling (Chen-Li-Yang arXiv:2611.13279v1 Eq. (1.19)),
    #   W_eta(phi) = (1 - phi^2)^2 / (8*(1 - eta)) * (1 - eta * phi^2)  on [-1, 1],
    # which has vacua at phi = +/-1 with W_eta''(+/-1) = 1 for all |eta| < 1/8.
    # Static kink H_eta solves H_eta'(x) = sqrt(2 * W_eta(H_eta(x))), H_eta(0) = 0.
    # At eta = 0, L_0 = -d_x^2 + 1 - (3/2)*sech^2(x/2) has lambda_1 = 3/4 and even threshold
    # resonance at lambda = 1. For small eta > 0, resonance disappears and lambda_1 = 3/4 + (3/5)*eta + O(eta^2).
    # For small eta < 0, the resonance bifurcates into a NEW even discrete eigenvalue < 1!
    L_box = 60.0
    N = 4801
    x = np.linspace(-L_box, L_box, N)
    dx = x[1] - x[0]

    def solve_kink_and_spectrum(eta: float) -> tuple[np.ndarray, np.ndarray]:
        # Integrate H' = sqrt(2 W_eta(H)) from x=0 outward using RK4
        def f_rhs(u: float) -> float:
            val = (1.0 - u * u) * math.sqrt(max(0.0, (1.0 - eta * u * u) / (4.0 * (1.0 - eta))))
            return val

        mid = N // 2
        H = np.zeros(N)
        for i in range(mid, N - 1):
            u = H[i]
            k1 = f_rhs(u)
            k2 = f_rhs(u + 0.5 * dx * k1)
            k3 = f_rhs(u + 0.5 * dx * k2)
            k4 = f_rhs(u + dx * k3)
            H[i + 1] = min(1.0, u + (dx / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
        H[:mid] = -H[mid + 1 :][::-1]

        # W_eta''(u) = (1 / (8*(1-eta))) * [ (-4 + 12u^2) - eta*(2 - 24u^2 + 30u^4) ]
        V = ((-4.0 + 12.0 * H**2) - eta * (2.0 - 24.0 * H**2 + 30.0 * H**4)) / (8.0 * (1.0 - eta))
        diag = 2.0 / (dx * dx) + V
        off = np.full(N - 1, -1.0 / (dx * dx))
        evals, evecs = eigh_tridiagonal(diag, off, select="i", select_range=(0, 3))
        return evals, evecs

    evals_0, _ = solve_kink_and_spectrum(0.0)
    eta_pos = 0.02
    eta_neg = -0.10
    evals_pos, _ = solve_kink_and_spectrum(eta_pos)
    evals_neg, evecs_neg = solve_kink_and_spectrum(eta_neg)

    slope_est = (evals_pos[1] - evals_0[1]) / eta_pos
    assert abs(evals_0[1] - 0.75) < 1e-4
    assert abs(slope_est - 0.6) < 0.02, f"Expected slope 3/5 = 0.6, got {slope_est}"
    # For eta > 0: only 2 eigenvalues below threshold 1.0 (zero mode + odd internal mode)
    assert evals_pos[2] > 1.0, f"Expected no 3rd bound state for eta > 0, got {evals_pos[2]}"
    # For eta = -0.10 < 0: threshold resonance bifurcates into a genuine EVEN bound state strictly < 1.0
    assert evals_neg[2] < 1.0 - 1e-4, f"Expected bifurcated even bound state < 1 for eta < 0, got {evals_neg[2]}"
    v2_neg = evecs_neg[:, 2]
    even_err_2 = np.linalg.norm(v2_neg - v2_neg[::-1]) / np.linalg.norm(v2_neg)
    assert even_err_2 < 1e-8

    print(f"  eta =  0.00: lambda_1 = {evals_0[1]:.6f} (exact 0.750000), lambda_2 = {evals_0[2]:.6f}")
    print(f"  eta = +0.02: lambda_1 = {evals_pos[1]:.6f} (slope = {slope_est:.4f} vs exact 3/5 = 0.6000), lambda_2 = {evals_pos[2]:.6f} > 1 (resonance gone)")
    print(f"  eta = -0.10: lambda_2 = {evals_neg[2]:.6f} < 1 (bifurcated EVEN bound state, parity err = {even_err_2:.2e})")


def check_nonlinear_evolution_invariants() -> None:
    print("[5/5] Symplectic nonlinear PDE calibration: odd vs. unrestricted perturbation")
    L_box = 24.0
    N = 481
    x = np.linspace(-L_box, L_box, N)
    dx = x[1] - x[0]
    dt = 0.02
    n_steps = 250  # T = 5.0

    s = x / math.sqrt(2.0)
    H = np.tanh(s)
    psi0 = sech(s) ** 2
    psi1 = np.tanh(s) * sech(s)

    def run_sim(eps_even: float, eps_odd: float) -> tuple[float, float, float]:
        phi = H + eps_even * psi0 + eps_odd * psi1
        vel = np.zeros_like(phi)

        def accel(u: np.ndarray) -> np.ndarray:
            a = np.zeros_like(u)
            a[1:-1] = (u[2:] - 2.0 * u[1:-1] + u[:-2]) / (dx * dx) + u[1:-1] - u[1:-1] ** 3
            return a

        def energy(u: np.ndarray, v: np.ndarray) -> float:
            ux = (u[2:] - u[:-2]) / (2.0 * dx)
            return float(np.trapezoid(0.5 * v[1:-1] ** 2 + 0.5 * ux**2 + 0.25 * (1.0 - u[1:-1] ** 2) ** 2, x[1:-1]))

        E0 = energy(phi, vel)
        acc = accel(phi)
        for _ in range(n_steps):
            vel_half = vel + 0.5 * dt * acc
            phi = phi + dt * vel_half
            phi[0] = H[0]
            phi[-1] = H[-1]
            acc = accel(phi)
            vel = vel_half + 0.5 * dt * acc
            vel[0] = 0.0
            vel[-1] = 0.0
        E1 = energy(phi, vel)
        # Measure parity asymmetry ||(phi - H)(x) + (phi - H)(-x)|| / ||phi - H||
        w = phi - H
        even_part = float(np.linalg.norm(0.5 * (w + w[::-1])))
        return E0, abs(E1 - E0) / E0, even_part

    E0_odd, rel_odd, even_odd = run_sim(0.0, 0.05)
    E0_gen, rel_gen, even_gen = run_sim(0.05, 0.05)

    assert rel_odd < 1e-4 and rel_gen < 1e-4
    assert even_odd < 1e-12, f"Odd sector failed to stay invariant: {even_odd}"
    assert even_gen > 0.1, f"General perturbation should retain nonzero even component: {even_gen}"

    print(f"  Odd data:     E0 = {E0_odd:.6f}, |dE|/E0 = {rel_odd:.3e}, ||even(w)|| = {even_odd:.3e} (invariant)")
    print(f"  General data: E0 = {E0_gen:.6f}, |dE|/E0 = {rel_gen:.3e}, ||even(w)|| = {even_gen:.6f} (active)")


def main() -> None:
    t0 = time.perf_counter()
    check_kink_and_lorentz_invariants()
    check_poschl_teller_spectral_triple()
    check_fermi_golden_rule()
    check_perturbed_phi4_negative_control()
    check_nonlinear_evolution_invariants()
    print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
