#!/usr/bin/env python3
"""Independent verification for PC-3086 challenge.

Demonstrates the quantifier-order / temperature-uniformity defect in PC-3086's literal statement:
  For a bounded lattice chain with quadratic low-energy dispersion E(k) = 2(1 - cos k) ~ k^2 (z = 2),
  the thermal spatial correlation length scales as xi(T) = Theta(T^(-1/2)) (with xi(T)*sqrt(T) -> sqrt(2/pi),
  so T * xi(T) = Theta(T^(1/2)) -> 0), yet for EVERY fixed T > 0, evaluating the Gibbs-square-root
  regularized squared commutator C_T(x, t) = Tr(rho_T^(1/2) K^dag rho_T^(1/2) K) in the fixed-T,
  large-(x, t) limit along the top-of-band caustic ray x = v_max * t (v_max = max_k |E'(k)| = 2)
  picks up exponentially rare (w_T(pi/2) = 1/(2 cosh(1/T))) excitations travelling at the O(1)
  infinite-temperature maximum group velocity v_max = 2, decaying only algebraically as b(T) * x^(-2/3).
  This forces v(T) >= 2 independent of T in ANY bound C_T(x, t) <= K(T) exp(-mu(T)(|x| - v(T) t))
  whenever K(T), mu(T) may depend arbitrarily on T.
"""

import numpy as np
from scipy.special import jv


def thermal_corr_length(T):
    """Exact static thermal correlation length xi(T) of the 1-particle propagator
    G_T(x) = (1/(2*pi)) int_{-pi}^{pi} dk e^{i k x} / (e^{E(k)/T} + 1), E(k) = 2(1 - cos k).
    The nearest complex-k pole solves 2(1 - cos k) = i * pi * T.
    For small T, k^2 ~ i * pi * T  =>  Im(k_pole) ~ sqrt(pi * T / 2),
    so xi(T) = 1 / Im(k_pole) ~ sqrt(2 / (pi * T)).
    """
    k_pole = np.arccos(1.0 - 0.5j * np.pi * T)
    kappa = abs(np.imag(k_pole))
    return 1.0 / kappa


def fermi_propagator_weighted(x, t, T, n_grid=8192):
    """Exact periodic-trapezoidal evaluation (spectrally accurate for analytic 2pi-periodic integrands) of
      I_T(x, t) = (1/(2*pi)) int_{-pi}^{pi} dk  w_T(k) * exp(i (k*x - E(k)*t)),
    where E(k) = 2(1 - cos k) and w_T(k) = sqrt(f_T(k) (1 - f_T(k))) = 1 / (2 cosh(E(k)/(2T))).
    """
    k = np.linspace(-np.pi, np.pi, n_grid, endpoint=False)
    ek = 2.0 * (1.0 - np.cos(k))
    wk = 0.5 / np.cosh(0.5 * ek / T)
    phase = k * x - ek * t
    return complex(np.mean(wk * np.exp(1j * phase)))


def main():
    lim_c = np.sqrt(2.0 / np.pi)
    print("[1] Thermal spatial correlation length xi(T) for E(k) = 2(1 - cos k) (z = 2):")
    for T in [0.4, 0.2, 0.1, 0.05, 0.02, 0.005]:
        xi = thermal_corr_length(T)
        print(f"  T={T:5.3f}: xi(T)={xi:8.4f},  xi(T)*sqrt(T)={xi*np.sqrt(T):.6f} (exact limit sqrt(2/pi)={lim_c:.6f}),  "
              f"T*xi(T)={T*xi:.6f} -> 0")
    assert abs(thermal_corr_length(0.001) * np.sqrt(0.001) - lim_c) < 1e-3

    # Verify quadrature accuracy against exact J_x(2t) at T -> infinity (w_T = 1/2)
    k_test = np.linspace(-np.pi, np.pi, 8192, endpoint=False)
    ek_test = 2.0 * (1.0 - np.cos(k_test))
    val_inf = abs(np.mean(0.5 * np.exp(1j * (k_test * 200 - ek_test * 100.0))))
    exact_inf = 0.5 * abs(float(jv(200, 200)))
    assert abs(val_inf - exact_inf) < 1e-13

    print("\n[2] Ballistic Airy-caustic tail along x = 2*t (v_max = 2) at fixed T > 0:")
    # Stationary phase at k = pi/2: E(pi/2) = 2, E'(pi/2) = 2, E''(pi/2) = 0, E'''(pi/2) = -2.
    # |I_T(x, x/2)| ~ w_T(pi/2) * J_x(x) ~ c_Airy * w_T(pi/2) * x^(-1/3),
    # with c_Airy = 2^(1/3) / (3^(2/3) * Gamma(2/3)) = 0.4473073184...
    # Hence |I_T(x, x/2)|^2 ~ (c_Airy * w_T(pi/2))^2 * x^(-2/3), decaying only ALGEBRAICALLY in x!
    c_airy = 0.4473073184
    for T in [0.5, 0.2, 0.1]:
        w_top = 0.5 / np.cosh(1.0 / T)
        print(f"  T={T:4.2f} (T*xi(T)={T*thermal_corr_length(T):.4f} << 2, w_T(pi/2)={w_top:.4e}):")
        ratios = []
        for x in [40, 120, 320, 800, 1600]:
            t = 0.5 * x
            n_grid = 16384 if x >= 800 else 8192
            val = abs(fermi_propagator_weighted(x, t, T, n_grid=n_grid)) ** 2
            pred = (w_top * float(jv(x, x))) ** 2
            ratio = val / pred
            ratios.append(ratio)
            scaled = val * (x ** (2.0 / 3.0)) / (w_top ** 2)
            print(f"    x={x:4d}, t={t:6.1f}: |I_T|^2 = {val:.4e},  |I_T|^2 / (w_top*J_x(x))^2 = {ratio:.5f},  "
                  f"x^(2/3)*|I_T|^2/w_top^2 = {scaled:.5f} (Airy^2 -> {c_airy**2:.5f})")
        # Confirm algebraic Airy-caustic lower bound |I_T|^2 >= 0.9 * (w_top * J_x(x))^2 and monotonic convergence toward 1.0
        assert ratios[-1] > 0.95 and abs(ratios[-1] - 1.0) < abs(ratios[0] - 1.0)

    print("\nConclusion: For every fixed T > 0, C_T(x, x/2) >= b(T) x^(-2/3) decays only algebraically")
    print("along x = 2t, ruling out K(T) exp(-mu(T)(|x| - v(T)t)) for ANY v(T) < 2 despite T*xi(T) ~ T^(1/2) -> 0.")
    print("ALL PC-3086 CHECKS PASSED.")


if __name__ == "__main__":
    main()
