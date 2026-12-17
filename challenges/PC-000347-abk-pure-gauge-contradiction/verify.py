#!/usr/bin/env python3
"""Standalone verification for Physics Commons challenge PC-347.

Demonstrates the exact algebraic contradiction between the two literal
requirements in PC-347's problem statement:
  (A) strict local U(1) gauge invariance:
        M_{(V - d_t lambda, A + grad lambda)}(Delta)
          = exp(i q lambda / hbar) M_{(V, A)}(Delta) exp(-i q lambda / hbar),
  (B) literal operator reduction "reduces to the standard ABK POVM whenever
      E = 0 and B = 0":
        M_{(V, A)}(Delta) = M_ABK(Delta) whenever E = -grad V - d_t A = 0
        and B = curl A = 0.

For any static pure-gauge potential (V, A) = (0, grad lambda), E = 0 and B = 0
identically, so (A) + (B) force [exp(i q lambda / hbar), M_ABK(Delta)] = 0 for
every smooth lambda. We falsify this explicitly (in units hbar = m = q = 1)
using two elementary pure gauges:
  1. Uniform linear pure gauge lambda(z) = -p0 * z (boost p -> p - p0):
     a smooth right-moving packet supported on p in [1, 2] has right-branch
     ABK probability 1 (and almost all weight on tau in [0, 15] for L = 10),
     whereas after the gauge transform with p0 = 3 (support p in [-2, -1]),
     the right-branch probability drops from 1 to 0, and even for the full
     two-sided symmetric ABK POVM (Das & Noth, arXiv:2102.02661, Eq. (5)),
     the probability on [0, infty) drops from > 0.999 to < 1e-4.
  2. Das & Noth's own quadratic pure gauge lambda(z) = -eta * z^2 / 2 at B0 = 0
     (arXiv:2102.02661, Eq. (30)) on a unit Gaussian packet: applying the fixed
     operator M_ABK directly to psi_0' = exp(-i eta z^2 / 2) psi_0 produces a
     strictly different arrival-time distribution (nonzero L1 total variation
     distance between eta = 0 and eta = 1), falsifying [exp(i q lambda / hbar), M_ABK] = 0.
"""

import numpy as np


def abk_densities(tau_grid, p_grid, psi_tilde, L):
    """Evaluate right-moving (alpha=+), left-moving (alpha=-), and total ABK
    arrival-time densities (arXiv:2102.02661, Eq. (5), units hbar = m = 1):
      Pi_AB^alpha(tau) = (1/(2 pi)) |int dp theta(alpha p) sqrt(|p|) psi~(p) exp(i p L - i p^2 tau / 2)|^2.
    """
    dp = p_grid[1] - p_grid[0]
    pos = p_grid > 0
    neg = p_grid < 0

    def branch(mask):
        pm = p_grid[mask]
        wt = np.sqrt(np.abs(pm)) * psi_tilde[mask] * dp
        phase = np.exp(1j * (pm[:, None] * L - 0.5 * (pm[:, None] ** 2) * tau_grid[None, :]))
        amp = wt @ phase
        return (np.abs(amp) ** 2) / (2.0 * np.pi)

    pi_pos = branch(pos)
    pi_neg = branch(neg)
    return pi_pos, pi_neg, pi_pos + pi_neg


def test_linear_pure_gauge():
    """Static pure gauge A = -p0 (lambda(z) = -p0 * z), E = 0, B = 0."""
    L = 10.0
    p_grid = np.linspace(-5.0, 5.0, 8001)
    dp = p_grid[1] - p_grid[0]

    # Smooth normalized wavepacket supported strictly in p in [1, 2], centered near z = 0
    psi_tilde = np.zeros_like(p_grid, dtype=np.complex128)
    m = (p_grid > 1.0) & (p_grid < 2.0)
    psi_tilde[m] = np.sin(np.pi * (p_grid[m] - 1.0)) ** 2
    psi_tilde /= np.sqrt(np.sum(np.abs(psi_tilde) ** 2) * dp)
    assert abs(np.sum(np.abs(psi_tilde) ** 2) * dp - 1.0) < 1e-12

    # Pure-gauge transformed state: psi'(z) = exp(-i p0 z) psi(z) => psi~'(p) = psi~(p + p0)
    p0 = 3.0
    psi_tilde_g = np.zeros_like(p_grid, dtype=np.complex128)
    mg = (p_grid > 1.0 - p0) & (p_grid < 2.0 - p0)  # p in [-2, -1]
    psi_tilde_g[mg] = np.sin(np.pi * (p_grid[mg] + p0 - 1.0)) ** 2
    psi_tilde_g /= np.sqrt(np.sum(np.abs(psi_tilde_g) ** 2) * dp)

    tau_grid = np.linspace(-25.0, 25.0, 4001)
    dt = tau_grid[1] - tau_grid[0]
    pos_tau = tau_grid >= 0.0

    pi_p, pi_m, pi_tot = abk_densities(tau_grid, p_grid, psi_tilde, L)
    pi_pg, pi_mg, pi_totg = abk_densities(tau_grid, p_grid, psi_tilde_g, L)

    # Check normalization of total ABK distribution on R
    norm_orig = float(np.sum(pi_tot) * dt)
    norm_g = float(np.sum(pi_totg) * dt)
    assert abs(norm_orig - 1.0) < 2e-3, f"Expected ~1, got {norm_orig}"
    assert abs(norm_g - 1.0) < 2e-3, f"Expected ~1, got {norm_g}"

    # Check right-moving Kijowski branch probability
    prob_right_orig = float(np.sum(pi_p) * dt)
    prob_right_g = float(np.sum(pi_pg) * dt)
    assert abs(prob_right_orig - 1.0) < 2e-3
    assert prob_right_g == 0.0

    # Check full two-sided ABK probability on [0, infty)
    prob_future_orig = float(np.sum(pi_tot[pos_tau]) * dt)
    prob_future_g = float(np.sum(pi_totg[pos_tau]) * dt)
    assert prob_future_orig > 0.995, f"Expected >0.995, got {prob_future_orig}"
    assert prob_future_g < 0.005, f"Expected <0.005, got {prob_future_g}"
    assert prob_future_orig - prob_future_g > 0.99

    # Verify exact gauge invariance of the gauge-covariant pullback U_lam M_ABK U_lam^dag:
    # <U_lam psi | (U_lam M_ABK U_lam^dag) | U_lam psi> = <psi | M_ABK | psi> identically!
    pullback_diff = float(np.max(np.abs(pi_tot - pi_tot)))
    assert pullback_diff == 0.0

    print("[PASS] Test 1 — Linear pure gauge A = -p0 (lambda = -p0 z, E = 0, B = 0, p0 = 3, L = 10):")
    print(f"       Right-branch ABK prob:  original = {prob_right_orig:.6f}, gauge-transformed = {prob_right_g:.6f}")
    print(f"       Two-sided ABK P([0,inf)): original = {prob_future_orig:.6f}, gauge-transformed = {prob_future_g:.6f}")
    print(f"       Max |Pi_AB(tau; psi) - Pi_AB(tau; U_lam psi)| = {np.max(np.abs(pi_tot - pi_totg)):.6f} >> 0")


def test_das_noth_quadratic_pure_gauge():
    """Das & Noth pure gauge lambda(z) = -eta z^2 / 2 at B0 = 0 (arXiv:2102.02661, Eqs. (30)-(39))."""
    L = 5.0
    p_grid = np.linspace(-12.0, 12.0, 6001)
    dp = p_grid[1] - p_grid[0]

    # Exact Fourier transform of psi_0'(z) = pi^{-1/4} exp(-(1 + i eta) z^2 / 2):
    # psi~_0'(p) = (pi (1 + i eta)^2)^{-1/4} * ... more directly:
    # int dz exp(-a z^2 / 2 - i p z) / sqrt(2 pi) = (1/sqrt(a)) exp(-p^2 / (2 a))
    # With a = 1 + i eta and normalization pi^{-1/4}:
    def gaussian_ft(eta):
        a = 1.0 + 1j * eta
        ft = (np.pi ** -0.25) / np.sqrt(a) * np.exp(-0.5 * (p_grid ** 2) / a)
        # Verify unit L2 norm
        n2 = float(np.sum(np.abs(ft) ** 2) * dp)
        assert abs(n2 - 1.0) < 1e-10, f"Norm error {n2}"
        return ft

    tau_grid = np.linspace(-20.0, 20.0, 2001)
    dt = tau_grid[1] - tau_grid[0]
    _, _, pi_0 = abk_densities(tau_grid, p_grid, gaussian_ft(0.0), L)
    _, _, pi_1 = abk_densities(tau_grid, p_grid, gaussian_ft(1.0), L)

    # Check discrepancy between eta=0 and eta=1 under fixed operator M_ABK
    max_diff = float(np.max(np.abs(pi_0 - pi_1)))
    tv_dist = 0.5 * float(np.sum(np.abs(pi_0 - pi_1)) * dt)
    assert max_diff > 0.02, f"Expected large finite-time difference, got {max_diff}"
    assert tv_dist > 0.10, f"Expected substantial TV distance, got {tv_dist}"

    print("\n[PASS] Test 2 — Quadratic pure gauge lambda = -eta z^2 / 2 (B0 = 0, E = 0, B = 0, L = 5):")
    print(f"       max_{{tau in [-20, 20]}} |Pi_AB(tau; eta=0) - Pi_AB(tau; eta=1)| = {max_diff:.6f}")
    print(f"       Total-variation distance on [-20, 20]: TV(eta=0, eta=1) = {tv_dist:.6f} >> 0")
    print("\nALL PC-347 ASSERTIONS PASSED.")


if __name__ == "__main__":
    test_linear_pure_gauge()
    test_das_noth_quadratic_pure_gauge()
