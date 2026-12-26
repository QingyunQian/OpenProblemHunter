#!/usr/bin/env python3
"""Independent verification for PC-90058 challenge.

Verifies the 3-line deduction of the full noncommuting Reeb-Kastoryano-Wolf conjecture
    Q(rho, sigma) = min_{s in [0,1]} Tr(rho^s sigma^(1-s)) >= sech(h(rho, sigma) / 4)
from two pre-2026 published/preprint results:
  (1) Beigi, Hirche & Tomamichel, arXiv:2501.03799 (Jan 2025), Proposition 3.9:
      (1 - Q_s(rho, sigma)) / (1 - s) = H_bar_s(rho || sigma) <= H_s(rho || sigma) = D_{f_s}(rho || sigma).
  (2) Hirche & Tomamichel, arXiv:2306.12343 (Jun 2023; CMP 2024), Proposition 5.2:
      D_{f_s}(rho || sigma) <= zeta_1(rho, sigma) * E_1(rho || sigma).
"""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh


def zeta1_integral(a, b, s):
    """Exact integral from Hirche-Tomamichel (arXiv:2306.12343, Prop. 5.2)
    for f_s(gamma) = (1 - gamma^s)/(1 - s), f_s''(gamma) = s * gamma^(s - 2).
    """
    inv_a = 1.0 / a
    # Term 1: int_1^b ((b - g)/(b - 1)) * s * g^(s - 2) dg
    if abs(b - 1.0) < 1e-12:
        t1 = 0.0
    else:
        t1, _ = quad(lambda g: ((b - g) / (b - 1.0)) * s * (g ** (s - 2.0)), 1.0, b, epsabs=1e-13, epsrel=1e-13)
    # Term 2: int_1^{1/a} ((1/a - g)/(1/a - 1)) * g^{-3} * f_s''(g^{-1}) dg
    # Note: g^{-3} * s * (g^{-1})^(s - 2) = s * g^{-s - 1}
    if abs(inv_a - 1.0) < 1e-12:
        t2 = 0.0
    else:
        t2, _ = quad(
            lambda g: ((inv_a - g) / (inv_a - 1.0)) * s * (g ** (-s - 1.0)),
            1.0,
            inv_a,
            epsabs=1e-13,
            epsrel=1e-13,
        )
    return t1 + t2


def zeta1_closed_form(a, b, s):
    """Closed form: (1 - s) * zeta_1 = (1 - a^s)/(1 - a) - (b^s - 1)/(b - 1)."""
    t_a = (1.0 - a ** s) / (1.0 - a) if abs(1.0 - a) > 1e-12 else s
    t_b = (b ** s - 1.0) / (b - 1.0) if abs(b - 1.0) > 1e-12 else s
    return (t_a - t_b) / (1.0 - s)


def random_density_matrix(rng, d):
    x = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    m = x @ x.conj().T + 0.05 * np.eye(d)
    return m / np.trace(m)


def matrix_power_herm(m, p):
    w, v = eigh(m)
    w = np.maximum(w, 1e-15)
    return (v * (w ** p)) @ v.conj().T


def main():
    # 1. Verify closed-form evaluation of Hirche-Tomamichel Prop. 5.2 integral zeta_1
    max_int_err = 0.0
    for a in [0.05, 0.2, 0.5, 0.85]:
        for b in [1.15, 2.0, 5.0, 15.0]:
            for s in [0.05, 0.25, 0.5, 0.75, 0.95]:
                num = zeta1_integral(a, b, s)
                ana = zeta1_closed_form(a, b, s)
                max_int_err = max(max_int_err, abs(num - ana))
    assert max_int_err < 1e-11, f"Integral mismatch: {max_int_err}"
    print(f"[1] Closed-form (1-s)*zeta_1 vs numerical quadrature max err = {max_int_err:.3e}")

    # 2. Verify scalar minimum over a in (e^{-h}, 1), b = a e^h, s in [0,1] equals sech(h/4)
    max_min_err = 0.0
    for h in [0.2, 0.8, 1.5, 3.0, 6.0, 10.0]:
        target = 1.0 / np.cosh(h / 4.0)
        # Grid search over t = log(b) in (0, h), a = exp(t - h), b = exp(t), s in [0,1]
        t_grid = np.linspace(1e-4 * h, (1.0 - 1e-4) * h, 400)
        s_grid = np.linspace(0.0, 1.0, 201)
        a_g = np.exp(t_grid - h)[:, None]
        b_g = np.exp(t_grid)[:, None]
        s_g = s_grid[None, :]
        q_bound = ((b_g - 1.0) * (a_g ** s_g) + (1.0 - a_g) * (b_g ** s_g)) / (b_g - a_g)
        min_val = float(np.min(q_bound))
        # Exact attainment at a = e^{-h/2}, b = e^{h/2}, s = 1/2
        a0, b0 = np.exp(-h / 2.0), np.exp(h / 2.0)
        att = ((b0 - 1.0) * (a0 ** 0.5) + (1.0 - a0) * (b0 ** 0.5)) / (b0 - a0)
        assert min_val >= target - 1e-13, f"Bound below sech(h/4) at h={h}: {min_val} < {target}"
        max_min_err = max(max_min_err, abs(att - target))
    assert max_min_err < 1e-14
    print(f"[2] Scalar reduction min((b-1)a^s+(1-a)b^s)/(b-a) == sech(h/4) max err = {max_min_err:.3e}")

    # 3. Verify complete chain on 1,000 random noncommuting density matrix pairs (d=2..5)
    rng = np.random.default_rng(20261226)
    n_pairs = 0
    min_gap_t = np.inf
    min_gap_ht = np.inf
    min_gap_rkw = np.inf
    for d in [2, 3, 4, 5]:
        for _ in range(250):
            rho = random_density_matrix(rng, d)
            sig = random_density_matrix(rng, d)
            sig_mhalf = matrix_power_herm(sig, -0.5)
            mat = sig_mhalf @ rho @ sig_mhalf
            mat = 0.5 * (mat + mat.conj().T)
            evals = np.linalg.eigvalsh(mat)
            a, b = float(evals[0]), float(evals[-1])
            if a <= 0 or b <= 1.0 + 1e-12 or a >= 1.0 - 1e-12:
                continue
            h = np.log(b / a)
            # Trace distance E_1(rho || sigma) = 0.5 * ||rho - sigma||_1
            diff_evals = np.linalg.eigvalsh(rho - sig)
            t_dist = 0.5 * float(np.sum(np.abs(diff_evals)))
            t_ceil = (b - 1.0) * (1.0 - a) / (b - a)
            min_gap_t = min(min_gap_t, t_ceil - t_dist)
            assert t_dist <= t_ceil + 1e-12

            sech_val = 1.0 / np.cosh(h / 4.0)
            for s in [0.1, 0.3, 0.5, 0.7, 0.9]:
                q_s = float(np.real(np.trace(matrix_power_herm(rho, s) @ matrix_power_herm(sig, 1.0 - s))))
                # HT + BHT bound with exact T: Q_s >= 1 - (1-s)*zeta_1(a,b,s)*T
                q_ht_t = 1.0 - (1.0 - s) * zeta1_closed_form(a, b, s) * t_dist
                # Substituting T <= (b-1)(1-a)/(b-a) yields commuting-qubit envelope:
                q_comm = ((b - 1.0) * (a ** s) + (1.0 - a) * (b ** s)) / (b - a)
                assert abs((1.0 - (1.0 - s) * zeta1_closed_form(a, b, s) * t_ceil) - q_comm) < 1e-13
                assert q_s >= q_ht_t - 1e-11
                assert q_ht_t >= q_comm - 1e-11
                assert q_comm >= sech_val - 1e-12
                min_gap_ht = min(min_gap_ht, q_s - q_ht_t)
                min_gap_rkw = min(min_gap_rkw, q_s - sech_val)
            n_pairs += 1

    print(f"[3] Verified {n_pairs} random noncommuting state pairs (d=2..5) across 5 orders s:")
    print(f"    min(T_ceil - T)           = {min_gap_t:.6e} >= 0")
    print(f"    min(Q_s - Q_HT_BHT(T))    = {min_gap_ht:.6e} >= 0")
    print(f"    min(Q_s - sech(h/4))      = {min_gap_rkw:.6e} >= 0")

    # 4. Commuting qubit sharpness check
    h_test = 2.4
    a0, b0 = np.exp(-h_test / 2.0), np.exp(h_test / 2.0)
    p = b0 * (1.0 - a0) / (b0 - a0)
    q = (1.0 - a0) / (b0 - a0)
    q_half = np.sqrt(p * q) + np.sqrt((1.0 - p) * (1.0 - q))
    assert abs(q_half - 1.0 / np.cosh(h_test / 4.0)) < 1e-15
    print(f"[4] Sharp attainment on commuting qubit (h={h_test}): Q_(1/2) = {q_half:.15f}, sech(h/4) = {1/np.cosh(h_test/4):.15f}")
    print("\nALL PC-90058 CHECKS PASSED.")


if __name__ == "__main__":
    main()
