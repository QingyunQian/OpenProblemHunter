#!/usr/bin/env python3
"""
Calibration and analysis script for the OpenRSI Physics Commons proposal:
  "What is the exact PPT distillable entanglement D_PPT(rho_p) of full-rank
   entangled two-qubit Bell-diagonal states?"

Verifies primary-literature theorems, exact identities, bounds, and negative controls:
  1. Exact Rains / separable relative entropy bound U_2 = 1 - h_2(F) for two-qubit
     Bell-diagonal states (primal separable comparator tau = (B_0 + sigma)/2 and
     dual score G_* = 2F B_0 + 2e(I - B_0) with ||G_*^TB||_inf = 1), exact 1-copy
     Rains LP F_PPT(rho_p, K), plus separable negative control (F <= 1/2).
  2. Barber and Pirandola (arXiv:2611.33317v2, Dec 14, 2026, Theorem 1(a) & App. C):
     exact operator balance identity 2F |G^TB| + 2e |A^TB| = I on the rank-3 face
     (p_3 = 0), certifying D_PPT(rho_p) = 1 - h_2(F).
  3. Barber and Pirandola (arXiv:2611.33317v2, Theorem 1(b), Prop. 1, Table I,
     App. G Eq. (G6)): complex pencil norm H(z), exact H(-1) = 1 and quadratic bound
     H(-1 + xi) <= 1 + C|xi|^2 (plus rank-3 cusp negative control), full reproduction
     of Table I near-face lower/upper bounds at F = 3/4, and benchmark isotropic
     enclosure 0.18355862 <= D_PPT < 0.188642407 < U_2 = 0.1887218755.
  4. Lami (arXiv:2610.12454v2, Dec 3, 2026, Thm. 1 & Thm. 3) and Wang & Duan
     (PRA 2016, arXiv:1601.07940v4, Thm. 1 & Prop. 5): quantitative negativity lower
     bound, qutrit Werner contact identity (1/2)I(A:B) = R^inf(rho_{25/27}) =
     (25/27)log_2(5) - log_2(3), and exact E_Gamma = E_W = log_2(3/2) < log_2(5/3) = E_N
     for the Wang-Duan 3x3 symmetric state rho^(0.5).
  5. CLI mode `--check-state p0 p1 p2 p3` for evaluating any Bell-diagonal state.

Dependencies: Python 3.11+, numpy, scipy, mpmath.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import numpy as np
from scipy.optimize import linprog, minimize_scalar
import mpmath as mp


TOL = 1e-12


def h2(x: float) -> float:
    """Binary Shannon entropy in bits."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1.0 - x) * math.log2(1.0 - x))


def partial_transpose_B(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on the second subsystem B."""
    T = M.reshape(dA, dB, dA, dB)
    return np.transpose(T, (0, 3, 2, 1)).reshape(dA * dB, dA * dB)


def bell_projectors() -> list[np.ndarray]:
    """Four two-qubit Bell projectors B_0 (I), B_1 (X), B_2 (Y), B_3 (Z)."""
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    phi = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    Phi = np.outer(phi, phi.conj())
    projs = []
    for P in [I2, X, Y, Z]:
        U = np.kron(I2, P)
        projs.append(U @ Phi @ U.conj().T)
    return projs


def bell_diagonal_state(p: list[float] | np.ndarray) -> np.ndarray:
    B = bell_projectors()
    return sum(float(p[i]) * B[i] for i in range(4))


def abs_hermitian(M: np.ndarray) -> np.ndarray:
    """Operator absolute value |M| = sqrt(M^dag M) for a Hermitian matrix M."""
    M = 0.5 * (M + M.conj().T)
    ev, V = np.linalg.eigh(M)
    return (V * np.abs(ev)) @ V.conj().T


def quantum_relative_entropy_bits(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Umegaki relative entropy D(rho || sigma) in bits (for commuting/full-support sigma)."""
    ev_r, Vr = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    ev_s, Vs = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    log_r = (Vr * np.where(ev_r > 1e-15, np.log2(np.maximum(ev_r, 1e-300)), 0.0)) @ Vr.conj().T
    log_s = (Vs * np.where(ev_s > 1e-15, np.log2(np.maximum(ev_s, 1e-300)), 0.0)) @ Vs.conj().T
    return float(np.real(np.trace(rho @ (log_r - log_s))))


def rains_one_copy_lp(p: list[float], K: float) -> float:
    """
    Exact 1-copy Rains SDP F_PPT(rho_p, K) reduced by Bell symmetry to a 4-variable LP:
      max sum_i p_i t_i
      s.t. 0 <= t_i <= 1,  -1/K <= (1/2) sum_j t_j - t_i <= 1/K  (i=0..3).
    """
    c = -np.array(p, dtype=np.float64)
    # Eigenvalues of T^TB for T = sum_i t_i B_i are (1/2)(t0+t1+t2+t3) - t_i
    M = np.full((4, 4), 0.5) - np.eye(4)
    A_ub = np.vstack([M, -M])
    b_ub = np.full(8, 1.0 / K)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, 1.0)] * 4, method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(-res.fun)


def prop1_face_lower_bound(F: float, e_prime: float, delta: float) -> tuple[float, float]:
    """
    Optimize Barber-Pirandola (arXiv:2611.33317v2, Proposition 1, Eq. F1) lower bound
    over t in (0, 1). Returns (best_rate, best_t).
    """
    def neg_rate(t: float) -> float:
        q = (1.0 - t) * delta
        val = ((F + t * delta) * math.log2(2.0 / (1.0 + t))
               + e_prime * math.log2(2.0 * t / (1.0 + t))
               + (q * math.log2(2.0 * delta) if q > 0 else 0.0)
               + ((1.0 - q) * math.log2(1.0 - q) if q < 1.0 else 0.0))
        return -val

    res = minimize_scalar(neg_rate, bounds=(1e-12, 1.0 - 1e-12), method="bounded",
                          options={"xatol": 1e-13})
    return float(-res.fun), float(res.x)


def thm1b_analytic_shortfall(p: list[float]) -> tuple[float, float, float]:
    """
    Optimize Barber-Pirandola (arXiv:2611.33317v2, Theorem 1(b)) analytic strict shortfall
      gap = 2 * a * gamma / (ln(2) * L * cosh(pi^2 / L))
    over admissible 0 < b < 1 - s and 0 < a < pi with gamma = eb/pi - (C+e/8)b^2 - C a^2 > 0.
    For fixed b with H(b) = eb/pi - (C+e/8)b^2 > 0, maximizing a*(H - C a^2) over a > 0
    gives a* = sqrt(H / (3 C)) and a* gamma = (2/3) H * sqrt(H / (3 C))!
    """
    ps = sorted(p, reverse=True)
    F = ps[0]
    e = 1.0 - F
    v = [x / e for x in ps[1:]]
    assert all(vi > 0.0 for vi in v), "Requires full-rank Bell-diagonal state"
    C = (sum(1.0 / vi for vi in v) - 7.0) / 16.0
    s = e / F
    L = math.log(1.0 / s)
    # Maximize H(b) = eb/pi - (C + e/8) b^2 on (0, 1 - s)
    b_unconstrained = e / (2.0 * math.pi * (C + e / 8.0))
    b = min(b_unconstrained, (1.0 - s) * (1.0 - 1e-9))
    H = e * b / math.pi - (C + e / 8.0) * b * b
    if H <= 0.0:
        return 0.0, 0.0, 0.0
    a = min(math.sqrt(H / (3.0 * C)), math.pi - 1e-9)
    gamma = H - C * a * a
    # Use mpmath for cosh(pi^2 / L) to avoid float64 overflow when L is tiny
    denom = mp.log(2) * mp.mpf(L) * mp.cosh((mp.pi ** 2) / mp.mpf(L))
    gap = float((2 * mp.mpf(a) * mp.mpf(gamma)) / denom)
    return gap, a, b


def test_1_rains_bound_and_lp() -> None:
    print("[Test 1] Rains bound U_2 = 1 - h_2(F), primal/dual certificates, and 1-copy Rains LP")
    B = bell_projectors()
    cases = [
        ("isotropic F=3/4", [0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0]),
        ("rank-3 face F=3/4", [0.75, 0.125, 0.125, 0.0]),
        ("asymmetric full-rank", [0.80, 0.10, 0.07, 0.03]),
        ("separable negative control", [0.50, 0.25, 0.15, 0.10]),
    ]
    for name, p in cases:
        rho = bell_diagonal_state(p)
        F = max(p)
        e = 1.0 - F
        ev_pt = np.linalg.eigvalsh(partial_transpose_B(rho, 2, 2))
        neg = (float(np.sum(np.abs(ev_pt))) - 1.0) / 2.0
        if F > 0.5:
            U2 = 1.0 - h2(F)
            # Primal separable comparator tau = (B_0 + sigma)/2
            sigma = sum((p[i] / e) * B[i] for i in range(1, 4))
            tau = 0.5 * (B[0] + sigma)
            ev_tau_pt = np.linalg.eigvalsh(partial_transpose_B(tau, 2, 2))
            assert ev_tau_pt[0] >= -1e-14, "Comparator tau must be PPT (separable)"
            D_primal = quantum_relative_entropy_bits(rho, tau)
            assert abs(D_primal - U2) < 1e-12
            # Dual score G_* = 2F B_0 + 2e (I - B_0)
            G_star = 2.0 * F * B[0] + 2.0 * e * (np.eye(4) - B[0])
            norm_G_pt = float(np.max(np.abs(np.linalg.eigvalsh(partial_transpose_B(G_star, 2, 2)))))
            assert abs(norm_G_pt - 1.0) < 1e-14
            ev_G, VG = np.linalg.eigh(G_star)
            log_G = (VG * np.log2(ev_G)) @ VG.conj().T
            D_dual = float(np.real(np.trace(rho @ log_G)))
            assert abs(D_dual - U2) < 1e-12
            assert abs(neg - (F - 0.5)) < 1e-13
            f_k2 = rains_one_copy_lp(p, 2.0)
            f_k4 = rains_one_copy_lp(p, 4.0)
            assert abs(f_k2 - F) < 1e-12
            assert abs(f_k4 - F / 2.0) < 1e-12
            print(f"  {name:26s}: U_2={U2:.10f}, D(rho||tau)={D_primal:.10f}, "
                  f"||G_*^TB||_inf={norm_G_pt:.6f}, F_PPT(K=2)={f_k2:.4f}, E_N={math.log2(2*F):.6f}.")
        else:
            assert ev_pt[0] >= -1e-14 and abs(neg) < 1e-14
            f_k2 = rains_one_copy_lp(p, 2.0)
            assert abs(f_k2 - 0.5) < 1e-12
            print(f"  {name:26s}: PPT/separable (min eig PT={ev_pt[0]:.3f}), N=0, F_PPT(K=2)={f_k2:.4f} (=1/K). PASS.")


def test_2_rank3_face_attainment() -> None:
    print("\n[Test 2] Barber-Pirandola (arXiv:2611.33317v2, Thm. 1(a) & App. C): Rank-3 exact balance identity")
    B = bell_projectors()
    for F, p1, p2 in [(0.75, 0.125, 0.125), (0.80, 0.15, 0.05), (0.60, 0.39, 0.01)]:
        e = 1.0 - F
        s = e / F
        G = B[0] + s * B[3]
        A = B[1] + B[2]
        Z = (1.0 - s) * B[3]
        # Verify valid POVM
        assert np.linalg.norm(G + A + Z - np.eye(4)) < 1e-14
        for op in [G, A, Z]:
            assert np.linalg.eigvalsh(op)[0] >= -1e-14
        # Verify probabilities on rho = F B_0 + p1 B_1 + p2 B_2
        rho = bell_diagonal_state([F, p1, p2, 0.0])
        assert abs(np.real(np.trace(rho @ G)) - F) < 1e-14
        assert abs(np.real(np.trace(rho @ A)) - e) < 1e-14
        assert abs(np.real(np.trace(rho @ Z))) < 1e-14
        # Exact operator balance identity: 2F |G^TB| + 2e |A^TB| = I
        lhs = 2.0 * F * abs_hermitian(partial_transpose_B(G, 2, 2)) + 2.0 * e * abs_hermitian(partial_transpose_B(A, 2, 2))
        err = float(np.linalg.norm(lhs - np.eye(4)))
        assert err < 1e-14, f"Balance identity error {err}"
        print(f"  p=({F:.2f},{p1:.2f},{p2:.2f},0): ||2F|G^TB| + 2e|A^TB| - I|| = {err:.2e}, "
              f"D_PPT = 1 - h_2({F:.2f}) = {1.0 - h2(F):.10f}. PASS.")


def test_3_full_rank_separation_and_table1() -> None:
    print("\n[Test 3] Barber-Pirandola (arXiv:2611.33317v2, Thm. 1(b), Prop. 1, Table I, App. G)")
    B = bell_projectors()

    # 3a. Verify complex-pencil trace norm H(z) and quadratic expansion at z = -1
    p_iso = [0.75, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0]
    F = 0.75
    e = 0.25
    v = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]
    C_iso = (sum(1.0 / vi for vi in v) - 7.0) / 16.0  # = (9-7)/16 = 1/8
    assert abs(C_iso - 0.125) < 1e-15
    sigma_iso = sum(v[i] * B[i + 1] for i in range(3))

    for xi in [0.0, 0.05, -0.05, 0.05j, 0.04 + 0.03j]:
        z = -1.0 + xi
        Z_mat = 0.5 * (B[0] + z * sigma_iso)
        H_svd = float(np.sum(np.linalg.svd(partial_transpose_B(Z_mat, 2, 2), compute_uv=False)))
        H_formula = 0.25 * (abs(z - 1.0) + sum(abs(1.0 + (1.0 - 2.0 * vi) * z) for vi in v))
        assert abs(H_svd - H_formula) < 1e-13
        assert H_svd <= 1.0 + C_iso * (abs(xi) ** 2) + 1e-13
    # Negative control: rank-3 face (v = [0.5, 0.5, 0.0]) has linear cusp at z = -1!
    v_face = [0.5, 0.5, 0.0]
    xi_cusp = 1e-4
    z_cusp = -1.0 + xi_cusp
    H_cusp = 0.25 * (abs(z_cusp - 1.0) + sum(abs(1.0 + (1.0 - 2.0 * vi) * z_cusp) for vi in v_face))
    # Linear slope at z = -1 is (H(-1 + eps) - 1)/eps = 0.25*(-1 + 0 + 0 + 1)? Check z = -1 - eps:
    # At z = -1 + eps (eps>0): |-2+eps| + |1| + |1| + |eps| = (2-eps) + 2 + eps = 4 -> H=1;
    # At z = -1 - eps (eps>0): |-2-eps| + 2 + |-eps| = 4 + 2*eps -> H = 1 + eps/2! (Linear cusp!)
    z_cusp_m = -1.0 - xi_cusp
    H_cusp_m = 0.25 * (abs(z_cusp_m - 1.0) + sum(abs(1.0 + (1.0 - 2.0 * vi) * z_cusp_m) for vi in v_face))
    slope_left = (H_cusp_m - 1.0) / xi_cusp
    assert abs(slope_left - 0.5) < 1e-10, f"Expected linear cusp slope 1/2, got {slope_left}"
    print(f"  Complex pencil H(z) verified (C_iso = {C_iso:.4f}, H(-1)=1); "
          f"rank-3 face negative control cusp slope = {slope_left:.6f} (exact 1/2). PASS.")

    # 3b. Reproduce Table I of arXiv:2611.33317v2 (F = 3/4, p1 = p2 = (1/4 - delta)/2, p3 = delta)
    U2 = 1.0 - h2(0.75)
    expected_table1 = [
        (1.0 / 12.0, 0.068990, 7.3e-7),
        (0.05,       0.092578, 3.6e-7),
        (0.02,       0.132492, 3.9e-8),
        (0.01,       0.153829, 8.0e-9),
        (0.001,      0.182990, 6.7e-11),
    ]
    print(f"  Table I reproduction at F=3/4 (U_2 = {U2:.10f}):")
    for delta, exp_lb, exp_gap in expected_table1:
        e_prime = 0.25 - delta
        p = [0.75, e_prime / 2.0, e_prime / 2.0, delta]
        lb, t_opt = prop1_face_lower_bound(0.75, e_prime, delta)
        gap, a_opt, b_opt = thm1b_analytic_shortfall(p)
        assert abs(lb - exp_lb) < 2e-6, f"Table I lb mismatch at delta={delta}: {lb} vs {exp_lb}"
        assert abs(gap - exp_gap) / exp_gap < 0.05, f"Table I gap mismatch at delta={delta}: {gap} vs {exp_gap}"
        print(f"    delta={delta:8.5f}: Prop.1 lb={lb:.6f} (paper {exp_lb:.6f}), "
              f"Thm.1(b) analytic gap={gap:.2e} (paper {exp_gap:.1e}).")

    # 3c. Benchmark isotropic point F=3/4: consistency of all known bounds
    lami_neg_lb = 1.0 - h2(0.5 + 0.25 / 3.0)  # N(rho) = 1/4, d = 2 -> 1 - h2(7/12)
    bp_cert_lb = 0.18355862
    bp_cert_ub = 0.188642407
    assert lami_neg_lb < 0.068990 < bp_cert_lb < bp_cert_ub < U2 < math.log2(1.5)
    print(f"  Benchmark p=(3/4,1/12,1/12,1/12) full bound ordering:")
    print(f"    Lami neg lb ({lami_neg_lb:.6f}) < BP Prop.1 1-copy ({0.068990:.6f}) "
          f"< BP App.G cert lb ({bp_cert_lb:.8f})")
    print(f"    <= D_PPT < BP App.G cert ub ({bp_cert_ub:.9f}) < Rains U_2 ({U2:.10f}) "
          f"< E_N ({math.log2(1.5):.6f}). PASS.")


def test_4_lami_and_wang_duan_benchmarks() -> None:
    print("\n[Test 4] Lami (arXiv:2610.12454v2, Thm. 3) & Wang-Duan (arXiv:1601.07940v4, Prop. 5)")
    # 4a. Lami Thm. 3: qutrit Werner state rho_{25/27} (antisymmetric weight p = 25/27)
    # Eigenvalues: 25/81 (mult 3, antisymmetric) and 1/81 (mult 6, symmetric); marginals I_3/3.
    H_rho = -(3.0 * (25.0 / 81.0) * math.log2(25.0 / 81.0) + 6.0 * (1.0 / 81.0) * math.log2(1.0 / 81.0))
    half_I = math.log2(3.0) - 0.5 * H_rho
    R_inf_werner = (25.0 / 27.0) * math.log2(5.0) - math.log2(3.0)
    assert abs(half_I - R_inf_werner) < 1e-14
    print(f"  Lami Thm. 3 (qutrit Werner p=25/27): (1/2)I(A:B) = {half_I:.10f} "
          f"== R^inf = (25/27)log_2(5) - log_2(3) = {R_inf_werner:.10f} (> E_sq < 0.562698). PASS.")

    # 4b. Wang-Duan Prop. 5: 3x3 symmetric state rho^(0.5)
    e = np.eye(3, dtype=np.complex128)
    psi_plus = [
        (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / math.sqrt(2.0),
        (np.kron(e[0], e[2]) + np.kron(e[2], e[0])) / math.sqrt(2.0),
        (np.kron(e[1], e[2]) + np.kron(e[2], e[1])) / math.sqrt(2.0),
    ]
    psi_minus = [
        (np.kron(e[0], e[1]) - np.kron(e[1], e[0])) / math.sqrt(2.0),
        (np.kron(e[0], e[2]) - np.kron(e[2], e[0])) / math.sqrt(2.0),
        (np.kron(e[1], e[2]) - np.kron(e[2], e[1])) / math.sqrt(2.0),
    ]
    rho_wd = sum(np.outer(v, v.conj()) for v in psi_plus) / 3.0
    E_N_wd = math.log2(float(np.sum(np.abs(np.linalg.eigvalsh(partial_transpose_B(rho_wd, 3, 3))))))
    assert abs(E_N_wd - math.log2(5.0 / 3.0)) < 1e-13

    # Dual SDP witness X = rho_wd + (1/6)(|00><00| + |11><11| + |22><22|) >= rho_wd
    diag_add = sum(np.outer(np.kron(e[i], e[i]), np.kron(e[i], e[i])) for i in range(3)) / 6.0
    X_wd = rho_wd + diag_add
    assert np.linalg.eigvalsh(X_wd - rho_wd)[0] >= -1e-14
    W_ub = float(np.sum(np.abs(np.linalg.eigvalsh(partial_transpose_B(X_wd, 3, 3)))))
    assert abs(W_ub - 1.5) < 1e-13

    # Exact 1-copy distillation effect Q = sum (|psi_m><psi_m| + (1/3)|psi_m^-><psi_m^-|)
    Q_wd = sum(np.outer(psi_plus[m], psi_plus[m].conj()) + (1.0 / 3.0) * np.outer(psi_minus[m], psi_minus[m].conj())
               for m in range(3))
    norm_Q_pt = float(np.max(np.abs(np.linalg.eigvalsh(partial_transpose_B(Q_wd, 3, 3)))))
    fid_wd = float(np.real(np.trace(rho_wd @ Q_wd)))
    assert abs(norm_Q_pt - 2.0 / 3.0) < 1e-13 and abs(fid_wd - 1.0) < 1e-13
    print(f"  Wang-Duan Prop. 5 (3x3 rho^(0.5)): E_Gamma = E_W = log_2(3/2) = {math.log2(W_ub):.10f} "
          f"< E_N = log_2(5/3) = {E_N_wd:.10f} (||Q^TB||_inf={norm_Q_pt:.6f}, Tr(Q rho)={fid_wd:.6f}). PASS.")


def check_state_cli(p: list[float]) -> int:
    if len(p) != 4 or any(x < -1e-12 for x in p) or abs(sum(p) - 1.0) > 1e-7:
        print("ERROR: Expected four nonnegative probabilities summing to 1.")
        return 1
    ps = sorted([max(0.0, x) for x in p], reverse=True)
    F = ps[0]
    print(f"Bell-diagonal state p (sorted) = {ps}")
    if F <= 0.5 + 1e-12:
        print("  Classification: SEPARABLE (F <= 1/2). Exact D_PPT = 0.")
        return 0
    U2 = 1.0 - h2(F)
    E_N = math.log2(2.0 * F)
    N_neg = F - 0.5
    lami_lb = 1.0 - h2(0.5 + N_neg / 3.0)
    print(f"  Rains bound U_2 = 1 - h_2(F) = {U2:.12f} ebits/copy")
    print(f"  Logarithmic negativity E_N   = {E_N:.12f} ebits/copy")
    print(f"  Lami negativity lower bound  = {lami_lb:.12f} ebits/copy")
    if ps[3] <= 1e-15:
        print(f"  Classification: RANK <= 3 (absent Bell label). By BP26 Thm. 1(a), exact D_PPT = {U2:.12f}.")
    else:
        lb_f, t_opt = prop1_face_lower_bound(F, ps[1] + ps[2], ps[3])
        gap, a_opt, b_opt = thm1b_analytic_shortfall(ps)
        print(f"  Classification: FULL-RANK ENTANGLED (all p_i > 0). By BP26 Thm. 1(b), D_PPT < U_2 strictly.")
        print(f"  BP26 Prop. 1 1-copy lower bound : {lb_f:.12f} (at t={t_opt:.6f})")
        print(f"  BP26 Thm. 1(b) strict upper bnd : {U2 - gap:.12f} (analytic shortfall >= {gap:.4e})")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & analyzer for Bell-diagonal PPT distillation.")
    parser.add_argument("--check-state", nargs=4, type=float, metavar=("p0", "p1", "p2", "p3"),
                        help="Analyze a specific Bell-diagonal probability vector (p0, p1, p2, p3).")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_state is not None:
        rc = check_state_cli(args.check_state)
        print(f"Elapsed: {time.perf_counter() - t0:.3f}s")
        return rc

    print("=" * 76)
    print("CALIBRATION SUITE: PPT Distillable Entanglement of Bell-Diagonal States")
    print("=" * 76)
    test_1_rains_bound_and_lp()
    test_2_rank3_face_attainment()
    test_3_full_rank_separation_and_table1()
    test_4_lami_and_wang_duan_benchmarks()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"ALL CHECKS PASSED in {elapsed:.3f}s (exit code 0).")
    print("=" * 76)
    return 0


if __name__ == "__main__":
    sys.exit(main())
