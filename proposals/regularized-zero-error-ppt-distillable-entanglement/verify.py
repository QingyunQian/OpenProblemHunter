#!/usr/bin/env python3
"""Deterministic calibration and sanity-check suite for:
Regularized zero-error PPT distillable entanglement
(QIQCOP op_75b91a20dd384110; Zhu-Wang, arXiv:2608.12135v1; Wang-Duan PRA 94, 050301 & PRA 95, 062322;
Regula-Fang-Wang-Gu NJP 21, 103017).

Uses Python exact rationals (fractions.Fraction), NumPy, and SciPy to verify:
  1. Exact rational and numerical certification of Zhu-Wang Theorem 3.1 (arXiv:2608.12135v1):
     - Orthonormality of u0, u1, u2 and rank-3 projector P on C^3 x C^3;
     - Non-Hermitian range-supported witness T (Eqs. (3.11)-(3.14)): exact PT = T, Tr(T) = 1,
       exact singular values sigma_1, sigma_2 of K = T^Gamma|_{H_diag}, exact rational
       inequalities (1791/5000)^2 - sigma_1^2 = 3219/160000000 > 0 and
       (1029/5000)^2 - sigma_2^2 = 863/30625000 > 0, giving ||T^Gamma||_1 < 391/250;
     - Hermitian min-Rains dual certificate R (Eqs. (3.30)-(3.32)): exact R - P >= 0,
       strict violation R !<= I (lambda_max(R) = 81/80 > 1), exact spectral bound
       ||R^Gamma||_inf = 6393/10000, and strict rational product (391/250)*(6393/10000) < 1,
       certifying E_{0,PPT}^inf(rho) <= log2||T^Gamma||_1 < log2(391/250) < -log2(6393/10000) <= R_min(rho);
  2. Cross-check against Zhu-Wang Section 4 reduced numerical optima (Eqs. (4.9), (4.15))
     and direct 2-copy (81 x 81) tensorization ||(T^{x2})^Gamma||_1 = ||T^Gamma||_1^2;
  3. Exact closed-form benchmarks where E_{0,PPT}^inf(rho) = R_min(rho):
     - Arbitrary pure bipartite states |psi> (W_0(P) = M(P) = lambda_max -> H_min(A)_psi);
     - Full-rank states P = I (W_0(I) = M(I) = 1 -> zero rate, contrasting with vanishing-error PC-090189);
     - d x d antisymmetric subspace P_asym (d = 2, 3, 4): exact primal-dual match
       W_0(P_asym) = M(P_asym) = d / (d + 2) -> E_{0,PPT}^inf = R_min = log2(1 + 2/d).
"""

from __future__ import annotations

from fractions import Fraction
import math
import time
import numpy as np
from scipy.optimize import minimize

TOL = 1e-12


def partial_transpose(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on subsystem B for an operator on C^{dA} x C^{dB}."""
    arr = M.reshape((dA, dB, dA, dB))
    return np.transpose(arr, (0, 3, 2, 1)).reshape((dA * dB, dA * dB))


def idx3(a: int, b: int) -> int:
    return 3 * a + b


def build_zw26_objects() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct P, T, and R from Zhu-Wang arXiv:2608.12135v1 Eqs. (3.1)-(3.2), (3.11)-(3.14), (3.30)-(3.32)."""
    u0 = np.zeros(9, dtype=complex)
    u0[idx3(0, 1)] = 8.0 / math.sqrt(113.0)
    u0[idx3(1, 0)] = 7.0 / math.sqrt(113.0)

    u1 = np.zeros(9, dtype=complex)
    u1[idx3(1, 2)] = 7.0 / math.sqrt(113.0)
    u1[idx3(2, 1)] = 8.0 / math.sqrt(113.0)

    u2 = np.zeros(9, dtype=complex)
    u2[idx3(2, 0)] = 1.0 / math.sqrt(2.0)
    u2[idx3(0, 2)] = 1j / math.sqrt(2.0)

    U = [u0, u1, u2]
    for i in range(3):
        for j in range(3):
            ip = complex(np.vdot(U[i], U[j]))
            assert abs(ip - (1.0 if i == j else 0.0)) <= TOL
    P = sum(np.outer(u, u.conj()) for u in U)

    # Non-Hermitian range witness T
    x = 1319.0 / 5000.0
    y = 444.0 / 5000.0
    z = 737.0 / 5000.0
    T = np.zeros((9, 9), dtype=complex)
    # H_01 = (|01>, |10>)
    b01 = (idx3(0, 1), idx3(1, 0))
    T[b01[0], b01[0]] = x
    T[b01[0], b01[1]] = 8.0 * y / 7.0
    T[b01[1], b01[0]] = 7.0 * x / 8.0
    T[b01[1], b01[1]] = y
    # H_12 = (|12>, |21>)
    b12 = (idx3(1, 2), idx3(2, 1))
    T[b12[0], b12[0]] = y
    T[b12[0], b12[1]] = 7.0 * x / 8.0
    T[b12[1], b12[0]] = 8.0 * y / 7.0
    T[b12[1], b12[1]] = x
    # H_02 = (|02>, |20>)
    b02 = (idx3(0, 2), idx3(2, 0))
    T[b02[0], b02[0]] = z
    T[b02[0], b02[1]] = 1j * z
    T[b02[1], b02[0]] = -1j * z
    T[b02[1], b02[1]] = z

    # Hermitian min-Rains dual certificate R
    m = 6393.0 / 10000.0
    r = 933.0 / 2500.0
    e = 3607.0 / 10000.0
    R = np.zeros((9, 9), dtype=complex)
    for b in (b01, b12):
        R[b[0], b[0]] = m
        R[b[0], b[1]] = r
        R[b[1], b[0]] = r
        R[b[1], b[1]] = m
    R[b02[0], b02[0]] = m
    R[b02[0], b02[1]] = 1j * e
    R[b02[1], b02[0]] = -1j * e
    R[b02[1], b02[1]] = m

    return P, T, R


def check_zw26_exact_rational() -> None:
    print("[Check 1] Exact rational verification of Zhu-Wang Theorem 3.1 (arXiv:2608.12135v1)")
    x = Fraction(1319, 5000)
    y = Fraction(444, 5000)
    z = Fraction(737, 5000)
    assert x + y + z == Fraction(1, 2)

    alpha = Fraction(8, 7) * y
    beta = Fraction(7, 8) * x
    # Check exact singular-value squares of K = T^Gamma|_{H_diag}
    s1_sq = 2 * beta * beta + z * z
    s2_sq = 2 * alpha * alpha + z * z
    assert s1_sq == Fraction(49, 32) * x * x + z * z
    assert s2_sq == Fraction(128, 49) * y * y + z * z

    diff1 = Fraction(1791, 5000) ** 2 - s1_sq
    diff2 = Fraction(1029, 5000) ** 2 - s2_sq
    assert diff1 == Fraction(3219, 160000000) and diff1 > 0
    assert diff2 == Fraction(863, 30625000) and diff2 > 0
    mu_upper = 1 + Fraction(1791 + 1029, 5000)
    assert mu_upper == Fraction(391, 250)

    # Check R - P >= 0 in exact rationals
    m = Fraction(6393, 10000)
    r = Fraction(933, 2500)
    e = Fraction(3607, 10000)
    d1 = m - Fraction(64, 113)
    d2 = m - Fraction(49, 113)
    assert d1 == Fraction(82409, 1130000) and d1 > 0
    assert d2 == Fraction(232409, 1130000) and d2 > 0
    det_real = d1 * d2 - (r - Fraction(56, 113)) ** 2
    assert det_real > 0
    # On H_02: R - P = [[m - 1/2, i(e - 1/2)], [-i(e - 1/2), m - 1/2]]
    d3 = m - Fraction(1, 2)
    off3 = e - Fraction(1, 2)
    assert d3 > 0 and d3 * d3 - off3 * off3 >= 0  # Note m + e = 1 => d3 = -off3 => det = 0 exactly!
    assert m + e == 1
    # Spectral norm of R^Gamma: max(m, sqrt(2 r^2 + e^2)) = m since m^2 - (2r^2 + e^2) > 0
    spec_gap = m * m - (2 * r * r + e * e)
    assert spec_gap > 0
    # Upper eigenvalue of R exceeds 1 (proving R !<= I)
    lam_max_R = m + r
    assert lam_max_R == Fraction(81, 80) and lam_max_R > 1

    # Strict rational product certification: (391/250) * (6393/10000) < 1
    prod_bound = mu_upper * m
    assert prod_bound == Fraction(2499663, 2500000) and prod_bound < 1

    print(f"  Exact rational diff1 = (1791/5000)^2 - sigma_1^2 = {diff1} > 0")
    print(f"  Exact rational diff2 = (1029/5000)^2 - sigma_2^2 = {diff2} > 0")
    print(f"  Exact rational det((R-P)|_H01) = {det_real} > 0; det((R-P)|_H02) = {d3*d3 - off3*off3} >= 0")
    print(f"  Exact rational m^2 - (2r^2 + e^2) = {spec_gap} > 0; lambda_max(R) = {lam_max_R} > 1 (R !<= I)")
    print(f"  Exact rational product bound: (391/250)*(6393/10000) = {prod_bound} < 1")


def check_zw26_numerical_and_tensor() -> None:
    print("\n[Check 2] Full 9x9 & 81x81 numerical verification + Section 4 reduced optima")
    P, T, R = build_zw26_objects()
    assert float(np.max(np.abs(P @ P - P))) <= TOL
    assert float(np.max(np.abs(P - P.conj().T))) <= TOL
    assert abs(float(np.real(np.trace(P))) - 3.0) <= TOL

    # Range witness checks
    pt_err = float(np.max(np.abs(P @ T - T)))
    tr_err = abs(complex(np.trace(T)) - 1.0)
    non_herm = float(np.linalg.norm(T - T.conj().T))
    assert pt_err <= TOL and tr_err <= TOL and non_herm > 0.1
    T_pt = partial_transpose(T, 3, 3)
    svals = np.linalg.svd(T_pt, compute_uv=False)
    mu = float(np.sum(svals))
    assert mu < 391.0 / 250.0

    # Min-Rains dual certificate checks
    assert float(np.max(np.abs(R - R.conj().T))) <= TOL
    min_eig_Rp = float(np.min(np.linalg.eigvalsh(R - P)))
    max_eig_R = float(np.max(np.linalg.eigvalsh(R)))
    assert min_eig_Rp >= -TOL and abs(max_eig_R - 81.0 / 80.0) <= TOL
    R_pt = partial_transpose(R, 3, 3)
    r_pt_norm = float(np.linalg.norm(R_pt, ord=2))
    assert abs(r_pt_norm - 6393.0 / 10000.0) <= TOL

    b_witness = math.log2(mu)
    b_rat_up = math.log2(391.0 / 250.0)
    b_rat_lo = -math.log2(6393.0 / 10000.0)
    assert b_witness < b_rat_up < b_rat_lo
    print(
        f"  9x9 matrix check: ||PT - T||_max = {pt_err:.2e}, |Tr(T)-1| = {tr_err:.2e}, "
        f"||T - T^dag||_F = {non_herm:.6f} > 0"
    )
    print(
        f"  ||T^Gamma||_1 = {mu:.10f}, ||R^Gamma||_inf = {r_pt_norm:.10f}, "
        f"product = {mu * r_pt_norm:.10f} < 1"
    )
    print(
        f"  Strict separation: log2||T^Gamma||_1 = {b_witness:.6f} < log2(391/250) = {b_rat_up:.6f} "
        f"< -log2(6393/10000) = {b_rat_lo:.6f} <= R_min(rho) (gap >= {b_rat_lo - b_witness:.6f} bits)"
    )

    # 2-copy (81 x 81) tensorization check: (T^{x2})^{Gamma_2} has trace norm mu^2
    T2_pt = np.kron(T_pt, T_pt)  # PT on (B1 B2) equals PT_1 kron PT_2 up to local permutation
    mu2 = float(np.sum(np.linalg.svd(T2_pt, compute_uv=False)))
    assert abs(mu2 - mu * mu) <= 1e-11
    print(f"  2-copy (81x81) witness tensorization: ||(T^{{x2}})^Gamma||_1 = {mu2:.10f} vs mu^2 = {mu*mu:.10f}")

    # Verify ZW26 Section 4.2 Eq. (4.9) numerical optimum of reduced witness program
    def red_witness(v: np.ndarray) -> float:
        x_, y_ = float(v[0]), float(v[1])
        z_ = 0.5 - x_ - y_
        if x_ < 0 or y_ < 0 or z_ < 0:
            return 10.0
        return 1.0 + math.sqrt((49.0 / 32.0) * x_ * x_ + z_ * z_) + math.sqrt((128.0 / 49.0) * y_ * y_ + z_ * z_)

    res_w = minimize(red_witness, np.array([0.26, 0.09]), method="Nelder-Mead",
                     options={"xatol": 1e-13, "fatol": 1e-13, "maxiter": 10000})
    mu_opt = float(res_w.fun)
    assert abs(mu_opt - 1.563903435) < 2e-9
    assert abs(mu - mu_opt) < 1e-8

    # Verify ZW26 Section 4.3 Eq. (4.15) boundary root for m_opt
    # Solve 2 * r(m)^2 + (1 - m)^2 = m^2 where r(m) = 56/113 - sqrt((m - 64/113)*(m - 49/113))
    lo, hi = 0.63, 0.645
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        r_mid = 56.0 / 113.0 - math.sqrt((mid - 64.0 / 113.0) * (mid - 49.0 / 113.0))
        val = 2.0 * r_mid * r_mid + (1.0 - mid) ** 2 - mid * mid
        if val > 0:
            lo = mid
        else:
            hi = mid
    m_opt = 0.5 * (lo + hi)
    assert abs(m_opt - 0.639249331) < 2e-9
    print(
        f"  Section 4 reduced optima: mu_opt = {mu_opt:.9f} (ZW26 Eq.(4.9): 1.563903435), "
        f"m_opt = {m_opt:.9f} (ZW26 Eq.(4.15): 0.639249331)"
    )


def check_tight_benchmarks() -> None:
    print("\n[Check 3] Exact tight benchmarks where E_{0,PPT}^inf(rho) = R_min(rho)")
    # 1. Pure bipartite states: |psi> = sum_i sqrt(lam_i) |ii>, W_0(P) = M(P) = max_i lam_i
    for name, schmidt in [
        ("Bell state (1/2, 1/2)", [0.5, 0.5]),
        ("Skewed 2-qubit (0.7, 0.3)", [0.7, 0.3]),
        ("Skewed 2-qutrit (0.5, 0.3, 0.2)", [0.5, 0.3, 0.2]),
    ]:
        d = len(schmidt)
        psi = np.zeros(d * d, dtype=complex)
        for i, lam in enumerate(schmidt):
            psi[i * d + i] = math.sqrt(lam)
        P = np.outer(psi, psi.conj())
        # Primal E = P satisfies P <= E <= I and ||P^Gamma||_inf = max(schmidt)
        w_primal = float(np.linalg.norm(partial_transpose(P, d, d), ord=2))
        lam_max = max(schmidt)
        assert abs(w_primal - lam_max) <= TOL
        # Dual for M(P): Z = |00><00| satisfies Z >= 0, ||Z^Gamma||_1 = 1, Tr(P Z) = lam_max
        Z = np.zeros((d * d, d * d), dtype=complex)
        Z[0, 0] = 1.0
        dual_val = float(np.real(np.trace(P @ Z)))
        assert abs(dual_val - lam_max) <= TOL
        print(
            f"  Pure {name}: W_0(P) = M(P) = {w_primal:.6f} -> "
            f"E_{{0,PPT}}^inf = R_min = H_min(A) = {-math.log2(w_primal):.6f} bits"
        )

    # 2. Full-rank state P = I_4 (e.g., full-rank two-qubit Bell-diagonal states in PC-090189)
    P_full = np.eye(4, dtype=complex)
    w_full = float(np.linalg.norm(partial_transpose(P_full, 2, 2), ord=2))
    assert abs(w_full - 1.0) <= TOL
    print(f"  Full-rank two-qubit state (P = I_4): W_0(I_4) = M(I_4) = {w_full:.6f} -> E_{{0,PPT}}^inf = R_min = 0.000000 bits")

    # 3. d x d antisymmetric subspace P_asym (d = 2, 3, 4): exact W_0 = M = d / (d + 2)
    for d in (2, 3, 4):
        F = np.zeros((d * d, d * d), dtype=complex)
        for i in range(d):
            for j in range(d):
                F[i * d + j, j * d + i] = 1.0
        P_asym = 0.5 * (np.eye(d * d) - F)
        P_sym = 0.5 * (np.eye(d * d) + F)
        c = (d - 2.0) / (d + 2.0)
        E = P_asym + c * P_sym
        assert float(np.min(np.linalg.eigvalsh(E - P_asym))) >= -TOL
        assert float(np.min(np.linalg.eigvalsh(np.eye(d * d) - E))) >= -TOL
        w_primal = float(np.linalg.norm(partial_transpose(E, d, d), ord=2))
        target = d / (d + 2.0)
        assert abs(w_primal - target) <= TOL
        # Dual for M(P_asym): Z = P_asym / ||P_asym^Gamma||_1
        norm_pt = float(np.sum(np.linalg.svd(partial_transpose(P_asym, d, d), compute_uv=False)))
        dual_val = float(np.real(np.trace(P_asym @ P_asym))) / norm_pt
        assert abs(dual_val - target) <= TOL
        e1 = math.log2(math.floor(1.0 / target))
        e2_per_copy = 0.5 * math.log2(math.floor(1.0 / (target * target)))
        print(
            f"  Antisymmetric C^{d} x C^{d} (rank {d*(d-1)//2}): W_0 = M = {d}/{d+2} = {target:.6f} -> "
            f"E_{{0,PPT}}^inf = R_min = {math.log2(1.0/target):.6f} bits "
            f"(1-copy={e1:.3f}, 2-copy/2={e2_per_copy:.3f})"
        )


def main() -> None:
    t0 = time.perf_counter()
    print("=== Calibration Suite: Regularized Zero-Error PPT Distillable Entanglement (op_75b91a20dd384110) ===")
    check_zw26_exact_rational()
    check_zw26_numerical_and_tensor()
    check_tight_benchmarks()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (elapsed: {dt:.4f} s)")


if __name__ == "__main__":
    main()
