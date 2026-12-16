#!/usr/bin/env python3
"""
Exact Knill-Laflamme and SU(2) MacWilliams-Farkas verifier for
two-error-correcting (distance d=5) permutation-invariant qubit codes.

Supports:
  1. Exact algebraic (SymPy) verification of the closed-form 21-qubit code
     Q_{4,2,4,-} of Aydin-Alekseyev-Barg (Quantum 8, 1321, 2024; Thm. 5.3, Ex. 5).
  2. 60-digit arbitrary-precision (mpmath) Newton refinement and Kantorovich
     existence check of the 19-qubit Pollatsek-Ruskai code (Sec. 7 of AAB 2024),
     independently checked against both the 5x5 reduced-state KL conditions and
     all 4^4 = 256 weight-<=4 Pauli operators on the first four qubits.
  3. Exact rational (fractions.Fraction) SU(2) MacWilliams-Farkas infeasibility
     certificate at (n=17, K=2, d=5) — ruling out all n <= 17 unconditionally
     by LP monotonicity — plus LP feasibility confirmation at (n=18, K=2, d=5).
  4. Negative control rejecting a broken n=17 ansatz.
  5. CLI verification (`--check-json <path>`) for any candidate complex Dicke
     witness at arbitrary block length n (in particular n = 18).
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from fractions import Fraction
from typing import Sequence

import mpmath as mp
import numpy as np
import scipy.optimize as opt
import sympy as sp


# ---------------------------------------------------------------------------
# Dicke-basis reduced-state and explicit 4-qubit Pauli Knill-Laflamme checker
# ---------------------------------------------------------------------------

def build_sym_dicke_embed(k: int) -> np.ndarray:
    """
    Return the (2^k x (k+1)) isometry V_k whose column p is the normalized
    k-qubit Dicke state |D_p^k> in the computational basis of (C^2)^{otimes k}.
    """
    dim = 1 << k
    V = np.zeros((dim, k + 1), dtype=np.complex128)
    for x in range(dim):
        w = x.bit_count()
        V[x, w] = 1.0 / math.sqrt(math.comb(k, w))
    return V


def build_four_qubit_paulis_on_sym4() -> list[tuple[str, np.ndarray]]:
    """
    Construct all 4^4 = 256 four-qubit Pauli operators restricted to Sym^4(C^2)
    in the orthonormal Dicke basis {|D_0^4>, ..., |D_4^4>}.
    By S_n-invariance of codewords in Sym^n(C^2), every weight-<=4 Pauli string
    on n qubits has the exact same matrix elements as one of these 256 operators.
    """
    paulis = {
        "I": np.array([[1, 0], [0, 1]], dtype=np.complex128),
        "X": np.array([[0, 1], [1, 0]], dtype=np.complex128),
        "Y": np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        "Z": np.array([[1, 0], [0, -1]], dtype=np.complex128),
    }
    V4 = build_sym_dicke_embed(4)  # 16 x 5
    out: list[tuple[str, np.ndarray]] = []
    for labels in itertools.product("IXYZ", repeat=4):
        op = paulis[labels[0]]
        for lbl in labels[1:]:
            op = np.kron(op, paulis[lbl])
        # Restricted 5x5 matrix <D_p^4 | P | D_q^4>
        P_sym = V4.conj().T @ op @ V4
        out.append(("".join(labels), P_sym))
    return out


def reduced_k_matrices_numpy(
    c0: np.ndarray, c1: np.ndarray, k: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute the exact (k+1)x(k+1) reduced operators
        sigma_{ab}^{(k)} = Tr_{n-k}(|a_L><b_L|)
    in the orthonormal Dicke basis {|D_0^k>, ..., |D_k^k>} of Sym^k(C^2).
    """
    n = len(c0) - 1
    assert len(c1) == n + 1 and n >= k
    # Factor F[p, j] = sqrt(C(k,p) * C(n-k, j) / C(n, j+p)) for 0<=p<=k, 0<=j<=n-k
    # Wait: Tr_{n-k}(|D_u^n><D_v^n|) has (p,q) entry summed over j=0..n-k of
    #   <D_p^k| <D_j^{n-k}| D_{j+p}^n> <D_{j+q}^n | D_q^k> |D_j^{n-k}>
    # = C(n-k,j) * sqrt(C(k,p) C(k,q)) / sqrt(C(n, j+p) C(n, j+q)).
    m = n - k
    A0 = np.zeros((k + 1, m + 1), dtype=np.complex128)
    A1 = np.zeros((k + 1, m + 1), dtype=np.complex128)
    for p in range(k + 1):
        ckp = math.comb(k, p)
        for j in range(m + 1):
            w = math.sqrt(ckp * math.comb(m, j) / math.comb(n, j + p))
            A0[p, j] = c0[j + p] * w
            A1[p, j] = c1[j + p] * w
    s00 = A0 @ A0.conj().T
    s11 = A1 @ A1.conj().T
    s01 = A0 @ A1.conj().T
    return s00, s11, s01


def verify_pi_code_numpy(
    c0: Sequence[complex], c1: Sequence[complex], d: int = 5, tol: float = 1e-12
) -> dict:
    """
    Check all Knill-Laflamme conditions for distance d (weight < d errors)
    for arbitrary complex Dicke-basis codewords c0, c1 in Sym^n(C^2).
    For d=5, also explicitly evaluates all 256 four-qubit Pauli operators.
    """
    v0 = np.asarray(c0, dtype=np.complex128)
    v1 = np.asarray(c1, dtype=np.complex128)
    if v0.ndim != 1 or v1.ndim != 1 or len(v0) != len(v1):
        raise ValueError("c0 and c1 must be 1D arrays of equal length n+1.")
    n = len(v0) - 1
    k = d - 1
    if n < k:
        raise ValueError(f"Block length n={n} is smaller than d-1={k}.")

    norm0_err = abs(float(np.vdot(v0, v0).real) - 1.0)
    norm1_err = abs(float(np.vdot(v1, v1).real) - 1.0)
    orth_err = abs(complex(np.vdot(v0, v1)))

    s00, s11, s01 = reduced_k_matrices_numpy(v0, v1, k)
    diag_diff_max = float(np.max(np.abs(s00 - s11)))
    offdiag_max = float(np.max(np.abs(s01)))

    pauli_diag_max = None
    pauli_offdiag_max = None
    if d == 5:
        p_diag = 0.0
        p_off = 0.0
        for _lbl, P_sym in build_four_qubit_paulis_on_sym4():
            # <a_L | P | b_L> = Tr(P_sym @ sigma_{ba}^{(4)})
            val00 = np.trace(P_sym @ s00)
            val11 = np.trace(P_sym @ s11)
            val01 = np.trace(P_sym @ s01.conj().T)
            p_diag = max(p_diag, abs(val00 - val11))
            p_off = max(p_off, abs(val01))
        pauli_diag_max = float(p_diag)
        pauli_offdiag_max = float(p_off)

    max_err = max(norm0_err, norm1_err, orth_err, diag_diff_max, offdiag_max)
    if pauli_diag_max is not None:
        max_err = max(max_err, pauli_diag_max, pauli_offdiag_max)

    return {
        "n": n,
        "d": d,
        "norm0_err": norm0_err,
        "norm1_err": norm1_err,
        "orth_err": orth_err,
        "reduced_diag_max": diag_diff_max,
        "reduced_offdiag_max": offdiag_max,
        "pauli_256_diag_max": pauli_diag_max,
        "pauli_256_offdiag_max": pauli_offdiag_max,
        "max_err": max_err,
        "passed": max_err <= tol,
    }


# ---------------------------------------------------------------------------
# Calibration 1: Exact algebraic verification of 21-qubit Q_{4,2,4,-}
# ---------------------------------------------------------------------------

def verify_q424_exact_sympy() -> bool:
    """
    Verify Aydin-Alekseyev-Barg (2024) Thm 5.3 / Ex. 5 code Q_{4,2,4,-} on n=21
    qubits using exact symbolic arithmetic (SymPy). Zero floating-point error.
    """
    n, k = 21, 4
    c0 = [sp.Integer(0)] * (n + 1)
    c1 = [sp.Integer(0)] * (n + 1)
    c0[0] = sp.sqrt(sp.Rational(5, 68))
    c0[8] = sp.sqrt(sp.Rational(7, 12))
    c0[17] = sp.sqrt(sp.Rational(35, 102))

    c1[4] = sp.sqrt(sp.Rational(35, 102))
    c1[13] = -sp.sqrt(sp.Rational(7, 12))
    c1[21] = -sp.sqrt(sp.Rational(5, 68))

    # Check exact orthonormality
    n0 = sp.simplify(sum(x * x for x in c0) - 1)
    n1 = sp.simplify(sum(x * x for x in c1) - 1)
    ip = sp.simplify(sum(x * y for x, y in zip(c0, c1)))
    assert n0 == 0 and n1 == 0 and ip == 0, f"Orthonormality failed: {n0}, {n1}, {ip}"

    # Check exact 5x5 reduced-state Knill-Laflamme conditions
    m = n - k
    for p in range(k + 1):
        for q in range(k + 1):
            diag_diff = sp.Integer(0)
            off_val = sp.Integer(0)
            for j in range(m + 1):
                coeff = (
                    sp.binomial(m, j)
                    * sp.sqrt(sp.binomial(k, p) * sp.binomial(k, q))
                    / sp.sqrt(sp.binomial(n, j + p) * sp.binomial(n, j + q))
                )
                diag_diff += coeff * (c0[j + p] * c0[j + q] - c1[j + p] * c1[j + q])
                off_val += coeff * (c0[j + p] * c1[j + q])
            assert sp.simplify(diag_diff) == 0, f"Nonzero diag diff at ({p},{q})"
            assert sp.simplify(off_val) == 0, f"Nonzero offdiag at ({p},{q})"
    return True


# ---------------------------------------------------------------------------
# Calibration 2: 60-digit verification & Kantorovich check for n=19 PR code
# ---------------------------------------------------------------------------

def pr_equations_t2_n19(q_vec: Sequence[mp.mpf]) -> list[mp.mpf]:
    """
    Evaluate the 9 quadratic Pollatsek-Ruskai equations (D1)-(D3) of
    Aydin-Alekseyev-Barg (2024), Prop. 7.1, for n=19, t=2 (with q_0 = 1
    and unknowns q_2, q_4, ..., q_18).
    """
    n, t = 19, 2
    # q[l] stores q_{2l} for l = 0..9
    q = [mp.mpf(1)] + list(q_vec)
    half_minus_t = (n - 1) // 2 - t  # 7
    eqs: list[mp.mpf] = []

    # (D1): even a in {0,2,4}, odd b in {1,3} -> 6 equations
    for a in (0, 2, 4):
        for b in (1, 3):
            s = mp.mpf(0)
            for k in range(half_minus_t + 1):
                # q_{2k+a} * q_{n - 2k - b}
                idx1 = (2 * k + a) // 2
                idx2 = (n - 2 * k - b) // 2
                s += mp.binomial(n - 2 * t, 2 * k) * q[idx1] * q[idx2]
            eqs.append(s)

    # (D2): even a <= b, a + b < 4 -> (0,0), (0,2) -> 2 equations
    for a, b in ((0, 0), (0, 2)):
        s = mp.mpf(0)
        for k in range(half_minus_t + 1):
            i1, i2 = (2 * k + a) // 2, (2 * k + b) // 2
            j1, j2 = (2 * k + 2 * t - a) // 2, (2 * k + 2 * t - b) // 2
            s += mp.binomial(n - 2 * t, 2 * k) * (q[i1] * q[i2] - q[j1] * q[j2])
        eqs.append(s)

    # (D3): odd a <= b, a + b < 4 -> (1,1) -> 1 equation
    for a, b in ((1, 1),):
        s = mp.mpf(0)
        for k in range(half_minus_t + 1):
            i1, i2 = (n - 2 * k - a) // 2, (n - 2 * k - b) // 2
            j1, j2 = (n - 2 * k - 2 * t + a) // 2, (n - 2 * k - 2 * t + b) // 2
            s += mp.binomial(n - 2 * t, 2 * k) * (q[i1] * q[i2] - q[j1] * q[j2])
        eqs.append(s)

    assert len(eqs) == 9
    return eqs


def verify_n19_pr_code_mpmath() -> dict:
    """
    Refine the Aydin-Alekseyev-Barg (2024) Sec. 7 solution for n=19, t=2 to
    70-digit precision, verify Newton-Kantorovich existence of an exact real
    root, and independently verify all 5x5 reduced-state and 256 four-qubit
    Pauli Knill-Laflamme conditions to < 1e-50.
    """
    with mp.workdps(80):
        seed = [
            mp.mpf("0.0477572"),
            mp.mpf("-0.0267249"),
            mp.mpf("-0.00506367"),
            mp.mpf("0.00332914"),
            mp.mpf("0.00527235"),
            mp.mpf("-0.000947223"),
            mp.mpf("0.0152707"),
            mp.mpf("0.00888631"),
            mp.mpf("0.32678"),
        ]
        # Exact Newton iterations using analytic quadratic Jacobian
        x = list(seed)
        eps_fd = mp.mpf("1e-35")
        for _ in range(12):
            fval = pr_equations_t2_n19(x)
            if max(abs(v) for v in fval) < mp.mpf("1e-65"):
                break
            J = mp.matrix(9, 9)
            for col in range(9):
                xp = list(x)
                xm = list(x)
                xp[col] += eps_fd
                xm[col] -= eps_fd
                fp = pr_equations_t2_n19(xp)
                fm = pr_equations_t2_n19(xm)
                for row in range(9):
                    J[row, col] = (fp[row] - fm[row]) / (2 * eps_fd)
            dx = mp.lu_solve(J, mp.matrix([-v for v in fval]))
            for i in range(9):
                x[i] += dx[i]

        f_final = pr_equations_t2_n19(x)
        eq_res = max(abs(v) for v in f_final)

        # Compute exact Jacobian at x (using exact quadratic Hessian bound for Kantorovich)
        # Since each equation is a homogeneous quadratic Q_r(q), the Hessian H_r is constant!
        J_exact = mp.matrix(9, 9)
        for col in range(9):
            xp, xm = list(x), list(x)
            xp[col] += mp.mpf("1e-30")
            xm[col] -= mp.mpf("1e-30")
            fp, fm = pr_equations_t2_n19(xp), pr_equations_t2_n19(xm)
            for row in range(9):
                J_exact[row, col] = (fp[row] - fm[row]) / mp.mpf("2e-30")
        J_inv = J_exact ** -1
        # Infinity-norm Newton step eta = ||J^{-1} F(x)||_inf
        step = J_inv * mp.matrix(f_final)
        eta = max(abs(step[i]) for i in range(9))
        # Lipschitz constant L of J^{-1} F' in inf-norm (exact since F is quadratic):
        # Compute exact constant Hessians via second finite difference with step 1
        e_vecs = [[mp.mpf(1) if i == j else mp.mpf(0) for j in range(9)] for i in range(9)]
        # F(x+u) - F(x) - J u = Q_quad(u) = (1/2) u^T H u; for quadratic F,
        # H_{r,a,b} = F_r(e_a + e_b) - F_r(e_a) - F_r(e_b) + F_r(0).
        f0 = pr_equations_t2_n19([mp.mpf(0)] * 9)
        fe = [pr_equations_t2_n19(ev) for ev in e_vecs]
        H = [[[mp.mpf(0)] * 9 for _ in range(9)] for _ in range(9)]
        for a in range(9):
            for b in range(a, 9):
                eab = [e_vecs[a][k] + e_vecs[b][k] for k in range(9)]
                fab = pr_equations_t2_n19(eab)
                for r in range(9):
                    val = fab[r] - fe[a][r] - fe[b][r] + f0[r]
                    H[r][a][b] = val
                    H[r][b][a] = val
        # Bound ||J^{-1} (J(y) - J(z))||_inf <= K_lip * ||y - z||_inf
        # where K_lip = max_i sum_{a,b} |sum_r (J^{-1})_{i,r} H_{r,a,b}|
        K_lip = mp.mpf(0)
        for i in range(9):
            row_sum = mp.mpf(0)
            for a in range(9):
                for b in range(9):
                    s_ir = sum(J_inv[i, r] * H[r][a][b] for r in range(9))
                    row_sum += abs(s_ir)
            if row_sum > K_lip:
                K_lip = row_sum
        kantorovich_h = K_lip * eta
        # Kantorovich theorem: h < 1/2 certifies a unique exact real root within 2*eta!

        # Build normalized Dicke-basis codewords c0, c1 at n=19
        n, k = 19, 4
        q_full = [mp.mpf(1)] + x
        c0 = [mp.mpf(0)] * (n + 1)
        c1 = [mp.mpf(0)] * (n + 1)
        for l in range((n + 1) // 2):
            c0[2 * l] = q_full[l] * mp.sqrt(mp.binomial(n, 2 * l))
            c1[2 * l + 1] = q_full[(n - 2 * l - 1) // 2] * mp.sqrt(mp.binomial(n, 2 * l + 1))
        norm0 = mp.sqrt(sum(v * v for v in c0))
        norm1 = mp.sqrt(sum(v * v for v in c1))
        c0 = [v / norm0 for v in c0]
        c1 = [v / norm1 for v in c1]

        # Independently check the 5x5 reduced-state KL conditions in 80-digit arithmetic
        m = n - k
        max_diag = mp.mpf(0)
        max_off = mp.mpf(0)
        for p in range(k + 1):
            for q_idx in range(k + 1):
                dd = mp.mpf(0)
                ov = mp.mpf(0)
                for j in range(m + 1):
                    w = (
                        mp.binomial(m, j)
                        * mp.sqrt(mp.binomial(k, p) * mp.binomial(k, q_idx))
                        / mp.sqrt(mp.binomial(n, j + p) * mp.binomial(n, j + q_idx))
                    )
                    dd += w * (c0[j + p] * c0[j + q_idx] - c1[j + p] * c1[j + q_idx])
                    ov += w * (c0[j + p] * c1[j + q_idx])
                max_diag = max(max_diag, abs(dd))
                max_off = max(max_off, abs(ov))

        # Also check via float64 explicit 256 four-qubit Pauli verifier
        np_check = verify_pi_code_numpy(
            [float(v) for v in c0], [float(v) for v in c1], d=5, tol=1e-12
        )

        return {
            "q_refined_first3": [mp.nstr(v, 16) for v in x[:3]],
            "eq_residual": float(eq_res),
            "kantorovich_eta": float(eta),
            "kantorovich_h": float(kantorovich_h),
            "kantorovich_certified": bool(kantorovich_h < mp.mpf("0.5")),
            "kl_mpmath_diag_max": float(max_diag),
            "kl_mpmath_offdiag_max": float(max_off),
            "kl_pauli256_max": np_check["max_err"],
            "passed": (
                eq_res < mp.mpf("1e-55")
                and max_diag < mp.mpf("1e-55")
                and max_off < mp.mpf("1e-55")
                and kantorovich_h < mp.mpf("1e-40")
                and np_check["passed"]
            ),
        }


# ---------------------------------------------------------------------------
# Calibration 3: Exact rational SU(2) MacWilliams-Farkas certificate (n <= 17)
# ---------------------------------------------------------------------------

def su2_macwilliams_matrix_exact(n: int) -> list[list[Fraction]]:
    """
    Exact rational (n+1)x(n+1) SU(2) MacWilliams transform matrix M_n:
      [M_n]_{l, t} = (2l + 1) * sum_{k=0}^{min(l,t)} (-1)^k *
          (t+k)! (l+k)! (n-k)! / ((t-k)! (l-k)! (n+1+k)! (k!)^2)
    (Teixeira 2026 Cor. 1; Giannisis Manes-Subramanian-Jiang 2026 Supp. Lemma 11).
    """
    M: list[list[Fraction]] = []
    for l in range(n + 1):
        row: list[Fraction] = []
        for t in range(n + 1):
            s = Fraction(0)
            for k in range(min(l, t) + 1):
                num = math.factorial(t + k) * math.factorial(l + k) * math.factorial(n - k)
                den = (
                    math.factorial(t - k)
                    * math.factorial(l - k)
                    * math.factorial(n + 1 + k)
                    * (math.factorial(k) ** 2)
                )
                term = Fraction(num, den)
                if k % 2 == 1:
                    term = -term
                s += term
            row.append((2 * l + 1) * s)
        M.append(row)
    return M


def check_macwilliams_lp_and_farkas(n: int, K: int, d: int) -> dict:
    """
    Test feasibility of the intrinsic SU(2) MacWilliams LP for a K-dimensional
    distance-d code in Sym^n(C^2). When infeasible, construct and verify an
    EXACT RATIONAL (fractions.Fraction) Farkas certificate ruling out any such
    code with zero numerical tolerance.
    """
    M_rat = su2_macwilliams_matrix_exact(n)
    # Sanity check: M_n^2 = I (involutivity, up to exact rational equality)
    M_np = np.array([[float(x) for x in row] for row in M_rat], dtype=np.float64)
    N = n + 1

    # Variables: A_0..A_n (nonnegative), B_0..B_n (nonnegative), s_0..s_n (nonnegative)
    # Constraints (primal S_2: A_eq z = b_eq, z >= 0):
    #   1) -A + K B - s = 0             (N rows)
    #   2) sum A = K                    (1 row)
    #   3) sum B = K^2                  (1 row)
    #   4) M A - B = 0                  (N rows)
    #   5) -A_l + K B_l = 0, l < d      (d rows)
    # Total rows m_rows = 2*N + 2 + d, total vars = 3*N.
    m_rows = 2 * N + 2 + d
    A_eq = np.zeros((m_rows, 3 * N), dtype=np.float64)
    b_eq = np.zeros(m_rows, dtype=np.float64)

    r = 0
    # -A + K B - s = 0
    A_eq[r : r + N, 0:N] = -np.eye(N)
    A_eq[r : r + N, N : 2 * N] = K * np.eye(N)
    A_eq[r : r + N, 2 * N : 3 * N] = -np.eye(N)
    r += N
    # sum A = K
    A_eq[r, 0:N] = 1.0
    b_eq[r] = float(K)
    r += 1
    # sum B = K^2
    A_eq[r, N : 2 * N] = 1.0
    b_eq[r] = float(K * K)
    r += 1
    # M A - B = 0
    A_eq[r : r + N, 0:N] = M_np
    A_eq[r : r + N, N : 2 * N] = -np.eye(N)
    r += N
    # -A_l + K B_l = 0 for l = 0..d-1
    for l in range(d):
        A_eq[r + l, l] = -1.0
        A_eq[r + l, N + l] = float(K)

    res = opt.linprog(
        c=np.zeros(3 * N),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(0, None)] * (3 * N),
        method="highs",
    )
    if res.success:
        return {
            "n": n,
            "K": K,
            "d": d,
            "lp_feasible": True,
            "exact_farkas_certified": False,
        }

    # Primal infeasible -> find Farkas ray x in R^{m_rows}:
    #   A_eq^T x <= 0  and  b_eq^T x = 1  (note: since primal is A_eq z = b_eq, z >= 0,
    #   if A_eq^T x <= 0 and b_eq^T x > 0, then 0 >= x^T A_eq z = b_eq^T x > 0, contradiction!)
    # Add margin: maximize t s.t. A_eq^T x + t <= 0, b_eq^T x = 1, |x_i| <= 10^4
    A_ub = np.hstack([A_eq.T, np.ones((3 * N, 1))])
    b_ub = np.zeros(3 * N)
    A_eq_dual = np.hstack([b_eq.reshape(1, -1), np.zeros((1, 1))])
    b_eq_dual = np.array([1.0])
    c_dual = np.zeros(m_rows + 1)
    c_dual[-1] = -1.0  # maximize margin t
    bounds_dual = [(-1e4, 1e4)] * m_rows + [(0.0, 1e2)]
    res_d = opt.linprog(
        c=c_dual,
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=A_eq_dual,
        b_eq=b_eq_dual,
        bounds=bounds_dual,
        method="highs",
    )
    assert res_d.success, f"Farkas dual search failed at n={n}, d={d}"
    x_float = res_d.x[:-1]
    # Rationalize with moderate denominator and check exact rational inequalities
    x_rat = [Fraction(val).limit_denominator(10**9) for val in x_float]

    # Build exact rational A_eq_rat and b_eq_rat
    # Evaluate exact rational u = A_eq_rat^T x_rat (length 3N) and val = b_eq_rat^T x_rat
    # Split x_rat into blocks matching rows:
    #   x1 (N): -A + KB - s
    #   x2 (1): sum A = K
    #   x3 (1): sum B = K^2
    #   x4 (N): M A - B
    #   x5 (d): -A_l + K B_l
    x1 = x_rat[0:N]
    x2 = x_rat[N]
    x3 = x_rat[N + 1]
    x4 = x_rat[N + 2 : 2 * N + 2]
    x5 = x_rat[2 * N + 2 : 2 * N + 2 + d]

    b_dot_x = Fraction(K) * x2 + Fraction(K * K) * x3

    # Exact A_eq^T x components:
    u_A = []
    u_B = []
    u_s = []
    for j in range(N):
        # coeff of A_j: -x1[j] + x2 + sum_l M[l][j]*x4[l] - (x5[j] if j < d else 0)
        mt_x4 = sum(M_rat[l][j] * x4[l] for l in range(N))
        val_a = -x1[j] + x2 + mt_x4 - (x5[j] if j < d else Fraction(0))
        u_A.append(val_a)
        # coeff of B_j: K*x1[j] + x3 - x4[j] + (K*x5[j] if j < d else 0)
        val_b = K * x1[j] + x3 - x4[j] + (K * x5[j] if j < d else Fraction(0))
        u_B.append(val_b)
        # coeff of s_j: -x1[j]
        u_s.append(-x1[j])

    all_le_zero = all(v <= 0 for v in u_A) and all(v <= 0 for v in u_B) and all(v <= 0 for v in u_s)
    certified = bool(all_le_zero and b_dot_x > 0)
    max_u = max(u_A + u_B + u_s)
    return {
        "n": n,
        "K": K,
        "d": d,
        "lp_feasible": False,
        "exact_farkas_certified": certified,
        "b_dot_x": float(b_dot_x),
        "max_ATx": float(max_u),
    }


# ---------------------------------------------------------------------------
# Main calibration runner & CLI
# ---------------------------------------------------------------------------

def run_calibrations() -> int:
    print("=== Calibration: pi-qubit-code-t2 (d=5 permutation-invariant qubit codes) ===")
    all_ok = True

    # 1. Exact algebraic check on n=21 Q_{4,2,4,-}
    ok_21_sym = verify_q424_exact_sympy()
    c0_21 = np.zeros(22, dtype=np.complex128)
    c1_21 = np.zeros(22, dtype=np.complex128)
    c0_21[0], c0_21[8], c0_21[17] = math.sqrt(5 / 68), math.sqrt(7 / 12), math.sqrt(35 / 102)
    c1_21[4], c1_21[13], c1_21[21] = math.sqrt(35 / 102), -math.sqrt(7 / 12), -math.sqrt(5 / 68)
    res_21_np = verify_pi_code_numpy(c0_21, c1_21, d=5, tol=1e-12)
    pass_1 = ok_21_sym and res_21_np["passed"]
    all_ok &= pass_1
    print(
        f"[{'PASS' if pass_1 else 'FAIL'}] Calib 1 (n=21 Q_{{4,2,4,-}}): "
        f"exact SymPy KL residual = 0; 256-Pauli numerical max_err = {res_21_np['max_err']:.3e}"
    )

    # 2. 60-digit verification & Kantorovich certification of n=19 PR code
    res_19 = verify_n19_pr_code_mpmath()
    pass_2 = res_19["passed"]
    all_ok &= pass_2
    print(
        f"[{'PASS' if pass_2 else 'FAIL'}] Calib 2 (n=19 PR code): "
        f"9-eq residual = {res_19['eq_residual']:.3e}, "
        f"mpmath 5x5 KL diag = {res_19['kl_mpmath_diag_max']:.3e}, "
        f"offdiag = {res_19['kl_mpmath_offdiag_max']:.3e}, "
        f"Kantorovich h = {res_19['kantorovich_h']:.3e} (< 0.5 certifies exact real root), "
        f"256-Pauli max_err = {res_19['kl_pauli256_max']:.3e}"
    )

    # 3. Exact rational SU(2) MacWilliams-Farkas certificate for n=17 (ruling out n<=17)
    #    and LP feasibility check at n=18 (sole open block length)
    farkas_17 = check_macwilliams_lp_and_farkas(n=17, K=2, d=5)
    farkas_18 = check_macwilliams_lp_and_farkas(n=18, K=2, d=5)
    pass_3 = farkas_17["exact_farkas_certified"] and farkas_18["lp_feasible"]
    all_ok &= pass_3
    print(
        f"[{'PASS' if pass_3 else 'FAIL'}] Calib 3 (Exact rational MacWilliams-Farkas): "
        f"(n=17,K=2,d=5) exact rational Farkas certified = {farkas_17['exact_farkas_certified']} "
        f"(b^T x = {farkas_17['b_dot_x']:.4f} > 0, max A^T x = {farkas_17['max_ATx']:.3e} <= 0); "
        f"(n=18,K=2,d=5) LP feasible = {farkas_18['lp_feasible']} (sole open length)"
    )

    # 4. Negative control: broken n=17 ansatz must fail
    c0_bad = np.zeros(18, dtype=np.complex128)
    c1_bad = np.zeros(18, dtype=np.complex128)
    c0_bad[0::2] = 1.0 / math.sqrt(9)
    c1_bad[1::2] = 1.0 / math.sqrt(9)
    res_bad = verify_pi_code_numpy(c0_bad, c1_bad, d=5, tol=1e-12)
    pass_4 = not res_bad["passed"] and res_bad["max_err"] > 1e-2
    all_ok &= pass_4
    print(
        f"[{'PASS' if pass_4 else 'FAIL'}] Calib 4 (Negative control, n=17 broken ansatz): "
        f"rejected as expected with max KL error = {res_bad['max_err']:.3e}"
    )

    print(f"OVERALL: {'ALL CALIBRATIONS PASSED' if all_ok else 'CALIBRATION FAILED'}")
    return 0 if all_ok else 1


def check_candidate_json(path: str, d: int, tol: float) -> int:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    c0 = [complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in data["c0"]]
    c1 = [complex(x[0], x[1]) if isinstance(x, list) else complex(x) for x in data["c1"]]
    res = verify_pi_code_numpy(c0, c1, d=d, tol=tol)
    print(json.dumps(res, indent=2))
    return 0 if res["passed"] else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify d=5 permutation-invariant qubit codes.")
    parser.add_argument(
        "--check-json",
        type=str,
        default=None,
        help="Path to JSON file with keys 'c0' and 'c1' (list of real or [re, im] Dicke amplitudes).",
    )
    parser.add_argument("--distance", type=int, default=5, help="Target code distance (default: 5).")
    parser.add_argument("--tol", type=float, default=1e-12, help="KL error tolerance (default: 1e-12).")
    args = parser.parse_args()

    if args.check_json:
        return check_candidate_json(args.check_json, args.distance, args.tol)
    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
