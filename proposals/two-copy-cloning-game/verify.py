#!/usr/bin/env python3
"""
Numerical strategy evaluator and exact lower-bound calibrations for the two-copy quantum cloning
game QCG_2^{x 2} (Colisson Palais-Escola-Farras-Speelman 2024/2025;
Naig-Fenner 2026, arXiv:2608.00930v1).

Calibrations:
  1. Single-copy game QCG_2: exact symbolic proof that omega*(QCG_2) = 3/4,
     attained by |varphi> = (|Phi^+>_{RA}|0>_B + |Phi^+>_{RB}|0>_A)/sqrt(3),
     and exact comparison with the prior parallel-repetition base cos^2(pi/8).
  2. Two-copy challenge-independent optimum: exact verification of 9/16
     (Naig-Fenner Prop. 4.5).
  3. Naig-Fenner Theorem 4.1 counterexample to strong parallel repetition:
     exact symbolic verification of K w = (5 + sqrt(17)) w, numerical general
     strategy evaluator matching (5 + sqrt(17))/16 ~ 0.5701941016, and numerical
     block Gram matrix check verifying ||M_{x,y}|| <= (N_2)_{x,y}.
  4. Naig-Fenner Corollary 5.1 & Proposition 3.2: exact symbolic eigenvalues
     of the cap matrix N_2 giving upper bound (11 + sqrt(65))/32 ~ 0.5956955546,
     plus exact tightness of ||M_{01,10}|| = 1/2 (loop) and ||M_{11,00}|| = 1/4 (chain).
  5. Negative control: invalid (non-unitary) local response is cleanly rejected.
"""

from __future__ import annotations

import argparse
import math
import sys
from typing import Dict

import numpy as np
import sympy as sp


# ---------------------------------------------------------------------------
# Basic operators in computational basis
# ---------------------------------------------------------------------------

PHI_PLUS = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
PHI_PLUS_PROJ = np.outer(PHI_PLUS, PHI_PLUS.conj())
I2 = np.eye(2, dtype=np.complex128)


def embed_two_qubit_op_on_6qubits(op2: np.ndarray, q1: int, q2: int) -> np.ndarray:
    """
    Embed a 4x4 operator acting on qubits (q1, q2) inside a 6-qubit space
    with qubits ordered (0:R1, 1:R2, 2:A1, 3:A2, 4:B1, 5:B2).
    """
    dim = 64
    out = np.zeros((dim, dim), dtype=np.complex128)
    for bra in range(dim):
        b1 = (bra >> (5 - q1)) & 1
        b2 = (bra >> (5 - q2)) & 1
        row2 = (b1 << 1) | b2
        rest_bra = bra & ~((1 << (5 - q1)) | (1 << (5 - q2)))
        for k1 in (0, 1):
            for k2 in (0, 1):
                col2 = (k1 << 1) | k2
                val = op2[row2, col2]
                if val != 0.0:
                    ket = rest_bra | (k1 << (5 - q1)) | (k2 << (5 - q2))
                    out[bra, ket] += val
    return out


def build_two_copy_projectors_6qubit() -> Dict[str, np.ndarray]:
    """
    Return the four 64x64 acceptance projectors Pi_x for x in {00, 01, 10, 11}
    on qubits (R1, R2, A1, A2, B1, B2).
    """
    # x_j = 0 -> test (R_j, A_j); x_j = 1 -> test (R_j, B_j)
    # indices: R1=0, R2=1, A1=2, A2=3, B1=4, B2=5
    P_R1A1 = embed_two_qubit_op_on_6qubits(PHI_PLUS_PROJ, 0, 2)
    P_R1B1 = embed_two_qubit_op_on_6qubits(PHI_PLUS_PROJ, 0, 4)
    P_R2A2 = embed_two_qubit_op_on_6qubits(PHI_PLUS_PROJ, 1, 3)
    P_R2B2 = embed_two_qubit_op_on_6qubits(PHI_PLUS_PROJ, 1, 5)
    return {
        "00": P_R1A1 @ P_R2A2,
        "01": P_R1A1 @ P_R2B2,
        "10": P_R1B1 @ P_R2A2,
        "11": P_R1B1 @ P_R2B2,
    }


def build_two_copy_coisometries_6qubit() -> Dict[str, np.ndarray]:
    """
    Return the four 4x64 coisometries C_x = <Phi_x| otimes I_rest for
    x in {00, 01, 10, 11} on qubits (R1, R2, A1, A2, B1, B2), satisfying
    C_x^dag C_x = Pi_x and C_x C_x^dag = I_4.
    """
    # For each x, identify tested pairs (r1, q1), (r2, q2) and remaining two qubits (u1, u2)
    configs = {
        "00": ((0, 2), (1, 3), (4, 5)),  # remaining B1, B2
        "01": ((0, 2), (1, 5), (3, 4)),  # remaining A2, B1
        "10": ((0, 4), (1, 3), (2, 5)),  # remaining A1, B2
        "11": ((0, 4), (1, 5), (2, 3)),  # remaining A1, A2
    }
    coisoms: Dict[str, np.ndarray] = {}
    for x, ((r1, q1), (r2, q2), (u1, u2)) in configs.items():
        C = np.zeros((4, 64), dtype=np.complex128)
        for ket in range(64):
            bit_r1 = (ket >> (5 - r1)) & 1
            bit_q1 = (ket >> (5 - q1)) & 1
            bit_r2 = (ket >> (5 - r2)) & 1
            bit_q2 = (ket >> (5 - q2)) & 1
            if bit_r1 == bit_q1 and bit_r2 == bit_q2:
                bu1 = (ket >> (5 - u1)) & 1
                bu2 = (ket >> (5 - u2)) & 1
                row = (bu1 << 1) | bu2
                C[row, ket] = 0.5  # (1/sqrt(2))^2
        coisoms[x] = C
    return coisoms


# ---------------------------------------------------------------------------
# General finite-dimensional 2-copy cloning strategy evaluator
# ---------------------------------------------------------------------------

def evaluate_two_copy_unitary_strategy(
    U_map: Dict[str, np.ndarray],
    V_map: Dict[str, np.ndarray],
    psi: np.ndarray | None = None,
    rho: np.ndarray | None = None,
    dim_EA: int = 1,
    dim_EB: int = 1,
    tol: float = 1e-10,
) -> dict:
    """
    Evaluate any finite-dimensional unitary strategy for QCG_2^{x 2}.
    Hilbert-space tensor ordering:
        R (dim 4: R1, R2) (x) A_full (dim 4*dim_EA: A1, A2, E_A) (x) B_full (dim 4*dim_EB: B1, B2, E_B).
    - Checks unitarity of U^x (4*dim_EA x 4*dim_EA) and V^x (4*dim_EB x 4*dim_EB).
    - If psi or rho is supplied, checks validity and computes numerical average winning prob.
    - Computes optimal initial-state value lambda_max(sum_x S_x^dag Pi_x S_x) / 4.
    - When dim_EA = dim_EB = 1, also constructs the numerical 16x16 block Gram matrix
      [M_{x,y}] and checks ||M_{x,y}|| <= (N_2)_{x,y} for all x, y.
    """
    if dim_EA < 1 or dim_EB < 1 or (psi is not None and rho is not None):
        raise ValueError("Need positive dimensions and at most one state.")
    for a in [*U_map.values(),*V_map.values(),psi,rho]:
        if a is not None and not np.isfinite(a).all():
            raise ValueError("Nonfinite strategy input.")
    challenges = ("00", "01", "10", "11")
    dA = 4 * dim_EA
    dB = 4 * dim_EB
    d_total = 4 * dA * dB

    # Validate unitaries
    max_unitary_err = 0.0
    for x in challenges:
        Ux = np.asarray(U_map[x], dtype=np.complex128)
        Vx = np.asarray(V_map[x], dtype=np.complex128)
        if Ux.shape != (dA, dA) or Vx.shape != (dB, dB):
            raise ValueError(f"Unitary shape mismatch for challenge {x}.")
        err_u = float(np.linalg.norm(Ux.conj().T @ Ux - np.eye(dA), ord=2))
        err_v = float(np.linalg.norm(Vx.conj().T @ Vx - np.eye(dB), ord=2))
        max_unitary_err = max(max_unitary_err, err_u, err_v)
    if max_unitary_err > tol:
        raise ValueError(f"Invalid non-unitary response operator: max error = {max_unitary_err:.3e}")

    # Build Pi_x on R (x) A1A2 (x) E_A (x) B1B2 (x) E_B via index permutation from (R1,R2,A1,A2,B1,B2,EA,EB)
    Pi_6 = build_two_copy_projectors_6qubit()
    I_R = np.eye(4, dtype=np.complex128)
    I_EA = np.eye(dim_EA, dtype=np.complex128)
    I_EB = np.eye(dim_EB, dtype=np.complex128)

    def embed_pi(P6: np.ndarray) -> np.ndarray:
        if dim_EA == 1 and dim_EB == 1:
            return P6
        # Reshape P6 to (4, 4, 4, 4, 4, 4) for (R, A12, B12; R', A12', B12')
        # Tensor with I_EA (dim_EA, dim_EA) and I_EB (dim_EB, dim_EB)
        # Reorder to (R, A12, EA, B12, EB; R', A12', EA', B12', EB')
        t = P6.reshape(4, 4, 4, 4, 4, 4)
        # Build via einsum: t_{r,a,b, r',a',b'} * delta_{ea,ea'} * delta_{eb,eb'}
        full = np.einsum("rabxyz,cd,ef->racbexydzf", t, I_EA, I_EB, optimize=True)
        return full.reshape(d_total, d_total)

    H = np.zeros((d_total, d_total), dtype=np.complex128)
    Sx_map: Dict[str, np.ndarray] = {}
    Pix_map: Dict[str, np.ndarray] = {}
    for x in challenges:
        Ux = np.asarray(U_map[x], dtype=np.complex128)
        Vx = np.asarray(V_map[x], dtype=np.complex128)
        Sx = np.kron(np.kron(I_R, Ux), Vx)
        Pix = embed_pi(Pi_6[x])
        Sx_map[x] = Sx
        Pix_map[x] = Pix
        H += Sx.conj().T @ Pix @ Sx

    H = 0.5 * (H + H.conj().T)
    evals = np.linalg.eigvalsh(H)
    opt_val = float(evals[-1] / 4.0)

    state_val = None
    per_x_probs = None
    if psi is not None:
        v = np.asarray(psi, dtype=np.complex128).reshape(-1)
        if v.shape != (d_total,):
            raise ValueError(f"State vector shape {v.shape} != ({d_total},).")
        norm_err = abs(float(np.vdot(v, v).real) - 1.0)
        if norm_err > tol:
            raise ValueError(f"State vector not normalized: |norm^2 - 1| = {norm_err:.3e}")
        per_x_probs = {}
        for x in challenges:
            sv = Sx_map[x] @ v
            per_x_probs[x] = float(np.vdot(sv, Pix_map[x] @ sv).real)
        state_val = float(sum(per_x_probs.values()) / 4.0)
    elif rho is not None:
        R = np.asarray(rho, dtype=np.complex128)
        if R.shape != (d_total, d_total):
            raise ValueError(f"Density matrix shape mismatch.")
        if np.linalg.norm(R - R.conj().T) > tol or abs(np.trace(R) - 1.0) > tol:
            raise ValueError("Density matrix not Hermitian trace-1.")
        if np.min(np.linalg.eigvalsh(0.5 * (R + R.conj().T))) < -tol:
            raise ValueError("Density matrix not positive semidefinite.")
        per_x_probs = {}
        for x in challenges:
            SrS = Sx_map[x] @ R @ Sx_map[x].conj().T
            per_x_probs[x] = float(np.trace(Pix_map[x] @ SrS).real)
        state_val = float(sum(per_x_probs.values()) / 4.0)

    gram_val = None
    cap_ok = None
    if dim_EA == 1 and dim_EB == 1:
        C_map = build_two_copy_coisometries_6qubit()
        A_map = {x: C_map[x] @ Sx_map[x] for x in challenges}
        N2 = np.array(
            [
                [1.0, 0.5, 0.5, 0.25],
                [0.5, 1.0, 0.5, 0.5],
                [0.5, 0.5, 1.0, 0.5],
                [0.25, 0.5, 0.5, 1.0],
            ]
        )
        G_blocks = np.zeros((16, 16), dtype=np.complex128)
        cap_ok = True
        for i, x in enumerate(challenges):
            for j, y in enumerate(challenges):
                Mxy = A_map[x] @ A_map[y].conj().T
                G_blocks[4 * i : 4 * (i + 1), 4 * j : 4 * (j + 1)] = Mxy
                nrm = float(np.linalg.norm(Mxy, ord=2))
                if nrm > N2[i, j] + 1e-12:
                    cap_ok = False
        gram_val = float(np.linalg.norm(G_blocks, ord=2) / 4.0)

    return {
        "max_unitary_err": max_unitary_err,
        "optimal_value_for_responses": opt_val,
        "state_value": state_val,
        "per_challenge_probs": per_x_probs,
        "gram_value": gram_val,
        "all_caps_satisfied": cap_ok,
    }


# ---------------------------------------------------------------------------
# Calibration 1: Exact single-copy value omega*(QCG_2) = 3/4
# ---------------------------------------------------------------------------

def verify_single_copy_exact() -> dict:
    """
    Exact SymPy verification of the single-copy two-player cloning game QCG_2:
      - Exact operator norm ||(Gamma^A + Gamma^B)/2|| = 3/4.
      - Explicit pure state |varphi> attains 3/4.
      - Exact cap matrix N_1 = [[1, 1/2], [1/2, 1]] has ||N_1||/2 = 3/4.
      - Contrast with prior parallel-repetition upper-bound base cos^2(pi/8) = (2+sqrt(2))/4.
    """
    # 3 qubits (R, A, B), dim = 8
    phi_p = sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2)
    P_phi = phi_p * phi_p.H  # 4x4

    def embed_3q(P4: sp.Matrix, q1: int, q2: int) -> sp.Matrix:
        M = sp.zeros(8, 8)
        for bra in range(8):
            b1 = (bra >> (2 - q1)) & 1
            b2 = (bra >> (2 - q2)) & 1
            rest = bra & ~((1 << (2 - q1)) | (1 << (2 - q2)))
            for k1 in (0, 1):
                for k2 in (0, 1):
                    v = P4[(b1 << 1) | b2, (k1 << 1) | k2]
                    if v != 0:
                        ket = rest | (k1 << (2 - q1)) | (k2 << (2 - q2))
                        M[bra, ket] += v
        return M

    GA = embed_3q(P_phi, 0, 1)
    GB = embed_3q(P_phi, 0, 2)
    H1 = sp.Rational(1, 2) * (GA + GB)
    evals = H1.eigenvals()
    lam_max = max(evals.keys())

    # Optimal state |varphi> = (|Phi^+>_{RA}|0>_B + |Phi^+>_{RB}|0>_A) / sqrt(3)
    # Basis ordering (R, A, B):
    # |Phi^+>_{RA}|0>_B = (|000> + |110>)/sqrt(2)
    # |Phi^+>_{RB}|0>_A = (|000> + |101>)/sqrt(2)
    # Sum = (2|000> + |110> + |101>)/sqrt(2); squared norm = (4+1+1)/2 = 3 -> normalized by 1/sqrt(3)
    varphi = sp.zeros(8, 1)
    varphi[0b000] = 2 / sp.sqrt(6)
    varphi[0b110] = 1 / sp.sqrt(6)
    varphi[0b101] = 1 / sp.sqrt(6)
    norm_sq = sp.simplify((varphi.H * varphi)[0])
    val_varphi = sp.simplify((varphi.H * H1 * varphi)[0])

    N1 = sp.Matrix([[1, sp.Rational(1, 2)], [sp.Rational(1, 2), 1]])
    cap1 = max(N1.eigenvals().keys()) / 2

    cos2_pi8 = sp.simplify(sp.cos(sp.pi / 8) ** 2)
    cos4_pi8 = sp.simplify(cos2_pi8 ** 2)

    passed = (
        lam_max == sp.Rational(3, 4)
        and norm_sq == 1
        and val_varphi == sp.Rational(3, 4)
        and cap1 == sp.Rational(3, 4)
        and sp.simplify(cos2_pi8 - (2 + sp.sqrt(2)) / 4) == 0
    )
    return {
        "omega_1copy": str(lam_max),
        "varphi_value": str(val_varphi),
        "cap_1copy": str(cap1),
        "cos2_pi8": float(cos2_pi8.evalf()),
        "cos4_pi8": float(cos4_pi8.evalf()),
        "passed": passed,
    }


# ---------------------------------------------------------------------------
# Calibration 3: Exact SymPy & NumPy check of Naig-Fenner Theorem 4.1
# ---------------------------------------------------------------------------

def build_naig_fenner_strategy() -> tuple[Dict[str, np.ndarray], Dict[str, np.ndarray], np.ndarray]:
    """
    Construct the explicit 6-qubit challenge-dependent strategy of
    Naig-Fenner (arXiv:2608.00930v1, Theorem 4.1).
    """
    minus_iY = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=np.complex128)
    P0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    P1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    G = np.kron(minus_iY, P0) + np.kron(I2, P1)
    SW = np.array(
        [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=np.complex128
    )
    G_sw = SW @ G @ SW
    I4 = np.eye(4, dtype=np.complex128)

    U_map = {"00": I4, "11": I4, "01": G, "10": G_sw}
    V_map = {"00": I4, "11": I4, "10": G, "01": G_sw}

    # Explicit eigenvector w from proof of Theorem 4.1 (qubits R1,R2,A1,A2,B1,B2)
    s17 = math.sqrt(17.0)
    w = np.zeros(64, dtype=np.complex128)
    for b in ("000011", "001100"):
        w[int(b, 2)] = 4 * s17 - 16
    for b in ("000110", "001001"):
        w[int(b, 2)] = 13 - 3 * s17
    for b in ("010010", "011000", "100001", "100100"):
        w[int(b, 2)] = 4 - s17
    for b in ("010111", "011101", "101011", "101110"):
        w[int(b, 2)] = 1.0
    w[int("110000", 2)] = 2 * s17 - 8
    w[int("111111", 2)] = 2.0
    psi = w / np.linalg.norm(w)
    return U_map, V_map, psi


def verify_naig_fenner_exact_sympy() -> dict:
    """
    Perform exact symbolic (SymPy, zero floating-point error) verification of
    Naig-Fenner Theorem 4.1:
      - K = 4 H is an exact 64x64 integer matrix.
      - K w = (5 + sqrt(17)) w identically.
      - ||w||^2 = 1972 - 476 sqrt(17) > 0.
      - Characteristic polynomial of K matches the exact factorization in Thm 4.1.
    """
    U_map, V_map, _ = build_naig_fenner_strategy()
    Pi_6 = build_two_copy_projectors_6qubit()
    I_R = np.eye(4, dtype=np.complex128)
    H_np = np.zeros((64, 64), dtype=np.complex128)
    for x in ("00", "01", "10", "11"):
        Sx = np.kron(np.kron(I_R, U_map[x]), V_map[x])
        H_np += Sx.conj().T @ Pi_6[x] @ Sx
    K_np = np.rint(4.0 * H_np.real).astype(int)
    assert np.max(np.abs(4.0 * H_np - K_np)) < 1e-13, "4H is not an exact integer matrix!"

    K_sym = sp.Matrix(K_np.tolist())
    s17 = sp.sqrt(17)
    w = sp.zeros(64, 1)
    for b in ("000011", "001100"):
        w[int(b, 2)] = 4 * s17 - 16
    for b in ("000110", "001001"):
        w[int(b, 2)] = 13 - 3 * s17
    for b in ("010010", "011000", "100001", "100100"):
        w[int(b, 2)] = 4 - s17
    for b in ("010111", "011101", "101011", "101110"):
        w[int(b, 2)] = 1
    w[int("110000", 2)] = 2 * s17 - 8
    w[int("111111", 2)] = 2

    eig_res = K_sym * w - (5 + s17) * w
    eig_exact_zero = all(sp.simplify(eig_res[i]) == 0 for i in range(64))
    w_norm_sq = sp.simplify((w.T * w)[0])
    norm_exact = sp.simplify(w_norm_sq - (1972 - 476 * s17)) == 0

    # Verify exact characteristic polynomial of K
    lam = sp.Symbol("lam")
    cp = K_sym.charpoly(lam).as_expr()
    expected_cp = (
        lam**48
        * (lam - 2) ** 2
        * (lam - 3) ** 3
        * (lam - 4) ** 2
        * (lam - 5) ** 3
        * (lam**2 - 7 * lam + 4)
        * (lam**2 - 10 * lam + 8)
        * (lam**2 - 11 * lam + 22)
    )
    cp_exact = sp.expand(cp - expected_cp) == 0

    return {
        "eigenvector_exact": eig_exact_zero,
        "norm_sq_exact": norm_exact,
        "charpoly_exact": cp_exact,
        "value_exact": "(5 + sqrt(17))/16",
        "value_float": float(((5 + s17) / 16).evalf()),
        "passed": eig_exact_zero and norm_exact and cp_exact,
    }


# ---------------------------------------------------------------------------
# Calibration 4: Exact SymPy verification of Corollary 5.1 & Proposition 3.2
# ---------------------------------------------------------------------------

def verify_cap_matrix_and_tightness() -> dict:
    """
    Verify:
      - Exact eigenvalues of 4x4 cap matrix N_2 -> ||N_2||/4 = (11 + sqrt(65))/32.
      - Proposition 3.2: swap response achieves ||M_{01,10}|| = 1/2 (tight loop cap).
      - Eq. (8): ||M_{11,00}|| = 1/4 (exact chain cap).
    """
    N2 = sp.Matrix(
        [
            [1, sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 4)],
            [sp.Rational(1, 2), 1, sp.Rational(1, 2), sp.Rational(1, 2)],
            [sp.Rational(1, 2), sp.Rational(1, 2), 1, sp.Rational(1, 2)],
            [sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(1, 2), 1],
        ]
    )
    evals = set(sp.simplify(e) for e in N2.eigenvals().keys())
    expected = {
        sp.Rational(1, 2),
        sp.Rational(3, 4),
        (11 - sp.sqrt(65)) / 8,
        (11 + sp.sqrt(65)) / 8,
    }
    evals_match = evals == expected
    upper = (11 + sp.sqrt(65)) / 32

    # Proposition 3.2: U^{01} = V^{10} = SWAP, all others I -> ||M_{01,10}|| = 1/2
    SW = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=np.complex128)
    I4 = np.eye(4, dtype=np.complex128)
    U_sw = {"00": I4, "01": SW, "10": I4, "11": I4}
    V_sw = {"00": I4, "01": I4, "10": SW, "11": I4}
    C_map = build_two_copy_coisometries_6qubit()
    I_R = np.eye(4, dtype=np.complex128)
    S01 = np.kron(np.kron(I_R, U_sw["01"]), V_sw["01"])
    S10 = np.kron(np.kron(I_R, U_sw["10"]), V_sw["10"])
    S00 = np.kron(np.kron(I_R, U_sw["00"]), V_sw["00"])
    S11 = np.kron(np.kron(I_R, U_sw["11"]), V_sw["11"])
    M_01_10 = (C_map["01"] @ S01) @ (C_map["10"] @ S10).conj().T
    M_11_00 = (C_map["11"] @ S11) @ (C_map["00"] @ S00).conj().T
    norm_loop = float(np.linalg.norm(M_01_10, ord=2))
    norm_chain = float(np.linalg.norm(M_11_00, ord=2))

    passed = (
        evals_match
        and abs(norm_loop - 0.5) < 1e-14
        and abs(norm_chain - 0.25) < 1e-14
    )
    return {
        "N2_eigenvalues_exact": evals_match,
        "upper_bound_exact": "(11 + sqrt(65))/32",
        "upper_bound_float": float(upper.evalf()),
        "loop_norm_M01_10": norm_loop,
        "chain_norm_M11_00": norm_chain,
        "passed": passed,
    }


# ---------------------------------------------------------------------------
# Main calibration suite & CLI
# ---------------------------------------------------------------------------

# Protocol from R. Patel, Sharp Certified Bounds for the Unrestricted
# Two-Copy Quantum Cloning Game (December 2026), permutation construction.
# The two Bell contractions each supply 1/sqrt(2). With uniform challenges
# the score operator is N.T N/16. This code builds N from the game rules.
z = sp.Symbol("z")
cubic = sp.Poly(z**3-14*z**2+47*z-26,z)
root = sp.CRootOf(cubic.as_expr(),2)
LOWER = root/16
DEC9_UPPER = sp.Rational(143839842311026678166819,250000000000000000000000)
REPORT = sp.Rational(920393097004245344,1600000000000000000)


def cubic_calibration():
    I = list(range(8))
    G = [0,1,2,4,7,5,6,3]
    S = [((v & 4)>>1) | ((v & 2)<<1) | (v & 1) for v in I]
    J = [S[G[S[v]]] for v in I]
    N = sp.zeros(64,256)
    U,V = {},{}
    for x,(A,B) in enumerate([(I,I),(G,J),(J,G),(I,I)]):
        if sorted(A)!=I or sorted(B)!=I:
            raise ArithmeticError("not a permutation")
        key = f"{x:02b}"
        U[key],V[key] = np.eye(8)[A],np.eye(8)[B]
        for j in range(16):
            for r in range(4):
                free = j>>2
                a = (r & (3^x)) | (free & x)
                b = (r & x) | (free & (3^x))
                N[16*x+j,64*r+8*A[2*a+((j>>1)&1)]+B[2*b+(j&1)]]=1
    T = N*N.T
    E = sp.zeros(64,3)
    for col,rows in enumerate([(31,47),(3,12,51,60),(19,28,35,44)]):
        for j in rows:
            E[j,col]=1
    Q = sp.Matrix([[4,0,2],[0,5,4],[1,4,5]])
    if E.rank()!=3 or T*E!=E*Q or Q.charpoly(z).as_expr()!=cubic.as_expr():
        raise ArithmeticError("invariant quotient failed")
    # A full-rank intertwiner proves attainability of each quotient eigenvalue.
    # No claim about the unrestricted optimum follows from the quotient.
    l,h = [sp.Rational(i,10**15) for i in (9197042499290087,9197042499290088)]
    if not (cubic.eval(l)<0<cubic.eval(h) and cubic.count_roots(h,sp.oo)==0):
        raise ArithmeticError("largest-root bracket failed")
    result=evaluate_two_copy_unitary_strategy(U,V,dim_EA=2,dim_EB=2)
    if abs(result["optimal_value_for_responses"]-float(LOWER))>1e-11:
        raise ArithmeticError("independent numerical contraction failed")
    return U,V


def run_calibrations() -> int:
    print("=== Calibration: two-copy-cloning-game (QCG_2^{x 2}) ===")
    all_ok = True

    # 1. Single-copy exact value
    c1 = verify_single_copy_exact()
    all_ok &= c1["passed"]
    print(
        f"[{'PASS' if c1['passed'] else 'FAIL'}] Calib 1 (Single-copy QCG_2): "
        f"omega*(QCG_2) = {c1['omega_1copy']} (state |varphi> = {c1['varphi_value']}, "
        f"||N_1||/2 = {c1['cap_1copy']}); prior parallel-rep base cos^2(pi/8) = {c1['cos2_pi8']:.10f} "
        f"(cos^4(pi/8) = {c1['cos4_pi8']:.10f})"
    )

    # 2. Challenge-independent 2-copy optimum = 9/16
    I4 = np.eye(4, dtype=np.complex128)
    U_id = {x: I4 for x in ("00", "01", "10", "11")}
    V_id = {x: I4 for x in ("00", "01", "10", "11")}
    c2 = evaluate_two_copy_unitary_strategy(U_id, V_id)
    pass_2 = abs(c2["optimal_value_for_responses"] - 9 / 16) < 1e-14 and abs(c2["gram_value"] - 9 / 16) < 1e-14
    all_ok &= pass_2
    print(
        f"[{'PASS' if pass_2 else 'FAIL'}] Calib 2 (Challenge-independent 2-copy, Prop. 4.5): "
        f"value = {c2['optimal_value_for_responses']:.10f} (exact 9/16 = 0.5625000000), "
        f"Gram value = {c2['gram_value']:.10f}"
    )

    # 3. Naig-Fenner Theorem 4.1 exact symbolic + general evaluator (including ancilla dim_EA=2 path)
    c3_sym = verify_naig_fenner_exact_sympy()
    U_nf, V_nf, psi_nf = build_naig_fenner_strategy()
    c3_num = evaluate_two_copy_unitary_strategy(U_nf, V_nf, psi=psi_nf)
    # Also exercise ancilla embedding with dim_EA=2 (U^x (x) I_2)
    U_nf_anc = {x: np.kron(U_nf[x], I2) for x in ("00", "01", "10", "11")}
    c3_anc = evaluate_two_copy_unitary_strategy(U_nf_anc, V_nf, dim_EA=2, dim_EB=1)
    target_lb = (5.0 + math.sqrt(17.0)) / 16.0
    pass_3 = (
        c3_sym["passed"]
        and abs(c3_num["state_value"] - target_lb) < 1e-14
        and abs(c3_num["optimal_value_for_responses"] - target_lb) < 1e-14
        and abs(c3_num["gram_value"] - target_lb) < 1e-14
        and abs(c3_anc["optimal_value_for_responses"] - target_lb) < 1e-14
        and bool(c3_num["all_caps_satisfied"])
    )
    all_ok &= pass_3
    print(
        f"[{'PASS' if pass_3 else 'FAIL'}] Calib 3 (Naig-Fenner Thm. 4.1 strategy): "
        f"SymPy exact Kw=(5+sqrt(17))w & charpoly = {c3_sym['passed']}; "
        f"state value = {c3_num['state_value']:.12f} (exact (5+sqrt(17))/16 = {target_lb:.12f}), "
        f"ancilla(dim_EA=2) value = {c3_anc['optimal_value_for_responses']:.12f}, "
        f"Gram value = {c3_num['gram_value']:.12f}, all block caps <= N_2: {c3_num['all_caps_satisfied']}"
    )

    # 4. Corollary 5.1 cap matrix upper bound & Prop. 3.2 tightness
    c4 = verify_cap_matrix_and_tightness()
    all_ok &= c4["passed"]
    print(
        f"[{'PASS' if c4['passed'] else 'FAIL'}] Calib 4 (Naig-Fenner Cor. 5.1 & Prop. 3.2): "
        f"||N_2||/4 = {c4['upper_bound_exact']} = {c4['upper_bound_float']:.12f} "
        f"(< cos^4(pi/8) = {c1['cos4_pi8']:.12f}); "
        f"tight loop ||M_{{01,10}}|| = {c4['loop_norm_M01_10']:.6f}, "
        f"chain ||M_{{11,00}}|| = {c4['chain_norm_M11_00']:.6f}"
    )

    # 5. Negative control: non-unitary response rejected
    U_bad = dict(U_id)
    U_bad["01"] = 1.2 * I4
    rejected = False
    try:
        evaluate_two_copy_unitary_strategy(U_bad, V_id)
    except ValueError:
        rejected = True
    all_ok &= rejected
    print(
        f"[{'PASS' if rejected else 'FAIL'}] Calib 5 (Negative control, non-unitary response): "
        f"rejected invalid strategy = {rejected}"
    )

    cubic_calibration()
    print("[PASS] Calib 6: d_A=d_B=2, rank(E)=3, NN^T E=EQ, z^3-14z^2+47z-26; z*/16 attained.")
    print(f"Dec 9 interval [z*/16, {DEC9_UPPER}] = [{float(LOWER):.10f}, {float(DEC9_UPPER):.10f}], gap {float(DEC9_UPPER-LOWER):.10f}")
    print(f"Later reported upper bound {float(REPORT):.16f}. Both upper bounds are attributed, not replayed here.")
    print(f"OVERALL: {'ALL CALIBRATIONS PASSED' if all_ok else 'CALIBRATION FAILED'}")
    return 0 if all_ok else 1


def check_npz(path: str) -> int:
    data = np.load(path, allow_pickle=False)
    U_map = {x: data[f"U_{x}"] for x in ("00", "01", "10", "11")}
    V_map = {x: data[f"V_{x}"] for x in ("00", "01", "10", "11")}
    dim_EA = U_map["00"].shape[0] // 4
    dim_EB = V_map["00"].shape[0] // 4
    psi = data["psi"] if "psi" in data else None
    rho = data["rho"] if "rho" in data else None
    res = evaluate_two_copy_unitary_strategy(
        U_map, V_map, psi=psi, rho=rho, dim_EA=dim_EA, dim_EB=dim_EB
    )
    lb = float(LOWER)
    print(f"dim_EA={dim_EA}, dim_EB={dim_EB}")
    print(f"Optimal winning prob for submitted responses: {res['optimal_value_for_responses']:.12f}")
    if res["state_value"] is not None:
        print(f"Winning prob for submitted state:             {res['state_value']:.12f}")
    print(f"Numerical screen above z*/16 = {lb:.12f}? {res['optimal_value_for_responses'] > lb + 1e-10}")
    if res["state_value"] is not None:
        print(f"Submitted state above z*/16 by >1e-10? {res['state_value'] > lb + 1e-10}")
    print("Floating-point comparisons do not certify an improvement.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify two-copy quantum cloning game strategies and bounds.")
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to .npz file containing U_00..U_11, V_00..V_11 and optional psi or rho.",
    )
    args = parser.parse_args()
    if args.check_npz:
        return check_npz(args.check_npz)
    return run_calibrations()


if __name__ == "__main__":
    sys.exit(main())
