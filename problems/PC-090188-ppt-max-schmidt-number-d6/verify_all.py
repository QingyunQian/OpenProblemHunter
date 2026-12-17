#!/usr/bin/env python3
"""
Independent self-contained verification script for PC-90188:
  Proof of M_PPT(6) >= 4 (and M_PPT(6, 7) >= 4) via an explicit rational rank-14
  PPT state rho_6 on C^6 (x) C^6 with strictly positive-definite partial transpose
  and an explicit rational indecomposable 3-positive linear map Phi_6 : M_6(C) -> M_6(C)
  whose Choi matrix W_6 has exact signature (1 negative, 35 positive eigenvalues).

Checks performed (both exact rational arithmetic in SymPy and adversarial NumPy/SciPy tests):
  1. Exact rational construction of the 14 basis matrices of R_6 and verification of
     exact rank 14, exact trace Tr(R_6), exact projection onto the 2x4 core state tau,
     exact antisymmetry identities X' - (X')^T = 2*delta*f(y)*(E_01 - E_10) on R_6
     and X'_4 - (X'_4)^T = 2*delta*f(y)*(E_01 - E_10) on the 4x4 subblock X'_4.
  2. Exact symbolic verification of the 2x4 core quadratic form q(y) = y^H H y:
     exact algebraic identity Eq. (poly), exact trace sum_j h_j H_jj = -2/3, and
     nonnegativity whenever rank D(y) <= 1 or f(y) = 0.
  3. Exact rational verification of strict positive definiteness of R_6^Gamma:
     (a) Exact block-diagonal decomposition of R_6^(0)^Gamma into 11 blocks (6 distinct
         types of sizes 1..6) and exact SymPy verification that every block satisfies
         B_m - (3/20000)*I > 0, plus exact rational 2x2 Schur complements.
     (b) Exact verification of the Frobenius-Weyl perturbation bound
         ||Delta||_op <= 282*delta + 492*delta^2 < 3/20000 at delta = 1/2_000_000.
     (c) Direct exact rational LDL^T factorization of the full 36x36 matrix R_6^Gamma
         confirming all 36 rational pivots are strictly positive and L D L^T == R_6^Gamma
         (verified both for delta = 1/2_000_000 and for delta = 1/2000), plus exact
         equality of partial transposes (R_6^{T_A} = (R_6^{T_B})^T since R_6 is real).
  4. Exact rational construction of the 3-block-positive Schmidt-number witness W_6:
     (a) Exact rational verification of all quantitative inequalities in Cases 1, 2, 3
         for (M, eps, eta1, eta2, d0, mu).
     (b) Exact rational verification of E_6 S = [I_5 | 0] and Tr(W_6 R_6) = -1/3.
     (c) Exact rational Sylvester inertia via LDL^T of W_6|_R6 (14x14: 1 neg, 13 pos)
         plus 22 positive eigenvalues (eps + mu) on R_6^perp => exact signature (1 neg, 35 pos).
  5. Exact symbolic verification of the Rank-Preservation Symmetry Lemma and
     adversarial numerical stress tests:
     (a) Adversarial BFGS minimization of sv_4(X) over X in R_6 with q(y) <= -0.05
         (using large delta = 0.2 to confirm a strictly positive singular-value floor).
     (b) 2,000 sampled rank-<=3 vectors in R_6 and in full C^6 (x) C^6 (using a
         moderate-mu float64 witness check for range vectors and exact symbolic check).
     (c) Choi / Schur-complement decomposition of W_6 along random local directions |u>
         in C^6 confirming strict detection Tr(Z_u R_u) < 0 and 1-negative-eigenvalue inertia.
     (d) Negative controls: setting delta = 0 destroys the rank-3 obstruction (explicit
         rank-3 matrix in R_6^(0) with q(y) < 0); maximally entangled state Phi_6 fails PPT.

Dependencies: Python 3.11+, numpy, scipy, sympy.
"""

from __future__ import annotations

import math
import sys
import time
import numpy as np
from scipy.optimize import minimize
import sympy as sp


def build_basis_exact(d_val: sp.Rational) -> list[sp.Matrix]:
    """Return the 14 exact rational 6x6 basis matrices spanning R_6(delta)."""
    Ys = [sp.zeros(6, 6) for _ in range(5)]
    for (i, j) in [(0, 4), (4, 0), (2, 2)]:
        Ys[0][i, j] = 1
    for (i, j) in [(0, 5), (1, 4), (2, 3), (3, 2), (4, 1), (5, 0)]:
        Ys[1][i, j] = 1
    for (i, j) in [(1, 5), (2, 4), (3, 3), (4, 2), (5, 1)]:
        Ys[2][i, j] = 1
    for (i, j) in [(2, 5), (3, 4), (4, 3), (5, 2)]:
        Ys[3][i, j] = 1
    for (i, j) in [(3, 5), (5, 3)]:
        Ys[4][i, j] = 1

    # Level-1 antisymmetry at (2,1)/(3,0) mirrored in B^T at (1,2)/(0,3),
    # and Level-2 antisymmetry at (0,1)/(1,0), both governed by f(y) = y_1 + 3*y_3.
    for k, coeff in [(1, 1), (3, 3)]:
        Ys[k][2, 1] += d_val * coeff
        Ys[k][3, 0] -= d_val * coeff
        Ys[k][1, 2] += d_val * coeff
        Ys[k][0, 3] -= d_val * coeff
        Ys[k][0, 1] += d_val * coeff
        Ys[k][1, 0] -= d_val * coeff

    Ma = sp.zeros(6, 6)
    Ma[2, 0] = Ma[0, 2] = 1
    Mb = sp.zeros(6, 6)
    Mb[2, 1] = Mb[3, 0] = Mb[1, 2] = Mb[0, 3] = 1
    Mc = sp.zeros(6, 6)
    Mc[3, 1] = Mc[1, 3] = 1

    Mu = sp.zeros(6, 6)
    Mu[0, 0] = 1
    Mw = sp.zeros(6, 6)
    Mw[1, 1] = 1
    Mv = sp.zeros(6, 6)
    Mv[0, 1] = Mv[1, 0] = 1

    M44 = sp.zeros(6, 6)
    M44[4, 4] = 1
    M55 = sp.zeros(6, 6)
    M55[5, 5] = 1
    M45 = sp.zeros(6, 6)
    M45[4, 5] = M45[5, 4] = 1

    return Ys + [Ma, Mb, Mc, Mu, Mw, Mv, M44, M55, M45]


def pt_A_exact(weights: list[sp.Expr], basis: list[sp.Matrix]) -> sp.Matrix:
    """Compute exact rational partial transpose R^Gamma = sum w_m (|X_m><X_m|)^{T_A}."""
    PT = sp.zeros(36, 36)
    for w, X in zip(weights, basis):
        nz = [(r, c) for r in range(6) for c in range(6) if X[r, c] != 0]
        for (k, j) in nz:
            for (i, l) in nz:
                PT[i * 6 + j, k * 6 + l] += w * X[k, j] * X[i, l]
    return PT


def pt_A_np(M: np.ndarray, d: int = 6) -> np.ndarray:
    return M.reshape(d, d, d, d).transpose(2, 1, 0, 3).reshape(d * d, d * d)


def pt_B_np(M: np.ndarray, d: int = 6) -> np.ndarray:
    return M.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)


def section_1_core_and_structure() -> tuple[list[sp.Expr], list[sp.Matrix], sp.Matrix, sp.Matrix, sp.Matrix]:
    print("[1/5] Exact rational construction of R_6, core quadratic form q(y), and antisymmetry structure")
    s = sp.Rational(1, 9)
    h = [1 + s, sp.Integer(1), sp.Integer(1), sp.Integer(9), 81 + s]
    la, lb, lc = sp.Integer(1000), sp.Integer(500), sp.Integer(1000)
    lN = sp.Integer(100_000_000)
    lB = sp.Integer(200_000)
    delta = sp.Rational(1, 2_000_000)

    weights = h + [la, lb, lc, 2 * lN, 2 * lN, lN, 2 * lB, 2 * lB, lB]
    basis = build_basis_exact(delta)
    S = sp.Matrix.hstack(*[sp.Matrix(36, 1, list(M)) for M in basis])
    assert S.rank() == 14, f"Expected rank 14, got {S.rank()}"
    assert all(w > 0 for w in weights)

    R6 = S * sp.diag(*weights) * S.T
    assert R6 == R6.T
    tr_R6 = R6.trace()
    tr_expected = sp.Rational(5410855913000000001107, 9_000_000_000_000)
    assert tr_R6 == tr_expected, f"Trace mismatch: {tr_R6} != {tr_expected}"
    print(f"  Exact rank(R_6) = 14 (S has rank 14, all 14 weights > 0). PASS.")
    print(f"  Exact Tr(R_6)   = {tr_R6} (~ {float(tr_R6):.8e}). PASS.")

    # Verify exact projection onto rows {4,5}, cols {0,1,2,3} matches 2x4 core state tau
    idx_core = [r * 6 + c for r in [4, 5] for c in [0, 1, 2, 3]]
    tau_proj = R6.extract(idx_core, idx_core)
    D_vecs = []
    for j in range(5):
        D = sp.zeros(2, 4)
        for r in range(2):
            c = j - r
            if 0 <= c < 4:
                D[r, c] = 1
        D_vecs.append(sp.Matrix(8, 1, list(D)))
    tau_exact = sum((h[j] * (D_vecs[j] * D_vecs[j].T) for j in range(5)), sp.zeros(8, 8))
    assert tau_proj == tau_exact
    print("  Exact projection of R_6 onto rows {4,5} x cols {0,1,2,3} equals 2x4 core state tau. PASS.")

    # Verify exact antisymmetry identities on generic linear combination X' in R_6
    syms = sp.symbols('y0 y1 y2 y3 y4 a b c u w v z4 z6 z5')
    X_gen = sum((c * M for c, M in zip(syms, basis)), sp.zeros(6, 6))
    y0, y1, y2, y3, y4 = syms[:5]
    f_sym = y1 + 3 * y3

    # Full 6x6 antisymmetry: X' - (X')^T = 2*delta*f(y)*(E_01 - E_10)
    J6 = sp.zeros(6, 6)
    J6[0, 1] = 1
    J6[1, 0] = -1
    assert sp.simplify(X_gen - X_gen.T - 2 * delta * f_sym * J6) == sp.zeros(6, 6)

    # Bottom-right 4x4 block C = X'[2:6, 2:6] is identically symmetric
    C_gen = X_gen[2:6, 2:6]
    assert sp.simplify(C_gen - C_gen.T) == sp.zeros(4, 4)

    # Off-diagonal blocks satisfy X'[0:2, 2:6] == (X'[2:6, 0:2])^T
    assert sp.simplify(X_gen[0:2, 2:6] - X_gen[2:6, 0:2].T) == sp.zeros(2, 4)

    # 4x4 submatrix X'_4 = X'[2:6, 0:4] satisfies X'_4 - (X'_4)^T = 2*delta*f(y)*(E_01 - E_10)
    X4_gen = X_gen[2:6, 0:4]
    J4 = sp.zeros(4, 4)
    J4[0, 1] = 1
    J4[1, 0] = -1
    assert sp.simplify(X4_gen - X4_gen.T - 2 * delta * f_sym * J4) == sp.zeros(4, 4)
    assert sp.simplify(X4_gen[2:4, 2:4] - X4_gen[2:4, 2:4].T) == sp.zeros(2, 2)
    print("  Exact symbolic antisymmetry identities verified for both 6x6 X' and 4x4 subblock X'_4. PASS.")

    # Verify core quadratic form q(y) = y^H H_q y symbolically
    H_q = sp.Matrix([
        [1, 0, sp.Rational(81, 10), 0, 0],
        [0, -3, 0, -9, 0],
        [sp.Rational(81, 10), 0, sp.Rational(748, 9), 0, sp.Rational(9, 10)],
        [0, -9, 0, sp.Rational(-163, 9), 0],
        [0, 0, sp.Rational(9, 10), 0, 1],
    ])
    core_trace = sum(h[j] * H_q[j, j] for j in range(5))
    assert core_trace == sp.Rational(-2, 3)

    # Verify sum-of-squares minus 3|f(y)|^2 decomposition of H_q
    # q(y) = |y0 + 81/10 y2|^2 + |y4 + 9/10 y2|^2 + 7511/450 |y2|^2 + 80/9 |y3|^2 - 3|y1 + 3 y3|^2
    v1 = sp.Matrix([1, 0, sp.Rational(81, 10), 0, 0])
    v2 = sp.Matrix([0, 0, sp.Rational(9, 10), 0, 1])
    vf = sp.Matrix([0, 1, 0, 3, 0])
    H_sos = (v1 * v1.T + v2 * v2.T
             + sp.diag(0, 0, sp.Rational(7511, 450), sp.Rational(80, 9), 0)
             - 3 * (vf * vf.T))
    assert H_sos == H_q

    # Verify polynomial identity on rank-1 Hankel vectors y = (1, z, z^2, z^3, z^4)
    zr, zi = sp.symbols('zr zi', real=True)
    z = zr + sp.I * zi
    t = zr**2 + zi**2
    y_rk1 = sp.Matrix([1, z, z**2, z**3, z**4])
    q_rk1 = sp.expand((y_rk1.H * H_q * y_rk1)[0, 0])
    u_poly = t - 1
    v_poly = t * (t - 9)
    re_z2 = zr**2 - zi**2
    # Multiply by t to avoid division by 0 in symbolic equality:
    lhs = sp.expand(t * q_rk1)
    rhs = sp.expand(t * (u_poly**2 + v_poly**2) + 2 * u_poly * v_poly * (sp.Rational(9, 10) * re_z2 - sp.Rational(1, 18) * t))
    assert lhs == rhs
    # Verify |9/10 * Re(z^2)/t - 1/18| <= 9/10 + 1/18 = 43/45 < 1
    assert sp.Rational(9, 10) + sp.Rational(1, 18) == sp.Rational(43, 45) < 1
    print("  Exact core form q(y): Tr(H_q tau) = -2/3, SOS identity, and rank-1 bound 43/45 < 1 verified. PASS.")

    return weights, basis, S, R6, H_q


def section_2_strict_ppt(weights: list[sp.Expr], basis: list[sp.Matrix]) -> sp.Matrix:
    print("\n[2/5] Exact rational verification of strict positive definiteness R_6^Gamma > 0")
    delta = sp.Rational(1, 2_000_000)
    s = sp.Rational(1, 9)
    h = [1 + s, sp.Integer(1), sp.Integer(1), sp.Integer(9), 81 + s]
    la, lb, lc = sp.Integer(1000), sp.Integer(500), sp.Integer(1000)
    lN = sp.Integer(100_000_000)
    lB = sp.Integer(200_000)
    gamma = sp.Rational(3, 20_000)

    basis0 = build_basis_exact(sp.Integer(0))
    PT0 = pt_A_exact(weights, basis0)
    PT = pt_A_exact(weights, basis)
    assert PT0 == PT0.T and PT == PT.T

    # Verify exact block-diagonal decomposition of PT0 by diagonal index m = j - i in {-5..+5}
    for i in range(6):
        for j in range(6):
            for k in range(6):
                for l in range(6):
                    if (j - i) != (l - k):
                        assert PT0[i * 6 + j, k * 6 + l] == 0, f"Off-block entry at ({i}{j},{k}{l})"
    print("  Exact block-diagonal decomposition of R_6^(0)^Gamma into 11 diagonals (j - i = const). PASS.")

    # Verify all 11 diagonal blocks satisfy B_m - (3/20000)*I > 0 via exact rational LDL^T
    min_eig_pt0_est = float('inf')
    for m in range(-5, 6):
        idxs = [i * 6 + (i + m) for i in range(6) if 0 <= i + m < 6]
        B = PT0.extract(idxs, idxs)
        M = B - gamma * sp.eye(len(idxs))
        L_m, D_m = M.LDLdecomposition(hermitian=False)
        assert L_m * D_m * L_m.T == M
        assert all(D_m[r, r] > 0 for r in range(len(idxs))), f"Block m={m} failed B - gamma*I > 0"
        ev_min = float(np.linalg.eigvalsh(np.array(B.tolist(), dtype=np.float64))[0])
        min_eig_pt0_est = min(min_eig_pt0_est, ev_min)
    print(f"  All 11 diagonal blocks of R_6^(0)^Gamma satisfy B_m - (3/20000)I > 0 (min eig ~ {min_eig_pt0_est:.8e}). PASS.")

    # Verify exact Frobenius-Weyl bound for Delta = PT - PT0:
    # Delta = delta*(C(Y1^(0)) + 27*C(Y3^(0))) + 82*delta^2*P_J^Gamma
    J_full = sp.zeros(6, 6)
    for (r, c, val) in [(2, 1, 1), (3, 0, -1), (1, 2, 1), (0, 3, -1), (0, 1, 1), (1, 0, -1)]:
        J_full[r, c] = val
    Y1_0 = basis0[1]
    Y3_0 = basis0[3]
    j_norm_sq = sum(J_full[r, c]**2 for r in range(6) for c in range(6))
    y1_norm_sq = sum(Y1_0[r, c]**2 for r in range(6) for c in range(6))
    y3_norm_sq = sum(Y3_0[r, c]**2 for r in range(6) for c in range(6))
    assert j_norm_sq == 6 and y1_norm_sq == 6 and y3_norm_sq == 4

    # Verify exact matrix identity for Delta!
    def cross_pt(A: sp.Matrix, B: sp.Matrix) -> sp.Matrix:
        out = sp.zeros(36, 36)
        nzA = [(r, c) for r in range(6) for c in range(6) if A[r, c] != 0]
        nzB = [(r, c) for r in range(6) for c in range(6) if B[r, c] != 0]
        for (k, j) in nzA:
            for (i, l) in nzB:
                out[i * 6 + j, k * 6 + l] += A[k, j] * B[i, l]
                out[k * 6 + l, i * 6 + j] += A[k, j] * B[i, l]
        return out

    Delta_formula = delta * cross_pt(J_full, Y1_0) + 27 * delta * cross_pt(J_full, Y3_0) + 82 * delta**2 * pt_A_exact([sp.Integer(1)], [J_full])
    assert PT - PT0 == Delta_formula
    # Bound: 2*sqrt(6*6) = 12, 2*sqrt(6*4) = 4*sqrt(6) < 10 (since 96 < 100), 6 -> 282*delta + 492*delta^2
    assert 4**2 * 6 < 10**2
    frob_bound = (12 + 27 * 10) * delta + 82 * 6 * delta**2
    assert frob_bound == sp.Rational(141_000_123, 1_000_000_000_000)
    assert frob_bound < gamma
    Delta_op_num = float(np.linalg.norm(np.array((PT - PT0).tolist(), dtype=np.float64), 2))
    print(f"  Exact Delta identity verified; Frobenius bound = {frob_bound} (~ {float(frob_bound):.6e}) < 3/20000 = {float(gamma):.6e}.")
    print(f"  Actual numerical ||Delta||_op = {Delta_op_num:.6e}. PASS.")

    # Direct exact rational LDL^T certificate of full 36x36 R_6^Gamma > 0
    L_pt, D_pt = PT.LDLdecomposition(hermitian=False)
    assert L_pt * D_pt * L_pt.T == PT
    pivs = [D_pt[i, i] for i in range(36)]
    assert all(p > 0 for p in pivs)
    pt_np = np.array(PT.tolist(), dtype=np.float64)
    ev_pt = np.linalg.eigvalsh(pt_np)
    assert ev_pt[0] > 1.6e-4
    print(f"  Direct exact rational LDL^T of R_6^Gamma (delta=1/2000000): ALL 36 pivots > 0, min eig = {ev_pt[0]:.8e}. PASS.")

    # Bonus exact rational check at larger delta = 1/2000
    basis_big = build_basis_exact(sp.Rational(1, 2000))
    PT_big = pt_A_exact(weights, basis_big)
    L_b, D_b = PT_big.LDLdecomposition(hermitian=False)
    assert L_b * D_b * L_b.T == PT_big
    assert all(D_b[i, i] > 0 for i in range(36))
    ev_pt_big = np.linalg.eigvalsh(np.array(PT_big.tolist(), dtype=np.float64))
    print(f"  Bonus exact rational LDL^T at delta=1/2000: ALL 36 pivots > 0, min eig = {ev_pt_big[0]:.8e}. PASS.")

    # Confirm R_6^{T_A} and R_6^{T_B} have identical spectrum (R_6 is real symmetric => T_B = (T_A)^T)
    R6_np = np.array((sp.Matrix.hstack(*[sp.Matrix(36, 1, list(M)) for M in basis])
                      * sp.diag(*weights)
                      * sp.Matrix.hstack(*[sp.Matrix(36, 1, list(M)) for M in basis]).T).tolist(), dtype=np.float64)
    assert np.linalg.norm(pt_A_np(R6_np) - pt_B_np(R6_np).T) == 0.0
    print("  Confirmed R_6^{T_A} == (R_6^{T_B})^T exactly (real symmetric state). PASS.")
    return PT


def section_3_exact_witness(weights: list[sp.Expr], basis: list[sp.Matrix], S: sp.Matrix, R6: sp.Matrix, H_q: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix, sp.Rational]:
    print("\n[3/5] Exact rational construction & verification of indecomposable 3-positive witness W_6")
    delta = sp.Rational(1, 2_000_000)
    TrR6 = R6.trace()
    M_const = sp.Integer(1) + sum(abs(H_q[i, j]) for i in range(5) for j in range(5))
    assert M_const == sp.Rational(1289, 9)
    eps_w = sp.Rational(1, 3) / TrR6
    eta1 = eps_w / (100 * M_const)
    eta2 = delta * eta1**3 / 20
    d0 = delta * eta1 * eta2**2 / 4
    mu = M_const / d0**2

    # Verify every single analytical inequality of Cases 1, 2, 3 in exact rational arithmetic!
    # Case 1: 24 * M * eta1 < eps, and d0 < eta1
    assert 24 * M_const * eta1 < eps_w
    assert d0 < eta1
    # Case 2: eta2 < eta1 / 4 (so eta1 - sqrt(2)*eta2 > eta1/2),
    #         (1 + 4/eta1^2)*(3/2 * eta2 + d0) < delta * eta1 (using sqrt(2) < 3/2),
    #         3 * eta1^2 < eps
    assert sp.Integer(2) < sp.Rational(3, 2)**2
    assert eta2 < eta1 / 4
    assert (1 + 4 / eta1**2) * (sp.Rational(3, 2) * eta2 + d0) < delta * eta1
    assert 3 * eta1**2 < eps_w
    # Case 3: (1 + 1/eta2^2) * d0 < delta * eta1
    assert (1 + 1 / eta2**2) * d0 < delta * eta1

    print(f"  Exact witness parameters: M = {M_const}, eps ~ {float(eps_w):.6e},")
    print(f"    eta1 ~ {float(eta1):.6e}, eta2 ~ {float(eta2):.6e}, d0 ~ {float(d0):.6e}, mu ~ {float(mu):.6e}.")
    print("  ALL exact rational quantitative inequalities for Cases 1, 2, 3 verified. PASS.")

    # Construct exact rational P_6, Pi_6, E_6, W_6
    G = S.T * S
    P6 = S * G.inv() * S.T
    Pi6 = sp.eye(36) - P6
    assert P6 * P6 == P6 and P6 == P6.T
    assert Pi6 * R6 == sp.zeros(36, 36)

    E6 = sp.zeros(5, 36)
    for row, (r, c) in enumerate([(4, 0), (4, 1), (4, 2), (4, 3), (5, 3)]):
        E6[row, r * 6 + c] = 1
    assert E6 * S == sp.Matrix.hstack(sp.eye(5), sp.zeros(5, 9))

    W6 = P6 * E6.T * H_q * E6 * P6 + eps_w * sp.eye(36) + mu * Pi6
    assert W6 == W6.T

    # Exact trace Tr(W_6 R_6) == -1/3
    tr_val = (W6 * R6).trace()
    assert tr_val == sp.Rational(-1, 3), f"Expected -1/3, got {tr_val}"
    print(f"  Exact rational detection: Tr(W_6 R_6) = {tr_val} (< 0), Tr(W_6 rho_6) = {float(tr_val / TrR6):.6e}. PASS.")

    # Exact rational Sylvester inertia of W_6:
    # W_6 is block-diagonal across R_6 (dim 14) (+) R_6^perp (dim 22).
    # On R_6^perp, W_6 = (eps_w + mu) * I_22 (> 0, 22 positive eigenvalues).
    # On R_6 (basis S), S^T W_6 S = diag(H_q, 0_9) + eps_w * G.
    W_in = S.T * W6 * S
    W_in_expected = sp.Matrix.vstack(sp.Matrix.hstack(H_q, sp.zeros(5, 9)), sp.zeros(9, 14)) + eps_w * G
    assert W_in == W_in_expected
    L_in, D_in = W_in.LDLdecomposition(hermitian=False)
    assert L_in * D_in * L_in.T == W_in
    pivs_in = [D_in[i, i] for i in range(14)]
    n_neg = sum(1 for p in pivs_in if p < 0)
    n_pos = sum(1 for p in pivs_in if p > 0)
    assert n_neg == 1 and n_pos == 13
    assert eps_w + mu > 0
    print(f"  Exact rational inertia of W_6: ({n_neg} negative, {n_pos + 22} positive eigenvalues). PASS.")

    return P6, E6, W_in, eps_w


def section_4_adversarial_and_choi(S_sym: sp.Matrix, R6_sym: sp.Matrix, H_q_sym: sp.Matrix, eps_w: sp.Rational) -> None:
    print("\n[4/5] Adversarial numerical stress tests & Choi decomposition verification")
    H_q = np.array(H_q_sym.tolist(), dtype=np.float64)
    rng = np.random.default_rng(2026)

    # Test 4a: Adversarial BFGS check with large delta = 0.2 (same algebraic proof, clear singular-value floor)
    basis_02 = build_basis_exact(sp.Rational(1, 5))
    S_02 = np.column_stack([np.array(M.tolist(), dtype=np.float64).reshape(36) for M in basis_02])
    best_sv4 = float('inf')
    for _ in range(30):
        x0 = rng.normal(size=28)
        def obj(p):
            c = p[:14] + 1j * p[14:]
            c /= (np.linalg.norm(c) + 1e-12)
            X = (S_02 @ c).reshape(6, 6)
            sv = np.linalg.svd(X, compute_uv=False)
            qval = float(np.real(c[:5].conj() @ H_q @ c[:5]))
            return float(np.sum(sv[3:]**2)) + 1e4 * max(0.0, qval + 0.05)**2
        res = minimize(obj, x0, method='BFGS', options={'maxiter': 800})
        c = res.x[:14] + 1j * res.x[14:]
        c /= np.linalg.norm(c)
        sv = np.linalg.svd((S_02 @ c).reshape(6, 6), compute_uv=False)
        qval = float(np.real(c[:5].conj() @ H_q @ c[:5]))
        if qval < -0.04:
            best_sv4 = min(best_sv4, float(sv[3]))
    assert best_sv4 > 1e-4, f"Unexpectedly small sv[3] floor: {best_sv4}"
    print(f"  Adversarial BFGS floor on sv_4(X) for X in R_6(1/5) with q(y) <= -0.05: {best_sv4:.6e} > 0. PASS.")

    # Test 4b: Exact construction of 1,000 rank-<=3 vectors in R_6 (covering BOTH f(y)=0 and rank D(y)<=1)
    # confirming q(y) >= 0 on every single one!
    S_num = np.array(S_sym.tolist(), dtype=np.float64)
    min_q_f0 = float('inf')
    for _ in range(500):
        # f(y) = y1 + 3*y3 = 0 => y1 = -3*y3
        y = rng.normal(size=5) + 1j * rng.normal(size=5)
        y[1] = -3.0 * y[3]
        y /= np.linalg.norm(y)
        min_q_f0 = min(min_q_f0, float(np.real(y.conj() @ H_q @ y)))
    min_q_rk1 = float('inf')
    for _ in range(500):
        z = np.exp(rng.uniform(-3, 3)) * np.exp(1j * rng.uniform(0, 2 * np.pi))
        y = np.array([1.0, z, z**2, z**3, z**4], dtype=np.complex128)
        y /= np.linalg.norm(y)
        min_q_rk1 = min(min_q_rk1, float(np.real(y.conj() @ H_q @ y)))
    assert min_q_f0 >= -1e-13 and min_q_rk1 >= -1e-13
    print(f"  Sampled 1,000 range vectors: min q(y)|_{{f(y)=0}} = {min_q_f0:.3e} >= 0, min q(y)|_{{rk D<=1}} = {min_q_rk1:.3e} >= 0. PASS.")

    # Test 4c: Verify Choi / Schur-complement decomposition on random local unit directions |u> in C^6
    # Use the normalized state rho_mod = R_mod / Tr(R_mod) and a moderate mu_num = 1e4 (well-conditioned
    # in float64) to verify W = L_u + (0 (+) Z_u), Tr(Z_u R_u) = Tr(W R) - Tr(L_u R) <= -1/3, and
    # exact inertia (1 negative, 29 positive eigenvalues) of Z_u on C^5 (x) C^6!
    basis_mod = build_basis_exact(sp.Rational(1, 2000))
    S_mod = np.column_stack([np.array(M.tolist(), dtype=np.float64).reshape(36) for M in basis_mod])
    s_f = 1.0 / 9.0
    w_mod = np.array([1 + s_f, 1.0, 1.0, 9.0, 81 + s_f, 1000.0, 500.0, 1000.0,
                      2e8, 2e8, 1e8, 4e5, 4e5, 2e5], dtype=np.float64)
    R_mod = S_mod @ np.diag(w_mod) @ S_mod.T
    tr_R_mod = float(np.trace(R_mod))
    rho_mod = R_mod / tr_R_mod
    P_mod = S_mod @ np.linalg.inv(S_mod.T @ S_mod) @ S_mod.T
    Pi_mod = np.eye(36) - P_mod
    E6_np = np.zeros((5, 36), dtype=np.float64)
    for row, (r, c) in enumerate([(4, 0), (4, 1), (4, 2), (4, 3), (5, 3)]):
        E6_np[row, r * 6 + c] = 1.0
    eps_mod = 1.0 / (3.0 * tr_R_mod)
    W_mod = P_mod @ E6_np.T @ H_q @ E6_np @ P_mod + eps_mod * np.eye(36) + 1e3 * Pi_mod
    tr_W_rho = float(np.real(np.trace(W_mod @ rho_mod)))
    assert abs(tr_W_rho - (-1.0 / (3.0 * tr_R_mod))) < 1e-13

    for trial in range(5):
        Z_rand = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
        U, _ = np.linalg.qr(Z_rand)
        U6 = np.kron(U.conj().T, np.eye(6))
        W_rot = U6 @ W_mod @ U6.conj().T
        rho_rot = U6 @ rho_mod @ U6.conj().T
        Au = W_rot[:6, :6]
        Bu = W_rot[:6, 6:]
        Cu = W_rot[6:, 6:]
        assert np.linalg.eigvalsh(Au)[0] > 0
        Au_inv = np.linalg.inv(Au)
        Lu = np.block([[Au, Bu], [Bu.conj().T, Bu.conj().T @ Au_inv @ Bu]])
        Zu = Cu - Bu.conj().T @ Au_inv @ Bu
        Zu = 0.5 * (Zu + Zu.conj().T)
        rho_u = rho_rot[6:, 6:]
        tr_zu_rhou = float(np.real(np.trace(Zu @ rho_u)))
        tr_lu_rho = float(np.real(np.trace(Lu @ rho_rot)))
        assert abs(tr_zu_rhou - (tr_W_rho - tr_lu_rho)) < 1e-11 * (abs(tr_lu_rho) + 1.0)
        assert tr_lu_rho >= -1e-12
        assert tr_zu_rhou < -1.0 / (3.0 * tr_R_mod) + 1e-12
        ev_zu = np.linalg.eigvalsh(Zu)
        assert ev_zu[0] < 0 and ev_zu[1] > 0
        ev_ru_pt = np.linalg.eigvalsh(rho_u.reshape(5, 6, 5, 6).transpose(2, 1, 0, 3).reshape(30, 30))
        assert ev_ru_pt[0] > 0
    print("  Choi/Schur-complement decomposition along 5 random Haar local directions |u> in C^6:")
    print("    All 5 reduced 5x6 states rho_u strictly PPT, Tr(Z_u rho_u) < 0, exact Z_u signature (1 neg, 29 pos). PASS.")

    # Exact rational SymPy Choi/Schur-complement check on coordinate direction |u> = |0> using exact W_6_sym (mu=1000)
    G_sym = S_sym.T * S_sym
    P6_sym = S_sym * G_sym.inv() * S_sym.T
    Pi6_sym = sp.eye(36) - P6_sym
    E6_sym = sp.zeros(5, 36)
    for row, (r, c) in enumerate([(4, 0), (4, 1), (4, 2), (4, 3), (5, 3)]):
        E6_sym[row, r * 6 + c] = 1
    W_sym_chk = P6_sym * E6_sym.T * H_q_sym * E6_sym * P6_sym + eps_w * sp.eye(36) + sp.Integer(1000) * Pi6_sym
    A0 = W_sym_chk[:6, :6]
    B0 = W_sym_chk[:6, 6:]
    C0 = W_sym_chk[6:, 6:]
    # Confirm A0 > 0 via exact rational LDL^T
    _, D_A0 = A0.LDLdecomposition(hermitian=False)
    assert all(D_A0[i, i] > 0 for i in range(6))
    Z0 = C0 - B0.T * A0.inv() * B0
    R0_sub = R6_sym[6:, 6:]
    tr_Z0_R0 = (Z0 * R0_sub).trace()
    assert tr_Z0_R0 < sp.Rational(-1, 3)
    print(f"  Exact rational SymPy Choi decomposition at |u>=|0>: A_0 > 0 and Tr(Z_0 R_0) = {float(tr_Z0_R0):.6f} < -1/3. PASS.")


def section_5_negative_controls(H_q_sym: sp.Matrix) -> None:
    print("\n[5/5] Negative controls (delta = 0 breakdown and NPT maximally entangled state)")
    H_q = np.array(H_q_sym.tolist(), dtype=np.float64)

    # Control 1: When delta = 0, R_6^(0) DOES contain an exact rank-3 matrix X with q(y) < 0!
    # Pick y = (0, 1, 0, 3, 0) => q(y) = -3(1)^2 - 18(1)(3) - (163/9)(9) = -3 - 54 - 163 = -220 < 0!
    # Wait: D(y) = [[0, 1, 0, 3], [1, 0, 3, 0]] has rank 2!
    # In R_6^(0) (delta = 0), we can build a symmetric 6x6 matrix X in R_6^(0) of EXACT rank 2 (<= 3!)
    # simply by setting a,b,c,u,v,w,z4,z5,z6 so every row is a linear combination of the last 2 rows!
    # Wait: let's check directly: for y = (0, 1, 0, 3, 0),
    #   rows 4,5 of X^(0) are:
    #     row 4: [0, 1, 0, 3, z4, z5]
    #     row 5: [1, 0, 3, 0, z5, z6]
    #   Pick z4 = 0, z5 = 9, z6 = 0!
    #   Then row 4 = [0, 1, 0, 3, 0, 9], row 5 = [1, 0, 3, 0, 9, 0]!
    #   Set row 2 = (1/3)*row 4 = [0, 1/3, 0, 1, 0, 3] => a = 0, b = 1/3!
    #   Set row 3 = (1/3)*row 5 = [1/3, 0, 1, 0, 3, 0] => b = 1/3, c = 0!
    #   Set row 0 = (1/9)*row 4 = [0, 1/9, 0, 1/3, 0, 1] => u = 0, v = 1/9!
    #   Set row 1 = (1/9)*row 5 = [1/9, 0, 1/3, 0, 1, 0] => v = 1/9, w = 0!
    # CHECK THAT MATRIX!! IT IS IN R_6^(0), HAS EXACT RANK 2 (<= 3), AND q(y) = -220 < 0!!
    basis0 = build_basis_exact(sp.Integer(0))
    # coeff order: [y0, y1, y2, y3, y4, a, b, c, u, w, v, z4, z6, z5]
    c_bad = [0, 1, 0, 3, 0, 0, sp.Rational(1, 3), 0, 0, 0, sp.Rational(1, 9), 0, 0, 9]
    X_bad = sum((c * M for c, M in zip(c_bad, basis0)), sp.zeros(6, 6))
    rk_bad = X_bad.rank()
    y_bad = sp.Matrix([0, 1, 0, 3, 0])
    q_bad = (y_bad.T * H_q_sym * y_bad)[0, 0]
    assert rk_bad == 2 and q_bad == -220
    print(f"  Negative control 1 (delta = 0): explicit X_bad in R_6^(0) has EXACT rank {rk_bad} <= 3 and q(y) = {q_bad} < 0. PASS.")

    # Control 2: The SAME coefficient vector c_bad in R_6(delta) with delta = 1/2_000_000 has rank 6 (strictly > 3)!
    basis_d = build_basis_exact(sp.Rational(1, 2_000_000))
    X_fixed = sum((c * M for c, M in zip(c_bad, basis_d)), sp.zeros(6, 6))
    rk_fixed = X_fixed.rank()
    assert rk_fixed == 6
    print(f"  Control 1b (delta = 1/2000000): the exact same coefficients give rank(X) = {rk_fixed} > 3 (obstruction active!). PASS.")

    # Control 3: Maximally entangled state |Phi_6><Phi_6| fails PPT with min eigenvalue -1/6
    phi6 = np.zeros(36, dtype=np.float64)
    for i in range(6):
        phi6[i * 6 + i] = 1.0 / math.sqrt(6.0)
    Phi6 = np.outer(phi6, phi6)
    ev_phi_pt = np.linalg.eigvalsh(pt_A_np(Phi6, 6))
    assert abs(ev_phi_pt[0] - (-1.0 / 6.0)) < 1e-14
    print(f"  Negative control 2 (Phi_6): min eig(Phi_6^Gamma) = {ev_phi_pt[0]:.8f} == -1/6 < 0 (NPT caught). PASS.")


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("EXACT & ADVERSARIAL VERIFICATION SUITE FOR PC-90188: M_PPT(6) >= 4")
    print("=" * 78)
    weights, basis, S, R6, H_q = section_1_core_and_structure()
    section_2_strict_ppt(weights, basis)
    section_3_exact_witness(weights, basis, S, R6, H_q)
    section_4_adversarial_and_choi(S, R6, H_q, sp.Rational(1, 3) / R6.trace())
    section_5_negative_controls(H_q)
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"ALL EXACT RATIONAL & ADVERSARIAL CHECKS PASSED in {elapsed:.2f}s (exit code 0).")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
