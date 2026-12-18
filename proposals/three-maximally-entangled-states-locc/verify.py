#!/usr/bin/env python3
"""
Lightweight verification and candidate-checking suite for QIQCOP op_0c63e4d2400a95b1:
"LOCC discrimination of three maximally entangled states"

Self-tests (default `python3 verify.py`):
  1. Nathanson (2005, Prop. 1) d=3 product-measurement discrimination on non-Bell
     orthogonal maximally entangled triples constructed via circulant phase alignment.
  2. Nathanson (2013, Theorem 4 & Corollary 1) universal PPT POVM construction in
     d = 4, 5, 6 (exact spectrum bound M_i^{T_B} >= (1 - 4/d)/3 * I >= 0) plus the
     sharp boundary negative control at d = 3 where the closed-form formula has
     eigenvalue -1/9 < 0 (requiring Prop. 1 instead).
  3. Nathanson (2013, Theorem 1 & Appendix A) explicit d = 4 and d = 5 triples
     separating one-way LOCC from two-way LOCC:
       - verifies algebraic 1-way obstruction (A -> B and B -> A),
       - constructs the full exact separable POVM from the d = 4 two-way LOCC
         protocol tree (verifying completeness, exact discrimination, and product
         decomposition of every effect),
       - verifies the 5 x 15 partial isometry W_0^* in d = 5 (Appendix A.2).
  4. Wang et al. (2017) exceptional generalized Bell triple {I, X^2, Z^2} in d = 4
     and Lim (2026) block-Gram decomposition check (G >= (3/4)I -> singleton + pair).
  5. Positive and negative controls for the candidate checker (--check-json / --check-npz).

Candidate-checking mode:
  python3 verify.py --check-json candidate.json
  python3 verify.py --check-npz candidate.npz

Expected keys in JSON/NPZ:
  - U: array of shape (3, d, d), three unitary matrices with Tr(U_i^dag U_j) = d delta_{ij}
       representing |psi_i> = (I \otimes U_i)|Phi_d>.
  - Optional M: array of shape (3, d^2, d^2), candidate POVM {M_0, M_1, M_2}
                distinguishing {|psi_i>}.
  - Optional branches: (in JSON) list of product-operator lists representing a
                       separable / LOCC leaf decomposition M_i = sum_l A_{i,l} \otimes B_{i,l}
                       with A_{i,l} >= 0, B_{i,l} >= 0.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np


TOL = 1e-11


def max_entangled_state(d: int) -> np.ndarray:
    """Return canonical |Phi_d> = (1/sqrt(d)) sum_{r=0}^{d-1} |r, r>."""
    vec = np.zeros(d * d, dtype=np.complex128)
    for r in range(d):
        vec[r * d + r] = 1.0 / np.sqrt(d)
    return vec


def state_from_unitary(U: np.ndarray) -> np.ndarray:
    """Return |psi> = (I \otimes U)|Phi_d> in C^d \otimes C^d."""
    d = U.shape[0]
    phi = max_entangled_state(d)
    return np.kron(np.eye(d, dtype=np.complex128), U) @ phi


def partial_transpose_B(M: np.ndarray, d: int) -> np.ndarray:
    """Compute partial transpose on Bob's subsystem B for (d*d, d*d) operator."""
    return M.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)


def check_mes_triple(U_list: np.ndarray, tol: float = TOL) -> Tuple[bool, str, Dict[str, float]]:
    """Verify U_list has shape (3, d, d) of pairwise Hilbert-Schmidt orthogonal unitaries."""
    if U_list.ndim != 3 or U_list.shape[0] != 3 or U_list.shape[1] != U_list.shape[2]:
        return False, f"Expected shape (3, d, d), got {U_list.shape}", {}
    d = U_list.shape[1]
    if d < 2:
        return False, f"Dimension d={d} must be >= 2", {}

    max_unitary_err = 0.0
    max_ortho_err = 0.0
    max_marginal_err = 0.0
    psis = []

    for i in range(3):
        Ui = U_list[i]
        u_err = float(np.linalg.norm(Ui.conj().T @ Ui - np.eye(d), ord=np.inf))
        max_unitary_err = max(max_unitary_err, u_err)
        psi = state_from_unitary(Ui)
        psis.append(psi)
        rho = np.outer(psi, psi.conj())
        rho_A = np.trace(rho.reshape(d, d, d, d), axis1=1, axis2=3)
        m_err = float(np.linalg.norm(rho_A - np.eye(d) / d, ord=np.inf))
        max_marginal_err = max(max_marginal_err, m_err)

    for i in range(3):
        for j in range(3):
            tr_val = np.trace(U_list[i].conj().T @ U_list[j]) / d
            expected = 1.0 if i == j else 0.0
            max_ortho_err = max(max_ortho_err, float(abs(tr_val - expected)))

    ok = (max_unitary_err <= tol) and (max_ortho_err <= tol) and (max_marginal_err <= tol)
    metrics = {
        "d": float(d),
        "max_unitary_err": max_unitary_err,
        "max_ortho_err": max_ortho_err,
        "max_marginal_err": max_marginal_err,
    }
    msg = (
        f"d={d}: unitary_err={max_unitary_err:.2e}, "
        f"ortho_err={max_ortho_err:.2e}, marginal_err={max_marginal_err:.2e}"
    )
    return ok, msg, metrics


def test_nathanson_2005_qutrit() -> None:
    """
    Verify Nathanson (2005, Prop. 1) on non-Bell orthogonal MES triples in C^3 \otimes C^3.
    Construct B_1 = I_3, B_2 = diag(1, w, w^2), B_3 = B_2 V^dag diag(1, w, w^2) V
    where V = U1 * C_circ * U2^dag is a phase-shifted circulant unitary.
    """
    w = np.exp(2j * np.pi / 3.0)
    B1 = np.eye(3, dtype=np.complex128)
    B2 = np.diag([1.0, w, w**2])

    # Build a generic non-trivial 3x3 circulant unitary via DFT of unit-modulus eigenvalues
    F3 = np.array([[w ** (j * k) for k in range(3)] for j in range(3)], dtype=np.complex128) / np.sqrt(3.0)
    phases_circ = np.exp(1j * np.array([0.37, -1.12, 2.05]))
    V_circ = F3 @ np.diag(phases_circ) @ F3.conj().T

    # Apply random diagonal phase shifts U1, U2 so V has nontrivial phases before Prop 1 adjustment
    U1 = np.diag(np.exp(1j * np.array([0.0, 0.81, -1.43])))
    U2 = np.diag(np.exp(1j * np.array([0.0, -0.55, 1.19])))
    V = U1.conj().T @ V_circ @ U2

    # Eigenvectors of B3^dag B2 are columns f_j of V^dag (so <e_i | f_j> = V^dag_{ij}? Wait:
    # B2^dag B1 = B2^dag has eigenbasis |e_i> = |i> with eigenvalues w^{-i} = w^{2i},
    # or equivalently B1^dag B2 = diag(1, w, w^2) has |e_i> = |i>.
    # Take B3 = B2 @ V @ diag(1, w, w^2) @ V^dag so B2^dag B3 = V diag(1, w, w^2) V^dag,
    # hence <e_i | f_j> = V_{ij}!)
    B3 = B2 @ V @ B2 @ V.conj().T
    ok, msg, _ = check_mes_triple(np.stack([B1, B2, B3]))
    assert ok, f"qutrit triple invalid: {msg}"

    # Verify this is NOT a generalized Bell triple (B3 is dense, non-monomial)
    assert np.min(np.abs(B3)) > 0.05, "Expected dense non-Bell B3"

    # Execute Nathanson (2005) Prop. 1 constructive phase alignment on V_{ij} = <e_i | f_j>
    # Step 1: check |V_{ij}| depends only on (j - i) mod 3
    for offset in range(3):
        mags = [abs(V[i, (i + offset) % 3]) for i in range(3)]
        assert max(mags) - min(mags) < 1e-12

    # Step 2: compute phase adjustments without 2*pi branch-cut ambiguity
    # Align rows by D1 = diag(1, e^{i alpha}, e^{i beta}) and cols by D2 = diag(1, e^{i gamma}, e^{i delta})
    # so that V' = D1 V D2^dag is circulant: V'[0,0]=V'[1,1]=V'[2,2], V'[0,1]=V'[1,2]=V'[2,0], V'[0,2]=V'[1,0]=V'[2,1].
    # Multiplying the three congruences for rows 0 and 1 gives e^{3 i alpha} = prod_j (V[0,j]/|V[0,j]|) / (V[1,j]/|V[1,j]|).
    uV = V / np.abs(V)
    prod_01 = (uV[0, 0] / uV[1, 0]) * (uV[0, 1] / uV[1, 1]) * (uV[0, 2] / uV[1, 2])
    alpha = float(np.angle(prod_01) / 3.0)
    gamma = float(np.angle(np.exp(1j * alpha) * uV[1, 1] / uV[0, 0]))
    beta = float(np.angle((uV[0, 1] / uV[2, 0]) * np.exp(-1j * gamma)))
    delta = float(np.angle((uV[0, 2] / uV[1, 0]) * np.exp(-1j * alpha)))
    D1 = np.diag([1.0, np.exp(1j * alpha), np.exp(1j * beta)])
    D2 = np.diag([1.0, np.exp(1j * gamma), np.exp(1j * delta)])
    V_aligned = D1 @ V @ D2.conj().T

    # Verify V_aligned is circulant (depends only on (j - i) mod 3)
    circ_err = 0.0
    for offset in range(3):
        vals = [V_aligned[i, (i + offset) % 3] for i in range(3)]
        circ_err = max(circ_err, abs(vals[0] - vals[1]), abs(vals[1] - vals[2]))
    assert circ_err < 1e-12, f"Circulant alignment failed: {circ_err}"

    # Step 3: Alice measures in basis {conj(U)|x>} where U|x> = D1^dag F3 |x>
    # (absorbing D1 into |e_i> = D1^dag |i>!)
    U_alice = D1.conj().T @ F3
    max_cond_overlap = 0.0
    for x in range(3):
        ux = U_alice[:, x]
        cond_vecs = [B1 @ ux, B2 @ ux, B3 @ ux]
        for a in range(3):
            for b in range(a + 1, 3):
                max_cond_overlap = max(max_cond_overlap, abs(np.vdot(cond_vecs[a], cond_vecs[b])))
    assert max_cond_overlap < 1e-12, f"Conditional vectors not orthogonal: {max_cond_overlap}"
    print(f"[PASS] Nathanson (2005) Prop. 1 d=3 non-Bell triple: circ_err={circ_err:.2e}, max_cond_overlap={max_cond_overlap:.2e}")


def test_nathanson_2013_ppt_bound() -> None:
    """
    Verify Nathanson (2013, Theorem 4 & Corollary 1) PPT POVM:
      M_i = rho_i + (I - sum_j rho_j)/3
    Across d = 4, 5, 6 (PPT >= (1 - 4/d)/3 >= 0) and sharp failure at d = 3 (-1/9 < 0).
    """
    rng = np.random.default_rng(20261218)
    for d in [3, 4, 5, 6]:
        # Construct an orthogonal MES triple in U(d) using block-diagonal / phase-shifted unitaries
        # U_0 = I, U_1 = diag(e^{i theta_r}), U_2 = cyclic shift X * diag(e^{i phi_r})
        w = np.exp(2j * np.pi / d)
        U0 = np.eye(d, dtype=np.complex128)
        U1 = np.diag([w**r for r in range(d)])
        # Random orthogonal basis rotation V on U0, U1, U2 keeps orthogonality
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Q, _ = np.linalg.qr(A)
        X = np.roll(np.eye(d, dtype=np.complex128), 1, axis=0)
        U2 = X @ np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, size=d)))
        U_triple = np.stack([Q @ U0 @ Q.conj().T, Q @ U1 @ Q.conj().T, Q @ U2 @ Q.conj().T])
        ok, msg, _ = check_mes_triple(U_triple)
        assert ok, msg

        psis = [state_from_unitary(U_triple[i]) for i in range(3)]
        rhos = [np.outer(p, p.conj()) for p in psis]
        rho_sum = sum(rhos)
        Id = np.eye(d * d, dtype=np.complex128)
        Ms = [rhos[i] + (Id - rho_sum) / 3.0 for i in range(3)]

        # Check POVM validity and exact discrimination
        comp_err = float(np.linalg.norm(sum(Ms) - Id, ord=np.inf))
        disc_err = max(
            abs(np.real_if_close(np.trace(Ms[i] @ rhos[j])) - (1.0 if i == j else 0.0))
            for i in range(3) for j in range(3)
        )
        min_eval = min(float(np.min(np.linalg.eigvalsh(M))) for M in Ms)
        min_pt_eval = min(float(np.min(np.linalg.eigvalsh(partial_transpose_B(M, d)))) for M in Ms)
        bound = (1.0 - 4.0 / d) / 3.0

        assert comp_err < 1e-12 and disc_err < 1e-12 and min_eval >= -1e-12
        assert min_pt_eval >= bound - 1e-12, f"d={d}: {min_pt_eval} < {bound}"

        if d == 3:
            # Sharp negative control: closed-form formula is NOT PPT at d = 3 (bound = -1/9 < 0)
            assert min_pt_eval < -1e-3, f"Expected negative PT eigenvalue at d=3, got {min_pt_eval}"
            print(
                f"[PASS] Nathanson (2013) Thm 4 negative control d=3: "
                f"min_pt_eval={min_pt_eval:.6f} < 0 (bound={bound:.6f}, needs Prop. 1)"
            )
        else:
            assert min_pt_eval >= -1e-12
            print(
                f"[PASS] Nathanson (2013) Thm 4 PPT POVM d={d}: "
                f"min_eval={min_eval:.2e}, min_pt_eval={min_pt_eval:.6f} >= bound={bound:.6f}"
            )


def test_nathanson_2013_d4_and_d5_separation() -> None:
    """
    Verify Nathanson (2013, Theorem 1 & Appendix A):
      - d=4 triple (Eq. 196-200): verify 1-way LOCC algebraic obstruction (both A->B and B->A)
        and construct the full separable POVM {E_0, E_1, E_2} of the 2-way protocol tree,
        checking exact completeness, exact discrimination, and product-sum separability.
      - d=5 triple (Eq. 234-236): verify 1-way obstruction and Appendix A.2's 5x15 partial isometry W_0^*.
    """
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Y2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    # Generic phases with none of omega, gamma, conj(omega)*gamma real
    omega = np.exp(1j * 2.0 * np.pi / 5.0)
    gamma = np.exp(1j * 4.0 * np.pi / 7.0)
    assert abs(np.imag(omega)) > 0.1
    assert abs(np.imag(gamma)) > 0.1
    assert abs(np.imag(np.conj(omega) * gamma)) > 0.1

    T_omega = np.diag([omega, 1.0])
    T_gamma = np.diag([gamma, 1.0])
    U0 = np.eye(4, dtype=np.complex128)
    U1 = np.kron(T_omega, X2)
    U2 = np.kron(T_gamma, Z2)
    U_d4 = np.stack([U0, U1, U2])
    ok, msg, _ = check_mes_triple(U_d4)
    assert ok, msg

    # 1-way LOCC obstruction check (both A->B via U_i^dag U_j and B->A via U_j U_i^dag):
    # Any Hermitian PSD M = [[A, C^*], [C, B]] satisfying Tr(U_i^dag U_j M) = 0 (i != j)
    # forces Tr(XA) = Tr(YA) = Tr(ZA) = 0, so A = t * I_2, hence rank(M) >= 2 whenever A != 0.
    # Let's test this explicitly on 20 random PSD matrices projected onto the orthogonal complement
    # or solved directly via nullspace of the 6 real linear equations for M_2x2 blocks:
    rng = np.random.default_rng(42)
    for direction, rels in [
        ("A->B", [U0.conj().T @ U1, U0.conj().T @ U2, U1.conj().T @ U2]),
        ("B->A", [U1 @ U0.conj().T, U2 @ U0.conj().T, U2 @ U1.conj().T]),
    ]:
        # Build 6 real linear constraints on 16 real parameters of Hermitian 4x4 matrix M
        # Basis of 4x4 Hermitian matrices: diagonal (4) + Re/Im off-diagonals (12)
        H_basis = []
        for r in range(4):
            E = np.zeros((4, 4), dtype=np.complex128)
            E[r, r] = 1.0
            H_basis.append(E)
            for c in range(r + 1, 4):
                E1 = np.zeros((4, 4), dtype=np.complex128)
                E1[r, c] = E1[c, r] = 1.0
                H_basis.append(E1)
                E2 = np.zeros((4, 4), dtype=np.complex128)
                E2[r, c] = 1j
                E2[c, r] = -1j
                H_basis.append(E2)
        rows = []
        for R in rels:
            rows.append([float(np.real(np.trace(R @ H))) for H in H_basis])
            rows.append([float(np.imag(np.trace(R @ H))) for H in H_basis])
        A_lin = np.array(rows)
        _, svals, Vt = np.linalg.svd(A_lin, full_matrices=True)
        null_dim = int(np.sum(svals < 1e-10)) + (16 - len(svals))
        null_vecs = Vt[len(svals) - int(np.sum(svals < 1e-10)):]
        # Every Hermitian M in the nullspace must have top-left 2x2 block A proportional to I_2
        max_dev_I2 = 0.0
        for v in null_vecs:
            M = sum(v[k] * H_basis[k] for k in range(16))
            A_block = M[:2, :2]
            t = np.trace(A_block) / 2.0
            max_dev_I2 = max(max_dev_I2, float(np.linalg.norm(A_block - t * I2)))
        assert max_dev_I2 < 1e-12, f"d=4 {direction} A-block not scalar: {max_dev_I2}"

    # Construct the exact 2-way LOCC protocol for d=4 (Appendix A.1) and assemble its separable POVM
    # Step (4): Find j in {0,1,2,3} (sigma_j in {I, X, Y, Z}) so {1, omega', gamma'} contains 0 in convex hull
    paulis = [I2, X2, Y2, Z2]
    chosen_j = None
    omega_p, gamma_p = omega, gamma
    W_j = None
    for j_idx, sig in enumerate(paulis):
        W_cand = np.kron(np.diag([1.0, 0.0]), sig) + np.kron(np.diag([0.0, 1.0]), I2)
        # Note: W_cand (T_alpha \otimes X) W_cand^\dag:
        # sig X sig^\dag = +X for I, X and -X for Y, Z; sig Z sig^\dag = +Z for I, Z and -Z for X, Y.
        s1 = 1.0 if j_idx in (0, 1) else -1.0
        s2 = 1.0 if j_idx in (0, 3) else -1.0
        w_cand = s1 * omega
        g_cand = s2 * gamma
        im1 = np.imag(np.conj(w_cand))
        im2 = np.imag(g_cand)
        im3 = np.imag(np.conj(g_cand) * w_cand)
        if (im1 > 0 and im2 > 0 and im3 > 0) or (im1 < 0 and im2 < 0 and im3 < 0):
            chosen_j = j_idx
            omega_p, gamma_p = w_cand, g_cand
            W_j = W_cand
            break
    assert chosen_j is not None and W_j is not None

    # Weights p = (p0, p1, p2) orthogonal to (1, omega', gamma')
    p = np.array([
        abs(np.imag(np.conj(gamma_p) * omega_p)),
        abs(np.imag(gamma_p)),
        abs(np.imag(omega_p)),
    ])
    assert abs(p[0] + p[1] * omega_p + p[2] * gamma_p) < 1e-12

    # Assemble separable POVM E_i = sum_branches A_branch \otimes B_branch
    # Initial local unitary rotation: conj(W_j) \otimes W_j
    E_sep = [np.zeros((16, 16), dtype=np.complex128) for _ in range(3)]
    product_terms: List[Tuple[int, np.ndarray, np.ndarray]] = []
    alphas = [1.0 + 0j, omega_p, gamma_p]

    # Alice measures A_{1,k} = |a_k><a_k| \otimes I_2 on A1 A2 (k in {0, 1})
    for k in (0, 1):
        a_k = np.array([1.0, (-1.0) ** k], dtype=np.complex128) / np.sqrt(2.0)
        Pa_k = np.outer(a_k, a_k.conj())
        # Bob's 3-outcome elimination POVM on B1 (with corrected minus sign matching |b><T_alpha a|=0)
        for elim in (0, 1, 2):
            b_vec = np.array([1.0, -((-1.0) ** k) * np.conj(alphas[elim])], dtype=np.complex128) / np.sqrt(2.0)
            Pb_elim = (2.0 * p[elim] / np.sum(p)) * np.outer(b_vec, b_vec.conj())

            # Remaining 2 Bell states on A2 B2: {0, 1, 2} \ {elim}
            # Pair {0,1} (I, X): Z-basis; Pair {0,2} (I, Z): X-basis; Pair {1,2} (X, Z): Y-basis
            rem = [idx for idx in (0, 1, 2) if idx != elim]
            if rem == [0, 1]:
                # |Phi+> = (|00>+|11>)/sqrt(2), |Psi+> = (|01>+|10>)/sqrt(2) -> both measure Z
                basis = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
                # outcome (r_A, r_B): same -> 0, diff -> 1
                pairs = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
            elif rem == [0, 2]:
                # |Phi+> = (|+ +>+|- ->)/sqrt(2), |Phi-> = (|+ ->+|- +>)/sqrt(2) -> both measure X
                basis = [np.array([1.0, 1.0]) / np.sqrt(2.0), np.array([1.0, -1.0]) / np.sqrt(2.0)]
                pairs = [(0, 0, 0), (1, 1, 0), (0, 1, 2), (1, 0, 2)]
            else:
                # rem == [1, 2]: |Psi+> = (|01>+|10>)/sqrt(2) vs |Phi-> = (|00>-|11>)/sqrt(2) -> both measure Z
                basis = [np.array([1.0, 0.0], dtype=np.complex128), np.array([0.0, 1.0], dtype=np.complex128)]
                pairs = [(0, 1, 1), (1, 0, 1), (0, 0, 2), (1, 1, 2)]

            for rA, rB, label in pairs:
                A_loc = W_j.T @ np.kron(Pa_k, np.outer(basis[rA], basis[rA].conj())) @ W_j.conj()
                B_loc = W_j.conj().T @ np.kron(Pb_elim, np.outer(basis[rB], basis[rB].conj())) @ W_j
                product_terms.append((label, A_loc, B_loc))
                E_sep[label] += np.kron(A_loc, B_loc)

    # Verify separable POVM completeness, positivity, and exact discrimination on original d=4 states
    psis_d4 = [state_from_unitary(U_d4[i]) for i in range(3)]
    comp_err = float(np.linalg.norm(sum(E_sep) - np.eye(16), ord=np.inf))
    disc_err = max(
        abs(np.vdot(psis_d4[j], E_sep[i] @ psis_d4[j]) - (1.0 if i == j else 0.0))
        for i in range(3) for j in range(3)
    )
    assert comp_err < 1e-12, f"d=4 2-way POVM completeness err: {comp_err}"
    assert disc_err < 1e-12, f"d=4 2-way POVM discrimination err: {disc_err}"
    print(
        f"[PASS] Nathanson (2013) Thm 1 d=4 separation: 1-way obstructed (A->B & B->A), "
        f"2-way tree ({len(product_terms)} product leaves) comp_err={comp_err:.2e}, disc_err={disc_err:.2e}"
    )

    # Verify d=5 example (Eq. 234-236) and Appendix A.2's 5 x 15 partial isometry W_0^*
    P3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.complex128)
    U1_d5 = np.block([[omega * X2, np.zeros((2, 3))], [np.zeros((3, 2)), P3]])
    U2_d5 = np.block([[gamma * Z2, np.zeros((2, 3))], [np.zeros((3, 2)), P3 @ P3]])
    U_d5 = np.stack([np.eye(5, dtype=np.complex128), U1_d5, U2_d5])
    ok5, msg5, _ = check_mes_triple(U_d5)
    assert ok5, msg5

    # Construct the 5 x 15 matrix W_0^* from Appendix A.2 (Eq. 447-448)
    s3 = np.sqrt(3.0)
    s32 = np.sqrt(1.5)
    s10 = np.sqrt(10.0)
    w_bar = np.conj(omega)
    g_bar = np.conj(gamma)
    iwg = 1j * omega * g_bar
    W0_star = np.array([
        [s3, -s3, 0, 0, s32, -s32, s32, -s32, s32, -s32, s32, -s32, 0, 0, 0],
        [0, 0, s3, -s3, s32, -s32, -s32, s32, -1j * s32, 1j * s32, 1j * s32, -1j * s32, 0, 0, 0],
        [1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, s10, 0, 0],
        [0, 0, 0, 0, -w_bar, -w_bar, w_bar, w_bar, 1, 1, 1, 1, 0, s10, 0],
        [-g_bar, -g_bar, g_bar, g_bar, 0, 0, 0, 0, -iwg, -iwg, iwg, iwg, 0, 0, s10],
    ], dtype=np.complex128) / np.sqrt(18.0)
    W0 = W0_star.conj().T
    iso_err = float(np.linalg.norm(W0_star @ W0 - np.eye(5), ord=np.inf))
    assert iso_err < 1e-12, f"d=5 W0^* partial isometry err: {iso_err}"
    A0 = np.diag([1.0 / 3.0, 1.0 / 3.0, 1.0, 0.0, 0.0])
    diag_err = 0.0
    for i in range(3):
        for j in range(3):
            if i != j:
                M_ij = W0 @ U_d5[i] @ A0 @ U_d5[j].conj().T @ W0_star
                diag_err = max(diag_err, float(np.max(np.abs(np.diag(M_ij)))))
    assert diag_err < 1e-12, f"d=5 W0 conditional diag err: {diag_err}"
    print(f"[PASS] Nathanson (2013) d=5 Appendix A.2: iso_err={iso_err:.2e}, cond_diag_err={diag_err:.2e}")


def test_wang2017_and_lim2026_mechanisms() -> None:
    """
    1. Verify Wang et al. (2017) Exceptional Case 1 in d=4: generalized Bell triple {I, X^2, Z^2}
       is distinguished by Alice measuring {|0> +/- |1>, |2> +/- |3>}.
    2. Verify Lim (2026, arXiv:2610.04288) block-Gram decomposition Lemma S2/Prop S2:
       Given k=3 conditional isometries W_i with C_{ij} = W_i^dag W_j, Tr(C_{ij})=0, ||C_{ij}|| <= 1/8,
       verify G >= (3/4)I and G = sum_i X_i + sum_{i<j} X_{ij} yields an exact Bob POVM reducing
       to singletons/orthogonal pairs.
    """
    # Part 1: Wang et al. (2017) d=4 generalized Bell exceptional case {I, X^2, Z^2}
    X4 = np.roll(np.eye(4, dtype=np.complex128), 1, axis=0)
    Z4 = np.diag([1j**k for k in range(4)])
    U_gb = np.stack([np.eye(4, dtype=np.complex128), X4 @ X4, Z4 @ Z4])
    ok, msg, _ = check_mes_triple(U_gb)
    assert ok, msg
    # Note: Wang et al. use (U \otimes I)|Phi_4>, equivalent to (I \otimes U^T)|Phi_4>; here X^2, Z^2 are symmetric.
    alice_basis = [
        np.array([1, 1, 0, 0], dtype=np.complex128) / np.sqrt(2.0),
        np.array([1, -1, 0, 0], dtype=np.complex128) / np.sqrt(2.0),
        np.array([0, 0, 1, 1], dtype=np.complex128) / np.sqrt(2.0),
        np.array([0, 0, 1, -1], dtype=np.complex128) / np.sqrt(2.0),
    ]
    max_ov = 0.0
    for a_vec in alice_basis:
        cond = [U_gb[i].T @ a_vec for i in range(3)]
        for i in range(3):
            for j in range(i + 1, 3):
                max_ov = max(max_ov, abs(np.vdot(cond[i], cond[j])))
    assert max_ov < 1e-12
    print(f"[PASS] Wang et al. (2017) d=4 generalized Bell {{I, X^2, Z^2}} 1-way LOCC: max_ov={max_ov:.2e}")

    # Part 2: Lim (2026, arXiv:2610.04288) block-Gram decomposition on synthetic r=4 conditional matrices
    # satisfying Tr(C_{ij}) = 0 and ||C_{ij}||_op <= 1/8 = 1/(4(k-1)) for k=3
    rng = np.random.default_rng(20261003)
    r = 4
    # Build isometries W_i: C^r -> C^{16} (via QR of perturbations around orthogonal subspaces)
    dim_B = 16
    Q_base, _ = np.linalg.qr(rng.normal(size=(dim_B, 3 * r)) + 1j * rng.normal(size=(dim_B, 3 * r)))
    W = [Q_base[:, i * r:(i + 1) * r].copy() for i in range(3)]
    # Add small traceless coupling from W_0 into W_1, W_2 while keeping isometries
    eps = 0.08
    # Construct C_{ij} directly and verify polar-decomposition Gram factorization
    # Perturb W_1 = (W_1 + eps * P_0) normalized? Better: take W_1_raw = W_1 + eps * (W_0 @ H01),
    # where Tr(H01) = 0, then normalize W_1 via polar/QR? No, to keep Tr(W_0^\dag W_1) = 0,
    # subtract projection onto W_0? No, just verify Prop S2 directly on a valid Gram matrix G = W^\dag W
    # where we construct H_{ij} traceless with ||H_{ij}|| <= 0.125 and check W = sqrt(G) gives valid W_i!
    C = [[np.eye(r, dtype=np.complex128) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(i + 1, 3):
            M = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
            M -= np.trace(M) / r * np.eye(r)
            M *= 0.10 / np.linalg.norm(M, ord=2)
            C[i][j] = M
            C[j][i] = M.conj().T
    G = np.block([[C[i][j] for j in range(3)] for i in range(3)])
    evals_G = np.linalg.eigvalsh(G)
    assert np.min(evals_G) >= 0.75 - 1e-12, f"G eigenvalue < 3/4: {np.min(evals_G)}"

    # Factor G = W_all^\dag W_all with W_all in C^{3r \times 3r}, so W_i = W_all[:, i*r:(i+1)*r] are isometries
    vals, vecs = np.linalg.eigh(G)
    W_all = np.diag(np.sqrt(vals)) @ vecs.conj().T
    W_list = [W_all[:, i * r:(i + 1) * r] for i in range(3)]
    R_all = W_all @ np.linalg.inv(G)
    P_T = R_all @ W_all.conj().T

    # Construct D_{ij} = (C_{ij} C_{ij}^\dag)^{1/2} and pair/singleton operators X_{ij}, X_i
    def sqrt_psd(A: np.ndarray) -> np.ndarray:
        ev, U = np.linalg.eigh(0.5 * (A + A.conj().T))
        return U @ np.diag(np.sqrt(np.maximum(ev, 0.0))) @ U.conj().T

    B_effects = []
    for i in range(3):
        D_sum = np.zeros((r, r), dtype=np.complex128)
        for j in range(3):
            if j != i:
                D_sum += sqrt_psd(C[i][j] @ C[i][j].conj().T)
        R_i = np.eye(r, dtype=np.complex128) - D_sum
        assert np.min(np.linalg.eigvalsh(R_i)) >= 0.75 - 1e-12
        X_i = np.zeros((3 * r, 3 * r), dtype=np.complex128)
        X_i[i * r:(i + 1) * r, i * r:(i + 1) * r] = R_i
        B_i = R_all @ X_i @ R_all.conj().T + (np.eye(3 * r) - P_T) / 3.0
        B_effects.append(("singleton", (i,), B_i))

    for i in range(3):
        for j in range(i + 1, 3):
            D_ij = sqrt_psd(C[i][j] @ C[i][j].conj().T)
            D_ji = sqrt_psd(C[i][j].conj().T @ C[i][j])
            X_ij = np.zeros((3 * r, 3 * r), dtype=np.complex128)
            X_ij[i * r:(i + 1) * r, i * r:(i + 1) * r] = D_ij
            X_ij[i * r:(i + 1) * r, j * r:(j + 1) * r] = C[i][j]
            X_ij[j * r:(j + 1) * r, i * r:(i + 1) * r] = C[i][j].conj().T
            X_ij[j * r:(j + 1) * r, j * r:(j + 1) * r] = D_ji
            assert np.min(np.linalg.eigvalsh(X_ij)) >= -1e-12
            B_ij = R_all @ X_ij @ R_all.conj().T
            B_effects.append(("pair", (i, j), B_ij))

    povm_sum_err = float(np.linalg.norm(sum(b[2] for b in B_effects) - np.eye(3 * r), ord=np.inf))
    assert povm_sum_err < 1e-12
    # Check each pair outcome kills the 3rd state and preserves orthogonality Tr(W_i^\dag B_{ij} W_j) = 0
    max_elim_err = 0.0
    max_pair_orth_err = 0.0
    for kind, lbls, B_eff in B_effects:
        for t in range(3):
            ov_diag = np.linalg.norm(W_list[t].conj().T @ B_eff @ W_list[t], ord=np.inf)
            if t not in lbls:
                max_elim_err = max(max_elim_err, float(ov_diag))
        if kind == "pair":
            i, j = lbls
            tr_pair = abs(np.trace(W_list[i].conj().T @ B_eff @ W_list[j]))
            max_pair_orth_err = max(max_pair_orth_err, float(tr_pair))
    assert max_elim_err < 1e-12 and max_pair_orth_err < 1e-12
    print(
        f"[PASS] Lim (2026) Prop. S2 block-Gram decomposition (k=3, r={r}): "
        f"min_eval(G)={np.min(evals_G):.4f}>=0.75, sum_err={povm_sum_err:.2e}, "
        f"elim_err={max_elim_err:.2e}, pair_orth_err={max_pair_orth_err:.2e}"
    )

    # Part 3: Nathanson (2013, Theorem 3) 1-way LOCC average error bound p_err <= 2 / (3d)
    # Test on d=4 one-way-indistinguishable triple with U_0=I, U_1=diag(T_w, ...) -> after local rotation,
    # U_1 is diagonalized as D_1; averaged POVM Pi_0 = |psi_0><psi_0| + R/d, Pi_1 = |psi_1><psi_1| + R/d,
    # Pi_2 = I - Pi_0 - Pi_1, where R = sum_{i != j} |i,j><i,j|.
    for d in (4, 5):
        w_ph = np.exp(1j * 0.73)
        g_ph = np.exp(1j * 1.91)
        X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
        Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
        if d == 4:
            U1_loc = np.kron(np.diag([w_ph, 1.0]), X2)
            U2_loc = np.kron(np.diag([g_ph, 1.0]), Z2)
        else:
            P3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.complex128)
            U1_loc = np.block([[w_ph * X2, np.zeros((2, 3))], [np.zeros((3, 2)), P3]])
            U2_loc = np.block([[g_ph * Z2, np.zeros((2, 3))], [np.zeros((3, 2)), P3 @ P3]])
        # Diagonalize U1_loc = V D V^dag; local unitary (conj(V) \otimes V^dag) maps U0=I->I, U1->D, U2->V^dag U2 V
        eigvals, V_eig = np.linalg.eig(U1_loc)
        # Re-orthogonalize V_eig for safety via QR on Schur/eigh? Use unitary diagonalization via Schur or SVD?
        # Wait: U1_loc is unitary (normal), so eigh on Hermitian/anti-Hermitian or Schur gives exact unitary V_eig
        # Actually np.linalg.eig on unitary with distinct eigenvalues gives orthogonal cols; let's use QR/svd or explicit check
        V_eig, _ = np.linalg.qr(V_eig) if np.linalg.norm(V_eig.conj().T @ V_eig - np.eye(d)) > 1e-10 else (V_eig, None)
        assert np.linalg.norm(V_eig.conj().T @ U1_loc @ V_eig - np.diag(np.diag(V_eig.conj().T @ U1_loc @ V_eig)), ord=np.inf) < 1e-10
        U_rot = [
            np.eye(d, dtype=np.complex128),
            np.diag(np.diag(V_eig.conj().T @ U1_loc @ V_eig)),
            V_eig.conj().T @ U2_loc @ V_eig,
        ]
        psis_r = [state_from_unitary(u) for u in U_rot]
        rhos_r = [np.outer(p, p.conj()) for p in psis_r]
        R_mat = np.diag([0.0 if (idx // d) == (idx % d) else 1.0 for idx in range(d * d)])
        Pi0 = rhos_r[0] + R_mat / d
        Pi1 = rhos_r[1] + R_mat / d
        Pi2 = np.eye(d * d) - Pi0 - Pi1
        assert np.min(np.linalg.eigvalsh(Pi2)) >= -1e-12
        p_err = 1.0 - (
            np.real(np.trace(Pi0 @ rhos_r[0]))
            + np.real(np.trace(Pi1 @ rhos_r[1]))
            + np.real(np.trace(Pi2 @ rhos_r[2]))
        ) / 3.0
        assert p_err <= 2.0 / (3.0 * d) + 1e-12, f"d={d}: p_err={p_err} > {2/(3*d)}"
        print(f"[PASS] Nathanson (2013) Thm 3 1-way error bound d={d}: p_err={p_err:.6f} <= 2/(3d)={2/(3*d):.6f}")

    # Part 4: Abdul-Hadi (Dec 16, 2026, Zenodo 25297401) Sec. 5 rational quaternionic filtering benchmark
    # Quaternionic map i -> iZ, j -> iY, k -> iX on unit columns q_0, q_1, q_2 in H^2 -> 4x2 complex isometries T_i
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Y2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)

    def quat_block(a: float, b: float, c: float, d_q: float) -> np.ndarray:
        return a * I2 + b * (1j * Z2) + c * (1j * Y2) + d_q * (1j * X2)

    T0 = np.vstack([quat_block(1.0, 0.0, 0.0, 0.0), quat_block(0.0, 0.0, 0.0, 0.0)])
    T1 = np.vstack([quat_block(0.0, 3.0 / 5.0, 0.0, 0.0), quat_block(4.0 / 5.0, 0.0, 0.0, 0.0)])
    T2 = np.vstack([quat_block(0.0, 0.0, 3.0 / 5.0, 0.0), quat_block(0.0, 12.0 / 25.0, 0.0, 16.0 / 25.0)])
    Ts = [T0, T1, T2]
    for idx_t in range(3):
        assert np.linalg.norm(Ts[idx_t].conj().T @ Ts[idx_t] - I2, ord=np.inf) < 1e-14
        for jdx_t in range(idx_t + 1, 3):
            assert abs(np.real(np.trace(Ts[idx_t].conj().T @ Ts[jdx_t]))) < 1e-14

    F1 = np.diag([1.0, 1.0, 45.0 / 64.0, 45.0 / 64.0])
    F2 = np.diag([0.0, 0.0, 19.0 / 64.0, 19.0 / 64.0])
    assert np.linalg.norm(F1 + F2 - np.eye(4), ord=np.inf) < 1e-15

    # Outcome 1 (F1): qubit X2-eigenbasis; Outcome 2 (F2): eliminates label 0, qubit Y2-eigenbasis
    x_basis = [np.array([1.0, 1.0]) / np.sqrt(2.0), np.array([1.0, -1.0]) / np.sqrt(2.0)]
    y_basis = [np.array([1.0, 1j]) / np.sqrt(2.0), np.array([1.0, -1j]) / np.sqrt(2.0)]
    p1 = [0.5 * float(np.real(np.trace(T.conj().T @ F1 @ T))) for T in Ts]
    p2 = [0.5 * float(np.real(np.trace(T.conj().T @ F2 @ T))) for T in Ts]
    assert np.allclose(p1, [1.0, 0.81, 0.81], atol=1e-14)
    assert np.allclose(p2, [0.0, 0.19, 0.19], atol=1e-14)
    max_ov_filt = 0.0
    for F_op, q_basis in [(F1, x_basis), (F2, y_basis)]:
        sF = np.sqrt(F_op)
        for bv in q_basis:
            vecs = [sF @ T @ bv for T in Ts]
            for a in range(3):
                for c in range(a + 1, 3):
                    max_ov_filt = max(max_ov_filt, abs(np.vdot(vecs[a], vecs[c])))
    assert max_ov_filt < 1e-14
    print(f"[PASS] Abdul-Hadi (2026, Zenodo 25297401) Sec. 5 filtering: p1={p1}, p2={p2}, max_ov={max_ov_filt:.2e}")


def _decode_complex(obj: Any) -> np.ndarray:
    """Decode JSON complex matrix representation (nested lists, [re, im] pairs, or {real, imag})."""
    if isinstance(obj, dict) and "real" in obj and "imag" in obj:
        return np.asarray(obj["real"], dtype=np.float64) + 1j * np.asarray(obj["imag"], dtype=np.float64)
    arr = np.asarray(obj)
    if arr.dtype.kind in ("i", "u", "f", "c"):
        if arr.ndim >= 1 and arr.shape[-1] == 2 and not np.iscomplexobj(arr):
            # Ambiguous only for 2x2 real matrices, so only treat trailing dim 2 as (re,im) if explicitly requested
            pass
        return arr.astype(np.complex128)
    # Handle nested [re, im] or string complex literals
    def conv(x: Any) -> complex:
        if isinstance(x, (int, float)):
            return complex(x, 0.0)
        if isinstance(x, str):
            return complex(x)
        if isinstance(x, (list, tuple)) and len(x) == 2 and all(isinstance(v, (int, float)) for v in x):
            return complex(x[0], x[1])
        raise ValueError(f"Unsupported complex entry: {x!r}")

    def rec(x: Any) -> Any:
        if isinstance(x, list) and x and not (len(x) == 2 and all(isinstance(v, (int, float)) for v in x)):
            return [rec(v) for v in x]
        return conv(x)

    return np.asarray(rec(obj), dtype=np.complex128)


def verify_candidate(data: Dict[str, Any], tol: float = 1e-10) -> Tuple[bool, str]:
    """Verify a submitted candidate triple U (and optional POVM M / separable branches)."""
    if "U" not in data:
        return False, "Candidate missing required key 'U' of shape (3, d, d)."
    U = data["U"]
    ok, msg, metrics = check_mes_triple(U, tol=tol)
    if not ok:
        return False, f"Invalid MES triple: {msg}"
    d = int(metrics["d"])

    if "M" in data:
        M = data["M"]
        if M.shape != (3, d * d, d * d):
            return False, f"Expected M shape (3, {d*d}, {d*d}), got {M.shape}"
        comp_err = float(np.linalg.norm(np.sum(M, axis=0) - np.eye(d * d), ord=np.inf))
        if comp_err > tol:
            return False, f"POVM completeness failed: ||sum M_i - I||_inf = {comp_err:.3e}"
        psis = [state_from_unitary(U[i]) for i in range(3)]
        for i in range(3):
            evals = np.linalg.eigvalsh(0.5 * (M[i] + M[i].conj().T))
            if float(np.min(evals)) < -tol:
                return False, f"M[{i}] not PSD: min_eval = {np.min(evals):.3e}"
            pt_evals = np.linalg.eigvalsh(partial_transpose_B(0.5 * (M[i] + M[i].conj().T), d))
            if float(np.min(pt_evals)) < -tol:
                return False, f"M[{i}] fails PPT necessary condition: min_pt_eval = {np.min(pt_evals):.3e}"
            for j in range(3):
                prob = complex(np.vdot(psis[j], M[i] @ psis[j]))
                expected = 1.0 if i == j else 0.0
                if abs(prob - expected) > tol:
                    return False, f"Discrimination failed at (i={i}, j={j}): <psi_j|M_i|psi_j> = {prob}"

    if "branches" in data:
        branches = data["branches"]
        if not isinstance(branches, list) or len(branches) != 3:
            return False, "Expected 'branches' to be a list of 3 outcome term-lists."
        M_recon = []
        for i in range(3):
            M_i = np.zeros((d * d, d * d), dtype=np.complex128)
            for term in branches[i]:
                A = _decode_complex(term["A"])
                B = _decode_complex(term["B"])
                if A.shape != (d, d) or B.shape != (d, d):
                    return False, f"Branch operator shape mismatch at outcome {i}"
                if np.min(np.linalg.eigvalsh(0.5 * (A + A.conj().T))) < -tol:
                    return False, f"Non-PSD A factor in branch of outcome {i}"
                if np.min(np.linalg.eigvalsh(0.5 * (B + B.conj().T))) < -tol:
                    return False, f"Non-PSD B factor in branch of outcome {i}"
                M_i += np.kron(A, B)
            M_recon.append(M_i)
        M_arr = np.stack(M_recon)
        if "M" in data:
            diff = float(np.max(np.abs(M_arr - data["M"])))
            if diff > tol:
                return False, f"Separable branches do not match M: diff={diff:.3e}"
        return verify_candidate({"U": U, "M": M_arr}, tol=tol)

    return True, f"Candidate ACCEPTED ({msg})"


def test_candidate_controls() -> None:
    """Positive and negative controls for verify_candidate."""
    # Positive control: d=3 generalized Bell triple with product POVM
    w = np.exp(2j * np.pi / 3.0)
    Z3 = np.diag([1.0, w, w**2])
    U_pos = np.stack([np.eye(3, dtype=np.complex128), Z3, Z3 @ Z3])
    F3 = np.array([[w ** (j * k) for k in range(3)] for j in range(3)], dtype=np.complex128) / np.sqrt(3.0)
    # States are (I \otimes Z^a)|Phi_3>. Alice measures F3^* basis, Bob measures F3 basis.
    M_pos = np.zeros((3, 9, 9), dtype=np.complex128)
    branches_pos = [[], [], []]
    for x in range(3):
        ax = F3[:, x].conj()
        Ax = np.outer(ax, ax.conj())
        for a in range(3):
            # (I \otimes Z^a) F3[:, x] = F3[:, (x+a)%3] (since Z F3[:, x] = F3[:, (x+1)%3]!)
            bx = F3[:, (x + a) % 3]
            Bx = np.outer(bx, bx.conj())
            branches_pos[a].append({"A": Ax, "B": Bx})
            M_pos[a] += np.kron(Ax, Bx)
    ok_pos, msg_pos = verify_candidate({"U": U_pos, "M": M_pos, "branches": branches_pos})
    assert ok_pos, msg_pos

    # Negative control 1: non-orthogonal unitary triple
    U_bad_orth = U_pos.copy()
    U_bad_orth[2] = U_pos[1]
    ok1, m1 = verify_candidate({"U": U_bad_orth})
    assert not ok1, "Should reject duplicate/non-orthogonal triple"

    # Negative control 2: non-unitary (non-maximally-entangled) matrix with Tr=0
    U_non_mes = U_pos.copy()
    U_non_mes[1] = np.diag([np.sqrt(1.5), -np.sqrt(1.5), 0.0])
    ok2, m2 = verify_candidate({"U": U_non_mes})
    assert not ok2, "Should reject non-unitary / non-MES matrix"

    # Negative control 3: mislabeled POVM
    M_bad = M_pos.copy()
    M_bad[0], M_bad[1] = M_pos[1], M_pos[0]
    ok3, m3 = verify_candidate({"U": U_pos, "M": M_bad})
    assert not ok3, "Should reject mislabeled POVM"

    # Negative control 4: globally valid POVM that fails the PPT necessary condition
    # Construct non-Bell qutrit triple (same form as Thm 4 negative control at d=3)
    X3 = np.roll(np.eye(3, dtype=np.complex128), 1, axis=0)
    U_npt = np.stack([
        np.eye(3, dtype=np.complex128),
        Z3,
        X3 @ np.diag(np.exp(1j * np.array([0.4, 1.7, -0.9]))),
    ])
    psis_3 = [state_from_unitary(U_npt[i]) for i in range(3)]
    rhos_3 = [np.outer(p, p.conj()) for p in psis_3]
    M_npt = np.stack([rhos_3[i] + (np.eye(9) - sum(rhos_3)) / 3.0 for i in range(3)])
    ok4, m4 = verify_candidate({"U": U_npt, "M": M_npt})
    assert not ok4 and "PPT" in m4, f"Should reject NPT POVM, got: {m4}"

    # Negative control 5: invalid separable branch with negative factor eigenvalue
    branches_bad = [[dict(t) for t in b] for b in branches_pos]
    branches_bad[0][0]["A"] = -branches_bad[0][0]["A"]
    ok5, m5 = verify_candidate({"U": U_pos, "branches": branches_bad})
    assert not ok5 and "Non-PSD" in m5, f"Should reject non-PSD branch factor, got: {m5}"

    print(
        f"[PASS] Candidate checker controls: pos OK ({msg_pos}); "
        f"neg rejected (5 controls: {m1} | {m2} | {m3} | {m4} | {m5})"
    )


def load_json_candidate(path: Path) -> Dict[str, Any]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    out: Dict[str, Any] = {"U": _decode_complex(raw["U"])}
    if "M" in raw:
        out["M"] = _decode_complex(raw["M"])
    if "branches" in raw:
        out["branches"] = raw["branches"]
    return out


def load_npz_candidate(path: Path) -> Dict[str, Any]:
    npz = np.load(path, allow_pickle=False)
    out: Dict[str, Any] = {"U": np.asarray(npz["U"], dtype=np.complex128)}
    if "M" in npz:
        out["M"] = np.asarray(npz["M"], dtype=np.complex128)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify QIQCOP op_0c63e4d2400a95b1 calibrations or candidates.")
    parser.add_argument("--check-json", type=Path, help="Check a candidate triple/POVM in JSON format.")
    parser.add_argument("--check-npz", type=Path, help="Check a candidate triple/POVM in NPZ format.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json:
        data = load_json_candidate(args.check_json)
        ok, msg = verify_candidate(data)
        print(msg)
        print(f"Elapsed: {time.perf_counter() - t0:.4f}s")
        return 0 if ok else 1

    if args.check_npz:
        data = load_npz_candidate(args.check_npz)
        ok, msg = verify_candidate(data)
        print(msg)
        print(f"Elapsed: {time.perf_counter() - t0:.4f}s")
        return 0 if ok else 1

    print("=== Calibration Suite: QIQCOP op_0c63e4d2400a95b1 (3 MES LOCC Discrimination) ===")
    test_nathanson_2005_qutrit()
    test_nathanson_2013_ppt_bound()
    test_nathanson_2013_d4_and_d5_separation()
    test_wang2017_and_lim2026_mechanisms()
    test_candidate_controls()
    elapsed = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED in {elapsed:.4f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
