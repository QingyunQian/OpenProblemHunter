#!/usr/bin/env python3
"""
Lightweight verification and candidate-checking script for the OpenRSI Physics Commons proposal:
  "Does local entanglement annihilation at every tensor power imply entanglement breaking?"
  (QIQCOP Zoo ID: op_86703e8398efb2c5)

Verifies primary-literature theorems, exact thresholds, and negative controls:
  1. Baseline sufficiency theorem: any entanglement-breaking (Holevo measure-prepare)
     channel N(X) = sum_k Tr(E_k X) sigma_k satisfies N^{otimes n}(rho) in SEP(B_1:...:B_n)
     for entangled n-partite inputs (n=2, 3), with exact convex product decompositions.
  2. Qubit depolarizing family D_p(X) = (1-p)X + p Tr(X) I_2/2 (visibility lambda = 1-p):
     - Exact EB threshold p_EB = 2/3 (lambda = 1/3).
     - Exact 2-LEA threshold p_{2-LEA} = 1 - 1/sqrt(3) (lambda = 1/sqrt(3)) from
       Moravcikova & Ziman (J. Phys. A 43, 275306, 2010; arXiv:1006.2502), verified
       both analytically and numerically via the Peres-Horodecki PPT criterion.
     - Exact 3-LEA GHZ breakdown threshold lambda_3^* ~ 0.556691 (root of 4*lambda^3 + lambda^2 - 1 = 0),
       proving 3-LEA is strictly smaller than 2-LEA.
     - Christandl, Muller-Hermes, and Wolf (Ann. Henri Poincare 20, 2295-2322, 2019;
       arXiv:1807.01266v2, Section 3.5 / Lemma III.2) qubit no-go calibration.
  3. Non-EB negative controls & higher-dimensional (d=3) checks:
     - Extremal Werner-Holevo qutrit channel W_3(X) = (Tr(X) I_3 - X^T)/2 (CPTP, NPT,
       non-EB certified by explicit decomposable witness W = F_3, and non-2-LEA).
     - Transpose map theta_3 (non-CP negative control rejected by CPTP check).
     - Qutrit depolarizing channel D_p^{(3)} (EB iff lambda <= 1/4 vs isotropic 2-LEA failure for lambda > 1/2).
     - Christandl-Muller-Hermes-Wolf (arXiv:1807.01266v2, Section 3.4-3.5) rank-3 2-EB
       non-EB qutrit map calibration (Theorem 3.5 requires every inf-LEA map to be 2-EB).
  4. Optional CLI checker `--check-npz <file.npz>` to screen candidate counterexample
     channels N: M_{d_A}(C) -> M_{d_B}(C) for CPTP, non-EB witnesses (including
     decomposable/PPT certificates W J(N) < 0), 2-LEA/composition obstructions, and
     explicit n-copy separable decompositions.

Dependencies: Python 3.11+, numpy, scipy.
"""

from __future__ import annotations

import argparse
import sys
import time
from typing import Any
import numpy as np
from scipy.optimize import brentq


TOL = 1e-10


def partial_transpose_B(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on the second subsystem B of an operator on C^{dA} (x) C^{dB}."""
    return M.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)


def partial_trace_B(M: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial trace over subsystem B of an operator on C^{dA} (x) C^{dB}."""
    return np.einsum("ijik->jk", M.reshape(dA, dB, dA, dB).transpose(1, 0, 3, 2))


def swap_op(d: int) -> np.ndarray:
    """SWAP operator F_d on C^d (x) C^d."""
    F = np.zeros((d * d, d * d), dtype=np.complex128)
    for i in range(d):
        for j in range(d):
            F[i * d + j, j * d + i] = 1.0
    return F


def max_ent_state(d: int) -> np.ndarray:
    """Normalized maximally entangled state |Phi_d><Phi_d| on C^d (x) C^d."""
    v = np.zeros(d * d, dtype=np.complex128)
    for i in range(d):
        v[i * d + i] = 1.0 / np.sqrt(d)
    return np.outer(v, v.conj())


def choi_from_kraus(kraus: np.ndarray) -> np.ndarray:
    """
    Construct the unnormalized Choi matrix J(N) = (id_A (x) N)(|Omega><Omega|)
    from Kraus operators of shape (K, dB, dA), where sum_k K_k^dag K_k = I_{dA}.
    """
    K, dB, dA = kraus.shape
    J = np.zeros((dA * dB, dA * dB), dtype=np.complex128)
    for k in range(K):
        # Vectorize column-wise? Careful: (I (x) K_k) |Omega> = sum_i |i> (x) (K_k |i>)
        vec = np.zeros(dA * dB, dtype=np.complex128)
        for i in range(dA):
            vec[i * dB : (i + 1) * dB] = kraus[k, :, i]
        J += np.outer(vec, vec.conj())
    return J


def apply_channel_from_choi(J: np.ndarray, rho: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Evaluate N(rho) = Tr_A[(rho^T (x) I_{dB}) J(N)]."""
    J4 = J.reshape(dA, dB, dA, dB)
    return np.einsum("ij,iajb->ab", rho, J4, optimize=True)


def apply_tensor_power_from_choi(
    J: np.ndarray, rho: np.ndarray, dA: int, dB: int, n: int
) -> np.ndarray:
    """Apply N^{otimes n} sequentially to a state rho on A^{otimes n}."""
    state = rho.copy()
    for j in range(n):
        dim_before = (dB ** j) if j > 0 else 1
        dim_after = dA ** (n - 1 - j)
        # Reshape into (before, A_j, after, before', A_j', after')
        st6 = state.reshape(dim_before, dA, dim_after, dim_before, dA, dim_after)
        J4 = J.reshape(dA, dB, dA, dB)
        # Apply N on A_j -> B_j
        st6_out = np.einsum("pqruvw,qbvd->pbrudw", st6, J4, optimize=True)
        state = st6_out.reshape(dim_before * dB * dim_after, dim_before * dB * dim_after)
    return state


def min_product_expectation(
    W: np.ndarray, dA: int, dB: int, seed: int = 123, trials: int = 40
) -> float:
    """
    Adversarial alternating-eigenvector search for min_{||u||=||v||=1} <u (x) v|W|u (x) v>.
    Used as a falsification / numerical sanity check (not a standalone proof of positivity).
    """
    rng = np.random.default_rng(seed)
    W4 = W.reshape(dA, dB, dA, dB)
    best = float("inf")
    for _ in range(trials):
        u = rng.normal(size=dA) + 1j * rng.normal(size=dA)
        u /= np.linalg.norm(u)
        for _step in range(30):
            MB = np.einsum("i,k,iakb->ab", u.conj(), u, W4)
            MB = 0.5 * (MB + MB.conj().T)
            evals, evecs = np.linalg.eigh(MB)
            v = evecs[:, 0]
            MA = np.einsum("a,b,iakb->ik", v.conj(), v, W4)
            MA = 0.5 * (MA + MA.conj().T)
            evals, evecs = np.linalg.eigh(MA)
            u = evecs[:, 0]
            val = float(evals[0].real)
            if val < best:
                best = val
    return best


def kron_list(mats: list[np.ndarray]) -> np.ndarray:
    """Kronecker product of a non-empty list of matrices."""
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


# ---------------------------------------------------------------------------
# Test 1: Entanglement-breaking (Holevo measure-prepare) sufficiency theorem
# ---------------------------------------------------------------------------
def test_1_eb_implies_all_powers_lea() -> None:
    print("[Test 1] Sufficiency: Measure-prepare (EB) channels satisfy N^{otimes n}(rho) in SEP")

    rng = np.random.default_rng(2026)

    def make_random_eb_channel(dA: int, dB: int, num_outcomes: int) -> tuple[list[np.ndarray], list[np.ndarray], np.ndarray]:
        # Build a non-commuting POVM {E_k} with sum_k E_k = I_{dA}
        raw = []
        total = np.zeros((dA, dA), dtype=np.complex128)
        for _ in range(num_outcomes):
            X = rng.normal(size=(dA, dA)) + 1j * rng.normal(size=(dA, dA))
            P = X @ X.conj().T + 0.1 * np.eye(dA)
            raw.append(P)
            total += P
        inv_sqrt = np.linalg.inv(np.linalg.cholesky(total))
        # Use S^{-1/2} P_k S^{-1/2} via Hermitian inverse square root
        evals, evecs = np.linalg.eigh(total)
        S_inv_half = (evecs / np.sqrt(evals)) @ evecs.conj().T
        povm = [S_inv_half @ P @ S_inv_half for P in raw]

        states = []
        for _ in range(num_outcomes):
            Y = rng.normal(size=(dB, dB)) + 1j * rng.normal(size=(dB, dB))
            sig = Y @ Y.conj().T
            sig /= np.trace(sig)
            states.append(sig)

        J = sum(np.kron(povm[k].T, states[k]) for k in range(num_outcomes))
        return povm, states, J

    for (dA, dB, M, n) in [(3, 3, 4, 2), (3, 4, 4, 3)]:
        povm, states, J = make_random_eb_channel(dA, dB, M)
        # Verify CPTP and PPT
        min_eig_J = float(np.linalg.eigvalsh(0.5 * (J + J.conj().T))[0])
        tp_err = float(np.linalg.norm(partial_trace_B(J, dA, dB) - np.eye(dA)))
        J_pt = partial_transpose_B(J, dA, dB)
        min_eig_pt = float(np.linalg.eigvalsh(0.5 * (J_pt + J_pt.conj().T))[0])
        assert min_eig_J >= -TOL and tp_err <= TOL and min_eig_pt >= -TOL

        # Construct an entangled n-partite pure state on A^{otimes n}
        if n == 2:
            psi = np.zeros(dA ** 2, dtype=np.complex128)
            for i in range(dA):
                psi[i * dA + i] = 1.0 / np.sqrt(dA)
        else:
            # Generalized GHZ + W superposition in C^3^{otimes 3}
            psi = np.zeros(dA ** n, dtype=np.complex128)
            psi[0] = 1.0
            psi[1 * dA**2 + 1 * dA + 1] = 1.0
            psi[2 * dA**2 + 2 * dA + 2] = 1.0
            psi[0 * dA**2 + 1 * dA + 2] = 0.5j
            psi /= np.linalg.norm(psi)
        rho_in = np.outer(psi, psi.conj())

        rho_out = apply_tensor_power_from_choi(J, rho_in, dA, dB, n)

        # Construct explicit separable decomposition from measure-prepare form
        recon = np.zeros_like(rho_out)
        weight_sum = 0.0
        min_weight = float("inf")
        from itertools import product

        for idx_tuple in product(range(M), repeat=n):
            E_prod = kron_list([povm[k] for k in idx_tuple])
            w = float(np.trace(E_prod @ rho_in).real)
            min_weight = min(min_weight, w)
            weight_sum += w
            sig_prod = kron_list([states[k] for k in idx_tuple])
            recon += w * sig_prod

        err = float(np.linalg.norm(rho_out - recon))
        assert min_weight >= -TOL, f"Negative probability weight {min_weight}"
        assert abs(weight_sum - 1.0) <= TOL, f"Weights sum to {weight_sum}"
        assert err <= 1e-12, f"Separable reconstruction mismatch {err}"
        print(
            f"  EB channel ({dA}->{dB}, M={M}) on entangled {n}-copy state: "
            f"CPTP PASS, min_w={min_weight:.6e}, sum_w={weight_sum:.12f}, ||out - sep||_F={err:.2e} PASS."
        )


# ---------------------------------------------------------------------------
# Test 2: Qubit depolarizing channel EB vs 2-LEA vs 3-LEA thresholds
# ---------------------------------------------------------------------------
def qubit_depolarizing_choi(p: float) -> np.ndarray:
    """Unnormalized Choi matrix J(D_p) for D_p(X) = (1-p)X + p Tr(X) I_2/2."""
    lam = 1.0 - p
    return 2.0 * lam * max_ent_state(2) + (1.0 - lam) * np.eye(4, dtype=np.complex128) / 2.0


def test_2_qubit_depolarizing_hierarchy() -> None:
    print("[Test 2] Qubit depolarizing channel D_p(X) = (1-p)X + p Tr(X) I_2/2 hierarchy")

    p_eb = 2.0 / 3.0
    p_2lea = 1.0 - 1.0 / np.sqrt(3.0)

    # 2a. Verify EB threshold at p = 2/3 (lambda = 1/3)
    for p, expected_eb in [(0.70, True), (p_eb, True), (0.60, False), (0.50, False)]:
        J = qubit_depolarizing_choi(p)
        tau_pt = partial_transpose_B(J / 2.0, 2, 2)
        min_pt = float(np.linalg.eigvalsh(0.5 * (tau_pt + tau_pt.conj().T))[0])
        analytic_min_pt = (3.0 * p - 2.0) / 4.0
        assert abs(min_pt - analytic_min_pt) < 1e-12
        is_eb = min_pt >= -TOL
        assert is_eb == expected_eb
    print(f"  EB threshold verified: p_EB = 2/3 = {p_eb:.8f} (lambda = 1/3); min_pt = (3p-2)/4.")

    # 2b. Verify 2-LEA threshold at p_{2-LEA} = 1 - 1/sqrt(3) (lambda = 1/sqrt(3))
    # By local unitary invariance and convexity, suffice pure states |psi> = sqrt(q)|00> + sqrt(1-q)|11>.
    q_grid = np.linspace(0.0, 1.0, 101)

    def min_2copy_pt_eig(p: float) -> float:
        J = qubit_depolarizing_choi(p)
        lam = 1.0 - p
        best = float("inf")
        for q in q_grid:
            psi = np.array([np.sqrt(q), 0.0, 0.0, np.sqrt(1.0 - q)], dtype=np.complex128)
            rho_in = np.outer(psi, psi.conj())
            rho_out = apply_tensor_power_from_choi(J, rho_in, 2, 2, 2)
            pt = partial_transpose_B(rho_out, 2, 2)
            min_eig = float(np.linalg.eigvalsh(0.5 * (pt + pt.conj().T))[0])
            # Cross-check Moravcikova-Ziman Eq. (20)-(22):
            mu1 = 0.25 * (1.0 - lam) ** 2 + lam * q
            mu2 = 0.25 * (1.0 - lam) ** 2 + lam * (1.0 - q)
            mu_minus = 0.25 * (1.0 - lam ** 2 - 4.0 * lam ** 2 * np.sqrt(q * (1.0 - q)))
            assert abs(min_eig - min(mu1, mu2, mu_minus)) < 1e-12
            best = min(best, min_eig)
        return best

    gap_min_pt = min_2copy_pt_eig(0.50)
    boundary_min_pt = min_2copy_pt_eig(p_2lea)
    below_min_pt = min_2copy_pt_eig(0.40)  # lambda = 0.60 > 1/sqrt(3)
    assert abs(boundary_min_pt) < 1e-12
    assert gap_min_pt > 0.06  # exact 1/16 = 0.0625
    assert abs(below_min_pt - (-0.02)) < 1e-12

    # Verify explicit entanglement witness for D_{0.5} Choi state (non-EB despite being 2-LEA!)
    J_half = qubit_depolarizing_choi(0.50)
    psi_minus = np.array([0.0, 1.0, -1.0, 0.0], dtype=np.complex128) / np.sqrt(2.0)
    proj_psi_minus = np.outer(psi_minus, psi_minus.conj())
    W_flip = partial_transpose_B(proj_psi_minus, 2, 2)  # block-positive since W^{T_B} = |Psi_-><Psi_-| >= 0
    witness_val = float(np.trace(W_flip @ (J_half / 2.0)).real)
    assert abs(witness_val - (-0.125)) < 1e-12
    print(
        f"  2-LEA threshold verified: p_2LEA = 1 - 1/sqrt(3) = {p_2lea:.8f} (lambda = {1/np.sqrt(3):.8f}).\n"
        f"  Gap control at p = 0.50 (lambda = 0.50): 2-copy min PT eig = {gap_min_pt:.6f} > 0 (2-LEA),\n"
        f"    while Tr(W_flip * J(D_0.5)/2) = {witness_val:.6f} < 0 (NOT EB)."
    )

    # 2c. Verify 3-LEA breakdown on |GHZ_3> (MZ10 Section 4.2)
    # Solve 4*lambda^3 + lambda^2 - 1 = 0 on [0, 1]
    lam3_star = float(brentq(lambda x: 4.0 * x**3 + x**2 - 1.0, 0.4, 0.7, xtol=1e-14))
    p3_star = 1.0 - lam3_star
    ghz = np.zeros(8, dtype=np.complex128)
    ghz[0] = 1.0 / np.sqrt(2.0)
    ghz[7] = 1.0 / np.sqrt(2.0)
    rho_ghz = np.outer(ghz, ghz.conj())

    for label, p_test in [("p_2LEA (lambda=1/sqrt(3))", p_2lea), ("p_3* boundary", p3_star)]:
        J = qubit_depolarizing_choi(p_test)
        out3 = apply_tensor_power_from_choi(J, rho_ghz, 2, 2, 3)
        pt_1_23 = partial_transpose_B(out3, 2, 4)
        min_eig_1_23 = float(np.linalg.eigvalsh(0.5 * (pt_1_23 + pt_1_23.conj().T))[0])
        lam = 1.0 - p_test
        analytic = 0.5 * (0.25 * (1.0 - lam**2) - lam**3)
        assert abs(min_eig_1_23 - analytic) < 1e-12
        print(f"  3-copy GHZ test at {label} (p={p_test:.6f}): min eig PT(1|23) = {min_eig_1_23:.8f}")

    assert abs(p_2lea - p3_star) > 0.01 and (1.0 - p_2lea) > lam3_star
    print(f"  Strict separation 3-LEA != 2-LEA confirmed: lambda_3* = {lam3_star:.8f} < 1/sqrt(3) = {1/np.sqrt(3):.8f}.")

    # 2d. CMW19 Lemma III.2 calibration: qubit non-EB channel cannot be inf-LEA.
    # For D_p at p = 0.40 (lambda = 0.60 > 1/sqrt(3)), taking P = theta_2 makes P o D_p positive
    # (in fact completely copositive -> still not CP if lambda > 1/3? Wait: D_p is invariant under theta_2,
    # so theta_2 o D_p = D_p o theta_2, which is co-CP? Wait: J(theta_2 o D_p) = J(D_p)^{T_B} has eig -0.20,
    # NOT CP, and J(theta_2 o theta_2 o D_p) = J(D_p) >= 0 so it IS co-CP! Rather, any positive map P: M_2 -> M_2
    # with P o T not CP produces Q = (P o T)(x)|0><0| + (theta_2 o P o T)(x)|1><1| non-CP and non-co-CP.)
    J_04 = qubit_depolarizing_choi(0.40)
    J_id = 2.0 * max_ent_state(2)  # Choi of id_2
    # Verify CMW19 Lemma III.2 tensor-stable positive map Q construction for T = D_{0.4}, P = theta_2
    # P o T = theta_2 o D_{0.4}: Choi is J_04^{T_B} (non-CP), theta_2 o P o T = D_{0.4}: Choi is J_04 (CP)
    # Wait: Q = (P o T)(x)|0><0| + (theta_2 o P o T)(x)|1><1| has Choi J_Q = sum |i><j| (x) Q(|i><j|)
    def map_from_choi_func(J_m: np.ndarray, d1: int, d2: int):
        return lambda X: apply_channel_from_choi(J_m, X, d1, d2)

    J_PT = partial_transpose_B(J_04, 2, 2)  # Choi of theta_2 o D_{0.4}
    e00 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    e11 = np.array([[0, 0], [0, 1]], dtype=np.complex128)
    J_Q = np.zeros((8, 8), dtype=np.complex128)
    for i in range(2):
        for j in range(2):
            Eij = np.zeros((2, 2), dtype=np.complex128)
            Eij[i, j] = 1.0
            Q_Eij = np.kron(apply_channel_from_choi(J_PT, Eij, 2, 2), e00) + np.kron(
                apply_channel_from_choi(J_04, Eij, 2, 2), e11
            )
            J_Q += np.kron(Eij, Q_Eij)
    min_Q_cp = float(np.linalg.eigvalsh(0.5 * (J_Q + J_Q.conj().T))[0])
    min_Q_cocp = float(np.linalg.eigvalsh(0.5 * (partial_transpose_B(J_Q, 2, 4) + partial_transpose_B(J_Q, 2, 4).conj().T))[0])
    assert min_Q_cp < -0.1 and min_Q_cocp < -0.1
    # Check Q^{(x)2} already fails positivity on |Phi_2> (since lambda = 0.60 > 1/sqrt(3))
    out_Q2 = np.kron(apply_tensor_power_from_choi(J_04, max_ent_state(2), 2, 2, 2), np.kron(e11, e11))
    # More directly, apply Q^{(x)2} to max_ent_state(2)
    Q2_on_phi = apply_tensor_power_from_choi(J_Q, max_ent_state(2), 2, 4, 2)
    min_Q2 = float(np.linalg.eigvalsh(0.5 * (Q2_on_phi + Q2_on_phi.conj().T))[0])
    assert min_Q2 < -0.01, f"Expected Q^(x)2 failure for D_0.4, got {min_Q2}"
    print(f"  CMW19 Lemma III.2 construction Q for D_0.4: non-CP ({min_Q_cp:.4f}), non-co-CP ({min_Q_cocp:.4f}), Q^(x)2 fails ({min_Q2:.4f}) PASS.")


# ---------------------------------------------------------------------------
# Test 3: Non-EB negative controls & d=3 CMW19 2-EB calibration
# ---------------------------------------------------------------------------
def test_3_non_eb_controls_and_cmw19_qutrit() -> None:
    print("[Test 3] Non-EB negative controls (Werner-Holevo, transpose, qutrit depolarizing, CMW19 2-EB)")

    # 3a. Extremal Werner-Holevo qutrit channel W_3(X) = (Tr(X) I_3 - X^T)/2
    F3 = swap_op(3)
    J_wh = 0.5 * (np.eye(9, dtype=np.complex128) - F3)
    min_wh = float(np.linalg.eigvalsh(0.5 * (J_wh + J_wh.conj().T))[0])
    tp_wh = float(np.linalg.norm(partial_trace_B(J_wh, 3, 3) - np.eye(3)))
    assert min_wh >= -TOL and tp_wh <= TOL

    # Explicit decomposable witness W = F_3 (W^{T_B} = 3 |Phi_3><Phi_3| >= 0, hence block-positive)
    W_wh = F3
    W_wh_pt = partial_transpose_B(W_wh, 3, 3)
    assert np.linalg.eigvalsh(0.5 * (W_wh_pt + W_wh_pt.conj().T))[0] >= -TOL
    wit_val = float(np.trace(W_wh @ J_wh).real)
    assert abs(wit_val - (-3.0)) < 1e-12

    # On |Phi_3>, W_3^(x)2 sits right on the d=3 isotropic separability boundary (min PT eig = 0),
    # whereas on the embedded 2-qubit Bell state |Phi_2> in C^3 (x) C^3 it is strongly NPT (-1/8)!
    out_wh2_phi3 = apply_tensor_power_from_choi(J_wh, max_ent_state(3), 3, 3, 2)
    min_wh2_phi3_pt = float(np.linalg.eigvalsh(partial_transpose_B(out_wh2_phi3, 3, 3))[0])
    assert abs(min_wh2_phi3_pt) < 1e-12
    phi2_in_3 = np.zeros(9, dtype=np.complex128)
    phi2_in_3[0] = phi2_in_3[4] = 1.0 / np.sqrt(2.0)
    out_wh2_phi2 = apply_tensor_power_from_choi(J_wh, np.outer(phi2_in_3, phi2_in_3.conj()), 3, 3, 2)
    min_wh2_phi2_pt = float(np.linalg.eigvalsh(partial_transpose_B(out_wh2_phi2, 3, 3))[0])
    assert abs(min_wh2_phi2_pt - (-0.125)) < 1e-12
    print(
        f"  Werner-Holevo W_3: CPTP PASS, Tr(F_3 J(W_3)) = {wit_val:.4f} < 0 (non-EB),\n"
        f"    2-copy |Phi_3> PT = {min_wh2_phi3_pt:.2e} (boundary), embedded |Phi_2> PT = {min_wh2_phi2_pt:.6f} < 0 (non-2-LEA)."
    )

    # 3b. Transpose map theta_3 negative control (co-CP, NOT CP)
    J_theta3 = F3
    min_theta3 = float(np.linalg.eigvalsh(J_theta3)[0])
    assert abs(min_theta3 - (-1.0)) < 1e-12
    print(f"  Transpose theta_3 negative control: min eig(J) = {min_theta3:.4f} < 0 (correctly rejected as non-CP).")

    # 3c. Qutrit depolarizing channel D_p^{(3)}(X) = (1-p)X + p Tr(X) I_3/3 (lambda = 1-p)
    # Choi state is isotropic: lambda |Phi_3><Phi_3| + (1-lambda) I_9/9, EB iff lambda <= 1/4 (p >= 3/4).
    # 2-copy on |Phi_3><Phi_3| is lambda^2 |Phi_3><Phi_3| + (1-lambda^2) I_9/9, entangled iff lambda > 1/2 (p < 1/2).
    for p, exp_eb, exp_2copy_sep in [(0.80, True, True), (0.60, False, True), (0.40, False, False)]:
        lam = 1.0 - p
        J_d3 = 3.0 * lam * max_ent_state(3) + (1.0 - lam) * np.eye(9, dtype=np.complex128) / 3.0
        pt1 = partial_transpose_B(J_d3 / 3.0, 3, 3)
        is_ppt1 = float(np.linalg.eigvalsh(pt1)[0]) >= -TOL
        out2 = apply_tensor_power_from_choi(J_d3, max_ent_state(3), 3, 3, 2)
        pt2 = partial_transpose_B(out2, 3, 3)
        is_ppt2 = float(np.linalg.eigvalsh(pt2)[0]) >= -TOL
        assert is_ppt1 == exp_eb and is_ppt2 == exp_2copy_sep
    print("  Qutrit depolarizing D_p^{(3)} controls (p=0.80 EB, p=0.60 non-EB/PPT-on-Phi3^(x)2, p=0.40 non-2-LEA) PASS.")

    # 3d. CMW19 (arXiv:1807.01266v2, Section 3.4-3.5) explicit rank-3 2-EB non-EB qutrit map
    # Theorem 3.5 proves any inf-LEA map M_d -> M_d must be 2-EB; here we calibrate the explicit
    # rank-3 Choi matrix C_P = H_0 (x) I_3 + rho_1 (x) H_1 + rho_2 (x) H_2 from Section 3.4.
    rho1 = np.array([[2, 1, 0], [1, 2, 1], [0, 1, 2]], dtype=np.complex128) / 6.0
    rho2 = np.array([[2, 1, 0], [1, 2, -1j], [0, 1j, 2]], dtype=np.complex128) / 6.0
    H0 = np.array([[2.4, -5.3, 0], [-5.3, 26.7, 0], [0, 0, 28.8]], dtype=np.complex128)
    H1 = np.array(
        [
            [10.6, -25.0 + 3.2j, 44.0 + 33.4j],
            [-25.0 - 3.2j, 54.6, -174.4 - 146.2j],
            [44.0 - 33.4j, -174.4 + 146.2j, 44.0],
        ],
        dtype=np.complex128,
    )
    H2 = np.array(
        [
            [10.6, -25.0 - 3.2j, -33.4 - 44.0j],
            [-25.0 + 3.2j, 54.6, 146.2 + 174.4j],
            [-33.4 + 44.0j, 146.2 - 174.4j, 44.0],
        ],
        dtype=np.complex128,
    )
    C_P = np.kron(H0, np.eye(3)) + np.kron(rho1, H1) + np.kron(rho2, H2)
    min_cp = float(np.linalg.eigvalsh(0.5 * (C_P + C_P.conj().T))[0])
    C_P_pt = partial_transpose_B(C_P, 3, 3)
    min_cp_pt = float(np.linalg.eigvalsh(0.5 * (C_P_pt + C_P_pt.conj().T))[0])
    # Operator Schmidt rank <= 3 (sum of 3 tensor terms), so 2-EB by CMW19 Theorem 3.3/3.4!
    u_svd, s_svd, _ = np.linalg.svd(C_P.reshape(3, 3, 3, 3).transpose(0, 2, 1, 3).reshape(9, 9))
    op_schmidt_rank = int(np.sum(s_svd > 1e-10))
    assert min_cp > 0.0 and min_cp_pt < -1.0 and op_schmidt_rank <= 3
    print(
        f"  CMW19 qutrit 2-EB non-EB calibration: min eig(C_P) = {min_cp:.4f} > 0 (CP), "
        f"op Schmidt rank = {op_schmidt_rank} <= 3 (2-EB), min eig(C_P^TB) = {min_cp_pt:.4f} < 0 (non-EB)."
    )


# ---------------------------------------------------------------------------
# Candidate NPZ screening logic (`--check-npz`)
# ---------------------------------------------------------------------------
def check_candidate_npz(data: Any) -> dict[str, Any]:
    """
    Verify a candidate counterexample NPZ archive for op_86703e8398efb2c5.
    Expected keys:
      - Channel: either `kraus` (shape (K, dB, dA)) or `choi` (shape (dA*dB, dA*dB))
        with optional `dA`, `dB`.
      - Non-EB certificate: optional `witness` (Hermitian (dA*dB, dA*dB)) with optional
        `witness_P`, `witness_Q` (decomposable certificate W = P + Q^{T_B}, P>=0, Q>=0).
      - Optional n-copy separable decomposition check:
        `sep_rho` (shape (dA^n, dA^n)), `sep_weights` (shape (M,)),
        `sep_factors` (shape (M, n, dB, dB)).
    """
    keys = set(data.keys())
    if "kraus" in keys:
        kraus = np.asarray(data["kraus"], dtype=np.complex128)
        if kraus.ndim != 3:
            raise ValueError(f"`kraus` must have 3 dims (K, dB, dA), got {kraus.shape}")
        _, dB, dA = kraus.shape
        J = choi_from_kraus(kraus)
    elif "choi" in keys:
        J = np.asarray(data["choi"], dtype=np.complex128)
        if J.ndim != 2 or J.shape[0] != J.shape[1]:
            raise ValueError(f"`choi` must be square, got {J.shape}")
        N = J.shape[0]
        if "dA" in keys and "dB" in keys:
            dA = int(np.asarray(data["dA"]).item())
            dB = int(np.asarray(data["dB"]).item())
        else:
            r = int(round(np.sqrt(N)))
            if r * r != N:
                raise ValueError("Provide `dA` and `dB` when Choi dimension is not a square.")
            dA = dB = r
        if dA * dB != N:
            raise ValueError(f"dA*dB = {dA*dB} != choi dim {N}")
    else:
        raise ValueError("NPZ must contain either `kraus` or `choi`.")

    # 1. CPTP check
    herm_err = float(np.linalg.norm(J - J.conj().T))
    J_sym = 0.5 * (J + J.conj().T)
    min_eig_J = float(np.linalg.eigvalsh(J_sym)[0])
    tp_err = float(np.linalg.norm(partial_trace_B(J_sym, dA, dB) - np.eye(dA)))
    is_cptp = (herm_err <= 1e-8) and (min_eig_J >= -1e-8) and (tp_err <= 1e-8)
    if not is_cptp:
        raise AssertionError(
            f"Candidate failed CPTP check: herm_err={herm_err:.2e}, min_eig(J)={min_eig_J:.2e}, tp_err={tp_err:.2e}"
        )

    # 2. Non-EB certification
    J_pt = partial_transpose_B(J_sym, dA, dB)
    J_pt = 0.5 * (J_pt + J_pt.conj().T)
    min_eig_pt = float(np.linalg.eigvalsh(J_pt)[0])
    non_eb_certified = False
    cert_mode = []

    if min_eig_pt < -1e-8:
        non_eb_certified = True
        cert_mode.append(f"NPT Choi (min eig J^TB = {min_eig_pt:.6e} < 0)")

    if "witness" in keys:
        W = np.asarray(data["witness"], dtype=np.complex128)
        if W.shape != (dA * dB, dA * dB):
            raise ValueError(f"`witness` shape {W.shape} != {(dA * dB, dA * dB)}")
        if np.linalg.norm(W - W.conj().T) > 1e-8:
            raise AssertionError("Provided `witness` is not Hermitian.")
        W = 0.5 * (W + W.conj().T)
        tr_wj = float(np.trace(W @ J_sym).real)
        if tr_wj >= -1e-8:
            raise AssertionError(f"Witness fails to detect Choi matrix: Tr(W J) = {tr_wj:.6e} >= 0")

        # Verify block positivity (W >= 0 on product vectors)
        if "witness_P" in keys and "witness_Q" in keys:
            P = np.asarray(data["witness_P"], dtype=np.complex128)
            Q = np.asarray(data["witness_Q"], dtype=np.complex128)
            P = 0.5 * (P + P.conj().T)
            Q = 0.5 * (Q + Q.conj().T)
            decomp_err = float(np.linalg.norm(W - (P + partial_transpose_B(Q, dA, dB))))
            min_P = float(np.linalg.eigvalsh(P)[0])
            min_Q = float(np.linalg.eigvalsh(Q)[0])
            if decomp_err > 1e-8 or min_P < -1e-8 or min_Q < -1e-8:
                raise AssertionError(
                    f"Invalid decomposable witness certificate: err={decomp_err:.2e}, min_P={min_P:.2e}, min_Q={min_Q:.2e}"
                )
            non_eb_certified = True
            cert_mode.append(f"explicit decomposable witness (Tr(W J) = {tr_wj:.6e})")
        else:
            W_pt = partial_transpose_B(W, dA, dB)
            W_pt = 0.5 * (W_pt + W_pt.conj().T)
            min_W = float(np.linalg.eigvalsh(W)[0])
            min_W_pt = float(np.linalg.eigvalsh(W_pt)[0])
            if min_W >= -1e-8 or min_W_pt >= -1e-8:
                non_eb_certified = True
                cert_mode.append(f"explicit PPT/PSD witness (Tr(W J) = {tr_wj:.6e})")
            else:
                prod_min = min_product_expectation(W, dA, dB, seed=7, trials=50)
                if prod_min < -1e-8:
                    raise AssertionError(
                        f"Provided witness is NOT block-positive: <u (x) v|W|u (x) v> = {prod_min:.6e} < 0"
                    )
                non_eb_certified = True
                cert_mode.append(
                    f"witness Tr(W J)={tr_wj:.6e} (numerical product min={prod_min:.6e}; provide witness_P/Q for algebraic BP proof)"
                )

    if not non_eb_certified:
        raise AssertionError(
            f"Candidate Choi is PPT (min eig J^TB = {min_eig_pt:.2e}) and no valid non-EB witness was provided."
        )

    # 3. Quick 2-LEA obstruction tests on |Phi_{dA}> and embedded |Phi_2>
    out2_phi = apply_tensor_power_from_choi(J_sym, max_ent_state(dA), dA, dB, 2)
    out2_phi_pt = partial_transpose_B(out2_phi, dB, dB)
    min_2copy_pt = float(np.linalg.eigvalsh(0.5 * (out2_phi_pt + out2_phi_pt.conj().T))[0])
    if dA >= 3:
        phi2_emb = np.zeros(dA * dA, dtype=np.complex128)
        phi2_emb[0] = phi2_emb[dA + 1] = 1.0 / np.sqrt(2.0)
        out2_phi2 = apply_tensor_power_from_choi(J_sym, np.outer(phi2_emb, phi2_emb.conj()), dA, dB, 2)
        out2_phi2_pt = partial_transpose_B(out2_phi2, dB, dB)
        min_2copy_phi2_pt = float(np.linalg.eigvalsh(0.5 * (out2_phi2_pt + out2_phi2_pt.conj().T))[0])
        min_2copy_pt = min(min_2copy_pt, min_2copy_phi2_pt)

    # 4. Optional n-copy separable decomposition check
    sep_checked = False
    sep_err = None
    if "sep_rho" in keys and "sep_weights" in keys and "sep_factors" in keys:
        sep_rho = np.asarray(data["sep_rho"], dtype=np.complex128)
        weights = np.asarray(data["sep_weights"], dtype=np.float64).ravel()
        factors = np.asarray(data["sep_factors"], dtype=np.complex128)
        if factors.ndim != 4 or factors.shape[2:] != (dB, dB):
            raise ValueError(f"`sep_factors` must have shape (M, n, {dB}, {dB}), got {factors.shape}")
        M, n_copy = factors.shape[0], factors.shape[1]
        if weights.shape[0] != M:
            raise ValueError("`sep_weights` length must match `sep_factors` first axis.")
        if sep_rho.shape != (dA ** n_copy, dA ** n_copy):
            raise ValueError(f"`sep_rho` shape {sep_rho.shape} != {(dA**n_copy, dA**n_copy)}")
        if np.min(weights) < -1e-8 or abs(float(np.sum(weights)) - 1.0) > 1e-8:
            raise AssertionError("`sep_weights` must be nonnegative and sum to 1.")
        if np.linalg.eigvalsh(0.5 * (sep_rho + sep_rho.conj().T))[0] < -1e-8:
            raise AssertionError("`sep_rho` is not positive semidefinite.")
        if abs(float(np.trace(sep_rho).real) - 1.0) > 1e-8:
            raise AssertionError("`sep_rho` does not have unit trace.")

        recon = np.zeros((dB ** n_copy, dB ** n_copy), dtype=np.complex128)
        for m in range(M):
            fac_list = []
            for j in range(n_copy):
                sig = 0.5 * (factors[m, j] + factors[m, j].conj().T)
                if np.linalg.eigvalsh(sig)[0] < -1e-8 or abs(float(np.trace(sig).real) - 1.0) > 1e-8:
                    raise AssertionError(f"Factor ({m}, {j}) is not a valid density matrix.")
                fac_list.append(sig)
            recon += weights[m] * kron_list(fac_list)
        actual = apply_tensor_power_from_choi(J_sym, sep_rho, dA, dB, n_copy)
        sep_err = float(np.linalg.norm(actual - recon))
        if sep_err > 1e-7:
            raise AssertionError(f"n-copy separable decomposition mismatch: ||N^(x)n(rho) - sep||_F = {sep_err:.2e}")
        sep_checked = True

    return {
        "dA": dA,
        "dB": dB,
        "is_cptp": is_cptp,
        "min_eig_J": min_eig_J,
        "tp_err": tp_err,
        "min_eig_J_pt": min_eig_pt,
        "cert_mode": cert_mode,
        "min_2copy_phi_pt": min_2copy_pt,
        "sep_checked": sep_checked,
        "sep_err": sep_err,
    }


def test_4_npz_checker_self_test() -> None:
    print("[Test 4] Candidate `--check-npz` verifier self-test (positive witness & negative controls)")

    # Positive control: qubit depolarizing D_{0.5} with explicit witness W = (|Psi_-><Psi_-|)^{T_B} and 2-copy separable decomposition
    J_half = qubit_depolarizing_choi(0.50)
    psi_minus = np.array([0.0, 1.0, -1.0, 0.0], dtype=np.complex128) / np.sqrt(2.0)
    proj_psi_minus = np.outer(psi_minus, psi_minus.conj())
    W_flip = partial_transpose_B(proj_psi_minus, 2, 2)
    # Note: for |Phi_2>, (D_{0.5} (x) D_{0.5})(|Phi_2><Phi_2|) = 1/4 |Phi_2><Phi_2| + 3/16 I_4,
    # which is a Bell-diagonal state with Bell weights (7/16, 3/16, 3/16, 3/16) <= 1/2, hence separable!
    # Explicit product decomposition into 6 computational/X/Y product projectors:
    # (1/4)|Phi_+><Phi_+| + 3/4 (I/4) = (1/4)(|++><++| + |--><--| + |+i,-i><+i,-i| + |-i,+i><-i,+i|? Check!)
    # Easier: 1/4 |Phi_+><Phi_+| + 3/16 I_4 = 1/8 (|00><00|+|11><11|+|++><++|+|--><--|+|+i,-i><+i,-i|+|-i,+i><-i,+i|)?
    # Check exact coefficients for 6 product states vs isotropic state a |Phi_+><Phi_+| + (1-a) I/4 at a = 1/4:
    # Let S_z = (|00><00|+|11><11|)/2, S_x = (|++><++|+|--><--|)/2, S_y = (|+i,-i><+i,-i|+|-i,+i><-i,+i|)/2.
    # Notice: (S_z + S_x + S_y)/3 = 1/12 * (3 I_4 + XX - YY + ZZ) = 1/4 I_4 + 1/12 (4 |Phi_+><Phi_+| - I_4)
    # = 1/3 |Phi_+><Phi_+| + (2/3) (I_4 / 4)!
    #Wait: at a = 1/4, 1/4 |Phi_+><Phi_+| + 3/4 (I_4/4) = (3/4)*(S_z + S_x + S_y)/3 + (1/4)*(I_4/4)!
    # Expand I_4/4 = 1/4 (|00><00|+|01><01|+|10><10|+|11><11|) -> 8 product states!
    k0 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    k1 = np.array([[0, 0], [0, 1]], dtype=np.complex128)
    kp = 0.5 * np.array([[1, 1], [1, 1]], dtype=np.complex128)
    km = 0.5 * np.array([[1, -1], [-1, 1]], dtype=np.complex128)
    kpi = 0.5 * np.array([[1, -1j], [1j, 1]], dtype=np.complex128)
    kmi = 0.5 * np.array([[1, 1j], [-1j, 1]], dtype=np.complex128)
    factors = np.array(
        [
            [kp, kp],
            [km, km],
            [kpi, kmi],
            [kmi, kpi],
            [k0, k0],
            [k1, k1],
            [k0, k1],
            [k1, k0],
        ],
        dtype=np.complex128,
    )
    # Weights: 3/4 * (1/6) for each of the 4 x,y terms = 1/8; 3/4 * (1/6) + 1/4 * (1/4) = 3/16 for |00>,|11>; 1/16 for |01>,|10>
    weights = np.array([1 / 8, 1 / 8, 1 / 8, 1 / 8, 3 / 16, 3 / 16, 1 / 16, 1 / 16], dtype=np.float64)
    res = check_candidate_npz(
        {
            "choi": J_half,
            "dA": 2,
            "dB": 2,
            "witness": W_flip,
            "witness_P": np.zeros((4, 4), dtype=np.complex128),
            "witness_Q": proj_psi_minus,
            "sep_rho": max_ent_state(2),
            "sep_weights": weights,
            "sep_factors": factors,
        }
    )
    assert res["is_cptp"] and res["sep_checked"] and res["sep_err"] < 1e-12
    print(f"  Positive NPZ roundtrip (D_0.5 + decomposable witness + 2-copy sep): sep_err = {res['sep_err']:.2e} PASS.")

    # Negative control 1: Reject an EB channel (D_{0.75})
    try:
        check_candidate_npz({"choi": qubit_depolarizing_choi(0.75), "dA": 2, "dB": 2})
        raise RuntimeError("Should have rejected EB channel D_{0.75}!")
    except AssertionError as exc:
        print(f"  Negative control (EB channel D_0.75) properly rejected: {exc}")

    # Negative control 2: Reject non-block-positive bogus witness
    bogus_W = -np.eye(4, dtype=np.complex128)
    try:
        check_candidate_npz({"choi": qubit_depolarizing_choi(0.75), "dA": 2, "dB": 2, "witness": bogus_W})
        raise RuntimeError("Should have rejected non-block-positive witness!")
    except AssertionError as exc:
        print(f"  Negative control (non-block-positive witness -I_4) properly rejected: {exc}")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify baseline theorems and candidate counterexamples for op_86703e8398efb2c5."
    )
    parser.add_argument(
        "--check-npz",
        type=str,
        default=None,
        help="Path to candidate .npz file to screen for CPTP, non-EB witness, and n-copy separability.",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_npz is not None:
        with np.load(args.check_npz, allow_pickle=False) as data:
            res = check_candidate_npz(data)
        elapsed = time.perf_counter() - t0
        print(f"CANDIDATE CHECK PASSED ({elapsed:.4f}s): {res}")
        return 0

    print("=== Verification Suite: All-Powers Local Entanglement Annihilation vs Entanglement Breaking ===")
    test_1_eb_implies_all_powers_lea()
    print()
    test_2_qubit_depolarizing_hierarchy()
    print()
    test_3_non_eb_controls_and_cmw19_qutrit()
    print()
    test_4_npz_checker_self_test()
    elapsed = time.perf_counter() - t0
    print(f"\nALL TESTS PASSED in {elapsed:.4f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
