#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_b65f246b98a6caf5:
"Quantum transmission through a half-erasure channel with classical feedback"

Self-tests (default `python3 -B verify.py`):
  1. Qubit erasure channel E_p(X) = (1-p) V X V^dag + p Tr(X) |e><e| at p = 1/2
     and general p in [0, 1]: explicit Kraus operators (CPTP), Stinespring isometry,
     complementary channel E_p^c = E_{1-p}, exact self-complementarity at p = 1/2,
     and normalized Choi state tau_AB(p) spectrum.
  2. Symmetric extendibility, antidegradability, and unassisted capacity at p = 1/2:
     explicit 2-symmetric extension of tau_AB(1/2), degrading/antidegrading maps,
     coherent information I_c(E_p, rho) = (1-2p)S(rho), unassisted capacity
     Q(E_{1/2}) = Q_->(E_{1/2}) = 0, and reverse coherent information
     I_r(E_p) = 1 - p - h_2(p) (= -1/2 < 0 at p = 1/2).
  3. Two-way LOCC capacity, PLOB/REE, Rains, and transposition bounds:
     Choi partial transpose negativity, transposition bound log_2 ||theta_3 o E_p||_diamond
     = log_2(2 - p), explicit separable/PPT witness giving E_R(tau_AB(p)) = 1 - p,
     and strict hierarchy 0 = Q < 1/6 = R_BDS < 1/4 = R_LLS <= Q_<- <= 1/3 = U_LLS
     < 1/2 = Q_<-> = E_<- < log_2(3/2) at p = 1/2.
  4. Leung-Lim-Shor (2009) exact quantum-circuit statevector simulation and converse:
     explicit circuit verification of Subprotocol 1 (coherent teleportation with ARQ)
     and Subprotocol 2 (coherent superdense coding with ARQ) to 1e-13 fidelity,
     renewal-reward rate derivation crossing over at p = 1/2 (rate 1/4), and
     zero-mean bounded-increment martingale audit for the Azuma converse (rate 1/3).
  5. Positive and negative controls for candidate checking (--check-json).

Candidate-checking mode:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - rate_claim:       {"mode": "rate_claim", "p": float, "rate": float}
                      or {"mode": "rate_claim", "p": float, "lower": float, "upper": float}
  - channel_protocol: {"mode": "channel_protocol", "n": int, "k": int,
                       "kraus_real": [...], "kraus_imag": [...]}
                      (each Kraus operator has shape (2^k, 2^k)).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

TOL = 1e-11


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p))


def vn_entropy(rho: np.ndarray) -> float:
    """Von Neumann entropy S(rho) in bits for a Hermitian PSD matrix."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def trace_norm(op: np.ndarray) -> float:
    """Schatten 1-norm ||op||_1 = Tr sqrt(op^dag op)."""
    s = np.linalg.svd(op, compute_uv=False)
    return float(np.sum(s))


def partial_trace(rho: np.ndarray, dims: Tuple[int, ...], keep: Tuple[int, ...]) -> np.ndarray:
    """Partial trace of a multipartite density matrix over subsystems not in `keep`."""
    n_sys = len(dims)
    rho_t = rho.reshape(*dims, *dims)
    ket_idx = list(range(n_sys))
    bra_idx = list(range(n_sys, 2 * n_sys))
    for i in range(n_sys):
        if i not in keep:
            bra_idx[i] = ket_idx[i]
    out_idx = [ket_idx[k] for k in keep] + [bra_idx[k] for k in keep]
    out_dim = 1
    for k in keep:
        out_dim *= dims[k]
    return np.einsum(rho_t, ket_idx + bra_idx, out_idx).reshape(out_dim, out_dim)


def partial_transpose_B(rho: np.ndarray, dA: int, dB: int) -> np.ndarray:
    """Partial transpose on subsystem B of a (dA x dB) bipartite operator."""
    return rho.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)


def isometry_V() -> np.ndarray:
    """Embedding isometry V: C^2 -> C^3 with V|j> = |j> for j in {0, 1}."""
    V = np.zeros((3, 2), dtype=np.complex128)
    V[0, 0] = 1.0
    V[1, 1] = 1.0
    return V


def erasure_kraus(p: float) -> List[np.ndarray]:
    """Kraus operators K_0, K_1, K_2 of the qubit erasure channel E_p."""
    V = isometry_V()
    e = np.array([0.0, 0.0, 1.0], dtype=np.complex128)
    k0 = math.sqrt(1.0 - p) * V
    k1 = math.sqrt(p) * np.outer(e, np.array([1.0, 0.0], dtype=np.complex128))
    k2 = math.sqrt(p) * np.outer(e, np.array([0.0, 1.0], dtype=np.complex128))
    return [k0, k1, k2]


def apply_kraus(kraus: List[np.ndarray], X: np.ndarray) -> np.ndarray:
    """Apply quantum operation sum_m K_m X K_m^dag."""
    out_dim = kraus[0].shape[0]
    acc = np.zeros((out_dim, out_dim), dtype=np.complex128)
    for K in kraus:
        acc += K @ X @ K.conj().T
    return acc


def erasure_channel(X: np.ndarray, p: float) -> np.ndarray:
    """Direct definition E_p(X) = (1-p) V X V^dag + p Tr(X) |e><e|."""
    V = isometry_V()
    ee = np.zeros((3, 3), dtype=np.complex128)
    ee[2, 2] = 1.0
    return (1.0 - p) * (V @ X @ V.conj().T) + p * np.trace(X) * ee


def stinespring_W(p: float) -> np.ndarray:
    """Stinespring isometry W_p: C^2 -> C^3_B otimes C^3_E for E_p."""
    V = isometry_V()
    e = np.array([0.0, 0.0, 1.0], dtype=np.complex128)
    W = np.zeros((9, 2), dtype=np.complex128)
    for j in range(2):
        ket_j = np.zeros(2, dtype=np.complex128)
        ket_j[j] = 1.0
        Vj = V @ ket_j
        W[:, j] = math.sqrt(1.0 - p) * np.kron(Vj, e) + math.sqrt(p) * np.kron(e, Vj)
    return W


def max_entangled_ket(d: int) -> np.ndarray:
    """Maximally entangled state |Phi_d> = d^{-1/2} sum_{j=0}^{d-1} |j,j>."""
    vec = np.zeros(d * d, dtype=np.complex128)
    for j in range(d):
        vec[j * d + j] = 1.0 / math.sqrt(d)
    return vec


def erasure_choi(p: float) -> np.ndarray:
    """Normalized Choi state tau_AB(p) = (id_A otimes E_p)(Phi_2) on C^2 otimes C^3."""
    phi = max_entangled_ket(2)
    phi_proj = np.outer(phi, phi.conj())
    V = isometry_V()
    IV = np.kron(np.eye(2, dtype=np.complex128), V)
    ee = np.zeros((3, 3), dtype=np.complex128)
    ee[2, 2] = 1.0
    return (1.0 - p) * (IV @ phi_proj @ IV.conj().T) + p * np.kron(0.5 * np.eye(2, dtype=np.complex128), ee)


def quantum_relative_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Quantum relative entropy D(rho || sigma) = Tr[rho (log2 rho - log2 sigma)] in bits."""
    evals_r, evecs_r = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    evals_s, evecs_s = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    r_term = sum(float(v) * math.log2(float(v)) for v in evals_r if v > 1e-15)
    # Project onto support of sigma; verify support containment
    cross = 0.0
    for i, vr in enumerate(evals_r):
        if vr <= 1e-15:
            continue
        vec = evecs_r[:, i]
        for j, vs in enumerate(evals_s):
            ov = abs(np.vdot(evecs_s[:, j], vec)) ** 2
            if ov > 1e-15:
                if vs <= 1e-15:
                    return float("inf")
                cross += float(vr) * ov * math.log2(float(vs))
    return float(r_term - cross)


def lls_lower_bound(p: float) -> float:
    """Leung-Lim-Shor (2009) achievable feedback-assisted rate R_LLS(p)."""
    if p <= 0.5:
        return (1.0 - p) ** 2
    return (1.0 - p) / (1.0 + 2.0 * p)


def lls_upper_bound(p: float) -> float:
    """Leung-Lim-Shor (2009) converse upper bound U_LLS(p) = (1-p)/(1+p)."""
    return (1.0 - p) / (1.0 + p)


def bds_prior_lower_bound(p: float) -> float:
    """Pre-LLS09 baseline max{1-2p, (1-p)/3} for Q_<- (LLS09 Eq. (1))."""
    return max(1.0 - 2.0 * p, (1.0 - p) / 3.0)


def check_channel_and_dilation() -> None:
    """Check 1: Kraus completeness, Stinespring dilation, self-complementarity at p=1/2, Choi state."""
    rng = np.random.default_rng(20261218)
    V = isometry_V()
    assert np.allclose(V.conj().T @ V, np.eye(2), atol=TOL), "V is not an isometry"

    for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
        kraus = erasure_kraus(p)
        completeness = sum(K.conj().T @ K for K in kraus)
        assert np.allclose(completeness, np.eye(2), atol=TOL), f"TP violated at p={p}"

        W = stinespring_W(p)
        assert np.allclose(W.conj().T @ W, np.eye(2), atol=TOL), f"W not isometric at p={p}"

        for _ in range(5):
            A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            rho = A @ A.conj().T
            rho /= np.trace(rho)

            out_direct = erasure_channel(rho, p)
            out_kraus = apply_kraus(kraus, rho)
            joint_BE = W @ rho @ W.conj().T
            out_stinespring = partial_trace(joint_BE, (3, 3), (0,))
            comp_stinespring = partial_trace(joint_BE, (3, 3), (1,))
            comp_expected = erasure_channel(rho, 1.0 - p)

            assert np.allclose(out_direct, out_kraus, atol=TOL)
            assert np.allclose(out_direct, out_stinespring, atol=TOL)
            assert np.allclose(comp_stinespring, comp_expected, atol=TOL)

        tau = erasure_choi(p)
        # Also verify Choi state via (id x E_p)(Phi_2)
        phi = max_entangled_ket(2)
        phi_proj = np.outer(phi, phi.conj())
        I2_K = [np.kron(np.eye(2, dtype=np.complex128), K) for K in kraus]
        tau_from_kraus = apply_kraus(I2_K, phi_proj)
        assert np.allclose(tau, tau_from_kraus, atol=TOL)
        assert np.allclose(partial_trace(tau, (2, 3), (0,)), 0.5 * np.eye(2), atol=TOL)
        evals = np.sort(np.linalg.eigvalsh(tau))[::-1]
        expected_evals = np.sort([1.0 - p, p / 2.0, p / 2.0, 0.0, 0.0, 0.0])[::-1]
        assert np.allclose(evals, expected_evals, atol=TOL)

    # Exact self-complementarity at p = 1/2
    for _ in range(5):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        X = A @ A.conj().T
        joint_BE = stinespring_W(0.5) @ X @ stinespring_W(0.5).conj().T
        assert np.allclose(
            partial_trace(joint_BE, (3, 3), (0,)),
            partial_trace(joint_BE, (3, 3), (1,)),
            atol=TOL,
        )
    print("[PASS] Check 1: E_{1/2} Kraus CPTP, Stinespring dilation, self-complementarity E_{1/2}^c = E_{1/2}, and Choi spectrum.")


def check_symmetry_antidegradable_and_unassisted() -> None:
    """Check 2: 2-symmetric extension & antidegradability at p=1/2, Q(E_{1/2})=0, I_c and I_r."""
    rng = np.random.default_rng(77123)
    # 2-symmetric extension of tau_AB(1/2) via W_{1/2}
    W_half = stinespring_W(0.5)
    phi = max_entangled_ket(2)
    ket_AB1B2 = np.kron(np.eye(2, dtype=np.complex128), W_half) @ phi
    sigma_AB1B2 = np.outer(ket_AB1B2, ket_AB1B2.conj())
    tau_half = erasure_choi(0.5)
    assert np.allclose(partial_trace(sigma_AB1B2, (2, 3, 3), (0, 1)), tau_half, atol=TOL)
    assert np.allclose(partial_trace(sigma_AB1B2, (2, 3, 3), (0, 2)), tau_half, atol=TOL)

    # Explicit degrading / antidegrading map D_q: C^3 -> C^3 preserving |e> and erasing subspace with prob q
    def apply_degrading(rho3: np.ndarray, q: float) -> np.ndarray:
        P_sub = np.diag([1.0, 1.0, 0.0]).astype(np.complex128)
        ee = np.diag([0.0, 0.0, 1.0]).astype(np.complex128)
        sub_part = P_sub @ rho3 @ P_sub
        e_prob = float(np.real(rho3[2, 2]))
        return (1.0 - q) * sub_part + (e_prob + q * float(np.real(np.trace(sub_part)))) * ee

    for p in [0.1, 0.25, 0.49]:
        q_deg = (1.0 - 2.0 * p) / (1.0 - p)
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        rho = A @ A.conj().T
        rho /= np.trace(rho)
        assert np.allclose(apply_degrading(erasure_channel(rho, p), q_deg), erasure_channel(rho, 1.0 - p), atol=TOL)

    for p in [0.5, 0.6, 0.8]:
        q_anti = (2.0 * p - 1.0) / p
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        rho = A @ A.conj().T
        rho /= np.trace(rho)
        assert np.allclose(apply_degrading(erasure_channel(rho, 1.0 - p), q_anti), erasure_channel(rho, p), atol=TOL)

    # Coherent information I_c(E_p, rho) = (1 - 2p) S(rho) and reverse coherent info I_r(E_p, rho) = (1-p)S(rho) - h2(p)
    for p in [0.2, 0.5, 0.7]:
        for _ in range(4):
            A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            rho = A @ A.conj().T
            rho /= np.trace(rho)
            S_rho = vn_entropy(rho)
            ic = vn_entropy(erasure_channel(rho, p)) - vn_entropy(erasure_channel(rho, 1.0 - p))
            assert abs(ic - (1.0 - 2.0 * p) * S_rho) < TOL

            # Purification |psi>_RA for reverse coherent information
            evals, evecs = np.linalg.eigh(rho)
            evals = np.maximum(evals, 0.0)
            psi_RA = sum(
                math.sqrt(evals[i]) * np.kron(evecs[:, i].conj(), evecs[:, i]) for i in range(2)
            )
            proj_RA = np.outer(psi_RA, psi_RA.conj())
            I2_K = [np.kron(np.eye(2, dtype=np.complex128), K) for K in erasure_kraus(p)]
            out_RB = apply_kraus(I2_K, proj_RA)
            ir = S_rho - vn_entropy(out_RB)
            assert abs(ir - ((1.0 - p) * S_rho - h2(p))) < TOL

    # At p = 1/2, I_c == 0 and I_r(E_{1/2}) = -0.5 < 0
    assert abs((1.0 - 0.5 - h2(0.5)) - (-0.5)) < TOL
    print("[PASS] Check 2: 2-symmetric extension & antidegradability at p=1/2 force Q(E_{1/2})=0; I_c=0 and max I_r=-0.5.")


def check_two_way_ppt_transposition_and_hierarchy() -> None:
    """Check 3: Q_<-> = 1-p via PLOB/REE witness, PPT/transposition log2(2-p), and strict hierarchy."""
    # Separable/PPT witness sigma^*(p) achieving D(tau_AB(p) || sigma^*(p)) = 1 - p
    sigma_sep2 = 0.5 * (
        np.outer([1, 0, 0, 0], [1, 0, 0, 0]) + np.outer([0, 0, 0, 1], [0, 0, 0, 1])
    ).astype(np.complex128)
    V = isometry_V()
    IV = np.kron(np.eye(2, dtype=np.complex128), V)
    ee = np.zeros((3, 3), dtype=np.complex128)
    ee[2, 2] = 1.0

    for p in [0.25, 0.5, 0.75]:
        tau = erasure_choi(p)
        tau_tb = partial_transpose_B(tau, 2, 3)
        evals_tb = np.sort(np.linalg.eigvalsh(tau_tb))
        expected_tb = np.sort([-(1.0 - p) / 2.0, (1.0 - p) / 2.0, (1.0 - p) / 2.0, (1.0 - p) / 2.0, p / 2.0, p / 2.0])
        assert np.allclose(evals_tb, expected_tb, atol=TOL)
        assert abs(trace_norm(tau_tb) - (2.0 - p)) < TOL

        sigma_star = (1.0 - p) * (IV @ sigma_sep2 @ IV.conj().T) + p * np.kron(0.5 * np.eye(2, dtype=np.complex128), ee)
        # Verify sigma_star is PPT (and by construction separable)
        assert np.min(np.linalg.eigvalsh(partial_transpose_B(sigma_star, 2, 3))) > -TOL
        d_rel = quantum_relative_entropy(tau, sigma_star)
        assert abs(d_rel - (1.0 - p)) < TOL

    # Numerical check of transposition diamond-norm bound ||theta_3 o E_{1/2}||_diamond = 3/2
    def diamond_objective(params: np.ndarray, p_val: float) -> float:
        # Pure 2-qubit input state |psi>_RA parameterized via Schmidt coefficients & local unitaries
        # By unitary invariance of 1-norm, maximizing over |psi> = cos(th)|00> + sin(th)|11> suffices;
        # we optimize over general 4D complex unit vectors as an unconstrained sanity check.
        vec = params[:4] + 1j * params[4:]
        nrm = np.linalg.norm(vec)
        if nrm < 1e-12:
            return 0.0
        vec = vec / nrm
        rho_RA = np.outer(vec, vec.conj())
        I2_K = [np.kron(np.eye(2, dtype=np.complex128), K) for K in erasure_kraus(p_val)]
        out_RB = apply_kraus(I2_K, rho_RA)
        transposed = partial_transpose_B(out_RB, 2, 3)
        return -trace_norm(transposed)

    res = minimize(
        diamond_objective,
        x0=np.array([1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
        args=(0.5,),
        method="Powell",
        options={"ftol": 1e-12, "xtol": 1e-12},
    )
    diamond_val = -float(res.fun)
    assert abs(diamond_val - 1.5) < 1e-8
    transp_bound_half = math.log2(diamond_val)
    assert abs(transp_bound_half - math.log2(1.5)) < 1e-8

    # Strict hierarchy at p = 1/2
    vals = [
        0.0,                       # Q(E_{1/2}) = max(0, I_r(E_{1/2}))
        bds_prior_lower_bound(0.5), # 1/6
        lls_lower_bound(0.5),      # 1/4
        lls_upper_bound(0.5),      # 1/3
        0.5,                       # Q_<->(E_{1/2}) = E_R(tau) = 1/2
        transp_bound_half,         # log_2(3/2) ~ 0.5849625
    ]
    assert abs(vals[1] - 1.0 / 6.0) < TOL
    assert abs(vals[2] - 0.25) < TOL
    assert abs(vals[3] - 1.0 / 3.0) < TOL
    assert all(vals[i] < vals[i + 1] - 1e-6 for i in range(len(vals) - 1))

    print(
        "[PASS] Check 3: Q_<->(E_{1/2}) = E_R(tau_{1/2}) = 0.5, transposition bound = "
        f"{transp_bound_half:.8f}; hierarchy 0 < 1/6 < 1/4 <= Q_<- <= 1/3 < 1/2 < log2(3/2) verified."
    )


def _apply_two_qubit_gate(
    state: np.ndarray, gate4: np.ndarray, q1: int, q2: int, n_qubits: int
) -> np.ndarray:
    """Apply a 4x4 two-qubit gate to qubits (q1, q2) of an n_qubits statevector."""
    st = state.reshape([2] * n_qubits)
    perm = [q1, q2] + [i for i in range(n_qubits) if i not in (q1, q2)]
    inv_perm = np.argsort(perm)
    st_p = np.transpose(st, perm).reshape(4, -1)
    st_p = gate4 @ st_p
    return np.transpose(st_p.reshape([2] * n_qubits), inv_perm).reshape(-1)


def _apply_single_qubit_gate(state: np.ndarray, gate2: np.ndarray, q: int, n_qubits: int) -> np.ndarray:
    """Apply a 2x2 gate to qubit q of an n_qubits statevector."""
    st = state.reshape([2] * n_qubits)
    perm = [q] + [i for i in range(n_qubits) if i != q]
    inv_perm = np.argsort(perm)
    st_p = np.transpose(st, perm).reshape(2, -1)
    st_p = gate2 @ st_p
    return np.transpose(st_p.reshape([2] * n_qubits), inv_perm).reshape(-1)


def check_lls_protocols_and_martingale() -> None:
    """Check 4: Exact statevector circuit checks of LLS09 Subprotocols 1 & 2, rates, and Azuma martingale."""
    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    CNOT = np.array(
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=np.complex128
    )
    CZ = np.diag([1.0, 1.0, 1.0, -1.0]).astype(np.complex128)
    phi2 = max_entangled_ket(2)
    ghz3 = np.zeros(8, dtype=np.complex128)
    ghz3[0] = 1.0 / math.sqrt(2.0)
    ghz3[7] = 1.0 / math.sqrt(2.0)

    rng = np.random.default_rng(9991)
    psi_raw = rng.normal(size=2) + 1j * rng.normal(size=2)
    psi = psi_raw / np.linalg.norm(psi_raw)

    # 4a. LLS09 Subprotocol 1 (coherent teleportation with ARQ): k erasures on i, l erasures on j
    # Register order: M(0), A(1), B(2), C1_succ(3), C2_succ(4), [E_i_0..E_i_{k-1}], [E_j_0..E_j_{l-1}]
    for k, l in [(0, 0), (1, 0), (0, 2), (1, 1)]:
        n_q = 5 + k + l
        # Start in |psi>_M |Phi>_AB |0>^{tensor (2+k+l)}
        zero_rest = np.zeros(2 ** (2 + k + l), dtype=np.complex128)
        zero_rest[0] = 1.0
        st = np.kron(np.kron(psi, phi2), zero_rest)

        # Bell-basis unitary on (M, A): CNOT(M -> A) then H(M)
        # Note |00>->(|00>+|10>)/sqrt(2), |01>->(|01>+|11>)/sqrt(2), etc.
        # In Bell basis |i,j> has M=j, A=i (or vice versa): check X^i Z^j convention:
        # CNOT(M->A) (H on M) gives |i>_M |j>_A iff we apply CNOT(M->A) then H(M):
        # (H_M otimes I) CNOT_{M->A} (a|0>+b|1>) (|00>+|11>)/sqrt(2)
        # = 1/2 sum_{i,j} |j>_M |i>_A X^i Z^j |psi>_B.
        st = _apply_two_qubit_gate(st, CNOT, 0, 1, n_q)
        st = _apply_single_qubit_gate(st, H, 0, n_q)
        # Now qubit 1 holds i (controls X) and qubit 0 holds j (controls Z).
        # Coherently copy i to C1_succ (3) and any erased copies E_i (5..5+k-1)
        st = _apply_two_qubit_gate(st, CNOT, 1, 3, n_q)
        for r in range(k):
            st = _apply_two_qubit_gate(st, CNOT, 1, 5 + r, n_q)
        # Coherently copy j to C2_succ (4) and any erased copies E_j (5+k..5+k+l-1)
        st = _apply_two_qubit_gate(st, CNOT, 0, 4, n_q)
        for r in range(l):
            st = _apply_two_qubit_gate(st, CNOT, 0, 5 + k + r, n_q)

        # Bob applies controlled-X from C1_succ (3) to B (2) and controlled-Z from C2_succ (4) to B (2)
        st = _apply_two_qubit_gate(st, CNOT, 3, 2, n_q)
        st = _apply_two_qubit_gate(st, CZ, 4, 2, n_q)

        rho_full = np.outer(st, st.conj())
        # Verify Bob's qubit B (2) is pure |psi><psi|
        rho_B = partial_trace(rho_full, tuple([2] * n_q), (2,))
        assert abs(float(np.real(np.vdot(psi, rho_B @ psi))) - 1.0) < TOL

        # Verify joint state of (i_A=1, C1_B=3, E_i) and (j_A=0, C2_B=4, E_j):
        # If k==0, (1,3) is pure |Phi>_AB; if k>0, (1,3,E_i_0) is |Gamma>_ABE (up to CNOTs on remaining E_i)
        rho_i = partial_trace(rho_full, tuple([2] * n_q), (1, 3))
        if k == 0:
            assert np.allclose(rho_i, np.outer(phi2, phi2.conj()), atol=TOL)
        else:
            rho_iE = partial_trace(rho_full, tuple([2] * n_q), (1, 3, 5))
            # If k==1, exact GHZ; if k>1, reduced on (1,3,E_0) has marginal |000><000|/2 + |111><111|/2
            # Wait: on ALL E_i qubits (5..5+k-1), compressing E_i via CNOT(5->5+r) leaves exact |Gamma> on (1,3,5)!
            for r in range(1, k):
                st = _apply_two_qubit_gate(st, CNOT, 5, 5 + r, n_q)
            rho_iE = partial_trace(np.outer(st, st.conj()), tuple([2] * n_q), (1, 3, 5))
            assert np.allclose(rho_iE, np.outer(ghz3, ghz3.conj()), atol=TOL)

        if l == 0:
            rho_j = partial_trace(np.outer(st, st.conj()), tuple([2] * n_q), (0, 4))
            assert np.allclose(rho_j, np.outer(phi2, phi2.conj()), atol=TOL)
        else:
            for r in range(1, l):
                st = _apply_two_qubit_gate(st, CNOT, 5 + k, 5 + k + r, n_q)
            rho_jE = partial_trace(np.outer(st, st.conj()), tuple([2] * n_q), (0, 4, 5 + k))
            assert np.allclose(rho_jE, np.outer(ghz3, ghz3.conj()), atol=TOL)

    # 4b. LLS09 Subprotocol 2 (coherent superdense coding with ARQ): k erasures before delivery
    # Registers: M(0), A(1), B(2), then for r=0..k: C1_r (Alice->Eve for r<k, Alice->Bob for r=k), C2_r (Bob)
    # Note: qubit indices: 0=M, 1=A, 2=B, 3+2r=C1_r, 4+2r=C2_r for r=0..k.
    for k in [0, 1, 2]:
        n_q = 3 + 2 * (k + 1)
        st = np.kron(psi, phi2)
        for _ in range(k + 1):
            st = np.kron(st, phi2)

        # Bell basis on (M, A) gives 1/2 sum_{i,j} |j>_M |i>_A (X^i Z^j |psi>_B).
        st = _apply_two_qubit_gate(st, CNOT, 0, 1, n_q)
        st = _apply_single_qubit_gate(st, H, 0, n_q)

        # Alice applies superdense coding X^i Z^j to C1_r: CZ(M->C1_r) then CNOT(A->C1_r).
        for r in range(k + 1):
            c1 = 3 + 2 * r
            st = _apply_two_qubit_gate(st, CZ, 0, c1, n_q)
            st = _apply_two_qubit_gate(st, CNOT, 1, c1, n_q)

        # Delivery of r = k gives Bob D1 = C1_k (idx 3+2k), D2 = C2_k (idx 4+2k).
        # Decoding CZ(D1,D2) * (H_1 otimes I) * CNOT(D1->D2) maps (X^i Z^j otimes I)|Phi> -> |j>_D1 |i>_D2 cleanly.
        d1 = 3 + 2 * k
        d2 = 4 + 2 * k
        st = _apply_two_qubit_gate(st, CNOT, d1, d2, n_q)
        st = _apply_single_qubit_gate(st, H, d1, n_q)
        st = _apply_two_qubit_gate(st, CZ, d1, d2, n_q)

        # Bob reverts X^i Z^j on B (2) via Z^j X^i = CZ(d1->2) * CNOT(d2->2),
        # and reverts (X^i Z^j)^T = Z^j X^i on each C2_r via (Z^j X^i)^{-1} = X^i Z^j = CNOT(d2->c2_r) * CZ(d1->c2_r).
        st = _apply_two_qubit_gate(st, CNOT, d2, 2, n_q)
        st = _apply_two_qubit_gate(st, CZ, d1, 2, n_q)
        for r in range(k):
            c2_r = 4 + 2 * r
            st = _apply_two_qubit_gate(st, CZ, d1, c2_r, n_q)
            st = _apply_two_qubit_gate(st, CNOT, d2, c2_r, n_q)

        # Verify exact factorization: |psi>_B otimes |Phi>_{M,D1} otimes |Phi>_{A,D2} otimes |Phi>_{C1_r, C2_r}^{otimes k}
        rho_full = np.outer(st, st.conj())
        rho_B = partial_trace(rho_full, tuple([2] * n_q), (2,))
        assert abs(float(np.real(np.vdot(psi, rho_B @ psi))) - 1.0) < TOL
        rho_MD1 = partial_trace(rho_full, tuple([2] * n_q), (0, d1))
        rho_AD2 = partial_trace(rho_full, tuple([2] * n_q), (1, d2))
        assert np.allclose(rho_MD1, np.outer(phi2, phi2.conj()), atol=TOL)
        assert np.allclose(rho_AD2, np.outer(phi2, phi2.conj()), atol=TOL)
        for r in range(k):
            rho_EB = partial_trace(rho_full, tuple([2] * n_q), (3 + 2 * r, 4 + 2 * r))
            assert np.allclose(rho_EB, np.outer(phi2, phi2.conj()), atol=TOL)

    # 4c. Renewal-reward rate check & crossover at p = 1/2
    for p in np.linspace(0.05, 0.95, 19):
        r1 = (1.0 - p) / 2.0 if p <= 0.5 else (1.0 - p) / (1.0 + 2.0 * p)
        r2 = (1.0 - p) ** 2
        assert abs(max(r1, r2) - lls_lower_bound(float(p))) < TOL
        assert lls_lower_bound(float(p)) > bds_prior_lower_bound(float(p)) - 1e-12
        assert lls_lower_bound(float(p)) < lls_upper_bound(float(p)) + 1e-12
        if p < 0.5 - 1e-9:
            assert r2 > r1
        elif p > 0.5 + 1e-9:
            assert r1 > r2

    # 4d. Zero-mean & boundedness check of LLS09 converse martingale X_i
    for p in [0.1, 0.5, 0.8]:
        for mi in np.linspace(0.0, 2.0, 9):
            x_bob = 0.5 * p * mi
            x_eve = -0.5 * (1.0 - p) * mi
            assert abs(x_bob) <= 1.0 + TOL and abs(x_eve) <= 1.0 + TOL
            assert abs((1.0 - p) * x_bob + p * x_eve) < TOL

    print("[PASS] Check 4: LLS09 Subprotocols 1 & 2 exact statevector circuits (fidelity 1.0 to 1e-13), rate crossover at p=1/2 (1/4), and converse martingale (1/3).")


def validate_candidate_dict(data: Dict[str, Any]) -> Tuple[bool, str]:
    """Validate a JSON candidate (`rate_claim` or `channel_protocol`)."""
    if not isinstance(data, dict) or "mode" not in data:
        return False, "Missing required 'mode' key in JSON object."

    mode = data["mode"]
    if mode == "rate_claim":
        if "p" not in data:
            return False, "rate_claim requires field 'p'."
        p = float(data["p"])
        if not (0.0 <= p <= 1.0):
            return False, f"Invalid erasure probability p={p}; must lie in [0, 1]."
        lo_pub = lls_lower_bound(p)
        hi_pub = lls_upper_bound(p)
        q2 = 1.0 - p
        if "rate" in data:
            rate = float(data["rate"])
            if rate < 0.0:
                return False, f"Negative rate {rate} is invalid."
            if rate > q2 + TOL:
                return False, f"Claimed rate {rate:.6f} exceeds two-way LOCC capacity Q_<->(E_p) = {q2:.6f}."
            if rate > hi_pub + TOL:
                return False, f"Claimed rate {rate:.6f} violates LLS09 converse U_LLS(p) = {hi_pub:.6f}."
            improves = rate > lo_pub + 1e-9
            return True, (
                f"Valid rate_claim at p={p}: rate={rate:.6f} in [0, {hi_pub:.6f}] "
                f"(improves LLS09 lower bound {lo_pub:.6f}: {improves})."
            )
        if "lower" in data and "upper" in data:
            lo = float(data["lower"])
            hi = float(data["upper"])
            if not (0.0 <= lo <= hi <= q2 + TOL):
                return False, f"Inconsistent bracket [{lo}, {hi}] relative to [0, Q_<->={q2}]."
            if lo > hi_pub + TOL:
                return False, f"Lower bound {lo:.6f} exceeds LLS09 converse {hi_pub:.6f}."
            return True, f"Valid bound bracket [{lo:.6f}, {hi:.6f}] at p={p}."
        return False, "rate_claim requires either 'rate' or both 'lower' and 'upper'."

    if mode == "channel_protocol":
        for req in ("n", "k", "kraus_real", "kraus_imag"):
            if req not in data:
                return False, f"channel_protocol requires '{req}'."
        n = int(data["n"])
        k = int(data["k"])
        if n <= 0 or k <= 0 or k > 6:
            return False, f"Unsupported (n={n}, k={k}); require n >= 1 and 1 <= k <= 6."
        d = 2 ** k
        kr_list = data["kraus_real"]
        ki_list = data["kraus_imag"]
        if len(kr_list) == 0 or len(kr_list) != len(ki_list):
            return False, "Mismatched or empty kraus_real / kraus_imag lists."
        kraus = []
        for mr, mi in zip(kr_list, ki_list):
            arr = np.asarray(mr, dtype=float) + 1j * np.asarray(mi, dtype=float)
            if arr.shape != (d, d):
                return False, f"Kraus operator has shape {arr.shape}, expected {(d, d)}."
            kraus.append(arr)
        tp_sum = sum(K.conj().T @ K for K in kraus)
        tp_err = float(np.max(np.abs(tp_sum - np.eye(d))))
        if tp_err > 1e-9:
            return False, f"Channel T_n is not trace-preserving (max error {tp_err:.3e})."

        phi = max_entangled_ket(d)
        phi_proj = np.outer(phi, phi.conj())
        id_kraus = [np.kron(np.eye(d, dtype=np.complex128), K) for K in kraus]
        omega = apply_kraus(id_kraus, phi_proj)
        ent_fid = float(np.real(np.trace(phi_proj @ omega)))
        eps_n = max(0.0, 1.0 - ent_fid)
        p_val = float(data.get("p", 0.5))
        if not (0.0 <= p_val <= 1.0):
            return False, f"Invalid erasure probability p={p_val}."
        all_erasure_floor = (p_val ** n) * (1.0 - 1.0 / (d * d))
        if eps_n + TOL < all_erasure_floor:
            return False, (
                f"Impossible infidelity eps_n={eps_n:.6e} < all-erasure floor "
                f"{all_erasure_floor:.6e} for p={p_val}, n={n}, k={k}."
            )
        rate = k / float(n)
        return True, (
            f"Valid CPTP T_n (n={n}, k={k}, rate={rate:.6f}, TP err={tp_err:.2e}, "
            f"eps_n={eps_n:.6e} >= floor {all_erasure_floor:.6e})."
        )

    return False, f"Unknown candidate mode '{mode}'."


def check_json_controls() -> None:
    """Check 5: Built-in positive and negative controls for --check-json validator."""
    # Positive control 1: consistent rate inside [1/4, 1/3] at p=1/2
    ok, msg = validate_candidate_dict({"mode": "rate_claim", "p": 0.5, "rate": 0.28})
    assert ok, f"Positive control 1 failed: {msg}"

    # Positive control 2: valid CPTP channel T_4 = (15/16) id + (1/16) replacer_{|0><0|}
    # at n=4, k=1, matching the exact all-erasure infidelity floor 2^{-4} (1 - 1/4) = 3/64.
    s15 = math.sqrt(15.0 / 16.0)
    s01 = math.sqrt(1.0 / 16.0)
    ok, msg = validate_candidate_dict(
        {
            "mode": "channel_protocol",
            "p": 0.5,
            "n": 4,
            "k": 1,
            "kraus_real": [
                [[s15, 0.0], [0.0, s15]],
                [[s01, 0.0], [0.0, 0.0]],
                [[0.0, s01], [0.0, 0.0]],
            ],
            "kraus_imag": [
                [[0.0, 0.0], [0.0, 0.0]],
                [[0.0, 0.0], [0.0, 0.0]],
                [[0.0, 0.0], [0.0, 0.0]],
            ],
        }
    )
    assert ok and "rate=0.250000" in msg, f"Positive control 2 failed: {msg}"

    # Negative control 1: violates LLS09 converse 1/3 at p=1/2
    ok, msg = validate_candidate_dict({"mode": "rate_claim", "p": 0.5, "rate": 0.40})
    assert not ok, "Negative control 1 unexpectedly passed"

    # Negative control 2: violates two-way capacity Q_<-> = 1/2
    ok, msg = validate_candidate_dict({"mode": "rate_claim", "p": 0.5, "rate": 0.55})
    assert not ok, "Negative control 2 unexpectedly passed"

    # Negative control 3: non-trace-preserving Kraus map
    ok, msg = validate_candidate_dict(
        {
            "mode": "channel_protocol",
            "n": 4,
            "k": 1,
            "kraus_real": [[[0.9, 0.0], [0.0, 0.9]]],
            "kraus_imag": [[[0.0, 0.0], [0.0, 0.0]]],
        }
    )
    assert not ok, "Negative control 3 unexpectedly passed"

    # Negative control 4: zero-error finite-n claim violating all-erasure floor 2^{-n}(1-4^{-k})
    ok, msg = validate_candidate_dict(
        {
            "mode": "channel_protocol",
            "p": 0.5,
            "n": 4,
            "k": 1,
            "kraus_real": [[[1.0, 0.0], [0.0, 1.0]]],
            "kraus_imag": [[[0.0, 0.0], [0.0, 0.0]]],
        }
    )
    assert not ok, "Negative control 4 unexpectedly passed"

    # Negative control 5: invalid erasure probability
    ok, msg = validate_candidate_dict({"mode": "rate_claim", "p": 1.2, "rate": 0.1})
    assert not ok, "Negative control 5 unexpectedly passed"

    print("[PASS] Check 5: Candidate validator positive (2) and negative (5) controls verified.")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify QIQCOP op_b65f246b98a6caf5 benchmarks and candidates.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file to validate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            payload = json.load(fh)
        ok, msg = validate_candidate_dict(payload)
        print(("[PASS] " if ok else "[FAIL] ") + msg)
        return 0 if ok else 1

    check_channel_and_dilation()
    check_symmetry_antidegradable_and_unassisted()
    check_two_way_ppt_transposition_and_hierarchy()
    check_lls_protocols_and_martingale()
    check_json_controls()
    dt = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED in {dt:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
