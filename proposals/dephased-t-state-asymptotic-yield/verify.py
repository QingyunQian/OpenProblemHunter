#!/usr/bin/env python3
"""Independent verification and protocol-checker suite for QIQCOP op_ae968c5086f34fea:
Optimal asymptotic distillation yield D_T(rho_p) of dephased T states under
catalyst-free stabilizer operations.

Zero-leak self-contained Python 3 + NumPy script (< 2 s).
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

# Exact single-qubit constants and Pauli matrices
I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
H_GATE = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
S_GATE = np.array([[1.0, 0.0], [0.0, 1.0j]], dtype=np.complex128)
T_GATE = np.array([[1.0, 0.0], [0.0, np.exp(1.0j * math.pi / 4.0)]], dtype=np.complex128)

KET_T = np.array([1.0, np.exp(1.0j * math.pi / 4.0)], dtype=np.complex128) / math.sqrt(2.0)
TAU = np.outer(KET_T, KET_T.conj())
Z_TAU_Z = Z @ TAU @ Z

Q_OPT = 0.5 * (1.0 + 1.0 / math.sqrt(2.0))  # cos^2(pi/8) = 0.8535533905932738
P_STAR = 1.0 - Q_OPT                        # sin^2(pi/8) = 0.14644660940672624


def dephased_t_state(p: float) -> np.ndarray:
    """Return rho_p = (1 - p)|T><T| + p Z|T><T|Z for 0 <= p <= 1."""
    return (1.0 - p) * TAU + p * Z_TAU_Z


def bloch_vector(rho: np.ndarray) -> np.ndarray:
    """Return real Bloch vector (Tr(rho X), Tr(rho Y), Tr(rho Z))."""
    return np.array(
        [
            float(np.real(np.trace(rho @ X))),
            float(np.real(np.trace(rho @ Y))),
            float(np.real(np.trace(rho @ Z))),
        ],
        dtype=np.float64,
    )


def pure_stab_1qubit() -> list[tuple[str, np.ndarray]]:
    """Return the 6 pure single-qubit stabilizer vertices."""
    kets = {
        "|0>": np.array([1.0, 0.0], dtype=np.complex128),
        "|1>": np.array([0.0, 1.0], dtype=np.complex128),
        "|+>": np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0),
        "|->": np.array([1.0, -1.0], dtype=np.complex128) / math.sqrt(2.0),
        "|+i>": np.array([1.0, 1.0j], dtype=np.complex128) / math.sqrt(2.0),
        "|-i>": np.array([1.0, -1.0j], dtype=np.complex128) / math.sqrt(2.0),
    }
    return [(name, np.outer(k, k.conj())) for name, k in kets.items()]


def enumerate_pure_stabilizer_states(n: int) -> np.ndarray:
    """Deterministically generate all pure n-qubit stabilizer state vectors (up to phase).

    Uses canonical BFS under single-qubit {H, S} and two-qubit {CNOT} generators on |0^n>.
    Only intended for small n <= 2 (6 states for n=1, 60 states for n=2).
    """
    if n < 1 or n > 2:
        raise ValueError(f"Exact stabilizer enumeration supported for n in {{1,2}}, got n={n}.")
    dim = 1 << n

    def canonical_key(vec: np.ndarray) -> tuple[int, ...]:
        nz = np.flatnonzero(np.abs(vec) > 1e-8)
        v = vec / vec[nz[0]]
        v = v / np.linalg.norm(v)
        return tuple(int(round(x * 1e6)) for x in np.concatenate([v.real, v.imag]))

    # Build elementary Clifford gates
    cliff_gates: list[np.ndarray] = []
    for q in range(n):
        for g in (H_GATE, S_GATE):
            op = np.array([[1.0 + 0.0j]])
            for idx in range(n):
                op = np.kron(op, g if idx == q else I2)
            cliff_gates.append(op)
    if n == 2:
        cnot01 = np.array(
            [
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [0, 0, 0, 1],
                [0, 0, 1, 0],
            ],
            dtype=np.complex128,
        )
        cnot10 = np.array(
            [
                [1, 0, 0, 0],
                [0, 0, 0, 1],
                [0, 0, 1, 0],
                [0, 1, 0, 0],
            ],
            dtype=np.complex128,
        )
        cliff_gates.extend([cnot01, cnot10])

    v0 = np.zeros(dim, dtype=np.complex128)
    v0[0] = 1.0
    seen: dict[tuple[int, ...], np.ndarray] = {canonical_key(v0): v0}
    queue = [v0]
    while queue:
        cur = queue.pop()
        for U in cliff_gates:
            nxt = U @ cur
            key = canonical_key(nxt)
            if key not in seen:
                seen[key] = nxt
                queue.append(nxt)
    return np.stack(list(seen.values()), axis=0)


def kl_binary_bits(p: float, q: float) -> float:
    """Compute binary KL divergence D_KL((1-p, p) || (q, 1-q)) in bits."""
    val = 0.0
    if p < 1.0:
        val += (1.0 - p) * math.log2((1.0 - p) / q)
    if p > 0.0:
        val += p * math.log2(p / (1.0 - q))
    return val


def rel_entropy_magic_axis(p: float) -> float:
    """Exact relative entropy of magic D(rho_p) in bits (Rubboli-Takagi-Tomamichel Prop. 10)."""
    if P_STAR <= p <= 1.0 - P_STAR:
        return 0.0
    eff_p = min(p, 1.0 - p)
    return kl_binary_bits(eff_p, Q_OPT)


def rtt_converse_upper_bound(p: float) -> float:
    """Exact Rubboli-Takagi-Tomamichel (2024) converse D_T(rho_p) <= D(rho_p) / D(tau)."""
    d_tau = -math.log2(Q_OPT)
    return rel_entropy_magic_axis(p) / d_tau


def seddon_robustness_upper_bound(p: float) -> float:
    """Seddon-Regula-Pashayan-Ouyang-Campbell (2021) bound log2(Lambda^+(rho_p)) / (-log2 q)."""
    if P_STAR <= p <= 1.0 - P_STAR:
        return 0.0
    eff_p = min(p, 1.0 - p)
    lambda_plus = (1.0 - eff_p) / Q_OPT
    return math.log2(lambda_plus) / (-math.log2(Q_OPT))


def matrix_rel_entropy_bits(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Compute Umegaki relative entropy Tr(rho (log2 rho - log2 sigma)) for 2x2 states."""
    er, vr = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    es, vs = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    er = np.maximum(er, 0.0)
    if np.any(es <= 1e-15):
        return float("inf")
    log_rho = (vr * np.where(er > 1e-15, np.log2(np.maximum(er, 1e-15)), 0.0)) @ vr.conj().T
    log_sigma = (vs * np.log2(es)) @ vs.conj().T
    return float(np.real(np.trace(rho @ (log_rho - log_sigma))))


def kron_all(mats: list[np.ndarray]) -> np.ndarray:
    """Kronecker product of a non-empty list of matrices."""
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def pauli_from_str(s: str) -> np.ndarray:
    """Convert Pauli string like 'IIIXXXX' to matrix."""
    lut = {"I": I2, "X": X, "Y": Y, "Z": Z}
    return kron_all([lut[ch] for ch in s])


def steane_exact_out(p: float) -> float:
    """Reichardt (2005) exact Steane [[7,1,3]] output error probability for dephased T states."""
    x = (1.0 - 2.0 * p) / math.sqrt(2.0)
    x_out = (x**3 * (7.0 + 8.0 * x**4)) / (1.0 + 14.0 * x**4)
    return 0.5 * (1.0 - math.sqrt(2.0) * x_out)


def rm15_exact_out(p: float) -> tuple[float, float]:
    """Bravyi-Kitaev (2005) exact 15-to-1 Reed-Muller (p_succ, p_out)."""
    t = 1.0 - 2.0 * p
    p_s = (1.0 + 15.0 * t**8) / 16.0
    p_out = (1.0 - 15.0 * t**7 + 15.0 * t**8 - t**15) / (2.0 * (1.0 + 15.0 * t**8))
    return p_s, p_out


def reed_muller_15_matrix() -> np.ndarray:
    """Return 5x15 triorthogonal matrix G for [[15,1,3]] punctured RM(1,4): 1 logical + 4 X-stabs."""
    cols = np.array([[((j >> b) & 1) for b in range(4)] for j in range(1, 16)], dtype=np.int64)
    g1 = np.ones((1, 15), dtype=np.int64)
    g0 = cols.T
    return np.vstack([g1, g0])


def bravyi_haah_14_to_2_matrix() -> np.ndarray:
    """Return 5x14 triorthogonal matrix G (Eq. 290, Bravyi-Haah 2012): 2 logical + 3 X-stabs."""
    return np.array(
        [
            [1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1],
            [1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1],
            [0, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1],
            [0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1],
        ],
        dtype=np.int64,
    )


def evaluate_triorthogonal_matrix(G: np.ndarray, k: int, p: float) -> dict[str, Any]:
    """Validate triorthogonality of binary matrix G (first k rows odd logicals, rest even stabs)
    and compute exact postselected logical k-qubit output state on rho_p^n via MacWilliams.
    """
    if G.ndim != 2:
        raise ValueError("G must be a 2D binary matrix.")
    if not np.all((G == 0) | (G == 1)):
        raise ValueError("G must contain only 0 and 1 entries.")
    m, n = G.shape
    if k < 1 or k > m:
        raise ValueError(f"Invalid logical count k={k} for m={m} rows.")
    r = m - k
    if r > 14 or k > 4:
        raise ValueError(f"Matrix dimensions r={r}, k={k} exceed lightweight exact check limit.")

    G1 = G[:k]
    G0 = G[k:]

    # Row-weight conditions
    for idx in range(k):
        if int(np.sum(G1[idx])) % 2 != 1:
            return {"valid": False, "reason": f"Logical row {idx} does not have odd weight."}
    for idx in range(r):
        if int(np.sum(G0[idx])) % 2 != 0:
            return {"valid": False, "reason": f"Stabilizer row {idx} does not have even weight."}

    # Pairwise orthogonality mod 2
    for a in range(m):
        for b in range(a + 1, m):
            if int(np.sum(G[a] & G[b])) % 2 != 0:
                return {"valid": False, "reason": f"Rows ({a},{b}) fail even pairwise overlap."}

    # Triple orthogonality mod 2
    for a in range(m):
        for b in range(a + 1, m):
            ab = G[a] & G[b]
            for c in range(b + 1, m):
                if int(np.sum(ab & G[c])) % 2 != 0:
                    return {"valid": False, "reason": f"Rows ({a},{b},{c}) fail even triple overlap."}

    # Exact MacWilliams evaluation over G0 (2^r codewords) and G1 (2^k cosets)
    t = 1.0 - 2.0 * p
    if r == 0:
        span_G0 = np.zeros((1, n), dtype=np.int64)
    else:
        coeffs0 = np.array(list(itertools.product([0, 1], repeat=r)), dtype=np.int64)
        span_G0 = (coeffs0 @ G0) % 2

    # Check linear independence / non-degeneracy of G0
    if len({tuple(row) for row in span_G0}) != (1 << r):
        return {"valid": False, "reason": "Stabilizer rows G0 are linearly dependent over F_2."}

    coeffs_alpha = np.array(list(itertools.product([0, 1], repeat=k)), dtype=np.int64)
    W = np.zeros(1 << k, dtype=np.float64)
    inv_g0 = 1.0 / (1 << r)
    for a_idx, alpha in enumerate(coeffs_alpha):
        shift = (alpha @ G1) % 2
        shifted = span_G0 ^ shift
        wts = np.sum(shifted, axis=1)
        W[a_idx] = inv_g0 * float(np.sum(t ** wts))

    p_succ = float(W[0])
    if p_succ <= 0.0:
        return {"valid": False, "reason": f"Zero acceptance probability p_succ={p_succ}."}

    # Hadamard transform over F_2^k to obtain conditional probability P(z | accept)
    probs_z = np.zeros(1 << k, dtype=np.float64)
    for z_idx, z_bits in enumerate(coeffs_alpha):
        signs = 1.0 - 2.0 * ((coeffs_alpha @ z_bits) % 2)
        probs_z[z_idx] = float(np.sum(signs * W)) / ((1 << k) * p_succ)

    joint_fidelity = float(probs_z[0])
    # Compute marginal error probability on qubit 0: sum over z with z_0 == 1
    marg_mask = np.array([bits[0] == 1 for bits in coeffs_alpha], dtype=bool)
    p_out_marg = float(np.sum(probs_z[marg_mask]))
    eff_yield = (k * p_succ) / n

    return {
        "valid": True,
        "n": n,
        "k": k,
        "r": r,
        "p_in": p,
        "p_succ": p_succ,
        "joint_fidelity": joint_fidelity,
        "joint_error": 1.0 - joint_fidelity,
        "marginal_error_0": p_out_marg,
        "effective_round_yield": eff_yield,
    }


def verify_kraus_channel(n: int, p: float, kraus: list[np.ndarray]) -> dict[str, Any]:
    """Validate an n-to-1 CPTP stabilizer-preserving channel specified by Kraus operators."""
    if n < 1 or n > 2:
        return {"valid": False, "reason": f"Kraus stabilizer check supports n in {{1,2}}, got n={n}."}
    dim_in = 1 << n
    dim_out = 2
    if not kraus:
        return {"valid": False, "reason": "Empty Kraus list."}

    comp = np.zeros((dim_in, dim_in), dtype=np.complex128)
    for idx, K in enumerate(kraus):
        if K.shape != (dim_out, dim_in):
            return {"valid": False, "reason": f"Kraus[{idx}] has shape {K.shape}, expected {(dim_out, dim_in)}."}
        comp += K.conj().T @ K

    cptp_err = float(np.max(np.abs(comp - np.eye(dim_in, dtype=np.complex128))))
    if cptp_err > 1e-8:
        return {"valid": False, "reason": f"Not CPTP: ||sum K^dag K - I||_max = {cptp_err:.3e}."}

    # Check every pure n-qubit stabilizer state maps inside the single-qubit stabilizer octahedron
    stab_kets = enumerate_pure_stabilizer_states(n)
    max_l1 = 0.0
    for ket in stab_kets:
        rho_in = np.outer(ket, ket.conj())
        rho_out = np.zeros((2, 2), dtype=np.complex128)
        for K in kraus:
            rho_out += K @ rho_in @ K.conj().T
        l1 = float(np.sum(np.abs(bloch_vector(rho_out))))
        max_l1 = max(max_l1, l1)
        if l1 > 1.0 + 1e-8:
            return {
                "valid": False,
                "reason": f"Not stabilizer-preserving: image of pure stabilizer state has ||r||_1={l1:.6f} > 1.",
            }

    # Evaluate on rho_p^n
    rho_1 = dephased_t_state(p)
    rho_in = rho_1 if n == 1 else np.kron(rho_1, rho_1)
    rho_out = np.zeros((2, 2), dtype=np.complex128)
    for K in kraus:
        rho_out += K @ rho_in @ K.conj().T

    fid = float(np.real(KET_T.conj() @ rho_out @ KET_T))
    evals = np.linalg.eigvalsh(0.5 * ((rho_out - TAU) + (rho_out - TAU).conj().T))
    tr_dist = 0.5 * float(np.sum(np.abs(evals)))
    return {
        "valid": True,
        "n": n,
        "k": 1,
        "p_in": p,
        "max_stab_bloch_l1": max_l1,
        "output_fidelity": fid,
        "trace_distance": tr_dist,
    }


def verify_rate_claim(p: float, r_low: float, r_high: float) -> dict[str, Any]:
    """Check whether a claimed rate interval [r_low, r_high] at noise p is consistent with proved bounds."""
    if not (0.0 <= p <= 1.0):
        return {"valid": False, "reason": f"Noise parameter p={p} outside [0, 1]."}
    if r_low < -1e-12 or r_high > 1.0 + 1e-12 or r_low > r_high + 1e-12:
        return {"valid": False, "reason": f"Invalid interval [{r_low}, {r_high}] inside [0, 1]."}
    u_rtt = rtt_converse_upper_bound(p)
    if P_STAR <= p <= 1.0 - P_STAR:
        if r_low > 1e-12:
            return {"valid": False, "reason": f"Claimed positive yield {r_low} inside stabilizer octahedron."}
    else:
        if r_high <= 0.0:
            return {"valid": False, "reason": f"Claimed zero upper bound outside octahedron where D_T(rho_p) > 0."}
        if r_low > u_rtt + 1e-9:
            return {"valid": False, "reason": f"Claimed achievable rate {r_low:.6f} exceeds RTT converse {u_rtt:.6f}."}
    return {"valid": True, "p": p, "r_low": r_low, "r_high": r_high, "u_rtt": u_rtt}


def test_1_state_geometry_and_threshold() -> None:
    """Verify Pauli/depolarizing equivalence, Clifford symmetry, and exact stabilizer boundary p_*."""
    tau_expected = 0.5 * (I2 + (X + Y) / math.sqrt(2.0))
    assert np.allclose(TAU, tau_expected, atol=1e-14)
    assert math.isclose(P_STAR, 0.5 * (1.0 - 1.0 / math.sqrt(2.0)), rel_tol=0.0, abs_tol=1e-15)
    assert math.isclose(Q_OPT, 0.5 * (1.0 + 1.0 / math.sqrt(2.0)), rel_tol=0.0, abs_tol=1e-15)

    for p in (0.0, 0.01, P_STAR, 0.25, 0.5, 0.99, 1.0):
        rho = dephased_t_state(p)
        rho_dep = 0.5 * (I2 + (1.0 - 2.0 * p) * (X + Y) / math.sqrt(2.0))
        assert np.allclose(rho, rho_dep, atol=1e-14)
        assert np.allclose(Z @ rho @ Z, dephased_t_state(1.0 - p), atol=1e-14)

    verts = dict(pure_stab_1qubit())
    # Exact convex stabilizer decomposition on [p_*, 1 - p_*]
    for p in (P_STAR, 0.25, 0.5, 0.75, 1.0 - P_STAR):
        u = math.sqrt(2.0) * (1.0 - 2.0 * p)
        assert -1.0 - 1e-12 <= u <= 1.0 + 1e-12
        w_pos = max(0.0, (1.0 + u) / 4.0)
        w_neg = max(0.0, (1.0 - u) / 4.0)
        assert math.isclose(2.0 * (w_pos + w_neg), 1.0, abs_tol=1e-12)
        recon = w_pos * (verts["|+>"] + verts["|+i>"]) + w_neg * (verts["|->"] + verts["|-i>"])
        assert np.allclose(recon, dephased_t_state(p), atol=1e-14)

    # Separating hyperplane witness W_+ = (I - X - Y)/2 outside [p_*, 1 - p_*]
    W_pos = 0.5 * (I2 - X - Y)
    W_neg = 0.5 * (I2 + X + Y)
    for _, v in verts.items():
        assert float(np.real(np.trace(W_pos @ v))) >= -1e-14
        assert float(np.real(np.trace(W_neg @ v))) >= -1e-14
    for p in (0.0, 0.01, 0.145):
        assert float(np.real(np.trace(W_pos @ dephased_t_state(p)))) < -1e-3
    for p in (0.855, 0.99, 1.0):
        assert float(np.real(np.trace(W_neg @ dephased_t_state(p)))) < -1e-3

    print(
        f"[PASS] Test 1: Dephased-T geometry verified; exact octahedron threshold "
        f"p_* = {P_STAR:.10f} (convex certificate inside, hyperplane witness outside)"
    )


def test_2_converses_and_kkt_optimality() -> dict[str, float]:
    """Verify RTT24 KKT optimality, RTT24 vs Seddon21 upper bounds, and alpha<1 discontinuity."""
    verts = pure_stab_1qubit()
    sigma_star = 0.5 * dict(verts)["|+>"] + 0.5 * dict(verts)["|+i>"]
    assert np.allclose(sigma_star, Q_OPT * TAU + (1.0 - Q_OPT) * Z_TAU_Z, atol=1e-14)

    # KKT check for alpha=1 (Umegaki) and alpha in {0.5, 2.0, 5.0} across (0, p_*)
    sigma_inv = np.linalg.inv(sigma_star)
    for p in (0.001, 0.01, 0.05, 0.10, 0.14):
        rho_p = dephased_t_state(p)
        # Commutation check
        assert np.allclose(rho_p @ sigma_star, sigma_star @ rho_p, atol=1e-14)
        # alpha = 1 first-order optimality: Tr(v * rho_p * sigma_star^{-1}) <= 1 for all stabilizer vertices
        kkt_vals = [float(np.real(np.trace(v @ rho_p @ sigma_inv))) for _, v in verts]
        assert max(kkt_vals) <= 1.0 + 1e-12
        assert abs(max(kkt_vals) - 1.0) < 1e-12
        assert math.isclose(matrix_rel_entropy_bits(rho_p, sigma_star), rel_entropy_magic_axis(p), abs_tol=1e-13)

        # General alpha KKT check (RTT24 Prop. 10 / Corollary 2)
        er, vr = np.linalg.eigh(rho_p)
        es, vs = np.linalg.eigh(sigma_star)
        for alpha in (0.5, 2.0, 5.0):
            rho_a = (vr * (er ** alpha)) @ vr.conj().T
            sig_ma = (vs * (es ** (-alpha))) @ vs.conj().T
            sig_1ma = (vs * (es ** (1.0 - alpha))) @ vs.conj().T
            q_val = float(np.real(np.trace(rho_a @ sig_1ma)))
            max_tr = max(float(np.real(np.trace(v @ rho_a @ sig_ma))) for _, v in verts)
            assert max_tr <= q_val + 1e-12
            d_az_mat = math.log2(q_val) / (alpha - 1.0)
            d_az_closed = math.log2((1.0 - p) ** alpha * Q_OPT ** (1.0 - alpha) + p ** alpha * P_STAR ** (1.0 - alpha)) / (alpha - 1.0)
            assert math.isclose(d_az_mat, d_az_closed, abs_tol=1e-13)

    # Independent dense grid / random convex search over all 6 stabilizer vertices at p = 0.01
    rho_001 = dephased_t_state(0.01)
    rng = np.random.default_rng(20261218)
    best_rel = float("inf")
    vert_mats = np.array([v for _, v in verts])
    weights = rng.dirichlet(np.ones(6), size=2000)
    for w in weights:
        sig = np.tensordot(w, vert_mats, axes=(0, 0))
        best_rel = min(best_rel, matrix_rel_entropy_bits(rho_001, sig))
    d_001 = rel_entropy_magic_axis(0.01)
    assert best_rel >= d_001 - 1e-12

    d_tau = -math.log2(Q_OPT)
    u_rtt = rtt_converse_upper_bound(0.01)
    u_sed = seddon_robustness_upper_bound(0.01)
    assert u_rtt < u_sed

    # Negative control: alpha = 1/2 (stabilizer fidelity) fails asymptotic continuity under trace norm
    for m in (4, 8, 12):
        eps = 1.0 / m
        ov = 2.0 ** (-m / 2.0)  # |<0^m | T^{\otimes m}>|
        tr_d = eps * math.sqrt(1.0 - ov**2)
        assert tr_d <= eps + 1e-15
        # eta_m = (1-eps)|T^m><T^m| + eps|0^m><0^m| satisfies F(eta_m, |0^m><0^m|) >= eps
        stab_fid_lower = eps + (1.0 - eps) * (ov**2)
        d12_per_copy = -math.log2(stab_fid_lower) / m
        assert d12_per_copy <= math.log2(m) / m + 1e-15

    print(
        f"[PASS] Test 2: RTT24 KKT optimality verified; D(tau)={d_tau:.10f}, "
        f"U_RTT(0.01)={u_rtt:.10f} < U_Lambda+(0.01)={u_sed:.10f}; alpha<1 continuity counterexample verified"
    )
    return {"d_tau": d_tau, "u_rtt_001": u_rtt, "u_sed_001": u_sed}


def test_3_protocols_and_scaling() -> dict[str, float]:
    """Verify Steane [[7,1,3]] 128x128 projection, 15-to-1 RM, BH12, and WHIY25 calibration."""
    # 1. Exact 128x128 density-matrix projection for Steane [[7,1,3]] (Reichardt 2005)
    stabs = ["IIIXXXX", "IXXIIXX", "XIXIXIX", "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"]
    proj = np.eye(128, dtype=np.complex128)
    for s in stabs:
        proj = proj @ (0.5 * (np.eye(128, dtype=np.complex128) + pauli_from_str(s)))
    # Logical basis states |0_L> and |1_L> from Steane parity checks
    S_even = np.array(
        [
            [0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 1, 1, 1, 1],
            [0, 1, 1, 0, 0, 1, 1],
            [0, 1, 1, 1, 1, 0, 0],
            [1, 0, 1, 0, 1, 0, 1],
            [1, 0, 1, 1, 0, 1, 0],
            [1, 1, 0, 0, 1, 1, 0],
            [1, 1, 0, 1, 0, 0, 1],
        ],
        dtype=np.int64,
    )
    idx0 = [int(sum(int(b) << (6 - i) for i, b in enumerate(row))) for row in S_even]
    idx1 = [int(sum((1 - int(b)) << (6 - i) for i, b in enumerate(row))) for row in S_even]
    ket0L = np.zeros(128, dtype=np.complex128)
    ket1L = np.zeros(128, dtype=np.complex128)
    ket0L[idx0] = 1.0 / math.sqrt(8.0)
    ket1L[idx1] = 1.0 / math.sqrt(8.0)
    basis_L = np.column_stack([ket0L, ket1L])
    assert np.allclose(proj @ basis_L, basis_L, atol=1e-13)

    # Exact single-qubit Clifford V = H S H mapping (X+Y)/sqrt(2) -> (X+Z)/sqrt(2) (BK05/Reichardt H-axis)
    V_rot = H_GATE @ S_GATE @ H_GATE
    assert np.allclose(V_rot @ ((X + Y) / math.sqrt(2.0)) @ V_rot.conj().T, (X + Z) / math.sqrt(2.0), atol=1e-14)

    for p, should_improve in ((0.01, True), (0.145, True), (0.15, False)):
        rho_H = V_rot @ dephased_t_state(p) @ V_rot.conj().T
        rho7 = kron_all([rho_H] * 7)
        raw_L = basis_L.conj().T @ rho7 @ basis_L
        p_succ_sim = float(np.real(np.trace(raw_L)))
        rho_L_out = raw_L / p_succ_sim
        rho_T_out = V_rot.conj().T @ rho_L_out @ V_rot
        p_out_sim = 1.0 - float(np.real(KET_T.conj() @ rho_T_out @ KET_T))
        p_out_exact = steane_exact_out(p)
        assert math.isclose(p_out_sim, p_out_exact, abs_tol=1e-13)
        if should_improve:
            assert p_out_sim < p
        else:
            assert p_out_sim > p

    # 2. 15-to-1 Reed-Muller and 14-to-2 Bravyi-Haah MacWilliams checks + BK05 threshold
    G_rm = reed_muller_15_matrix()
    for p in (0.01, 0.14, 0.142):
        res_rm = evaluate_triorthogonal_matrix(G_rm, 1, p)
        assert res_rm["valid"]
        p_s_bk, p_out_bk = rm15_exact_out(p)
        assert math.isclose(res_rm["p_succ"], p_s_bk, abs_tol=1e-14)
        assert math.isclose(res_rm["marginal_error_0"], p_out_bk, abs_tol=1e-14)

    # Solve BK05 fixed point epsilon_0 via bisection
    lo, hi = 0.13, 0.146
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if rm15_exact_out(mid)[1] < mid:
            lo = mid
        else:
            hi = mid
    eps0_bk = 0.5 * (lo + hi)
    assert math.isclose(eps0_bk, 0.141480292656167, abs_tol=1e-12)
    ps_001, p1_001 = rm15_exact_out(0.01)
    assert math.isclose(p1_001, 3.6087683965e-5, rel_tol=1e-9)

    # Bravyi-Haah 14-to-2 check
    res_bh14 = evaluate_triorthogonal_matrix(bravyi_haah_14_to_2_matrix(), 2, 0.01)
    assert res_bh14["valid"] and res_bh14["joint_error"] < 2.0 * 0.01
    # Asymptotic concatenated gamma for G(k) -> log2(3) > 0 implies asymptotic zero linear rate
    gamma_k100 = math.log2((3 * 100 + 8) / 100)
    assert gamma_k100 > math.log2(3.0)

    # 3. Wills-Hsieh-Yamasaki (2025, arXiv:2408.07764v2) Garcia-Stichtenoth Sec. 5.3 + Sec. 6 check
    l_field = 32
    gs_rows = []
    for i in (3, 4, 5):
        if i % 2 == 1:
            g_i = l_field**i + l_field**(i - 1) - l_field**((i + 1) // 2) - 2 * l_field**((i - 1) // 2) + 1
        else:
            g_i = l_field**i + l_field**(i - 1) - (l_field**(i // 2 + 1)) // 2 - (3 * l_field**(i // 2)) // 2 - l_field**(i // 2 - 1) + 1
        n_places = (l_field**2 - 1) * l_field**(i - 1) + 2 * l_field
        assert n_places > 31 * g_i
        k_i = (5 * g_i) // 4
        n_max = (118 * g_i) // 4 - 1
        t_i = g_i // 8
        gs_rows.append((i, g_i, n_max, k_i, t_i))

    # Asymptotic ratio bounds from WHIY25 Sec. 5.3 + App. B (C = 70) + 4T->CCZ, CCZ+T->3T
    C_whiy = 70
    r_qudit_min = 5.0 / 118.0
    t_over_n_min = 0.125 / (118.0 / 4.0)  # 1/236
    h_bin = lambda x: -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)
    p_th_ccz_bound = 1.0 / (C_whiy * (2.0 ** (h_bin(t_over_n_min) / t_over_n_min)))
    # Unoptimized effective T-to-T yield inside WHIY25 sub-threshold regime: (2*k) / (4*C*n) * predistill(15-to-1)
    r_whiy_unopt_001 = (2.0 * r_qudit_min) / (4.0 * C_whiy) / 15.0

    print(
        f"[PASS] Test 3: Steane 128x128 exact (p=0.145 -> {steane_exact_out(0.145):.6f} < 0.145; "
        f"p=0.15 -> {steane_exact_out(0.15):.6f} > 0.15); 15-to-1 eps_0={eps0_bk:.8f}; "
        f"WHIY25 GS i=3 k/n>={gs_rows[0][3]/gs_rows[0][2]:.5f}, C={C_whiy}, R_unopt~{r_whiy_unopt_001:.2e}"
    )
    return {
        "eps0_bk": eps0_bk,
        "p1_rm_001": p1_001,
        "ps_rm_001": ps_001,
        "p_th_ccz": p_th_ccz_bound,
        "r_whiy_unopt_001": r_whiy_unopt_001,
    }


def test_4_checker_controls() -> None:
    """Exercise positive and negative controls for all checker modes."""
    # Positive 1: triorthogonal 15-to-1 and 14-to-2
    res_pos1 = evaluate_triorthogonal_matrix(reed_muller_15_matrix(), 1, 0.01)
    assert res_pos1["valid"] and res_pos1["marginal_error_0"] < 4e-5
    res_pos2 = evaluate_triorthogonal_matrix(bravyi_haah_14_to_2_matrix(), 2, 0.01)
    assert res_pos2["valid"] and res_pos2["marginal_error_0"] < 0.01

    # Positive 2: CPTP stabilizer-preserving channel (2-to-1 discard + T-axis stabilizer twirl C_T = e^{-i pi/4} S X)
    C_T = np.exp(-1.0j * math.pi / 4.0) * (S_GATE @ X)
    assert np.allclose(C_T @ TAU @ C_T.conj().T, TAU, atol=1e-14)
    assert np.allclose(C_T @ Z_TAU_Z @ C_T.conj().T, Z_TAU_Z, atol=1e-14)
    # 2->1 partial trace Kraus operators E_0 = <0|_2, E_1 = <1|_2 composed with twirl {I, C_T}/sqrt(2)
    e0 = np.kron(I2, np.array([[1.0, 0.0]], dtype=np.complex128))
    e1 = np.kron(I2, np.array([[0.0, 1.0]], dtype=np.complex128))
    kraus_pos = [op @ e / math.sqrt(2.0) for op in (I2, C_T) for e in (e0, e1)]
    res_k_pos = verify_kraus_channel(2, 0.01, kraus_pos)
    assert res_k_pos["valid"] and math.isclose(res_k_pos["output_fidelity"], 0.99, abs_tol=1e-12)

    # Positive 3: rate_claim
    res_r_pos = verify_rate_claim(0.01, 2.0e-5, rtt_converse_upper_bound(0.01))
    assert res_r_pos["valid"]

    # Negative 1: corrupted triorthogonal matrix
    G_bad = reed_muller_15_matrix()
    G_bad[1, 0] ^= 1
    assert not evaluate_triorthogonal_matrix(G_bad, 1, 0.01)["valid"]

    # Negative 2: non-CPTP Kraus channel
    assert not verify_kraus_channel(1, 0.01, [0.5 * I2])["valid"]

    # Negative 3: non-stabilizer Kraus channel (T gate maps |+> outside octahedron)
    assert not verify_kraus_channel(1, 0.01, [T_GATE])["valid"]

    # Negative 4: rate claim exceeding RTT24 converse or claiming >0 inside octahedron
    assert not verify_rate_claim(0.01, 0.80, 0.90)["valid"]
    assert not verify_rate_claim(0.20, 0.01, 0.50)["valid"]

    print(
        "[PASS] Test 4: Checker positive controls (15-to-1 RM, 14-to-2 BH, 2->1 T-twirl CPTP, rate_claim) "
        "and 5 negative controls passed"
    )


def _to_complex_array(obj: Any) -> np.ndarray:
    arr = np.asarray(obj)
    if arr.dtype == object or (arr.ndim == 3 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number)):
        return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(np.complex128)


def run_check_json(path: Path) -> int:
    data = json.loads(path.read_text(encoding="utf-8"))
    mode = data.get("mode", "")
    if mode == "triorthogonal_protocol":
        G = np.asarray(data["G"], dtype=np.int64)
        k = int(data["k"])
        p = float(data.get("p", 0.01))
        res = evaluate_triorthogonal_matrix(G, k, p)
    elif mode == "kraus_channel":
        n = int(data["n"])
        p = float(data.get("p", 0.01))
        kraus = [_to_complex_array(item) for item in data["kraus"]]
        res = verify_kraus_channel(n, p, kraus)
    elif mode == "rate_claim":
        p = float(data["p"])
        r_low = float(data["r_low"])
        r_high = float(data["r_high"])
        res = verify_rate_claim(p, r_low, r_high)
    else:
        print(f"[FAIL] Unknown or missing mode: {mode!r}")
        return 1

    status = "[PASS]" if res.get("valid") else "[FAIL]"
    print(f"{status} {json.dumps(res, sort_keys=True)}")
    return 0 if res.get("valid") else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify bounds and certificates for QIQCOP op_ae968c5086f34fea.")
    parser.add_argument("--check-json", type=Path, default=None, help="Path to JSON protocol/bound certificate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        return run_check_json(args.check_json)

    print("=" * 78)
    print("QIQCOP op_ae968c5086f34fea Verification Suite (Dephased T-State Yield D_T(rho_p))")
    print("=" * 78)
    test_1_state_geometry_and_threshold()
    t2 = test_2_converses_and_kkt_optimality()
    t3 = test_3_protocols_and_scaling()
    test_4_checker_controls()
    dt = time.perf_counter() - t0
    print("-" * 78)
    print(
        f"Summary at p = 0.01: 0 < D_T(rho_0.01) <= {t2['u_rtt_001']:.10f} (RTT24 converse); "
        f"U_Lambda+ = {t2['u_sed_001']:.10f}"
    )
    print(f"Octahedron threshold: p_* = {P_STAR:.10f}; D(tau) = {t2['d_tau']:.10f} bits")
    print(f"ALL CHECKS PASSED in {dt:.4f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
