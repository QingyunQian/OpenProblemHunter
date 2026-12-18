#!/usr/bin/env python3
"""
Calibration and witness-checking suite for distributed compression of bipartite
pure-state ensembles (Ahn, Doherty, Hayden, and Winter, IEEE Trans. Inf. Theory
52(10), 4349-4357, 2006; arXiv:quant-ph/0403042v3).

Usage:
  python3 verify.py                      # Run full calibration & sanity suites (< 1s)
  python3 verify.py --check-json FILE    # Evaluate ensemble / rate pair / protocol from JSON
  python3 verify.py --check-npz FILE     # Evaluate ensemble / rate pair / protocol from NPZ
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

TOL_NORM = 1e-10
TOL_CPTP = 1e-10
TOL_GRAM = 1e-10
TOL_EQ = 1e-11


def parse_complex_array(obj: Any) -> np.ndarray:
    """Parse a real or complex array from JSON-compatible or numpy representations."""
    if isinstance(obj, dict) and "real" in obj and "imag" in obj:
        return np.asarray(obj["real"], dtype=float) + 1j * np.asarray(obj["imag"], dtype=float)
    arr = np.asarray(obj)
    if arr.ndim >= 2 and arr.shape[-1] == 2 and np.issubdtype(arr.dtype, np.number):
        return arr[..., 0].astype(float) + 1j * arr[..., 1].astype(float)
    return arr.astype(complex)


def shannon_entropy_bits(probs: np.ndarray) -> float:
    """Base-2 Shannon entropy H(p)."""
    p = np.asarray(probs, dtype=float)
    pos = p[p > 1e-15]
    return float(-np.sum(pos * np.log2(pos)))


def binary_entropy_bits(p: float) -> float:
    """Base-2 binary Shannon entropy h2(p)."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * np.log2(p) - (1.0 - p) * np.log2(1.0 - p))


def vn_entropy_bits(rho: np.ndarray) -> float:
    """Base-2 von Neumann entropy S(rho) = -Tr(rho log2 rho)."""
    herm = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(herm)
    pos = evals[evals > 1e-15]
    return float(-np.sum(pos * np.log2(pos)))


def validate_ensemble(
    dims: tuple[int, int], probabilities: np.ndarray, states: np.ndarray, tol: float = TOL_NORM
) -> tuple[tuple[int, int], np.ndarray, np.ndarray]:
    """Validate finite bipartite pure-state ensemble {p_i, |phi_i>^{AB}}."""
    if len(dims) != 2:
        raise ValueError(f"dims must have length 2, got {dims}.")
    d_a, d_b = int(dims[0]), int(dims[1])
    if d_a < 1 or d_b < 1:
        raise ValueError(f"dims must be positive integers, got {(d_a, d_b)}.")

    p = np.asarray(probabilities, dtype=float)
    if p.ndim != 1 or p.size < 1:
        raise ValueError(f"probabilities must be a non-empty 1D array, got shape {p.shape}.")
    if not np.all(np.isfinite(p)):
        raise ValueError("probabilities contain non-finite entries.")
    if np.any(p <= 0.0):
        raise ValueError(f"all probabilities must be strictly positive, min={float(np.min(p)):.3e}.")
    if abs(float(np.sum(p)) - 1.0) > tol:
        raise ValueError(f"probabilities must sum to 1, got {float(np.sum(p)):.12f}.")

    psi = np.asarray(states, dtype=complex)
    if psi.ndim != 2 or psi.shape[0] != p.size or psi.shape[1] != d_a * d_b:
        raise ValueError(
            f"states must have shape ({p.size}, {d_a * d_b}), got {psi.shape}."
        )
    if not np.all(np.isfinite(psi)):
        raise ValueError("states contain non-finite entries.")

    norms = np.linalg.norm(psi, axis=1)
    max_norm_err = float(np.max(np.abs(norms - 1.0)))
    if max_norm_err > tol:
        raise ValueError(f"states must be unit vectors (max |norm - 1| = {max_norm_err:.3e}).")

    psi = psi / norms[:, None]
    return (d_a, d_b), p, psi


def is_irreducible_density_family(rhos: list[np.ndarray], tol: float = TOL_GRAM) -> bool:
    """
    Check irreducibility of a family of states {rho_i}:
    the graph with edges (i, j) whenever ||rho_i rho_j||_F > tol is connected.
    Equivalent to absence of a partition into two nonempty orthogonal-support groups.
    """
    m = len(rhos)
    if m <= 1:
        return True
    adj = np.zeros((m, m), dtype=bool)
    for i in range(m):
        for j in range(i + 1, m):
            overlap = float(np.linalg.norm(rhos[i] @ rhos[j]))
            if overlap > tol:
                adj[i, j] = adj[j, i] = True
    visited = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(m):
            if adj[u, v] and v not in visited:
                visited.add(v)
                stack.append(v)
    return len(visited) == m


def ensemble_invariants(
    dims: tuple[int, int], probs: np.ndarray, states: np.ndarray
) -> dict[str, Any]:
    """Compute entropic invariants, irreducibility flags, and inner/outer rate bounds."""
    d_a, d_b = dims
    m = probs.size
    mats = [states[i].reshape(d_a, d_b) for i in range(m)]
    rho_ab = np.zeros((d_a * d_b, d_a * d_b), dtype=complex)
    rho_a_list: list[np.ndarray] = []
    rho_b_list: list[np.ndarray] = []
    pure_list: list[np.ndarray] = []
    max_schmidt_rank = 1

    for i in range(m):
        v = states[i]
        ketbra = np.outer(v, v.conj())
        pure_list.append(ketbra)
        rho_ab += probs[i] * ketbra
        mat = mats[i]
        rho_a_list.append(mat @ mat.conj().T)
        rho_b_list.append(mat.conj().T @ mat)
        svals = np.linalg.svd(mat, compute_uv=False)
        srank = int(np.sum(svals > TOL_GRAM))
        max_schmidt_rank = max(max_schmidt_rank, srank)

    rho_a = sum(probs[i] * rho_a_list[i] for i in range(m))
    rho_b = sum(probs[i] * rho_b_list[i] for i in range(m))

    s_a = vn_entropy_bits(rho_a)
    s_b = vn_entropy_bits(rho_b)
    s_ab = vn_entropy_bits(rho_ab)
    j_ab = s_a + s_b + s_ab

    global_irred = is_irreducible_density_family(pure_list)
    local_a_irred = is_irreducible_density_family(rho_a_list)
    local_b_irred = is_irreducible_density_family(rho_b_list)
    is_product = max_schmidt_rank == 1

    outer_ra = max(0.0, s_ab - s_b)
    outer_rb = max(0.0, s_ab - s_a)
    outer_sum = s_ab

    fqsw_p1 = (s_a, 0.5 * (s_b + s_ab - s_a))
    fqsw_p2 = (0.5 * (s_a + s_ab - s_b), s_b)
    fqsw_sum = 0.5 * j_ab

    return {
        "dims": [d_a, d_b],
        "num_states": m,
        "is_product_ensemble": is_product,
        "max_schmidt_rank": max_schmidt_rank,
        "local_A_irreducible": local_a_irred,
        "local_B_irreducible": local_b_irred,
        "global_irreducible": global_irred,
        "S_A": s_a,
        "S_B": s_b,
        "S_AB": s_ab,
        "I_AB": s_a + s_b - s_ab,
        "half_J_AB": fqsw_sum,
        "outer_slepian_wolf": {
            "R_A_min": outer_ra,
            "R_B_min": outer_rb,
            "sum_min": outer_sum,
        },
        "inner_fqsw": {
            "corner_1": list(fqsw_p1),
            "corner_2": list(fqsw_p2),
            "R_A_min": fqsw_p2[0],
            "R_B_min": fqsw_p1[1],
            "sum_min": fqsw_sum,
        },
    }


def validate_kraus_channel(
    kraus: list[np.ndarray], in_dim: int, out_dim: int, name: str, tol: float = TOL_CPTP
) -> list[np.ndarray]:
    """Validate Kraus operators {K_r : out_dim x in_dim} of a CPTP map."""
    if len(kraus) < 1:
        raise ValueError(f"{name}: Kraus list cannot be empty.")
    completeness = np.zeros((in_dim, in_dim), dtype=complex)
    checked: list[np.ndarray] = []
    for idx, k in enumerate(kraus):
        arr = np.asarray(k, dtype=complex)
        if arr.shape != (out_dim, in_dim):
            raise ValueError(
                f"{name}[{idx}]: expected shape ({out_dim}, {in_dim}), got {arr.shape}."
            )
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"{name}[{idx}]: contains non-finite entries.")
        completeness += arr.conj().T @ arr
        checked.append(arr)
    err = float(np.max(np.abs(completeness - np.eye(in_dim))))
    if err > tol:
        raise ValueError(
            f"{name}: not trace-preserving (max |sum K^dag K - I| = {err:.3e} > {tol:.1e})."
        )
    return checked


def apply_kraus(kraus: list[np.ndarray], rho: np.ndarray) -> np.ndarray:
    """Apply quantum channel sum_r K_r rho K_r^dag."""
    out_dim = kraus[0].shape[0]
    out = np.zeros((out_dim, out_dim), dtype=complex)
    for k in kraus:
        out += k @ rho @ k.conj().T
    return out


def evaluate_finite_block_protocol(
    dims: tuple[int, int],
    probs: np.ndarray,
    states: np.ndarray,
    n: int,
    kraus_a: list[np.ndarray],
    kraus_b: list[np.ndarray],
    kraus_d: list[np.ndarray],
) -> dict[str, Any]:
    """Compute exact average ensemble squared fidelity F_n (Eq. 1) for a finite-block code."""
    if n < 1:
        raise ValueError(f"block length n must be >= 1, got {n}.")
    d_a, d_b = dims
    in_a = d_a**n
    in_b = d_b**n
    m_a = kraus_a[0].shape[0]
    m_b = kraus_b[0].shape[0]
    out_ab = in_a * in_b

    ka = validate_kraus_channel(kraus_a, in_a, m_a, "kraus_A")
    kb = validate_kraus_channel(kraus_b, in_b, m_b, "kraus_B")
    kd = validate_kraus_channel(kraus_d, m_a * m_b, out_ab, "kraus_D")

    # Build n-fold ensemble {|phi_{i^n}>} and probabilities p_{i^n}
    m = probs.size
    if m**n > 4096:
        raise ValueError(
            f"m^n = {m**n} exceeds lightweight verification cap (4096)."
        )

    # Note: tensor factor ordering across copies is (A_1 ... A_n) x (B_1 ... B_n)
    mats = [states[i].reshape(d_a, d_b) for i in range(m)]
    total_fid = 0.0

    def rec_build(step: int, prob_acc: float, tensor_acc: np.ndarray) -> None:
        nonlocal total_fid
        if step == n:
            # tensor_acc currently has indices (A_1,...,A_n, B_1,...,B_n)
            vec = tensor_acc.reshape(in_a * in_b)
            # Apply (E_A x E_B)(|vec><vec|) = sum_{r,s} (K_A,r x K_B,s)|vec><vec|(K_A,r x K_B,s)^dag
            rho_msg = np.zeros((m_a * m_b, m_a * m_b), dtype=complex)
            mat_v = vec.reshape(in_a, in_b)
            for a_k in ka:
                left = a_k @ mat_v  # shape (m_a, in_b)
                for b_k in kb:
                    w = (left @ b_k.T).reshape(m_a * m_b)
                    rho_msg += np.outer(w, w.conj())
            rho_out = apply_kraus(kd, rho_msg)
            fid_i = float(np.real(np.vdot(vec, rho_out @ vec)))
            total_fid += prob_acc * fid_i
            return

        for idx in range(m):
            if step == 0:
                nxt = mats[idx]
            else:
                # Kronecker separately on A and B axes: (in_a_cur, in_b_cur) x (d_a, d_b)
                nxt = np.einsum("ij,kl->ikjl", tensor_acc, mats[idx]).reshape(
                    tensor_acc.shape[0] * d_a, tensor_acc.shape[1] * d_b
                )
            rec_build(step + 1, prob_acc * float(probs[idx]), nxt)

    rec_build(0, 1.0, np.empty((1, 1), dtype=complex))
    return {
        "n": int(n),
        "dim_M_A": int(m_a),
        "dim_M_B": int(m_b),
        "rate_A": float(np.log2(m_a) / n),
        "rate_B": float(np.log2(m_b) / n),
        "F_n": float(total_fid),
    }


def assess_rate_pair(inv: dict[str, Any], rate_pair: list[float]) -> dict[str, Any]:
    """Compare a candidate rate pair (R_A, R_B) against known outer and inner bounds."""
    if len(rate_pair) != 2:
        raise ValueError(f"rate_pair must have length 2, got {rate_pair}.")
    r_a, r_b = float(rate_pair[0]), float(rate_pair[1])
    if r_a < -TOL_EQ or r_b < -TOL_EQ:
        raise ValueError(f"Rates must be nonnegative, got {(r_a, r_b)}.")
    r_sum = r_a + r_b

    sw = inv["outer_slepian_wolf"]
    sw_ok = (
        r_a >= sw["R_A_min"] - TOL_EQ
        and r_b >= sw["R_B_min"] - TOL_EQ
        and r_sum >= sw["sum_min"] - TOL_EQ
    )

    fq = inv["inner_fqsw"]
    in_fqsw = (
        r_a >= fq["R_A_min"] - TOL_EQ
        and r_b >= fq["R_B_min"] - TOL_EQ
        and r_sum >= fq["sum_min"] - TOL_EQ
    )

    irred_prod_ok = True
    if inv["is_product_ensemble"] and inv["global_irreducible"]:
        irred_prod_ok = r_sum >= fq["sum_min"] - TOL_EQ

    return {
        "R_A": r_a,
        "R_B": r_b,
        "R_sum": r_sum,
        "satisfies_naive_slepian_wolf_outer": bool(sw_ok),
        "inside_fqsw_inner_region": bool(in_fqsw),
        "sum_rate_gain_over_fqsw": float(fq["sum_min"] - r_sum),
        "satisfies_th33_if_irred_product": bool(irred_prod_ok),
    }


def suite_1_classical_and_irred_product() -> None:
    print("[Suite 1] Slepian-Wolf classical limit & irreducible product separation (ADHW06 Thm III.3)")
    # 1a. Classical correlated binary ensemble: p=(0.4, 0.1, 0.1, 0.4) on {|00>,|01>,|10>,|11>}
    p_cl = np.array([0.4, 0.1, 0.1, 0.4])
    st_cl = np.eye(4, dtype=complex)
    inv_cl = ensemble_invariants((2, 2), p_cl, st_cl)
    assert inv_cl["is_product_ensemble"] and not inv_cl["global_irreducible"]
    h_a = binary_entropy_bits(0.5)
    h_b = binary_entropy_bits(0.5)
    h_ab = shannon_entropy_bits(p_cl)
    h_a_given_b = h_ab - h_b
    assert abs(inv_cl["S_A"] - h_a) < TOL_EQ
    assert abs(inv_cl["S_B"] - h_b) < TOL_EQ
    assert abs(inv_cl["S_AB"] - h_ab) < TOL_EQ
    assert abs(inv_cl["outer_slepian_wolf"]["R_A_min"] - h_a_given_b) < TOL_EQ
    print(
        f"  Classical binary corr.: S(AB)={h_ab:.4f}, S(A|B)={h_a_given_b:.4f}, "
        f"FQSW sum={inv_cl['half_J_AB']:.4f} > SW sum={h_ab:.4f} : PASS"
    )

    # 1b. Globally irreducible correlated product ensemble (non-orthogonal local overlaps)
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ketp = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
    ketm = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)
    ket1 = np.array([0.0, 1.0], dtype=complex)
    # 4 correlated product states: (|0>,|0>), (|+>,|+>), (|->,|->), (|1>,|1>) with skewed weights
    p_ir = np.array([0.45, 0.05, 0.05, 0.45])
    pairs = [(ket0, ket0), (ketp, ketp), (ketm, ketm), (ket1, ket1)]
    st_ir = np.array([np.kron(a, b) for a, b in pairs], dtype=complex)
    inv_ir = ensemble_invariants((2, 2), p_ir, st_ir)
    assert inv_ir["is_product_ensemble"]
    assert inv_ir["global_irreducible"]
    gap_ir = inv_ir["half_J_AB"] - inv_ir["S_AB"]
    assert gap_ir > 0.2
    print(
        f"  Irreducible product: S(A)=S(B)={inv_ir['S_A']:.4f}, S(AB)={inv_ir['S_AB']:.4f}, "
        f"Thm III.3 min sum={inv_ir['half_J_AB']:.4f} (gap vs SW={gap_ir:+.4f}) : PASS"
    )


def suite_2_bell_basis_ensembles() -> None:
    print("[Suite 2] Two-qubit Bell-basis exact rate region (ADHW06 Thm IV.1)")
    bell = np.array(
        [
            [1.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, -1.0],
            [0.0, 1.0, 1.0, 0.0],
            [0.0, 1.0, -1.0, 0.0],
        ],
        dtype=complex,
    ) / np.sqrt(2.0)
    gram = np.abs(bell @ bell.conj().T)
    assert np.max(np.abs(gram - np.eye(4))) < TOL_EQ

    cases = [
        ("Uniform Bell (1/4,1/4,1/4,1/4)", np.array([0.25, 0.25, 0.25, 0.25])),
        ("2-Bell separable (1/2,1/2,0,0)", np.array([0.5, 0.5])),
        ("Skewed 4-Bell (0.5,0.25,0.15,0.10)", np.array([0.5, 0.25, 0.15, 0.10])),
    ]
    for label, p in cases:
        st = bell[: p.size]
        inv = ensemble_invariants((2, 2), p, st)
        h_p = shannon_entropy_bits(p)
        assert abs(inv["S_AB"] - h_p) < TOL_EQ
        assert abs(inv["S_A"] - 1.0) < TOL_EQ and abs(inv["S_B"] - 1.0) < TOL_EQ
        r_hash = 0.5 * h_p
        sum_hash = h_p
        sum_fqsw = inv["half_J_AB"]
        assert abs(sum_fqsw - (1.0 + 0.5 * h_p)) < TOL_EQ
        if h_p < 2.0:
            # Strictly beats FQSW inner bound AND tightens naive SW single-party bound
            assert sum_hash < sum_fqsw - 1e-6
            assert r_hash > inv["outer_slepian_wolf"]["R_A_min"] + 1e-6
        print(
            f"  {label}: H(p)={h_p:.4f}, opt=(H/2,H/2)=({r_hash:.4f},{r_hash:.4f}), "
            f"sum={sum_hash:.4f} vs FQSW={sum_fqsw:.4f} : PASS"
        )

    # Explicit check: for p=(1/2,1/2,0,0), rho_AB is separable (PPT -> E_sq = 0),
    # separating fixed-ensemble rate sum 1.0 from purification-model rate sum 1.5!
    rho_sep = 0.5 * (np.outer(bell[0], bell[0].conj()) + np.outer(bell[1], bell[1].conj()))
    rho_tb = rho_sep.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    min_pt = float(np.min(np.linalg.eigvalsh(rho_tb)))
    assert abs(min_pt) < TOL_EQ
    print(
        f"  Separable 2-Bell check (min PT eig={min_pt:.2e}, E_sq=0): "
        f"ensemble sum=1.0000 < purification-model sum=1.5000 : PASS"
    )


def suite_3_hidden_orthogonality() -> None:
    print("[Suite 3] Hidden-orthogonality reducible product ensemble (ADHW06 Sec. V.A)")
    for eps in [1e-2, 1e-6]:
        a = eps
        b = eps
        phi = [
            np.array([1.0, 0.0], dtype=complex),
            np.array([np.sqrt(a), np.sqrt(1.0 - a)], dtype=complex),
            np.array([0.0, 1.0], dtype=complex),
        ]
        psi = [
            np.array([np.sqrt(1.0 - b), np.sqrt(b), 0.0], dtype=complex),
            np.array([0.0, 1.0, 0.0], dtype=complex),
            np.array([np.sqrt(b), 0.0, np.sqrt(1.0 - b)], dtype=complex),
        ]
        p = np.array([1.0, 1.0, 1.0]) / 3.0
        st = np.array([np.kron(phi[i], psi[i]) for i in range(3)], dtype=complex)
        inv = ensemble_invariants((2, 3), p, st)

        assert inv["is_product_ensemble"]
        assert inv["local_A_irreducible"] and inv["local_B_irreducible"]
        assert not inv["global_irreducible"]

        # Exact orthogonality of |phi_1>|psi_1>, |phi_2>|psi_2> with |phi_3>|psi_3>
        assert abs(np.vdot(st[0], st[2])) < TOL_EQ
        assert abs(np.vdot(st[1], st[2])) < TOL_EQ

        # Exact 1-copy CPTP protocol before Schumacher compression:
        # Alice: identity on C^2; Bob: project {|2>, |2>^perp} and reset |2> -> |0>
        k_a = [np.eye(2, dtype=complex)]
        proj_perp2 = np.diag([1.0, 1.0, 0.0]).astype(complex)
        k_b_reset = np.zeros((3, 3), dtype=complex)
        k_b_reset[0, 2] = 1.0
        k_b = [proj_perp2, k_b_reset]

        # Charlie: project onto |10><10| vs |10>^perp; if |10>, replace with |phi_3>|psi_3>
        ket10 = np.kron(phi[2], np.array([1.0, 0.0, 0.0], dtype=complex))
        proj_10 = np.outer(ket10, ket10.conj())
        k_d0 = np.eye(6, dtype=complex) - proj_10
        k_d1 = np.outer(st[2], ket10.conj())
        k_d = [k_d0, k_d1]

        res = evaluate_finite_block_protocol((2, 3), p, st, 1, k_a, k_b, k_d)
        assert abs(res["F_n"] - 1.0) < TOL_EQ

        # Post-reset Bob ensemble entropy S(N_B(E_B))
        psi_after = [psi[0], psi[1], np.array([1.0, 0.0, 0.0], dtype=complex)]
        rho_b_after = sum(np.outer(q, q.conj()) for q in psi_after) / 3.0
        s_b_after = vn_entropy_bits(rho_b_after)
        sum_hidden = inv["S_A"] + s_b_after
        assert sum_hidden < inv["half_J_AB"] - 0.15
        print(
            f"  eps={eps:.0e}: F_1={res['F_n']:.12f}, R_A+R_B={sum_hidden:.6f} "
            f"< FQSW/ThmIII.3={inv['half_J_AB']:.6f} (gain={inv['half_J_AB'] - sum_hidden:.6f}) : PASS"
        )


def hybrid_rate_a(p0: float, a0: float, a1: float) -> tuple[float, float, float, float]:
    """Compute ADHW06 Sec. V.B hybrid rate R_A and compare with FQSW corner at R_B=S(B)."""
    p1 = 1.0 - p0
    b0 = float(np.sqrt(1.0 - a0**2))
    b1 = float(np.sqrt(1.0 - a1**2))
    v0 = np.array([a0, 0.0, 0.0, b0], dtype=complex)
    v1 = np.array([0.0, a1, b1, 0.0], dtype=complex)
    p = np.array([p0, p1])
    st = np.array([v0, v1], dtype=complex)
    inv = ensemble_invariants((2, 2), p, st)

    q0 = p0 * a0**2 + p1 * a1**2
    q1 = p0 * b0**2 + p1 * b1**2
    w0 = np.diag([p0 * a0**2 / q0, p1 * a1**2 / q0])
    w1 = np.diag([p1 * b1**2 / q1, p0 * b0**2 / q1])
    rho_bp = q0 * w0 + q1 * w1
    h_ep = binary_entropy_bits(q0)
    chi_ep = vn_entropy_bits(rho_bp) - q0 * vn_entropy_bits(w0) - q1 * vn_entropy_bits(w1)
    chi_epp = 1.0 + inv["S_B"] - inv["S_AB"]
    r_a_hyb = (h_ep - chi_ep) / (h_ep - chi_ep + chi_epp)
    return r_a_hyb, inv["inner_fqsw"]["R_A_min"], inv["S_B"], inv["half_J_AB"]


def suite_4_hybrid_entangled_strategy() -> None:
    print("[Suite 4] Hybrid orthogonal non-maximally-entangled strategy (ADHW06 Sec. V.B)")
    r_bell, r_fq_bell, s_b_bell, _ = hybrid_rate_a(0.5, 1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0))
    assert abs(r_bell - 0.5) < TOL_EQ and abs(r_fq_bell - 0.5) < TOL_EQ
    print(
        f"  Bell limit (p0=0.5, a0=a1=1/sqrt(2)): R_A_hyb={r_bell:.6f} = R_A_FQSW={r_fq_bell:.6f} : PASS"
    )

    r_hyb, r_fq, s_b, j_half = hybrid_rate_a(0.2, 0.9, 0.6)
    assert r_hyb < r_fq - 0.02
    assert r_hyb + s_b < j_half - 0.02
    print(
        f"  Asymmetric (p0=0.2, a0=0.9, a1=0.6): R_A_hyb={r_hyb:.6f} < R_A_FQSW={r_fq:.6f} "
        f"(gain={r_fq - r_hyb:+.6f}, R_B=S(B)={s_b:.6f}) : PASS"
    )


def suite_5_witness_negative_controls_and_cli() -> None:
    print("[Suite 5] Witness validator negative controls & JSON/NPZ round-trip")
    # Negative control 1: negative probability
    for bad_p in [np.array([-0.1, 1.1]), np.array([0.4, 0.4])]:
        try:
            validate_ensemble((2, 2), bad_p, np.eye(4, dtype=complex)[:2])
            raise AssertionError("Expected ValueError for invalid probabilities")
        except ValueError:
            pass

    # Negative control 2: unnormalized state vector
    try:
        validate_ensemble((2, 2), np.array([0.5, 0.5]), 2.0 * np.eye(4, dtype=complex)[:2])
        raise AssertionError("Expected ValueError for unnormalized state")
    except ValueError:
        pass

    # Negative control 3: non-CPTP Kraus operators
    try:
        validate_kraus_channel([0.5 * np.eye(2, dtype=complex)], 2, 2, "bad_K")
        raise AssertionError("Expected ValueError for non-trace-preserving Kraus")
    except ValueError:
        pass

    # JSON & NPZ round-trip with explicit hidden-orthogonality protocol
    a, b = 1e-4, 1e-4
    phi = [
        np.array([1.0, 0.0], dtype=complex),
        np.array([np.sqrt(a), np.sqrt(1.0 - a)], dtype=complex),
        np.array([0.0, 1.0], dtype=complex),
    ]
    psi = [
        np.array([np.sqrt(1.0 - b), np.sqrt(b), 0.0], dtype=complex),
        np.array([0.0, 1.0, 0.0], dtype=complex),
        np.array([np.sqrt(b), 0.0, np.sqrt(1.0 - b)], dtype=complex),
    ]
    p = np.array([1.0, 1.0, 1.0]) / 3.0
    st = np.array([np.kron(phi[i], psi[i]) for i in range(3)], dtype=complex)
    ket10 = np.kron(phi[2], np.array([1.0, 0.0, 0.0], dtype=complex))
    k_a = [np.eye(2, dtype=complex)]
    k_b_reset = np.zeros((3, 3), dtype=complex)
    k_b_reset[0, 2] = 1.0
    k_b = [np.diag([1.0, 1.0, 0.0]).astype(complex), k_b_reset]
    k_d = [np.eye(6, dtype=complex) - np.outer(ket10, ket10.conj()), np.outer(st[2], ket10.conj())]

    with tempfile.TemporaryDirectory() as td:
        jpath = Path(td) / "witness.json"
        npath = Path(td) / "witness.npz"
        payload = {
            "dims": [2, 3],
            "probabilities": p.tolist(),
            "states": {"real": st.real.tolist(), "imag": st.imag.tolist()},
            "rate_pair": [0.918296, 0.918296],
            "protocol": {
                "n": 1,
                "kraus_A": [{"real": k.real.tolist(), "imag": k.imag.tolist()} for k in k_a],
                "kraus_B": [{"real": k.real.tolist(), "imag": k.imag.tolist()} for k in k_b],
                "kraus_D": [{"real": k.real.tolist(), "imag": k.imag.tolist()} for k in k_d],
            },
        }
        jpath.write_text(json.dumps(payload), encoding="utf-8")
        np.savez(
            npath,
            dims=np.array([2, 3], dtype=int),
            probabilities=p,
            states=st,
            rate_pair=np.array([0.918296, 0.918296]),
            n=np.array(1, dtype=int),
            kraus_A=np.array(k_a),
            kraus_B=np.array(k_b),
            kraus_D=np.array(k_d),
        )
        res_j = check_json_file(jpath)
        res_n = check_npz_file(npath)
        assert abs(res_j["protocol"]["F_n"] - 1.0) < TOL_EQ
        assert abs(res_n["protocol"]["F_n"] - 1.0) < TOL_EQ
        assert abs(res_j["invariants"]["S_AB"] - res_n["invariants"]["S_AB"]) < TOL_EQ
        assert not res_j["rate_pair_assessment"]["inside_fqsw_inner_region"]
        assert res_j["rate_pair_assessment"]["satisfies_naive_slepian_wolf_outer"]

    print("  Negative controls (bad probs, unnormalized state, non-CPTP Kraus) : PASS")
    print("  JSON & NPZ ensemble/rate/protocol round-trip consistency        : PASS")


def run_evaluation(
    dims: tuple[int, int],
    probs: np.ndarray,
    states: np.ndarray,
    rate_pair: list[float] | None = None,
    protocol: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Validate and evaluate an arbitrary candidate ensemble, rate pair, or finite-block code."""
    dims_v, probs_v, states_v = validate_ensemble(dims, probs, states)
    inv = ensemble_invariants(dims_v, probs_v, states_v)
    out: dict[str, Any] = {"invariants": inv}
    if rate_pair is not None:
        out["rate_pair_assessment"] = assess_rate_pair(inv, rate_pair)
    if protocol is not None:
        out["protocol"] = evaluate_finite_block_protocol(
            dims_v,
            probs_v,
            states_v,
            int(protocol["n"]),
            protocol["kraus_A"],
            protocol["kraus_B"],
            protocol["kraus_D"],
        )
    return out


def check_json_file(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    dims = (int(data["dims"][0]), int(data["dims"][1]))
    probs = np.asarray(data["probabilities"], dtype=float)
    states = parse_complex_array(data["states"])
    rate_pair = data.get("rate_pair")
    protocol = None
    if "protocol" in data and data["protocol"] is not None:
        pr = data["protocol"]
        protocol = {
            "n": int(pr["n"]),
            "kraus_A": [parse_complex_array(k) for k in pr["kraus_A"]],
            "kraus_B": [parse_complex_array(k) for k in pr["kraus_B"]],
            "kraus_D": [parse_complex_array(k) for k in pr["kraus_D"]],
        }
    return run_evaluation(dims, probs, states, rate_pair=rate_pair, protocol=protocol)


def check_npz_file(path: Path) -> dict[str, Any]:
    with np.load(path, allow_pickle=False) as z:
        dims_arr = np.asarray(z["dims"], dtype=int).ravel()
        dims = (int(dims_arr[0]), int(dims_arr[1]))
        probs = np.asarray(z["probabilities"], dtype=float)
        states = parse_complex_array(z["states"])
        rate_pair = z["rate_pair"].astype(float).tolist() if "rate_pair" in z else None
        protocol = None
        if "n" in z and "kraus_A" in z and "kraus_B" in z and "kraus_D" in z:
            protocol = {
                "n": int(np.asarray(z["n"]).item()),
                "kraus_A": [np.asarray(k, dtype=complex) for k in z["kraus_A"]],
                "kraus_B": [np.asarray(k, dtype=complex) for k in z["kraus_B"]],
                "kraus_D": [np.asarray(k, dtype=complex) for k in z["kraus_D"]],
            }
    return run_evaluation(dims, probs, states, rate_pair=rate_pair, protocol=protocol)


def run_all_suites() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION & WITNESS CHECKER: Distributed Bipartite Pure-State Compression")
    print("=" * 78)
    print()
    suite_1_classical_and_irred_product()
    print()
    suite_2_bell_basis_ensembles()
    print()
    suite_3_hidden_orthogonality()
    print()
    suite_4_hybrid_entangled_strategy()
    print()
    suite_5_witness_negative_controls_and_cli()
    elapsed = time.perf_counter() - t0
    print()
    print(f"ALL 5 CALIBRATION SUITES PASSED (0 FAILURES) in {elapsed:.3f}s")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify bounds and candidate witnesses for distributed bipartite pure-state ensemble compression."
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check-json", type=Path, help="Path to JSON candidate file")
    group.add_argument("--check-npz", type=Path, help="Path to NPZ candidate file")
    args = parser.parse_args()

    if args.check_json is not None:
        res = check_json_file(args.check_json)
        print(json.dumps(res, indent=2))
        return 0
    if args.check_npz is not None:
        res = check_npz_file(args.check_npz)
        print(json.dumps(res, indent=2))
        return 0
    return run_all_suites()


if __name__ == "__main__":
    sys.exit(main())
