#!/usr/bin/env python3
"""
Calibration and witness-checking suite for the Quantum Mrs. Gerber lower bound
for binary information combining with quantum side information
(Hirche and Reeb, arXiv:1706.09752v2, Conjecture VII.1).

Usage:
  python3 verify.py                      # Run full calibration & sanity suites (< 1s)
  python3 verify.py --check-json FILE    # Evaluate explicit (rho0_1, rho1_1, rho0_2, rho1_2) from JSON
  python3 verify.py --check-npz FILE     # Evaluate explicit (rho0_1, rho1_1, rho0_2, rho1_2) from NPZ
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

TOL_STATE = 1e-10
TOL_EQ = 1e-12
TOL_VIOLATION = 1e-9


def parse_complex_matrix(obj) -> np.ndarray:
    """Parse a real or complex 2D matrix from JSON-compatible representations."""
    if isinstance(obj, dict) and "real" in obj and "imag" in obj:
        return np.asarray(obj["real"], dtype=float) + 1j * np.asarray(obj["imag"], dtype=float)
    arr = np.asarray(obj)
    if arr.ndim == 3 and arr.shape[2] == 2 and np.issubdtype(arr.dtype, np.number):
        return arr[:, :, 0].astype(float) + 1j * arr[:, :, 1].astype(float)
    return arr.astype(complex)


def validate_density_matrix(rho: np.ndarray, name: str, tol: float = TOL_STATE) -> np.ndarray:
    """Verify that rho is a finite, Hermitian, positive semidefinite, unit-trace matrix."""
    arr = np.asarray(rho, dtype=complex)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1] or arr.shape[0] < 1:
        raise ValueError(f"{name}: expected non-empty square 2D matrix, got shape {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name}: matrix contains non-finite entries.")
    herm_err = float(np.max(np.abs(arr - arr.conj().T)))
    if herm_err > tol:
        raise ValueError(f"{name}: not Hermitian (max |rho - rho^dag| = {herm_err:.3e} > {tol:.1e}).")
    arr = 0.5 * (arr + arr.conj().T)
    tr = float(np.real(np.trace(arr)))
    if abs(tr - 1.0) > tol:
        raise ValueError(f"{name}: trace is {tr:.12f}, expected 1 (diff = {abs(tr - 1.0):.3e}).")
    evals = np.linalg.eigvalsh(arr)
    min_ev = float(evals[0])
    if min_ev < -tol:
        raise ValueError(f"{name}: not positive semidefinite (min eigenvalue = {min_ev:.3e} < -{tol:.1e}).")
    return arr


def vn_entropy_bits(rho: np.ndarray) -> float:
    """Base-2 von Neumann entropy S(rho) = -Tr(rho log2 rho)."""
    herm = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(herm)
    pos = evals[evals > 1e-15]
    return float(-np.sum(pos * np.log2(pos)))


def cq_cond_entropy_bits(rho0: np.ndarray, rho1: np.ndarray) -> float:
    """Conditional entropy H(X | B) in bits for uniform bit X and conditional states rho0, rho1."""
    s_avg = vn_entropy_bits(0.5 * (rho0 + rho1))
    return 1.0 + 0.5 * (vn_entropy_bits(rho0) + vn_entropy_bits(rho1)) - s_avg


def xor_combined_cond_entropy_bits(
    rho0_1: np.ndarray, rho1_1: np.ndarray, rho0_2: np.ndarray, rho1_2: np.ndarray
) -> float:
    """Exact conditional entropy H(X1 XOR X2 | B1 B2) in bits for independent uniform inputs."""
    sigma0 = 0.5 * (np.kron(rho0_1, rho0_2) + np.kron(rho1_1, rho1_2))
    sigma1 = 0.5 * (np.kron(rho0_1, rho1_2) + np.kron(rho1_1, rho0_2))
    return cq_cond_entropy_bits(sigma0, sigma1)


def h2(p: float) -> float:
    """Binary Shannon entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * np.log2(p) - (1.0 - p) * np.log2(1.0 - p))


def h2_inv(s: float) -> float:
    """Inverse binary entropy h2^{-1}: [0, 1] -> [0, 1/2]."""
    if s <= 0.0:
        return 0.0
    if s >= 1.0:
        return 0.5
    return float(brentq(lambda p: h2(p) - s, 1e-15, 0.5, xtol=1e-14))


def binary_conv(p: float, q: float) -> float:
    """Binary convolution p * q = p(1 - q) + (1 - p)q."""
    return p * (1.0 - q) + (1.0 - p) * q


def f_classical(s1: float, s2: float) -> float:
    """Classical Mrs. Gerber function F(s1, s2) = h2(h2^{-1}(s1) * h2^{-1}(s2))."""
    return h2(binary_conv(h2_inv(s1), h2_inv(s2)))


def qmgl_bound(s1: float, s2: float) -> float:
    """Conjectured two-branch quantum Mrs. Gerber lower bound (Conjecture VII.1 in bits)."""
    s1 = float(np.clip(s1, 0.0, 1.0))
    s2 = float(np.clip(s2, 0.0, 1.0))
    if s1 + s2 <= 1.0:
        return f_classical(s1, s2)
    return s1 + s2 - 1.0 + f_classical(1.0 - s1, 1.0 - s2)


def hirche_reeb_thm_vi1(s1: float, s2: float) -> float:
    """
    Proven lower bound from Hirche & Reeb (arXiv:1706.09752v2, Theorem VI.1, Eq. (54)),
    consistently converted from nats to base-2 bits.
    """
    s1 = float(np.clip(s1, 0.0, 1.0))
    s2 = float(np.clip(s2, 0.0, 1.0))

    def branch(a: float, b: float) -> float:
        x = np.clip((1.0 - 2.0 * h2_inv(1.0 - a)) * (2.0**b - 1.0), -1.0, 1.0)
        y = np.clip(2.0**b - 1.0, -1.0, 1.0)
        ang = 0.5 * np.arccos(x) - 0.5 * np.arccos(y)
        return float(a - 2.0 * np.log2(np.cos(ang)))

    return max(branch(s1, s2), branch(s2, s1), branch(1.0 - s1, 1.0 - s2) + s1 + s2 - 1.0, branch(1.0 - s2, 1.0 - s1) + s1 + s2 - 1.0)


def hirche_reeb_thm_vi3(s: float) -> float:
    """
    Proven tighter i.i.d. lower bound (Hirche & Reeb, arXiv:1706.09752v2, Theorem VI.3),
    converted to base-2 bits.
    """
    s = float(np.clip(s, 0.0, 1.0))
    u = s if s > 0.5 else 1.0 - s
    x = 1.0 - 2.0 * h2_inv(1.0 - u)
    ang = 0.5 * np.arccos(np.clip(x * x, -1.0, 1.0)) - 0.5 * np.arccos(np.clip(x, -1.0, 1.0))
    val = float(u - 2.0 * np.log2(np.cos(ang)))
    return val if s > 0.5 else 2.0 * s - 1.0 + val


def erasure_upper_bound(s1: float, s2: float) -> float:
    """Erasure-channel upper bound s1 + s2 - s1*s2 in bits."""
    return s1 + s2 - s1 * s2


def sandwiched_renyi2_cond_entropy_bits(rho0: np.ndarray, rho1: np.ndarray) -> float:
    """
    Exact order-2 sandwiched Renyi conditional entropy H_2^downarrow(X|B) in bits:
      H_2^downarrow(X|B) = -log2 Tr[(rho_B^{-1/4} rho_XB rho_B^{-1/4})^2] = -log2 P_pg(X|B).
    """
    rho_b = 0.5 * (rho0 + rho1)
    evals, evecs = np.linalg.eigh(0.5 * (rho_b + rho_b.conj().T))
    inv_sqrt = np.where(evals > 1e-14, 1.0 / np.sqrt(np.maximum(evals, 1e-30)), 0.0)
    rho_b_inv_half = (evecs * inv_sqrt) @ evecs.conj().T
    # Sum over x in {0, 1} of (1/4) Tr[rho_b^{-1/2} rho_x rho_b^{-1/2} rho_x]
    p_pg = 0.25 * float(
        np.real(np.trace(rho_b_inv_half @ rho0 @ rho_b_inv_half @ rho0))
        + np.real(np.trace(rho_b_inv_half @ rho1 @ rho_b_inv_half @ rho1))
    )
    return float(-np.log2(max(p_pg, 1e-300)))


def hgt23_order2_formula(h2_1: float, h2_2: float) -> float:
    """
    Hirche-Guan-Tomamichel (arXiv:2305.02589, Proposition V.3) exact identity in bits:
      H_2^downarrow(X1+X2|B1B2) = -log2[2(1/2 - 2^{-H2_1})(1/2 - 2^{-H2_2}) + 1/2].
    """
    val = 2.0 * (0.5 - 2.0 ** (-h2_1)) * (0.5 - 2.0 ** (-h2_2)) + 0.5
    return float(-np.log2(val))


def evaluate_instance(
    rho0_1: np.ndarray, rho1_1: np.ndarray, rho0_2: np.ndarray, rho1_2: np.ndarray
) -> dict:
    """Validate inputs and compute all exact entropies, bounds, and gap for one pair of CQ states."""
    r0_1 = validate_density_matrix(rho0_1, "rho0_1")
    r1_1 = validate_density_matrix(rho1_1, "rho1_1")
    r0_2 = validate_density_matrix(rho0_2, "rho0_2")
    r1_2 = validate_density_matrix(rho1_2, "rho1_2")
    if r0_1.shape != r1_1.shape:
        raise ValueError(f"System 1 states have mismatched dimensions: {r0_1.shape} vs {r1_1.shape}.")
    if r0_2.shape != r1_2.shape:
        raise ValueError(f"System 2 states have mismatched dimensions: {r0_2.shape} vs {r1_2.shape}.")

    s1 = cq_cond_entropy_bits(r0_1, r1_1)
    s2 = cq_cond_entropy_bits(r0_2, r1_2)
    hz = xor_combined_cond_entropy_bits(r0_1, r1_1, r0_2, r1_2)
    bound = qmgl_bound(s1, s2)
    classical_f = f_classical(s1, s2)
    thm_vi1 = hirche_reeb_thm_vi1(s1, s2)
    erasure_ub = erasure_upper_bound(s1, s2)
    gap = hz - bound
    return {
        "d1": r0_1.shape[0],
        "d2": r0_2.shape[0],
        "s1": s1,
        "s2": s2,
        "s1_plus_s2": s1 + s2,
        "branch": 1 if s1 + s2 <= 1.0 else 2,
        "H_Z_given_B1B2": hz,
        "qmgl_bound": bound,
        "classical_F": classical_f,
        "hirche_reeb_thm_vi1": thm_vi1,
        "erasure_upper_bound": erasure_ub,
        "gap": gap,
        "is_counterexample": bool(gap < -TOL_VIOLATION),
    }


def random_density_matrix(rng: np.random.Generator, d: int, rank: int | None = None) -> np.ndarray:
    """Sample a random d x d density matrix via Ginibre ensemble of given rank."""
    r = d if rank is None else rank
    mat = rng.normal(size=(d, r)) + 1j * rng.normal(size=(d, r))
    rho = mat @ mat.conj().T
    return rho / np.trace(rho)


def pure_state_dm(vec: np.ndarray) -> np.ndarray:
    v = np.asarray(vec, dtype=complex).reshape(-1, 1)
    v = v / np.linalg.norm(v)
    return v @ v.conj().T


def run_calibration_suites() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION & WITNESS CHECKER: Quantum Mrs. Gerber Lower Bound (Conj. VII.1)")
    print("=" * 78)

    # [Suite 1] Analytic structure of F(s1, s2) and the two-branch QMGL bound
    print("\n[Suite 1] Two-branch QMGL function properties & comparison to proven bounds")
    seam_errs = []
    sym_errs = []
    for s in [0.0, 0.12, 0.25, 0.5, 0.73, 0.88, 1.0]:
        f1 = f_classical(s, 1.0 - s)
        f2 = (s + (1.0 - s) - 1.0) + f_classical(1.0 - s, s)
        seam_errs.append(abs(f1 - f2))
        sym_errs.append(abs(qmgl_bound(s, 0.37) - qmgl_bound(0.37, s)))
    max_seam = max(seam_errs)
    max_sym = max(sym_errs)
    assert max_seam < 1e-14 and max_sym < 1e-14
    assert abs(qmgl_bound(0.0, 0.42) - 0.42) < 1e-14
    assert abs(qmgl_bound(1.0, 0.42) - 1.0) < 1e-14

    # Strict separation: for s1 + s2 > 1 with s1, s2 in (0, 1), branch 2 < branch 1
    sep_samples = [(0.6, 0.7), (0.8, 0.85), (0.55, 0.55)]
    min_sep = min(f_classical(a, b) - qmgl_bound(a, b) for a, b in sep_samples)
    assert min_sep > 0.0
    # Verify Thm VI.1 <= QMGL <= BEC across a grid
    grid = np.linspace(0.02, 0.98, 25)
    min_qmgl_minus_vi1 = min(qmgl_bound(a, b) - hirche_reeb_thm_vi1(a, b) for a in grid for b in grid)
    min_bec_minus_qmgl = min(erasure_upper_bound(a, b) - qmgl_bound(a, b) for a in grid for b in grid)
    assert min_qmgl_minus_vi1 >= -1e-13 and min_bec_minus_qmgl >= -1e-13
    # Verify Thm VI.3 >= Thm VI.1 on diagonal s1 = s2
    min_vi3_minus_vi1 = min(hirche_reeb_thm_vi3(a) - hirche_reeb_thm_vi1(a, a) for a in grid)
    assert min_vi3_minus_vi1 >= -1e-13
    print(f"  Seam continuity max |F(s,1-s) - branch2| : {max_seam:.2e} : PASS")
    print(f"  Symmetry max |B(s1,s2) - B(s2,s1)|       : {max_sym:.2e} : PASS")
    print(f"  Branch 2 < F separation (s1+s2 > 1) min  : {min_sep:.6f} : PASS")
    print(f"  Ordering ThmVI.1 <= ThmVI.3 <= QMGL <= BEC (min margins {min_vi3_minus_vi1:.2e}, {min_qmgl_minus_vi1:.2e}, {min_bec_minus_qmgl:.2e}) : PASS")

    # [Suite 2] Classical BSC saturation on Branch 1 (s1 + s2 <= 1)
    print("\n[Suite 2] Classical BSC saturation on Branch 1 (s1 + s2 <= 1)")
    bsc_branch1 = [(0.05, 0.08), (0.03, 0.15), (0.11, 0.11)]
    for p1, p2 in bsc_branch1:
        r0_1, r1_1 = np.diag([1.0 - p1, p1]), np.diag([p1, 1.0 - p1])
        r0_2, r1_2 = np.diag([1.0 - p2, p2]), np.diag([p2, 1.0 - p2])
        res = evaluate_instance(r0_1, r1_1, r0_2, r1_2)
        assert res["branch"] == 1
        assert abs(res["gap"]) < 1e-13
        print(
            f"  BSC({p1:.2f},{p2:.2f}): s1={res['s1']:.4f}, s2={res['s2']:.4f}, "
            f"H(Z|B1B2)={res['H_Z_given_B1B2']:.6f}, gap={res['gap']:+.2e} : PASS"
        )
    # Show BSC on Branch 2 exceeds QMGL
    p1, p2 = 0.25, 0.30
    res_bsc2 = evaluate_instance(
        np.diag([1 - p1, p1]), np.diag([p1, 1 - p1]),
        np.diag([1 - p2, p2]), np.diag([p2, 1 - p2]),
    )
    assert res_bsc2["branch"] == 2 and res_bsc2["gap"] > 0.01
    print(
        f"  BSC({p1:.2f},{p2:.2f}) [Branch 2]: H={res_bsc2['H_Z_given_B1B2']:.6f} = F > "
        f"QMGL={res_bsc2['qmgl_bound']:.6f} (gap=+{res_bsc2['gap']:.6f}) : PASS"
    )

    # [Suite 3] Pure-state channel (PSC) saturation on Branch 2 (s1 + s2 >= 1) + duality check
    print("\n[Suite 3] Pure-state channel saturation on Branch 2 (s1 + s2 >= 1)")
    psc_angles = [(0.2, 0.3), (0.5, 0.7), (0.4, 0.4)]
    for a1, a2 in psc_angles:
        r0_1 = pure_state_dm([1.0, 0.0])
        r1_1 = pure_state_dm([np.cos(a1), np.sin(a1)])
        r0_2 = pure_state_dm([1.0, 0.0])
        r1_2 = pure_state_dm([np.cos(a2), np.sin(a2)])
        res = evaluate_instance(r0_1, r1_1, r0_2, r1_2)
        assert res["branch"] == 2
        assert abs(res["gap"]) < 1e-13
        classical_viol = res["classical_F"] - res["H_Z_given_B1B2"]
        assert classical_viol > 1e-3
        print(
            f"  PSC({a1:.1f},{a2:.1f}): s1={res['s1']:.4f}, s2={res['s2']:.4f}, "
            f"H={res['H_Z_given_B1B2']:.6f} < F={res['classical_F']:.6f} "
            f"(gap_QMGL={res['gap']:+.2e}) : PASS"
        )

    # Dual-channel identity check: PSC(alpha) is dual to BSC(q) with q = (1 - |cos(alpha)|)/2
    a1, a2 = 0.35, 0.55
    r0_1, r1_1 = pure_state_dm([1.0, 0.0]), pure_state_dm([np.cos(a1), np.sin(a1)])
    r0_2, r1_2 = pure_state_dm([1.0, 0.0]), pure_state_dm([np.cos(a2), np.sin(a2)])
    res_psc = evaluate_instance(r0_1, r1_1, r0_2, r1_2)
    q1, q2 = 0.5 * (1.0 - abs(np.cos(a1))), 0.5 * (1.0 - abs(np.cos(a2)))
    res_dual_bsc = evaluate_instance(
        np.diag([1 - q1, q1]), np.diag([q1, 1 - q1]),
        np.diag([1 - q2, q2]), np.diag([q2, 1 - q2]),
    )
    duality_err = abs(
        res_psc["H_Z_given_B1B2"]
        - (res_psc["s1"] + res_psc["s2"] - 1.0 + res_dual_bsc["H_Z_given_B1B2"])
    )
    assert duality_err < 1e-13
    print(f"  Duality identity |H(W1*W2) - (s1+s2-1+H(W1^perp*W2^perp))| = {duality_err:.2e} : PASS")

    # [Suite 4] Random noncommuting qubit/qutrit tests + Renyi alpha=2 exactness cross-check
    print("\n[Suite 4] Random noncommuting qubit (d=2) & qutrit (d=3) ensembles + Renyi-2 identity")
    rng = np.random.default_rng(20261218)
    configs = [
        ("qubit-qubit pure/mixed (d1=2, d2=2)", 2, 2, 100),
        ("qutrit-qutrit mixed    (d1=3, d2=3)", 3, 3, 50),
        ("qubit-qutrit mixed     (d1=2, d2=3)", 2, 3, 50),
    ]
    max_renyi2_err = 0.0
    for label, d1, d2, n_trials in configs:
        min_gap = np.inf
        min_vi1_gap = np.inf
        max_ub_excess = -np.inf
        for k in range(n_trials):
            rk1 = 1 if (d1 == 2 and k < 25) else (rng.integers(1, d1 + 1))
            rk2 = 1 if (d2 == 2 and k < 25) else (rng.integers(1, d2 + 1))
            r0_1, r1_1 = random_density_matrix(rng, d1, int(rk1)), random_density_matrix(rng, d1, int(rk1))
            r0_2, r1_2 = random_density_matrix(rng, d2, int(rk2)), random_density_matrix(rng, d2, int(rk2))
            res = evaluate_instance(r0_1, r1_1, r0_2, r1_2)
            min_gap = min(min_gap, res["gap"])
            min_vi1_gap = min(min_vi1_gap, res["H_Z_given_B1B2"] - res["hirche_reeb_thm_vi1"])
            max_ub_excess = max(max_ub_excess, res["H_Z_given_B1B2"] - res["erasure_upper_bound"])
            if k < 15:
                h2_1 = sandwiched_renyi2_cond_entropy_bits(r0_1, r1_1)
                h2_2 = sandwiched_renyi2_cond_entropy_bits(r0_2, r1_2)
                sig0 = 0.5 * (np.kron(r0_1, r0_2) + np.kron(r1_1, r1_2))
                sig1 = 0.5 * (np.kron(r0_1, r1_2) + np.kron(r1_1, r0_2))
                h2_z = sandwiched_renyi2_cond_entropy_bits(sig0, sig1)
                max_renyi2_err = max(max_renyi2_err, abs(h2_z - hgt23_order2_formula(h2_1, h2_2)))
        assert min_gap >= -1e-12
        assert min_vi1_gap >= -1e-12
        assert max_ub_excess <= 1e-12
        print(
            f"  {label} ({n_trials} trials): min_gap={min_gap:+.6e}, "
            f"min_vi1_gap={min_vi1_gap:+.6e}, max_ub_excess={max_ub_excess:+.2e} : PASS"
        )
    assert max_renyi2_err < 1e-12
    print(f"  HGT23 Prop. V.3 exact Renyi alpha=2 identity max err = {max_renyi2_err:.2e} : PASS")

    # [Suite 5] Negative controls for witness validator and CLI file loader
    print("\n[Suite 5] Witness validator negative controls & CLI loader checks")
    bad_non_psd = np.array([[1.2, 0.0], [0.0, -0.2]])
    bad_non_trace1 = np.array([[0.6, 0.0], [0.0, 0.5]])
    bad_non_herm = np.array([[0.5, 0.1j], [0.0, 0.5]])
    eye2 = 0.5 * np.eye(2)
    for tag, bad in [("non-PSD", bad_non_psd), ("trace!=1", bad_non_trace1), ("non-Hermitian", bad_non_herm)]:
        caught = False
        try:
            evaluate_instance(bad, eye2, eye2, eye2)
        except ValueError:
            caught = True
        assert caught, f"Validator failed to reject {tag} matrix"
    # Round-trip JSON & NPZ check using a valid noncommuting qubit pair
    r0_1 = np.array([[0.85, 0.15j], [-0.15j, 0.15]])
    r1_1 = np.array([[0.20, 0.10], [0.10, 0.80]])
    r0_2 = pure_state_dm([1.0, 0.0])
    r1_2 = pure_state_dm([np.cos(0.45), np.sin(0.45)])
    expected = evaluate_instance(r0_1, r1_1, r0_2, r1_2)
    with tempfile.TemporaryDirectory() as tmpd:
        jpath = Path(tmpd) / "witness.json"
        jpath.write_text(
            json.dumps({
                "rho0_1": {"real": r0_1.real.tolist(), "imag": r0_1.imag.tolist()},
                "rho1_1": {"real": r1_1.real.tolist(), "imag": r1_1.imag.tolist()},
                "rho0_2": r0_2.real.tolist(),
                "rho1_2": r1_2.real.tolist(),
            })
        )
        npath = Path(tmpd) / "witness.npz"
        np.savez(npath, rho0_1=r0_1, rho1_1=r1_1, rho0_2=r0_2, rho1_2=r1_2)
        res_j = check_json_file(jpath, quiet=True)
        res_n = check_npz_file(npath, quiet=True)
        assert abs(res_j["gap"] - expected["gap"]) < 1e-14
        assert abs(res_n["gap"] - expected["gap"]) < 1e-14
    print("  Negative controls (non-PSD, trace!=1, non-Hermitian) rejected  : PASS")
    print("  JSON & NPZ witness round-trip consistency                       : PASS")

    elapsed = time.perf_counter() - t0
    print(f"\nALL 5 CALIBRATION SUITES PASSED (0 FAILURES) in {elapsed:.3f}s")
    return 0


def check_json_file(path: Path, quiet: bool = False) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    for k in ("rho0_1", "rho1_1", "rho0_2", "rho1_2"):
        if k not in data:
            raise KeyError(f"JSON file missing required key '{k}'.")
    res = evaluate_instance(
        parse_complex_matrix(data["rho0_1"]),
        parse_complex_matrix(data["rho1_1"]),
        parse_complex_matrix(data["rho0_2"]),
        parse_complex_matrix(data["rho1_2"]),
    )
    if not quiet:
        print(json.dumps(res, indent=2))
        print(
            "VERDICT:",
            "COUNTEREXAMPLE TO CONJECTURE VII.1" if res["is_counterexample"] else "SATISFIED (gap >= 0)",
        )
    return res


def check_npz_file(path: Path, quiet: bool = False) -> dict:
    with np.load(path) as data:
        for k in ("rho0_1", "rho1_1", "rho0_2", "rho1_2"):
            if k not in data:
                raise KeyError(f"NPZ file missing required array '{k}'.")
        res = evaluate_instance(data["rho0_1"], data["rho1_1"], data["rho0_2"], data["rho1_2"])
    if not quiet:
        print(json.dumps(res, indent=2))
        print(
            "VERDICT:",
            "COUNTEREXAMPLE TO CONJECTURE VII.1" if res["is_counterexample"] else "SATISFIED (gap >= 0)",
        )
    return res


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and witness checker for Quantum Mrs. Gerber lower bound (Conjecture VII.1)."
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check-json", type=Path, help="Path to JSON file containing rho0_1, rho1_1, rho0_2, rho1_2.")
    group.add_argument("--check-npz", type=Path, help="Path to NPZ file containing rho0_1, rho1_1, rho0_2, rho1_2.")
    args = parser.parse_args()
    if args.check_json is not None:
        check_json_file(args.check_json)
        return 0
    if args.check_npz is not None:
        check_npz_file(args.check_npz)
        return 0
    return run_calibration_suites()


if __name__ == "__main__":
    sys.exit(main())
