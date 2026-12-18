#!/usr/bin/env python3
"""
Verification, calibration, and candidate-checking suite for QIQCOP op_e490c9462b37a548:
"What is the exact two-way assisted quantum capacity of the qubit amplitude-damping channel?"

Self-tests (default `python3 -B verify.py`):
  1. Qubit amplitude-damping channel A_p(rho) = A_0 rho A_0^dag + A_1 rho A_1^dag:
     explicit Kraus completeness A_0^dag A_0 + A_1^dag A_1 = I_2, Stinespring isometry V_p,
     complementary channel A_p^c = A_{1-p}, semigroup composition, degradability (p <= 1/2)
     vs. antidegradability (p >= 1/2 => Q(A_p) = 0), phase covariance, and Choi NPT check.
  2. Achievable two-way lower bounds across p in (0, 1):
     reverse coherent information R_RCI(p) = max_u [h_2(u) - h_2(pu)], exact root &
     effective-channel identity R_RCI(p) = Q(A_{p/(1+p)}), exact value at p = 1/2,
     triple-rail protocol R_3(p) = ((1-p)/3) log_2 3 (with explicit 3-qubit Kraus check),
     and Hamming-weight-2 n = 6 erasure-conversion protocol Y_HW2(6, p).
  3. Upper-bound hierarchy and Nov/Dec 2026 strict improvement across p in (0, 1):
     PLOB REE U_PLOB(p) = min{1, -log_2 p}, max-REE U_max(p) = log_2(2-p),
     optimized balanced-squashing U_sq(p) = Q(A_{p/2}) (verifying the u=1/2 vs u=4/9
     correction at p = 1/2), FST22 6-copy D_2^# SDP benchmark values, and the
     arXiv:2611.29650v2 sector-REE bound B_sec(p) = log_2[1 + (1-p) p^{p/(1-p)}],
     confirming B_sec(p) < min{U_PLOB(p), U_max(p), U_sq(p), U_FST22(p)} on (0, 1)
     and a strictly positive open gap B_sec(p) - L_best(p) > 0 everywhere on (0, 1).
  4. Finite-block sector resource verification (s = 2, 3, 4):
     explicit matrix verification of conditional sector states tau_{s,m,k}, phase-twisted
     Dicke separable comparison states sigma_{s,m,k}, support identity
     sigma_{s,m,k} P_{s,m,k} = (C(m,k)/C(s,k)) tau_{s,m,k}, exact relative entropy
     D(tau_{s,m,k} || sigma_{s,m,k}) = log_2(C(s,k)/C(m,k)), and F_s(m) <= s f_p(m/s).
  5. Positive and negative controls for candidate validation (--check-json).

Candidate-checking mode:
  python3 -B verify.py --check-json candidate.json

Supported JSON schemas:
  - rate_claim:        {"mode": "rate_claim", "p": float, "rate": float}
  - bracket_claim:     {"mode": "bracket_claim", "p": float, "lower": float, "upper": float}
  - probe_state_check: {"mode": "probe_state_check", "p": float, "x": float}
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from typing import Any, Callable, Dict, List, Tuple

import numpy as np

TOL = 1e-11
PHI_GOLD = 0.5 * (math.sqrt(5.0) - 1.0)


def h2(x: float) -> float:
    """Binary Shannon entropy in bits with 0 log_2 0 := 0."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return float(-x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x))


def maximize_concave_1d(fn: Callable[[float], float], lo: float = 0.0, hi: float = 1.0) -> Tuple[float, float]:
    """Golden-section maximization on [lo, hi] for a strictly concave univariate function."""
    a, b = lo, hi
    c = b - PHI_GOLD * (b - a)
    d = a + PHI_GOLD * (b - a)
    fc, fd = fn(c), fn(d)
    for _ in range(95):
        if fc < fd:
            a = c
            c = d
            fc = fd
            d = a + PHI_GOLD * (b - a)
            fd = fn(d)
        else:
            b = d
            d = c
            fd = fc
            c = b - PHI_GOLD * (b - a)
            fc = fn(c)
    x_best = 0.5 * (a + b)
    val = fn(x_best)
    for ep in (lo, hi):
        ve = fn(ep)
        if ve > val:
            x_best, val = ep, ve
    return float(x_best), float(val)


def kraus_ad(p: float) -> Tuple[np.ndarray, np.ndarray]:
    """Kraus operators A_0, A_1 for qubit amplitude damping with decay probability p."""
    A0 = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - p)]], dtype=np.complex128)
    A1 = np.array([[0.0, math.sqrt(p)], [0.0, 0.0]], dtype=np.complex128)
    return A0, A1


def apply_ad(p: float, rho: np.ndarray) -> np.ndarray:
    """Apply amplitude-damping channel A_p to a 2x2 operator."""
    A0, A1 = kraus_ad(p)
    return A0 @ rho @ A0.conj().T + A1 @ rho @ A1.conj().T


def partial_trace(rho: np.ndarray, dims: Tuple[int, ...], keep: Tuple[int, ...]) -> np.ndarray:
    """Partial trace over subsystems not in `keep`."""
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


def q_unassisted_ad(r: float) -> Tuple[float, float]:
    """
    Exact unassisted quantum capacity Q(A_r) and optimal excited-state population u_*(r)
    for 0 <= r <= 1, using Pirandola's root characterization (arXiv:2609.31609v1, Sec. II).
    """
    if r <= 0.0:
        return 1.0, 0.5
    if r >= 0.5:
        return 0.0, 0.0
    k = r / (1.0 - 2.0 * r)
    # Solve (z - 1) z^k = c_k in log space to avoid overflow when k is large
    log_ck = k * math.log(k) - (k + 1.0) * math.log(k + 1.0)
    lo, hi = 1.0, 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if mid <= 1.0:
            lo = mid
            continue
        lhs = math.log(mid - 1.0) + k * math.log(mid)
        if lhs < log_ck:
            lo = mid
        else:
            hi = mid
    zk = 0.5 * (lo + hi)
    q_val = math.log2(zk)
    u_star = ((2.0 * k + 1.0) * (zk - 1.0)) / (1.0 + (k + 1.0) * (zk - 1.0))
    return float(q_val), float(u_star)


def rci_lower_bound(p: float) -> Tuple[float, float]:
    """Reverse coherent information lower bound max_{u in [0,1]} [h_2(u) - h_2(pu)]."""
    if p <= 0.0:
        return 1.0, 0.5
    if p >= 1.0:
        return 0.0, 0.0
    u_star, val = maximize_concave_1d(lambda u: h2(u) - h2(p * u))
    return val, u_star


def rci_root_formula(p: float) -> Tuple[float, float]:
    """Root formula for R_RCI(p) from arXiv:2609.31609v1, Proposition 1."""
    if p <= 0.0:
        return 1.0, 0.5
    if p >= 1.0:
        return 0.0, 0.0
    cp = (1.0 - p) * (p ** (p / (1.0 - p)))
    lo, hi = 0.0, 1.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        rhs = cp * ((1.0 - mid) ** (1.0 / (1.0 - p)))
        if mid < rhs:
            lo = mid
        else:
            hi = mid
    zp = 0.5 * (lo + hi)
    val = -math.log2(1.0 - zp)
    u_star = zp / (1.0 - p + p * zp)
    return float(val), float(u_star)


def triple_rail_lower(p: float) -> float:
    """Abdelhadi et al. (2026) triple-rail distillation rate ((1-p)/3) log_2 3."""
    return float(((1.0 - p) / 3.0) * math.log2(3.0))


def hw2_n6_lower(p: float) -> float:
    """Abdelhadi et al. (2026) Hamming-weight-2 (n=6) distillation rate."""
    return float((((1.0 - p) ** 2) * math.log2(15.0) + 2.0 * p * (1.0 - p) * math.log2(2.5)) / 6.0)


def best_known_lower(p: float) -> float:
    """Envelope of verified achievable two-way entanglement-distillation / quantum rates."""
    rci, _ = rci_lower_bound(p)
    return max(rci, triple_rail_lower(p), hw2_n6_lower(p))


def u_plob(p: float) -> float:
    """PLOB optical-embedding REE upper bound min{1, -log_2 p} (arXiv:1510.08863, Eq. S211)."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    return float(min(1.0, -math.log2(p)))


def u_max_ree(p: float) -> float:
    """Max-relative-entropy upper bound log_2(2-p) (Rigovacca et al. 2018, arXiv:1707.05543)."""
    return float(math.log2(2.0 - p))


def u_squashed_balanced(p: float) -> Tuple[float, float]:
    """Optimized balanced environmental-squashing upper bound max_u [h_2((1-p/2)u) - h_2(pu/2)]."""
    if p <= 0.0:
        return 1.0, 0.5
    if p >= 1.0:
        return 0.0, 0.0
    u_star, val = maximize_concave_1d(lambda u: h2((1.0 - 0.5 * p) * u) - h2(0.5 * p * u))
    return val, u_star


def b_sec_upper(p: float) -> Tuple[float, float]:
    """
    Pirandola (arXiv:2611.29650v2, Eq. 2 & Eq. 5) sector-REE two-way capacity upper bound:
      B_sec(p) = log_2[1 + (1-p) p^{p/(1-p)}],
    with unique optimal excitation population x_p^* = t_p / (1 + (1-p) t_p), t_p = p^{p/(1-p)}.
    """
    if p <= 0.0:
        return 1.0, 0.5
    if p >= 1.0:
        return 0.0, 0.0
    tp = p ** (p / (1.0 - p))
    val = math.log2(1.0 + (1.0 - p) * tp)
    x_star = tp / (1.0 + (1.0 - p) * tp)
    return float(val), float(x_star)


def check_1_channel_and_stinespring() -> None:
    """Check 1: Kraus completeness, Stinespring dilation, complementary channel, semigroup, Choi."""
    rng = np.random.default_rng(20261218)
    # Generic coherent qubit density matrix
    psi = np.array([0.6 + 0.2j, -0.3 + 0.7j], dtype=np.complex128)
    psi /= np.linalg.norm(psi)
    rho_pure = np.outer(psi, psi.conj())
    rho_mix = 0.7 * rho_pure + 0.3 * np.array([[0.35, -0.2j], [0.2j, 0.65]], dtype=np.complex128)

    p_grid = [0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0]
    for p in p_grid:
        A0, A1 = kraus_ad(p)
        completeness = A0.conj().T @ A0 + A1.conj().T @ A1
        assert np.allclose(completeness, np.eye(2), atol=TOL), f"Kraus incomplete at p={p}"

        # Stinespring isometry V_p: C^2 -> C^2_B x C^2_E
        Vp = np.array(
            [
                [1.0, 0.0],
                [0.0, math.sqrt(p)],
                [0.0, math.sqrt(1.0 - p)],
                [0.0, 0.0],
            ],
            dtype=np.complex128,
        )
        assert np.allclose(Vp.conj().T @ Vp, np.eye(2), atol=TOL), f"Stinespring not isometric at p={p}"

        for probe in (rho_pure, rho_mix):
            joint = Vp @ probe @ Vp.conj().T
            out_B = partial_trace(joint, (2, 2), (0,))
            out_E = partial_trace(joint, (2, 2), (1,))
            assert np.allclose(out_B, apply_ad(p, probe), atol=TOL), f"Channel mismatch at p={p}"
            assert np.allclose(out_E, apply_ad(1.0 - p, probe), atol=TOL), f"Complementary mismatch at p={p}"

            # Phase covariance: e^{i theta Z / 2} A_p(rho) e^{-i theta Z / 2} = A_p(...)
            theta = float(rng.uniform(0.0, 2.0 * math.pi))
            U_phase = np.diag([np.exp(0.5j * theta), np.exp(-0.5j * theta)])
            lhs = U_phase @ apply_ad(p, probe) @ U_phase.conj().T
            rhs = apply_ad(p, U_phase @ probe @ U_phase.conj().T)
            assert np.allclose(lhs, rhs, atol=TOL), f"Phase covariance failed at p={p}"

        # Degradability (p <= 1/2) and antidegradability (p >= 1/2)
        if p <= 0.5:
            q_deg = (1.0 - 2.0 * p) / (1.0 - p)
            assert np.allclose(apply_ad(q_deg, apply_ad(p, rho_mix)), apply_ad(1.0 - p, rho_mix), atol=TOL)
        if p >= 0.5:
            q_anti = (2.0 * p - 1.0) / p
            assert np.allclose(apply_ad(q_anti, apply_ad(1.0 - p, rho_mix)), apply_ad(p, rho_mix), atol=TOL)

        # Choi state & partial transpose
        phi2 = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
        choi = np.zeros((4, 4), dtype=np.complex128)
        for Ak in (A0, A1):
            Ik = np.kron(np.eye(2), Ak)
            vec = Ik @ phi2
            choi += np.outer(vec, vec.conj())
        evals_choi = np.sort(np.linalg.eigvalsh(0.5 * (choi + choi.conj().T)))
        expected_choi = np.sort(np.array([0.0, 0.0, 0.5 * p, 0.5 * (2.0 - p)]))
        assert np.allclose(evals_choi, expected_choi, atol=TOL), f"Choi spectrum mismatch at p={p}"
        choi_pt = partial_transpose_B(choi, 2, 2)
        min_pt = float(np.min(np.linalg.eigvalsh(0.5 * (choi_pt + choi_pt.conj().T))))
        if p < 1.0:
            assert min_pt < -1e-12, f"Expected NPT Choi for p={p} < 1, got {min_pt}"
        else:
            assert abs(min_pt) < TOL

    print("[PASS] Check 1: Kraus completeness, Stinespring A_p^c = A_{1-p}, degradability/antidegradability, covariance, and Choi NPT.")


def check_2_lower_bounds_and_protocols() -> None:
    """Check 2: R_RCI identities, triple-rail Kraus erasure conversion, and HW2 (n=6) yields."""
    # Exact analytical check at p = 1/2
    rci_half, u_half = rci_lower_bound(0.5)
    rci_root_half, u_root_half = rci_root_formula(0.5)
    q_eff_half, _ = q_unassisted_ad(1.0 / 3.0)
    exact_rci_half = -math.log2(2.0 * (math.sqrt(2.0) - 1.0))
    exact_u_half = 1.0 - 1.0 / math.sqrt(2.0)
    assert abs(rci_half - exact_rci_half) < 1e-12
    assert abs(u_half - exact_u_half) < 1e-8
    assert abs(rci_root_half - exact_rci_half) < 1e-12
    assert abs(u_root_half - exact_u_half) < 1e-12
    assert abs(q_eff_half - exact_rci_half) < 1e-12

    # Grid check: R_RCI(p) == root formula == Q(A_{p/(1+p)}) across (0, 1)
    max_err = 0.0
    for i in range(1, 100):
        p = i / 100.0
        r1, _ = rci_lower_bound(p)
        r2, _ = rci_root_formula(p)
        r3, _ = q_unassisted_ad(p / (1.0 + p))
        err = max(abs(r1 - r2), abs(r1 - r3))
        max_err = max(max_err, err)
        assert err < 1e-11, f"RCI identity mismatch at p={p}: {r1}, {r2}, {r3}"
        assert r1 > 0.0

        # Also check R_RCI(p) >= Q(A_p) strictly for 0 < p < 1
        qp, _ = q_unassisted_ad(p)
        assert r1 > qp + 1e-12

    # Explicit 3-qubit Kraus check for triple-rail erasure conversion (Abdelhadi et al. 2026)
    # Logical qutrit state |Phi_3>_enc in (C^3)_A x (C^2)^{\otimes 3}_B (dim 3*8 = 24)
    phi3_enc = np.zeros(24, dtype=np.complex128)
    # |0>_A|001>, |1>_A|010>, |2>_A|100>
    phi3_enc[0 * 8 + 1] = 1.0 / math.sqrt(3.0)
    phi3_enc[1 * 8 + 2] = 1.0 / math.sqrt(3.0)
    phi3_enc[2 * 8 + 4] = 1.0 / math.sqrt(3.0)
    rho_in = np.outer(phi3_enc, phi3_enc.conj())

    for p in (0.2, 0.5, 0.85):
        A0, A1 = kraus_ad(p)
        Ks = [A0, A1]
        rho_out = np.zeros((24, 24), dtype=np.complex128)
        for a, b, c in itertools.product(range(2), repeat=3):
            K3 = np.kron(np.eye(3), np.kron(Ks[a], np.kron(Ks[b], Ks[c])))
            rho_out += K3 @ rho_in @ K3.conj().T
        erased = np.zeros((24, 24), dtype=np.complex128)
        for j in range(3):
            v = np.zeros(24, dtype=np.complex128)
            v[j * 8 + 0] = 1.0
            erased += (1.0 / 3.0) * np.outer(v, v.conj())
        expected_out = (1.0 - p) * rho_in + p * erased
        assert np.allclose(rho_out, expected_out, atol=TOL), f"Triple-rail erasure conversion failed at p={p}"

    # Verify crossover between R_RCI, HW2(n=6), and Triple-Rail
    assert hw2_n6_lower(0.5) > rci_half
    assert abs(hw2_n6_lower(0.5) - 0.272947782724302) < 1e-12
    assert triple_rail_lower(0.6) > max(rci_lower_bound(0.6)[0], hw2_n6_lower(0.6))

    print(
        f"[PASS] Check 2: R_RCI(p) = Q(A_{{p/(1+p)}}) verified on 99 points (max diff {max_err:.2e}); "
        f"triple-rail & HW2(n=6) verified (at p=1/2: R_RCI={rci_half:.10f}, HW2_6={hw2_n6_lower(0.5):.10f})."
    )


def check_3_upper_bounds_and_gap() -> None:
    """Check 3: Upper-bound hierarchy, PLOB u=1/2 pitfall, FST22 comparison, and positive remaining gap."""
    # Check p = 1/2 exact benchmarks and the PLOB u=1/2 note
    s_half_at_half = h2((1.0 - 0.25) * 0.5) - h2(0.25 * 0.5)
    s_half_at_4_9 = h2((1.0 - 0.25) * (4.0 / 9.0)) - h2(0.25 * (4.0 / 9.0))
    usq_half, usq_u_half = u_squashed_balanced(0.5)
    q_quarter, u_quarter = q_unassisted_ad(0.25)
    bsec_half, xstar_half = b_sec_upper(0.5)

    assert abs(s_half_at_half - 0.4108695597) < 1e-9
    assert abs(s_half_at_4_9 - math.log2(4.0 / 3.0)) < 1e-12
    assert abs(usq_half - math.log2(4.0 / 3.0)) < 1e-12
    assert abs(usq_u_half - 4.0 / 9.0) < 1e-7
    assert abs(q_quarter - usq_half) < 1e-12
    assert abs(u_quarter - 4.0 / 9.0) < 1e-12
    assert abs(xstar_half - 0.4) < 1e-12
    assert abs(bsec_half - math.log2(1.25)) < 1e-12
    reduction_half = (usq_half - bsec_half) / usq_half
    assert abs(reduction_half - 0.2243397) < 1e-5

    # FST22 (arXiv:2203.02127, Fig. 2 / plot_amplitude_damping_tikz.tex) 6-copy D_2^# SDP values
    fst22_6copy = {
        0.05: 0.9389,
        0.10: 0.88519,
        0.20: 0.78795,
        0.30: 0.69779,
        0.40: 0.61079,
        0.50: 0.52441,
        0.60: 0.43635,
        0.70: 0.34402,
        0.80: 0.24404,
        0.90: 0.13166,
        0.95: 0.068773,
    }

    min_rel_gap = float("inf")
    max_abs_gap = 0.0
    max_z_diff = 0.0
    max_sq_diff = 0.0

    for i in range(1, 100):
        p = i / 100.0
        bsec, x_star = b_sec_upper(p)
        # Verify B_sec(p) equals Z-channel mutual info max_x [h_2((1-p)x) - x h_2(p)]
        x_num, z_max = maximize_concave_1d(lambda x: h2((1.0 - p) * x) - x * h2(p))
        max_z_diff = max(max_z_diff, abs(bsec - z_max))
        assert abs(bsec - z_max) < 1e-11
        assert abs(x_star - x_num) < 1e-6

        usq, _ = u_squashed_balanced(p)
        q_half_p, _ = q_unassisted_ad(0.5 * p)
        max_sq_diff = max(max_sq_diff, abs(usq - q_half_p))
        assert abs(usq - q_half_p) < 1e-11

        uplob = u_plob(p)
        umax = u_max_ree(p)

        # Strict improvement of B_sec over PLOB, max-REE, and U_sq everywhere on (0, 1)
        assert bsec < uplob - 1e-9, f"B_sec not < U_PLOB at p={p}"
        assert bsec < umax - 1e-9, f"B_sec not < U_max at p={p}"
        assert bsec < usq - 1e-8, f"B_sec not < U_sq at p={p}"

        # Strictly positive remaining open gap L_best(p) < B_sec(p)
        l_best = best_known_lower(p)
        gap = bsec - l_best
        assert gap > 1e-6, f"Gap closed at p={p}: L={l_best}, B_sec={bsec}"
        max_abs_gap = max(max_abs_gap, gap)
        min_rel_gap = min(min_rel_gap, gap / bsec)

    for p, u_fst in fst22_6copy.items():
        bsec, _ = b_sec_upper(p)
        assert bsec < u_fst - 1e-4, f"B_sec not < FST22 at p={p}"

    # High-damping ratio R_3(p)/B_sec(p) -> e ln(3) / 3 as p -> 1^-
    p_hi = 0.99999
    ratio_hi = triple_rail_lower(p_hi) / b_sec_upper(p_hi)[0]
    ratio_limit = math.e * math.log(3.0) / 3.0
    assert abs(ratio_hi - ratio_limit) < 1e-4

    print(
        f"[PASS] Check 3: U_sq(p) = Q(A_{{p/2}}) (max diff {max_sq_diff:.2e}), "
        f"B_sec(p) = max Z-MI (max diff {max_z_diff:.2e}), strict ordering "
        f"B_sec < min{{U_PLOB, U_max, U_sq, U_FST22}} across (0,1), "
        f"remaining gap > 0 everywhere (max abs {max_abs_gap:.6f}, min rel {min_rel_gap:.6f})."
    )
    print("  --- Calibration Table (all rates in qubits / channel use) ---")
    print("    p     |  R_RCI(p)  |  L_best(p) |  B_sec(p)  |  U_sq(p)   | U_PLOB(p)  |  U_max(p)  |  Gap B-L")
    for p in (0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99):
        rci, _ = rci_lower_bound(p)
        lb = best_known_lower(p)
        bs, _ = b_sec_upper(p)
        usq, _ = u_squashed_balanced(p)
        upl = u_plob(p)
        umx = u_max_ree(p)
        print(
            f"  {p:5.2f}   | {rci:10.6f} | {lb:10.6f} | {bs:10.6f} | {usq:10.6f} | {upl:10.6f} | {umx:10.6f} | {bs - lb:9.6f}"
        )


def check_4_finite_sector_ree() -> None:
    """
    Check 4: Explicit matrix verification of conditional sector states tau_{s,m,k}
    and phase-twisted Dicke separable comparisons sigma_{s,m,k} for s in {2, 3, 4}.
    """
    omega3 = np.exp(2j * math.pi / 3.0)

    for s in (2, 3, 4):
        t_vectors = list(itertools.product((0, 1, 2), repeat=s))
        for m in range(s + 1):
            sets_m = list(itertools.combinations(range(s), m))
            idx_m = {S: i for i, S in enumerate(sets_m)}
            dm = len(sets_m)

            # Build normalized phase-twisted Dicke states |D_{s,m}(t)> for all t in Z_3^s
            D_m = np.zeros((len(t_vectors), dm), dtype=np.complex128)
            for ti, t in enumerate(t_vectors):
                for si, S in enumerate(sets_m):
                    phase = sum(t[j] for j in S) % 3
                    D_m[ti, si] = (omega3 ** phase) / math.sqrt(dm)

            f_s_m = 0.0
            p_sample = 0.4  # sample damping probability to verify F_s(m) <= s f_p(m/s)
            eta_sample = 1.0 - p_sample

            for k in range(m + 1):
                ell = m - k
                sets_k = list(itertools.combinations(range(s), k))
                idx_k = {T: i for i, T in enumerate(sets_k)}
                dk = len(sets_k)
                sets_L = list(itertools.combinations(range(s), ell))

                # Build P_{s,m,k} and tau_{s,m,k} on H_{s,m} x H_{s,k}
                P_smk = np.zeros((dm * dk, dm * dk), dtype=np.complex128)
                q_comb = math.comb(s - ell, k)
                for L in sets_L:
                    L_set = set(L)
                    psi_L = np.zeros(dm * dk, dtype=np.complex128)
                    for T in sets_k:
                        if not L_set.intersection(T):
                            S_union = tuple(sorted(L_set.union(T)))
                            psi_L[idx_m[S_union] * dk + idx_k[T]] = 1.0 / math.sqrt(q_comb)
                    P_smk += np.outer(psi_L, psi_L.conj())

                tau_smk = P_smk / math.comb(s, ell)
                assert abs(np.trace(tau_smk).real - 1.0) < TOL

                # Build separable comparison sigma_{s,m,k} = (1/3^s) sum_t |D_{s,m}(t)><...| x |D_{s,k}(-t)><...|
                D_k = np.zeros((len(t_vectors), dk), dtype=np.complex128)
                for ti, t in enumerate(t_vectors):
                    for ki, T in enumerate(sets_k):
                        phase = sum(-t[j] for j in T) % 3
                        D_k[ti, ki] = (omega3 ** phase) / math.sqrt(dk)

                sigma_smk = np.zeros((dm * dk, dm * dk), dtype=np.complex128)
                for ti in range(len(t_vectors)):
                    vec = np.kron(D_m[ti], D_k[ti])
                    sigma_smk += np.outer(vec, vec.conj())
                sigma_smk /= float(3 ** s)
                assert abs(np.trace(sigma_smk).real - 1.0) < TOL

                w_smk = math.comb(m, k) / math.comb(s, k)
                assert np.allclose(sigma_smk @ P_smk, w_smk * tau_smk, atol=TOL)

                # Compute D(tau || sigma) directly from eigenbases
                evals_t, evecs_t = np.linalg.eigh(0.5 * (tau_smk + tau_smk.conj().T))
                evals_s, evecs_s = np.linalg.eigh(0.5 * (sigma_smk + sigma_smk.conj().T))
                # log2(tau) - log2(sigma) evaluated on support of tau
                rel_ent = 0.0
                for idx in range(len(evals_t)):
                    lam = evals_t[idx]
                    if lam > 1e-13:
                        v = evecs_t[:, idx]
                        # overlap with eigenspace of sigma
                        overlaps = np.abs(evecs_s.conj().T @ v) ** 2
                        mask = evals_s > 1e-14
                        assert np.sum(overlaps[~mask]) < 1e-12
                        log2_sig_v = float(np.sum(overlaps[mask] * np.log2(evals_s[mask])))
                        rel_ent += lam * (math.log2(lam) - log2_sig_v)
                expected_re = math.log2(math.comb(s, k) / math.comb(m, k))
                assert abs(rel_ent - expected_re) < 1e-11
                prob_mk = math.comb(m, k) * (eta_sample ** k) * (p_sample ** (m - k))
                f_s_m += prob_mk * expected_re

            f_bound = s * (h2((1.0 - p_sample) * (m / s)) - (m / s) * h2(p_sample))
            assert f_s_m <= f_bound + 1e-12

    print("[PASS] Check 4: Finite-block (s <= 4) sector states tau_{s,m,k}, separable Dicke states sigma_{s,m,k}, exact REE, and F_s(m) <= s f_p(m/s).")


def validate_candidate(payload: Dict[str, Any]) -> Tuple[bool, str]:
    """Validate a candidate JSON claim against verified bounds for Q_2(A_p)."""
    mode = payload.get("mode")
    if mode == "rate_claim":
        p = float(payload["p"])
        rate = float(payload["rate"])
        if not (0.0 < p < 1.0):
            return False, f"Require p in (0, 1); got p={p}."
        lb = best_known_lower(p)
        ub, _ = b_sec_upper(p)
        if rate < lb - 1e-12:
            return False, f"Rejected rate {rate:.10f} at p={p}: strictly below best known achievable rate {lb:.10f}."
        if rate > ub + 1e-12:
            return False, f"Rejected rate {rate:.10f} at p={p}: strictly above B_sec(p)={ub:.10f}."
        return True, f"Consistent rate {rate:.10f} at p={p} within [{lb:.10f}, {ub:.10f}]."

    if mode == "bracket_claim":
        p = float(payload["p"])
        lo = float(payload["lower"])
        hi = float(payload["upper"])
        if not (0.0 < p < 1.0):
            return False, f"Require p in (0, 1); got p={p}."
        lb = best_known_lower(p)
        ub, _ = b_sec_upper(p)
        if lo > hi + 1e-12:
            return False, f"Invalid bracket: lower={lo:.10f} > upper={hi:.10f}."
        if lo > ub + 1e-12:
            return False, f"Invalid lower bound {lo:.10f} > B_sec({p})={ub:.10f}."
        if hi < lb - 1e-12:
            return False, f"Invalid upper bound {hi:.10f} < L_best({p})={lb:.10f}."
        return True, f"Consistent bracket [{lo:.10f}, {hi:.10f}] at p={p} (benchmark [{lb:.10f}, {ub:.10f}])."

    if mode == "probe_state_check":
        p = float(payload["p"])
        x = float(payload["x"])
        if not (0.0 <= p <= 1.0 and 0.0 <= x <= 1.0):
            return False, f"Require p, x in [0, 1]; got p={p}, x={x}."
        psi = np.array([math.sqrt(1.0 - x), 0.0, 0.0, math.sqrt(x)], dtype=np.complex128)
        rho_in = np.outer(psi, psi.conj())
        A0, A1 = kraus_ad(p)
        omega = np.zeros((4, 4), dtype=np.complex128)
        for Ak in (A0, A1):
            Ik = np.kron(np.eye(2), Ak)
            omega += Ik @ rho_in @ Ik.conj().T
        evals_RA = np.linalg.eigvalsh(0.5 * (omega + omega.conj().T))
        evals_RA = evals_RA[evals_RA > 1e-15]
        s_RA = float(-np.sum(evals_RA * np.log2(evals_RA)))
        s_R = h2(x)
        s_B = h2((1.0 - p) * x)
        ir_probe = s_R - s_RA
        ic_probe = s_B - s_RA
        f_gain = h2((1.0 - p) * x) - x * h2(p)
        bsec, _ = b_sec_upper(p)
        assert abs(ir_probe - (h2(x) - h2(p * x))) < 1e-11
        assert ir_probe <= f_gain + 1e-11 <= bsec + 1e-11
        return True, (
            f"Probe Omega_(p={p},x={x}) verified: I_c={ic_probe:.8f}, "
            f"I_r={ir_probe:.8f} <= E_R^inf={f_gain:.8f} <= B_sec={bsec:.8f}."
        )

    return False, f"Unsupported mode: {mode!r}."


def check_5_candidate_controls() -> None:
    """Check 5: Positive and negative controls for candidate validator."""
    pos_cases = [
        {"mode": "rate_claim", "p": 0.5, "rate": 0.5 * (best_known_lower(0.5) + b_sec_upper(0.5)[0])},
        {"mode": "bracket_claim", "p": 0.5, "lower": best_known_lower(0.5), "upper": b_sec_upper(0.5)[0]},
        {"mode": "probe_state_check", "p": 0.5, "x": 0.4},
    ]
    for case in pos_cases:
        ok, _ = validate_candidate(case)
        assert ok, f"Positive control failed: {case}"

    neg_cases = [
        # Unassisted quantum capacity Q(A_{0.5}) = 0 is strictly below R_RCI(0.5)
        {"mode": "rate_claim", "p": 0.5, "rate": 0.0},
        # Balanced squashing U_sq(0.5) = log2(4/3) exceeds B_sec(0.5) = log2(5/4)
        {"mode": "rate_claim", "p": 0.5, "rate": math.log2(4.0 / 3.0)},
        # Old PLOB u=1/2 evaluation 0.4108695597 also exceeds B_sec(0.5)
        {"mode": "rate_claim", "p": 0.5, "rate": 0.4108695597},
        # Inverted bracket
        {"mode": "bracket_claim", "p": 0.3, "lower": 0.5, "upper": 0.4},
        # Upper bound contradicting R_RCI
        {"mode": "bracket_claim", "p": 0.25, "lower": 0.4, "upper": 0.45},
    ]
    for case in neg_cases:
        ok, _ = validate_candidate(case)
        assert not ok, f"Negative control unexpectedly passed: {case}"

    print(
        f"[PASS] Check 5: Candidate validator positive ({len(pos_cases)}) "
        f"and negative ({len(neg_cases)}) controls verified."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_e490c9462b37a548.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate payload.")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            payload = json.load(fh)
        ok, msg = validate_candidate(payload)
        print(msg)
        return 0 if ok else 1

    t0 = time.perf_counter()
    check_1_channel_and_stinespring()
    check_2_lower_bounds_and_protocols()
    check_3_upper_bounds_and_gap()
    check_4_finite_sector_ree()
    check_5_candidate_controls()
    dt = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED in {dt:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
