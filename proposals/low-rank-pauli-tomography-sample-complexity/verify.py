#!/usr/bin/env python3
"""
Lightweight verification and calibration script for:
  QIQCOP op_df689759a5203415 — Sample complexity of low-rank tomography with Pauli measurements.

Verifies:
  1. Asymptotic sample-complexity exponent bounds c(alpha) across alpha in [0, 1],
     including exact endpoints c(0)=1, c(1)=log2(10), crossover points, and the
     2026 adaptive single-copy sharpening from Nayak-Zhou (arXiv:2609.10514, t=1).
  2. Exact N-qubit Pauli-string POVM completeness, projective orthogonality, and
     Pauli-operator trace orthogonality for N=2, 3.
  3. Exact Measurement Information Channel (MIC) spectrum L_s(Q) and uniform ensemble
     eigenvalues 3^{-w(Q)} (ADLY25), plus the exact 10^N variance identity (Yu20/ADLY25).
  4. Exact GKKT20 (arXiv:1809.11162) second-moment identity E_s E[(X^(s))^2] = 5^N D_{1/5}^{otimes N}(rho)
     and operator norm saturation <= 3^N on pure product states.
  5. Exact rank-r padding reduction tau -> tau x |0><0|^{otimes(N-m)} (Born factorization
     and partial-trace trace-distance contractivity).
  6. Negative controls (2-outcome Pauli observables vs 2^N-outcome Pauli bases,
     computational-basis indistinguishability, and invalid exponent certificate rejection).
  7. CLI `--check-json` validator for exponent-bound or rank-r ensemble certificates.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from typing import Dict, List, Sequence, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Single-qubit Pauli matrices
# ---------------------------------------------------------------------------
I2 = np.array([[1, 0], [0, 1]], dtype=np.complex128)
X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULI_1Q = {"I": I2, "X": X2, "Y": Y2, "Z": Z2}
BASIS_1Q = ("X", "Y", "Z")


def kron_all(mats: Sequence[np.ndarray]) -> np.ndarray:
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def pauli_operator(label: str) -> np.ndarray:
    return kron_all([PAULI_1Q[c] for c in label])


def pauli_weight(label: str) -> int:
    return sum(1 for c in label if c != "I")


def pauli_povm_elements(setting: str) -> List[Tuple[Tuple[int, ...], np.ndarray]]:
    """Return [(x_tuple, M^s_x)] for setting s in {X,Y,Z}^N."""
    n = len(setting)
    single_proj = {}
    for ch in BASIS_1Q:
        P = PAULI_1Q[ch]
        single_proj[ch] = {
            +1: 0.5 * (I2 + P),
            -1: 0.5 * (I2 - P),
        }
    elems = []
    for x in itertools.product((+1, -1), repeat=n):
        M = kron_all([single_proj[setting[j]][x[j]] for j in range(n)])
        elems.append((x, M))
    return elems


def trace_distance(rho: np.ndarray, sigma: np.ndarray) -> float:
    diff = 0.5 * ((rho - sigma) + (rho - sigma).conj().T)
    evals = np.linalg.eigvalsh(diff)
    return 0.5 * float(np.sum(np.abs(evals)))


def partial_trace_last(rho: np.ndarray, keep_qubits: int, total_qubits: int) -> np.ndarray:
    d_keep = 1 << keep_qubits
    d_drop = 1 << (total_qubits - keep_qubits)
    reshaped = rho.reshape(d_keep, d_drop, d_keep, d_drop)
    return np.einsum("ijkj->ik", reshaped)


# ---------------------------------------------------------------------------
# Exponent bounds for c(alpha)
# ---------------------------------------------------------------------------
LOG2_3 = math.log2(3.0)
LOG2_10 = math.log2(10.0)
ALPHA_KINK_PRE26 = 1.0 / (LOG2_10 - 1.0)     # 1 / log2(5) ~ 0.43067656
ALPHA_KINK_LOWER = 1.0 / (LOG2_10 - 2.0)     # 1 / log2(2.5) ~ 0.75647080
ALPHA_KINK_UPPER = 0.5 * (LOG2_10 - LOG2_3)  # 0.5 * log2(10/3) ~ 0.86848280


def upper_exponent(alpha: float) -> float:
    if alpha == 0.0:
        return 1.0  # GGH+26 pure-state endpoint
    return min(LOG2_3 + 2.0 * alpha, LOG2_10)


def upper_exponent_pls_only(alpha: float) -> float:
    return min(LOG2_3 + 2.0 * alpha, LOG2_10)


def lower_exponent_pre26_adaptive(alpha: float) -> float:
    return max(1.0 + alpha, alpha * LOG2_10)


def lower_exponent_current(alpha: float) -> float:
    """Applies to both nonadaptive (LN25) and adaptive (Nayak-Zhou arXiv:2609.10514, t=1)."""
    return max(1.0 + 2.0 * alpha, alpha * LOG2_10)


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------
def verify_exponent_landscape() -> None:
    print("[1/6] Exponent bounds c(alpha) for r = ceil(2^{alpha N}), alpha in [0, 1]")
    assert abs(upper_exponent(0.0) - 1.0) < 1e-12
    assert abs(lower_exponent_current(0.0) - 1.0) < 1e-12
    assert abs(upper_exponent(1.0) - LOG2_10) < 1e-12
    assert abs(lower_exponent_current(1.0) - LOG2_10) < 1e-12

    # Check PLS looseness at endpoints
    pls_0 = upper_exponent_pls_only(0.0)
    pls_1 = LOG2_3 + 2.0
    assert abs(pls_0 - LOG2_3) < 1e-12
    assert abs(pls_1 - math.log2(12.0)) < 1e-12

    # Check kinks
    assert abs((1.0 + ALPHA_KINK_PRE26) - ALPHA_KINK_PRE26 * LOG2_10) < 1e-12
    assert abs((1.0 + 2.0 * ALPHA_KINK_LOWER) - ALPHA_KINK_LOWER * LOG2_10) < 1e-12
    assert abs((LOG2_3 + 2.0 * ALPHA_KINK_UPPER) - LOG2_10) < 1e-12

    samples = [0.0, 0.25, 0.431, 0.5, 0.75, ALPHA_KINK_LOWER, 0.8, ALPHA_KINK_UPPER, 0.9, 1.0]
    print(f"  Kinks: alpha_0(pre26)={ALPHA_KINK_PRE26:.6f}, alpha_*(lower)={ALPHA_KINK_LOWER:.6f}, alpha^*(upper)={ALPHA_KINK_UPPER:.6f}")
    print("  alpha     | L_pre26  | L_cur    | U_open   | gap(cur) | base_L_cur -> base_U")
    for a in samples:
        lp = lower_exponent_pre26_adaptive(a)
        lc = lower_exponent_current(a)
        u = upper_exponent(a)
        gap = u - lc
        if 0.0 < a < 1.0:
            assert gap > 0.0, f"Expected strict positive gap at alpha={a}"
        print(f"  {a:8.5f}  | {lp:8.5f} | {lc:8.5f} | {u:8.5f} | {gap:8.5f} | {2**lc:7.4f}^N  -> {2**u:7.4f}^N")

    # Fine grid strict positivity check on (0, 1)
    grid = [i / 2000.0 for i in range(1, 2000)]
    min_gap = min(upper_exponent(a) - lower_exponent_current(a) for a in grid)
    gap_at_upper_kink = upper_exponent(ALPHA_KINK_UPPER) - lower_exponent_current(ALPHA_KINK_UPPER)
    assert min_gap > 0.0
    print(f"  Grid check (1999 interior points): strict gap > 0 everywhere; gap at alpha^* = {gap_at_upper_kink:.6f}")
    print(f"  Full-rank Pauli penalty vs general single-copy (alpha=1): (10/8)^N = 1.25^N (exponent diff = {LOG2_10 - 3.0:.6f})")
    print(f"  Sqrt-rank (alpha=0.5, r=sqrt(d)): L_cur=4^N, U=6^N (ratio 1.5^N); padding=10^(N/2)={math.sqrt(10):.4f}^N")
    print("  PASS: Exponent landscape and boundary identities verified.\n")


def verify_pauli_povm_and_mic(n_list: Sequence[int] = (2, 3)) -> None:
    print("[2/6] Pauli POVM completeness, orthogonality, MIC spectrum, and 10^N identity")
    for N in n_list:
        d = 1 << N
        all_settings = ["".join(s) for s in itertools.product(BASIS_1Q, repeat=N)]
        all_paulis = ["".join(p) for p in itertools.product(("I", "X", "Y", "Z"), repeat=N)]
        assert len(all_settings) == 3**N
        assert len(all_paulis) == 4**N

        # Verify Pauli trace orthogonality
        P_mats = {lbl: pauli_operator(lbl) for lbl in all_paulis}
        for i, lbl1 in enumerate(all_paulis):
            for lbl2 in all_paulis[i:]:
                tr_val = np.trace(P_mats[lbl1] @ P_mats[lbl2])
                expected = float(d) if lbl1 == lbl2 else 0.0
                assert abs(tr_val - expected) < 1e-12

        # Verify POVM completeness, orthogonality, and MIC eigenvalues
        avg_mic = np.zeros((d * d, d * d), dtype=np.complex128)
        for s in all_settings:
            elems = pauli_povm_elements(s)
            total = sum(M for _, M in elems)
            assert np.allclose(total, np.eye(d, dtype=np.complex128), atol=1e-12)
            for idx1, (_, M1) in enumerate(elems):
                assert abs(np.trace(M1) - 1.0) < 1e-12
                assert np.allclose(M1 @ M1, M1, atol=1e-12)
                if idx1 + 1 < len(elems):
                    assert np.allclose(M1 @ elems[idx1 + 1][1], 0.0, atol=1e-12)
            # Check L_s(Q) directly on all 4^N Pauli operators
            for q_lbl, Q in P_mats.items():
                L_Q = np.zeros((d, d), dtype=np.complex128)
                for _, M in elems:
                    L_Q += M * (np.trace(M @ Q) / np.trace(M))
                matches = all(q_lbl[j] in ("I", s[j]) for j in range(N))
                expected_Q = Q if matches else np.zeros((d, d), dtype=np.complex128)
                assert np.allclose(L_Q, expected_Q, atol=1e-12)

            # Accumulate Choi representation C_s = sum_x |M_x><M_x| / Tr(M_x)
            for _, M in elems:
                v = M.reshape(-1, 1)
                avg_mic += (v @ v.conj().T) / (3**N)

        # Verify uniform MIC eigenvalues = 3^{-w(Q)}
        ten_sum = 0.0
        for q_lbl, Q in P_mats.items():
            vQ = (Q / math.sqrt(d)).reshape(-1, 1)
            eig = float(np.real((vQ.conj().T @ avg_mic @ vQ)[0, 0]))
            w = pauli_weight(q_lbl)
            expected_eig = 3.0 ** (-w)
            assert abs(eig - expected_eig) < 1e-12
            ten_sum += 1.0 / eig

        assert abs(ten_sum - (10.0**N)) < 1e-9
        print(f"  N={N} (d={d}): {3**N} settings, {4**N} Paulis verified; sum_Q 3^w(Q) = {ten_sum:.1f} == 10^{N}")
    print("  PASS: Pauli POVM, MIC spectrum, and 10^N variance identity verified.\n")


def verify_gkkt20_second_moment(n_list: Sequence[int] = (2, 3)) -> None:
    print("[3/6] GKKT20 second-moment identity E_s E[(X^(s))^2] = 5^N D_{1/5}^{otimes N}(rho)")
    rng = np.random.default_rng(20261218)
    single_proj = {
        ch: {+1: 0.5 * (I2 + PAULI_1Q[ch]), -1: 0.5 * (I2 - PAULI_1Q[ch])}
        for ch in BASIS_1Q
    }

    def D_p_1q(mat: np.ndarray, p: float) -> np.ndarray:
        return p * mat + (1.0 - p) * (np.trace(mat) / 2.0) * I2

    for N in n_list:
        d = 1 << N
        # Random mixed state
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        rho = A @ A.conj().T
        rho /= np.trace(rho)

        # Pure product state |0><0|^{\otimes N}
        ket0 = np.zeros((d, 1), dtype=np.complex128)
        ket0[0, 0] = 1.0
        rho_prod = ket0 @ ket0.conj().T

        all_settings = ["".join(s) for s in itertools.product(BASIS_1Q, repeat=N)]
        for label, state in [("random_mixed", rho), ("product_pure", rho_prod)]:
            mean_est = np.zeros((d, d), dtype=np.complex128)
            sec_moment_sum = np.zeros((d, d), dtype=np.complex128)
            for s in all_settings:
                for x in itertools.product((+1, -1), repeat=N):
                    M = kron_all([single_proj[s[j]][x[j]] for j in range(N)])
                    X_sx = kron_all([3.0 * single_proj[s[j]][x[j]] - I2 for j in range(N)])
                    prob = float(np.real(np.trace(M @ state)))
                    mean_est += (prob / (3**N)) * X_sx
                    sec_moment_sum += (prob / (3**N)) * (X_sx @ X_sx)

            assert np.allclose(mean_est, state, atol=1e-12), "Estimator not unbiased!"

            # Exact theoretical 5^N D_{1/5}^{\otimes N}(state) = sum_{S subset [N]} 2^{|S|} Tr_S(state) x I_S
            # Equivalently in Pauli expansion: state = (1/2^N) sum_Q alpha_Q Q => 5^N D_{1/5}^{otimes N}(Q) = 5^{N - w(Q)} Q
            rhs = np.zeros((d, d), dtype=np.complex128)
            for q_lbl in itertools.product(("I", "X", "Y", "Z"), repeat=N):
                Q = kron_all([PAULI_1Q[c] for c in q_lbl])
                w = sum(1 for c in q_lbl if c != "I")
                alpha_Q = np.trace(state @ Q) / d
                rhs += alpha_Q * (5.0 ** (N - w)) * Q

            assert np.allclose(sec_moment_sum, rhs, atol=1e-11)
            op_norm = float(np.linalg.norm(sec_moment_sum, ord=2))
            if label == "product_pure":
                assert abs(op_norm - (3.0**N)) < 1e-11
            else:
                assert op_norm <= 3.0**N + 1e-11
            print(f"  N={N} ({label}): ||E_s E[(X^s)^2]||_op = {op_norm:.6f} <= 3^{N} = {3**N}")
    print("  PASS: GKKT20 unbiasedness and 3^N variance bound verified.\n")


def verify_padding_reduction() -> None:
    print("[4/6] Rank-r padding reduction tau -> tau x |0><0|^{otimes(N-m)} (N=3, r=4, m=2)")
    rng = np.random.default_rng(77)
    N, r = 3, 4
    m = int(math.floor(math.log2(r)))
    assert m == 2 and (1 << m) <= r
    dm = 1 << m
    A = rng.normal(size=(dm, dm)) + 1j * rng.normal(size=(dm, dm))
    tau = A @ A.conj().T
    tau /= np.trace(tau)
    pad = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)  # |0><0|
    rho_emb = np.kron(tau, pad)
    rank_emb = int(np.sum(np.linalg.eigvalsh(rho_emb) > 1e-12))
    assert rank_emb <= r

    # Check Born distribution factorization across all 3^N settings
    max_prob_err = 0.0
    for s in itertools.product(BASIS_1Q, repeat=N):
        s_str = "".join(s)
        tau_elems = dict(pauli_povm_elements(s_str[:m]))
        for x, M in pauli_povm_elements(s_str):
            p_emb = float(np.real(np.trace(M @ rho_emb)))
            p_tau = float(np.real(np.trace(tau_elems[x[:m]] @ tau)))
            if s_str[m] == "Z":
                p_pad = 1.0 if x[m] == +1 else 0.0
            else:
                p_pad = 0.5
            max_prob_err = max(max_prob_err, abs(p_emb - p_tau * p_pad))
    assert max_prob_err < 1e-13

    # Check trace-distance contractivity under partial trace on random candidate rho_hat
    B = rng.normal(size=(1 << N, 1 << N)) + 1j * rng.normal(size=(1 << N, 1 << N))
    rho_hat = B @ B.conj().T
    rho_hat /= np.trace(rho_hat)
    tau_hat = partial_trace_last(rho_hat, m, N)
    td_full = trace_distance(rho_hat, rho_emb)
    td_red = trace_distance(tau_hat, tau)
    assert td_red <= td_full + 1e-12
    print(f"  Max Born factorization error = {max_prob_err:.2e}; trace distance {td_red:.6f} <= {td_full:.6f}")
    print("  PASS: Padding simulation & contractivity verified.\n")


def verify_negative_controls() -> None:
    print("[5/6] Negative controls (2-outcome Pauli observables & Z-basis blind states)")
    N = 3
    d = 1 << N
    # Control A: 2-outcome Pauli observable P vs 2^N-outcome Pauli basis s
    # Compute MIC trace on trace-0 normalized Pauli operators:
    # For 2-outcome { (I+P)/2, (I-P)/2 }, Tr[M_+ Q] = (d/2) delta_{P,Q}, Tr[M_+]=d/2 => Choi_P has trace 1 on P and 0 on all other non-I Paulis.
    # For 2^N-outcome Pauli basis s, Choi_s has trace 2^N - 1 on non-I Paulis!
    Q_list = ["".join(q) for q in itertools.product(("I", "X", "Y", "Z"), repeat=N) if any(c != "I" for c in q)]
    P_obs = pauli_operator("XXX")
    M_plus = 0.5 * (np.eye(d) + P_obs)
    M_minus = 0.5 * (np.eye(d) - P_obs)
    trace_2out = 0.0
    for q_lbl in Q_list:
        V = pauli_operator(q_lbl) / math.sqrt(d)
        L_V = M_plus * (np.trace(M_plus @ V) / np.trace(M_plus)) + M_minus * (np.trace(M_minus @ V) / np.trace(M_minus))
        trace_2out += float(np.real(np.trace(V.conj().T @ L_V)))
    trace_basis = 0.0
    elems_xxx = pauli_povm_elements("XXX")
    for q_lbl in Q_list:
        V = pauli_operator(q_lbl) / math.sqrt(d)
        L_V = sum(M * np.trace(M @ V) for _, M in elems_xxx)
        trace_basis += float(np.real(np.trace(V.conj().T @ L_V)))
    assert abs(trace_2out - 1.0) < 1e-12
    assert abs(trace_basis - (2**N - 1)) < 1e-12

    # Control B: Computational-basis blind pair rho0 = I/d vs rho1 = |+><+|^{otimes N}
    rho0 = np.eye(d, dtype=np.complex128) / d
    ket_plus = np.ones((d, 1), dtype=np.complex128) / math.sqrt(d)
    rho1 = ket_plus @ ket_plus.conj().T
    elems_zzz = pauli_povm_elements("Z" * N)
    p0 = [float(np.real(np.trace(M @ rho0))) for _, M in elems_zzz]
    p1 = [float(np.real(np.trace(M @ rho1))) for _, M in elems_zzz]
    tv_zzz = 0.5 * sum(abs(a - b) for a, b in zip(p0, p1))
    td_true = trace_distance(rho0, rho1)
    assert tv_zzz < 1e-14 and abs(td_true - (1.0 - 1.0 / d)) < 1e-12

    # Control C: Reject bogus exponent below Nayak-Zhou adaptive bound
    bogus = {"mode": "exponent_bounds", "model": "adaptive", "alpha": 0.5, "lower": 1.5, "upper": 1.8}
    ok, msg = check_certificate_dict(bogus)
    assert not ok
    print(f"  2-outcome MIC trace = {trace_2out:.1f} vs {2**N}-outcome Pauli-basis MIC trace = {trace_basis:.1f}")
    print(f"  Z-basis TV(I/d, |+>^N) = {tv_zzz:.1e} while trace distance = {td_true:.6f}")
    print(f"  Invalid certificate check rejected as expected: {msg}")
    print("  PASS: All negative controls passed.\n")


# ---------------------------------------------------------------------------
# Certificate checker (--check-json)
# ---------------------------------------------------------------------------
def check_certificate_dict(data: Dict) -> Tuple[bool, str]:
    mode = data.get("mode")
    if mode == "exponent_bounds":
        model = data.get("model")
        if model not in ("adaptive", "nonadaptive"):
            return False, "model must be 'adaptive' or 'nonadaptive'"
        alpha = float(data["alpha"])
        lo = float(data["lower"])
        hi = float(data["upper"])
        if not (0.0 <= alpha <= 1.0):
            return False, f"alpha={alpha} out of [0, 1]"
        if lo > hi + 1e-12:
            return False, f"inconsistent bounds: lower {lo} > upper {hi}"
        known_lo = lower_exponent_current(alpha)
        known_hi = upper_exponent(alpha)
        if hi < known_lo - 1e-12:
            return False, f"claimed upper {hi} violates rigorous lower bound {known_lo:.6f} (LN25 / Nayak-Zhou 2026)"
        if lo > known_hi + 1e-12:
            return False, f"claimed lower {lo} exceeds rigorous upper bound {known_hi:.6f} (GKKT20 / ADLY25)"
        return True, (
            f"Valid exponent certificate at alpha={alpha:.4f} ({model}): "
            f"[{lo:.6f}, {hi:.6f}] consistent with known [{known_lo:.6f}, {known_hi:.6f}]"
        )

    if mode == "rank_r_ensemble":
        N = int(data["N"])
        r = int(data["r"])
        if not (1 <= N <= 4):
            return False, "ensemble checker supports 1 <= N <= 4"
        d = 1 << N
        if not (1 <= r <= d):
            return False, f"rank r={r} must satisfy 1 <= r <= 2^N={d}"
        states_raw = data.get("states", [])
        if len(states_raw) < 2:
            return False, "ensemble must contain at least 2 states"
        states = []
        for idx, mat in enumerate(states_raw):
            arr = np.array(mat, dtype=np.complex128)
            if isinstance(mat[0][0], dict):
                # Optional {"re": ..., "im": ...}
                arr = np.array([[c["re"] + 1j * c["im"] for c in row] for row in mat], dtype=np.complex128)
            if arr.shape != (d, d):
                return False, f"state {idx} shape {arr.shape} != ({d},{d})"
            if not np.allclose(arr, arr.conj().T, atol=1e-9):
                return False, f"state {idx} is not Hermitian"
            evals = np.linalg.eigvalsh(arr)
            if np.min(evals) < -1e-9:
                return False, f"state {idx} is not PSD (min eig {np.min(evals):.3e})"
            if abs(float(np.sum(evals)) - 1.0) > 1e-8:
                return False, f"state {idx} does not have unit trace"
            rank = int(np.sum(evals > 1e-8))
            if rank > r:
                return False, f"state {idx} has rank {rank} > {r}"
            states.append(arr)
        min_td = min(
            trace_distance(states[i], states[j])
            for i in range(len(states))
            for j in range(i + 1, len(states))
        )
        return True, f"Valid rank-<={r} ensemble of {len(states)} states on {N} qubits; min pairwise trace distance = {min_td:.6f}"

    return False, f"unknown mode: {mode!r}"


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify QIQCOP op_df689759a5203415 bounds and Pauli tomography identities.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to a JSON certificate to validate.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ok, msg = check_certificate_dict(data)
        print(msg)
        return 0 if ok else 1

    verify_exponent_landscape()
    verify_pauli_povm_and_mic(n_list=(2, 3))
    verify_gkkt20_second_moment(n_list=(2, 3))
    verify_padding_reduction()
    verify_negative_controls()

    # [6/6] Valid certificate self-test
    print("[6/6] Valid certificate self-test")
    ok1, msg1 = check_certificate_dict({
        "mode": "exponent_bounds",
        "model": "adaptive",
        "alpha": 0.5,
        "lower": 2.0,
        "upper": math.log2(6.0),
    })
    assert ok1, msg1
    print(f"  {msg1}")

    dt = time.perf_counter() - t0
    print(f"  PASS: Certificate checker verified. Total runtime: {dt:.3f}s")
    assert dt < 2.0, f"Runtime {dt:.3f}s exceeded 2s budget"
    return 0


if __name__ == "__main__":
    sys.exit(main())
