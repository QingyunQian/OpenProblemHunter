#!/usr/bin/env python3
"""Independent calibration and verification suite for finite-copy entanglement purification
of two-qubit Werner states under bilocal Clifford protocols, LOCC, and PPT operations.

Verifies:
1. Exact rational evaluation (over all 4^n Pauli error patterns) of canonical one-round
   bilocal Clifford (stabilizer) distillation protocols on Werner states rho_W(F0)^{otimes n}:
   - BBPSSW / DEJMPS 2 -> 1 (F0 = 9/10);
   - [[4, 2, 2]] error-detection 4 -> 2 (F0 = 9/10);
   - [[5, 1, 3]] perfect code 5 -> 1 (both deterministic error-correction p=1 and
     postselected trivial-syndrome error-detection at F0 = 9/10);
   - Two-round iterated 4 -> 1 DEJMPS protocol tree at F0 = 9/10.
2. Numerical Rains (2001) / Fang-Wang-Tomamichel-Duan (2019) PPT linear program upper bounds
   for both deterministic fidelity and probabilistic acceptance probability p^*_PPT(n -> k; F0, F_tar),
   checking Krawtchouk partial-transpose identities (T * 1 = 1, n=1 tightness) and
   quantifying the numerical PPT vs bilocal-Clifford gap at:
   - (n=2, k=1, F0=0.9),
   - (n=6, k=1, F0=0.9, F_tar=0.99),
   - (n=12, k=2, F0=0.9, F_tar=0.99),
   - (n=14, k=2, F0=0.9, F_tar=0.999) (live QArena purify benchmark).
"""

from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog


def symplectic_commute(p1: tuple[int, ...], p2: tuple[int, ...]) -> int:
    """Return 0 if n-qubit Paulis p1, p2 commute, 1 if they anticommute.
    Encoding: 0=I, 1=X, 2=Y, 3=Z."""
    anti = 0
    for a, b in zip(p1, p2):
        if a != 0 and b != 0 and a != b:
            anti ^= 1
    return anti


def evaluate_stabilizer_distillation(
    n: int,
    stabilizers: list[tuple[int, ...]],
    logicals: list[tuple[int, ...]],
    f0: Fraction,
    label: str,
) -> tuple[Fraction, Fraction, Fraction]:
    """Exact evaluation of a one-round bilocal Clifford stabilizer distillation protocol
    on rho_W(f0)^{otimes n} (each Pauli I has prob f0, each of X, Y, Z has prob (1-f0)/3).

    Returns:
      (p_triv, f_triv, f_det_ml):
        - p_triv: acceptance probability of the trivial syndrome (0,...,0),
        - f_triv: conditional joint fidelity with |Phi^+>^{otimes k} on trivial syndrome,
        - f_det_ml: deterministic (p=1) maximum-likelihood decoding fidelity across all syndromes.
    """
    p_i = f0
    p_err = (Fraction(1) - f0) / 3
    probs_1q = (p_i, p_err, p_err, p_err)

    # Group all 4^n Pauli strings by (syndrome, logical_coset)
    # Wait: an error E is a stabilizer iff it commutes with ALL stabilizers AND ALL logicals!
    # More generally, two errors in the same syndrome produce the same logical error iff they
    # have the same commutation vector with all 2k logical operators (X_1..X_k, Z_1..Z_k).
    syn_log_probs: dict[tuple[int, ...], dict[tuple[int, ...], Fraction]] = {}
    for err in itertools.product((0, 1, 2, 3), repeat=n):
        pr = Fraction(1)
        for q in err:
            pr *= probs_1q[q]
        syn = tuple(symplectic_commute(err, s) for s in stabilizers)
        log = tuple(symplectic_commute(err, l) for l in logicals)
        bucket = syn_log_probs.setdefault(syn, {})
        bucket[log] = bucket.get(log, Fraction(0)) + pr

    zero_syn = (0,) * len(stabilizers)
    zero_log = (0,) * len(logicals)
    p_triv = sum(syn_log_probs[zero_syn].values(), Fraction(0))
    f_triv = syn_log_probs[zero_syn].get(zero_log, Fraction(0)) / p_triv
    # Deterministic ML decoding: for each syndrome, apply Pauli correction matching max-prob logical coset
    f_det_ml = sum(max(bucket.values()) for bucket in syn_log_probs.values())
    total_p = sum(sum(bucket.values(), Fraction(0)) for bucket in syn_log_probs.values())
    assert total_p == Fraction(1)
    print(f"[PASS] {label} (F0={f0}): trivial-syn p={p_triv} ({float(p_triv):.6f}), F={f_triv} ({float(f_triv):.6f}); det ML F={f_det_ml} ({float(f_det_ml):.6f})")
    return p_triv, f_triv, f_det_ml


def krawtchouk_pt_matrix(n: int) -> np.ndarray:
    """Exact partial-transpose transfer matrix T_{s, j} on n copies of two-qubit Werner/isotropic
    operators X = sum_j x_j P_j -> X^{T_B} = sum_s (T x)_s Q_s, where P_j sums strings with j
    copies of |Phi+><Phi+| and (n-j) of (I - |Phi+><Phi+|), and Q_s sums strings with s copies
    of Pi_sym and (n-s) of Pi_anti (Rains 2001, IEEE TIT 47, 2921)."""
    T = np.zeros((n + 1, n + 1), dtype=float)
    denom = float(1 << n)
    for s in range(n + 1):
        for j in range(n + 1):
            val = 0.0
            for r in range(max(0, j - (n - s)), min(j, s) + 1):
                val += math.comb(s, r) * math.comb(n - s, j - r) * ((-1) ** (j - r)) * (3 ** (n - s - j + r))
            T[s, j] = val / denom
    assert np.allclose(T @ np.ones(n + 1), np.ones(n + 1), atol=1e-12), "Identity PT check failed"
    return T


def ppt_max_deterministic_fidelity(n: int, k: int, f0: float) -> float:
    """Numerical Rains (2001) / FWTD (2019) deterministic (p=1) PPT maximum joint fidelity."""
    K = 1 << k
    T = krawtchouk_pt_matrix(n)
    w = np.array([math.comb(n, j) * (f0 ** j) * ((1.0 - f0) ** (n - j)) for j in range(n + 1)])
    A_ub = np.vstack([T, -T])
    b_ub = np.concatenate([np.ones(n + 1) / K, np.ones(n + 1) / K])
    res = linprog(-w, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success, res.message
    return float(-res.fun)


def ppt_max_acceptance_prob(n: int, k: int, f0: float, f_tar: float) -> float:
    """Numerical probabilistic PPT LP upper bound on acceptance probability p^*_PPT(n -> k; f0, f_tar).
    Failure requires T(m+r)<=1.\n    Variables m_0..m_n, r_0..r_n >= 0 with m_j + r_j <= 1:
      maximize  sum_j w_j (m_j + r_j)
      s.t.      sum_j w_j ((1 - f_tar) m_j - f_tar r_j) >= 0,
                (K + 1)(T m)_s + (T r)_s >= 0,
               -(K - 1)(T m)_s + (T r)_s >= 0   (K = 2^k).
    """
    K = 1 << k
    T = krawtchouk_pt_matrix(n)
    w = np.array([math.comb(n, j) * (f0 ** j) * ((1.0 - f0) ** (n - j)) for j in range(n + 1)])
    c = np.concatenate([-w, -w])
    A_ub = []
    b_ub = []
    for j in range(n + 1):
        row = np.zeros(2 * (n + 1))
        row[j] = 1.0
        row[n + 1 + j] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    A_ub.append(np.concatenate([-(1.0 - f_tar) * w, f_tar * w]))
    b_ub.append(0.0)
    for s in range(n + 1):
        # The PPT failure effect I - (M+R)^Gamma must also be positive.
        A_ub.append(np.concatenate([T[s], T[s]]))
        b_ub.append(1.0)
        A_ub.append(np.concatenate([-(K + 1) * T[s], -T[s]]))
        b_ub.append(0.0)
        A_ub.append(np.concatenate([(K - 1) * T[s], -T[s]]))
        b_ub.append(0.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=(0.0, 1.0), method="highs")
    assert res.success, res.message
    return float(-res.fun)


def main() -> None:
    t0 = time.perf_counter()
    print("=== Calibration Suite: Finite-Copy Werner Entanglement Purification ===")
    f0 = Fraction(9, 10)

    # 1. Exact 1-round bilocal Clifford protocols at F0 = 9/10
    # (a) BBPSSW / DEJMPS 2 -> 1: stabilizer ZZ, logicals XX, ZI
    p2, f2, f2_det = evaluate_stabilizer_distillation(
        2, [(3, 3)], [(1, 1), (3, 0)], f0, "BBPSSW 2->1"
    )
    exp_p2 = f0 * f0 + 2 * f0 * (1 - f0) / 3 + 5 * ((1 - f0) / 3) ** 2
    exp_f2 = (f0 * f0 + ((1 - f0) / 3) ** 2) / exp_p2
    assert p2 == exp_p2 and f2 == exp_f2 and f2_det == Fraction(379, 450) < f0

    # (b) [[4, 2, 2]] code 4 -> 2: stabilizers XXXX, ZZZZ; logicals XX11, ZZ11, 1XX1, 1ZZ1 -> check commutation!
    # Pair 1: X1=XXII (1,1,0,0), Z1=ZIZI (3,0,3,0) -> anticommute!
    # Pair 2: X2=IXIX (0,1,0,1), Z2=IIZZ (0,0,3,3) -> anticommute, commute with pair 1!
    p4, f4, _ = evaluate_stabilizer_distillation(
        4,
        [(1, 1, 1, 1), (3, 3, 3, 3)],
        [(1, 1, 0, 0), (3, 0, 3, 0), (0, 1, 0, 1), (0, 0, 3, 3)],
        f0,
        "[[4,2,2]] 4->2",
    )
    assert f4 > f0 * f0

    # (c) [[5, 1, 3]] perfect code 5 -> 1: cyclic stabilizers XZZXI, IXZZX, XIXZZ, ZXIXZ; logicals XXXXX, ZZZZZ
    p5, f5, f5_det = evaluate_stabilizer_distillation(
        5,
        [(1, 3, 3, 1, 0), (0, 1, 3, 3, 1), (1, 0, 1, 3, 3), (3, 1, 0, 1, 3)],
        [(1, 1, 1, 1, 1), (3, 3, 3, 3, 3)],
        f0,
        "[[5,1,3]] 5->1",
    )
    # Degenerate ML decoding of [[5,1,3]] corrects all weight<=1 errors PLUS stabilizer-equivalent higher-weight errors:
    assert f5_det > f0**5 + 5 * (f0**4) * (1 - f0)
    assert f5_det == Fraction(155333, 168750)
    assert f5 == Fraction(12456, 12475) and f5 > Fraction(998, 1000)

    # (d) Two-round DEJMPS 4 -> 1 (non-twirled Bell-diagonal state after round 1!)
    # Round 1 on 2 copies of Werner(9/10) with CNOT + Hadamard/S rotation (DEJMPS):
    # Input weights (a, b, c, d) = (27/30, 1/30, 1/30, 1/30) for (Phi+, Psi-, Psi+, Phi-)
    # After 1 round of DEJMPS: p1 = (a+d)^2 + (b+c)^2? Wait: standard DEJMPS formula:
    #   a' = (a^2 + b^2)/p, b' = 2cd/p, c' = (c^2 + d^2)/p, d' = 2ab/p with p = (a+b)^2 + (c+d)^2
    # Wait: for Werner (a=9/10, b=c=d=1/30), (a+b)^2 + (c+d)^2 = (28/30)^2 + (2/30)^2 = 788/900 = 197/225 = exp_p2!
    a = f0
    b = c = d = (Fraction(1) - f0) / 3
    p_r1 = (a + b) ** 2 + (c + d) ** 2
    assert p_r1 == exp_p2
    a1, b1, c1, d1 = (a * a + b * b) / p_r1, (2 * c * d) / p_r1, (c * c + d * d) / p_r1, (2 * a * b) / p_r1
    # Round 2 DEJMPS on two surviving copies (note c1 <-> d1 swap / permutation maximizes fidelity: pair a1 with b1!)
    # Optimal permutation pairs largest error d1 with smallest b1 or pairs a1 with smallest b1:
    # Standard DEJMPS pairs (a1, b1) so new F = (a1^2 + b1^2)/((a1+b1)^2 + (c1+d1)^2)
    p_r2 = (a1 + b1) ** 2 + (c1 + d1) ** 2
    f_r2 = (a1 * a1 + b1 * b1) / p_r2
    p_tot_4to1 = p_r1 * p_r1 * p_r2
    print(f"[PASS] Two-round DEJMPS 4->1 (F0=9/10): p_acc={float(p_tot_4to1):.6f}, F_out={float(f_r2):.6f}")
    assert f_r2 > Fraction(98, 100)

    # 2. Numerical Rains / FWTD PPT LP bounds
    print("\n=== Numerical Rains / FWTD PPT LP Upper Bounds (F0 = 0.9) ===")
    det_checks = [(1, 1), (2, 1), (3, 1), (6, 1), (12, 2), (14, 2)]
    for n, k in det_checks:
        f_det = ppt_max_deterministic_fidelity(n, k, 0.9)
        if n <= 2:
            assert abs(f_det - 0.9) < 1e-9, f"Expected F_det=0.9 for n={n}, got {f_det}"
        print(f"  Deterministic PPT max fidelity ({n:2d} -> {k}, F0=0.9): {f_det:.8f}")

    # Probabilistic PPT upper bounds vs live QArena purify records
    print("\n=== Probabilistic PPT LP Upper Bounds vs Bilocal-Clifford Records (F0 = 0.9) ===")
    p_ppt_2to1 = ppt_max_acceptance_prob(2, 1, 0.9, float(exp_f2))
    assert p_ppt_2to1 > float(exp_p2)
    print(f"  2->1 (F_tar=BBPSSW={float(exp_f2):.6f}): BBPSSW={float(exp_p2):.6f} < PPT_LP={p_ppt_2to1:.10f}")

    qa_cases = [
        ("bp-6to1-f90",       6,  1, 0.9, 0.99,  0.773258),
        ("bp-12to2-f90",      12, 2, 0.9, 0.99,  0.717142),
        ("bp-14to2-f90-t999", 14, 2, 0.9, 0.999, 0.687421),
    ]
    for name, n, k, fin, ftar, qa_rec in qa_cases:
        p_ppt = ppt_max_acceptance_prob(n, k, fin, ftar)
        assert 0 <= p_ppt <= 1.0 + 1e-9
        print(f"  {name:18s} ({n:2d}->{k}, F>={ftar}): reported={qa_rec:.6f}, PPT_LP={p_ppt:.10f} (gap={p_ppt - qa_rec:.6f})")

    # Verify strict PPT non-determinism at (14->2, 0.9, 0.999)
    p_ppt_14 = ppt_max_acceptance_prob(14, 2, 0.9, 0.999)
    assert abs(p_ppt_14 - .9986614141)<1e-7
    assert abs(p_ppt_2to1 - .9069053708)<1e-7

    acc = Fraction(197,225)
    joint = Fraction(9,10)**2+Fraction(1,30)**2
    target = Fraction(91,100)
    mix = (target-f0)/((joint-target*acc)+(target-f0))
    p = mix*acc+(1-mix)
    assert p == Fraction(130,137)
    print('randomized BBPSSW and discard-one mixture at .91',mix,p)
    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
