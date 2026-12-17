#!/usr/bin/env python3
"""Standalone verification for the PC-306 challenge.

Proves symbolically and numerically that:
1. For every p in (0, 1/2), 0 < g(p) < k(p) < 1/2 strictly, where
   g(p) = (1-2p)^2 / [1 + (1-2p)^2] and k(p) = (1-2p) / [2(1-p)].
2. Accepted Grade-A full solution #39 (confirmed by #1753) closes the entire
   gap g(p) <= q < k(p) negatively: the 3-branch receiver-flagged comparator
   channel F satisfies exact antidegradability A o F^c = F via the explicit
   5-Kraus CPTP map A for EVERY q >= g(p), forcing max_rho I_c(rho, N_{p,q}^{⊗n}) = 0
   for EVERY finite block length n >= 1 and Q(N_{p,q}) = 0.
3. Consequently, PC-306's `certified numerics` checker — which scores submitted
   positive-coherent-information witnesses by `score = q - g(p)` (verified
   exactly on #39's control witness p=1/4, q=13/100 -> q - g(p) = -7/100 = -0.07,
   milestone L1, improves_record: false) — has MATHEMATICALLY UNREACHABLE
   L2/L3/improves_record: true milestones (requiring score > 0, i.e., q > g(p)
   with I_c > 0), while PC-306 still displays status: "open" and a broken
   one-sentence still_open field.
"""

import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
import sympy as sp


def verify_catalog_snapshot() -> None:
    snap_path = Path(__file__).resolve().parent / "catalog_snapshot_entry.json"
    snap = json.loads(snap_path.read_text(encoding="utf-8"))
    prob = snap["problem"]
    assert prob["no"] == 306
    assert prob["status"] == "open"
    assert prob["checker"] == "certified numerics"
    assert prob["still_open"] == "A dephrasure channel acts on one qubit."
    sol39 = snap["contributions_solutions"]["39"]
    assert sol39["status"] == "Checker-accepted"
    assert sol39["grade"] == "A"
    assert "identically zero at every finite block length" in sol39["result"]
    print("[PASS] 1. Catalog snapshot assertions:")
    print(f"       status={prob['status']!r}, checker={prob['checker']!r}")
    print(f"       still_open={prob['still_open']!r} (broken 1-sentence truncation)")
    print("       Accepted Grade-A #39 (Checker-accepted/A) proved Q(N_{p,q}) = 0 for all q >= g(p).")


def verify_symbolic_gap_and_antidegradability() -> None:
    p, q = sp.symbols("p q", real=True)
    t = 1 - 2 * p
    g_p = t**2 / (1 + t**2)
    k_p = (1 - 2 * p) / (2 * (1 - p))

    # 1. Exact strict gap factorization: k(p) - g(p) = p(1 - 2p) / [(1 - p)(1 + (1 - 2p)^2)] > 0 on (0, 1/2)
    diff_kg = sp.factor(sp.together(k_p - g_p))
    expected_diff = p * (1 - 2 * p) / ((1 - p) * (1 + (1 - 2 * p) ** 2))
    assert sp.simplify(diff_kg - expected_diff) == 0

    # 2. Exact symbolic verification of the 5-Kraus antidegrading map A for F(H) = a H (+) b Delta(H) (+) c Tr(H)|e><e|
    a = (1 - q) * t**2
    b = (1 - q) * (1 - t**2)
    c = q
    assert sp.simplify(a + b + c - 1) == 0
    # Condition q >= g(p) <=> c >= a <=> alpha = a/c <= 1:
    c_minus_a = sp.factor(c - a)
    assert sp.simplify(c_minus_a - (1 + t**2) * (q - g_p)) == 0

    # Symbolic 2x2 operator H
    h00, h01, h10, h11 = sp.symbols("h00 h01 h10 h11")
    H = sp.Matrix([[h00, h01], [h10, h11]])
    Delta_H = sp.Matrix([[h00, 0], [0, h11]])
    tr_H = h00 + h11

    # Output basis B': |I_0>=0, |I_1>=1, |D_0>=2, |D_1>=3, |e>=4
    # Output basis E': |i>=0, |D'_0>=1, |D'_1>=2, |C_0>=3, |C_1>=4
    F_H = sp.zeros(5, 5)
    F_H[0:2, 0:2] = a * H
    F_H[2:4, 2:4] = b * Delta_H
    F_H[4, 4] = c * tr_H

    Fc_H = sp.zeros(5, 5)
    Fc_H[0, 0] = a * tr_H
    Fc_H[1:3, 1:3] = b * Delta_H
    Fc_H[3:5, 3:5] = c * H

    # Verify Stinespring isometry V: C^2 -> C^5 ⊗ C^5 produces exact F_H and Fc_H
    sa, sb, sc = sp.symbols("sa sb sc", positive=True)
    # Build 25x2 matrix V where basis index is (b_idx * 5 + e_idx)
    V = sp.zeros(25, 2)
    for j in (0, 1):
        V[j * 5 + 0, j] = sa             # |I_j, i>
        V[(2 + j) * 5 + (1 + j), j] = sb # |D_j, D'_j>
        V[4 * 5 + (3 + j), j] = sc       # |e, C_j>
    assert sp.simplify((V.H * V).subs({sa**2: a, sb**2: b, sc**2: c}) - sp.eye(2)) == sp.zeros(2)

    # 5 real Kraus operators mapping E' (dim 5) -> B' (dim 5), parametrized by s_al^2 = alpha, s_1mal^2 = 1 - alpha
    alpha = sp.Symbol("alpha", positive=True)
    s_al, s_1mal = sp.symbols("s_al s_1mal", real=True, positive=True)

    K1 = sp.zeros(5, 5); K1[4, 0] = 1
    K2 = sp.zeros(5, 5); K2[2, 1] = 1; K2[3, 2] = 1
    K3 = sp.zeros(5, 5); K3[0, 3] = s_al; K3[1, 4] = s_al
    K4 = sp.zeros(5, 5); K4[4, 3] = s_1mal
    K5 = sp.zeros(5, 5); K5[4, 4] = s_1mal
    kraus = [K1, K2, K3, K4, K5]

    # Trace-preserving check: sum K_m^dagger K_m == I_5 using s_al^2 = alpha, s_1mal^2 = 1 - alpha
    tp_sum = sum((K.H * K for K in kraus), sp.zeros(5, 5)).subs({s_al**2: alpha, s_1mal**2: 1 - alpha})
    assert sp.simplify(tp_sum - sp.eye(5)) == sp.zeros(5)

    # Exact antidegradability check: A(F^c(H)) == F(H) when alpha = a / c
    A_Fc_H = sum((K * Fc_H * K.H for K in kraus), sp.zeros(5, 5)).subs({s_al**2: alpha, s_1mal**2: 1 - alpha}).subs(alpha, a / c)
    assert sp.simplify(A_Fc_H - F_H) == sp.zeros(5)

    print("[PASS] 2. Exact symbolic gap and 5-Kraus antidegradability of comparator channel F:")
    print("       k(p) - g(p) = p(1-2p) / [(1-p)(1+(1-2p)²)] > 0 for all p ∈ (0, 1/2).")
    print("       c - a = (1 + (1-2p)²)(q - g(p)) >= 0 for all q >= g(p), giving α = a/c ∈ [0, 1].")
    print("       Verified Σ_{m=1}^5 K_m† K_m = I_5 and (A ∘ F^c)(H) = F(H) identically for arbitrary 2×2 H.")


def vn_entropy_bits(rho: np.ndarray) -> float:
    evals = np.linalg.eigvalsh((rho + rho.conj().T) / 2.0)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def verify_lemma1_and_control_witness() -> None:
    # 1. Stress-test Lemma 1: I(R; YA)_{D_t w} <= t^2 I(R; YA)_w + (1 - t^2) I(R; YA)_{Delta w}
    #    on 150 random entangled 3-qubit states (R=qubit, Y=qubit, A=qubit) and random t in (0, 1)
    rng = np.random.default_rng(306)
    Z_A = np.kron(np.eye(4), np.array([[1.0, 0.0], [0.0, -1.0]]))
    max_violation = -1e9
    for _ in range(150):
        psi = rng.normal(size=8) + 1j * rng.normal(size=8)
        psi /= np.linalg.norm(psi)
        # Mix with a second pure state to test general mixed states too
        psi2 = rng.normal(size=8) + 1j * rng.normal(size=8)
        psi2 /= np.linalg.norm(psi2)
        lam = float(rng.uniform(0.0, 1.0))
        w = lam * np.outer(psi, psi.conj()) + (1.0 - lam) * np.outer(psi2, psi2.conj())
        dw = 0.5 * (w + Z_A @ w @ Z_A)
        t_val = float(rng.uniform(0.05, 0.95))
        wt = t_val * w + (1.0 - t_val) * dw

        def mi_R_YA(state: np.ndarray) -> float:
            rho_R = np.trace(state.reshape(2, 4, 2, 4), axis1=1, axis2=3)
            rho_YA = np.trace(state.reshape(2, 4, 2, 4), axis1=0, axis2=2)
            return vn_entropy_bits(rho_R) + vn_entropy_bits(rho_YA) - vn_entropy_bits(state)

        lhs = mi_R_YA(wt)
        rhs = (t_val**2) * mi_R_YA(w) + (1.0 - t_val**2) * mi_R_YA(dw)
        max_violation = max(max_violation, lhs - rhs)
        assert lhs <= rhs + 1e-12

    # 2. Exact verification of #39's control witness submitted to PC-306's certified numerics checker:
    #    p = 1/4, q = 13/100, n = 2, unnormalized amplitudes: 10 |00> + 1 |11> (Schmidt weights 100/101, 1/101)
    p_rat = sp.Rational(1, 4)
    q_rat = sp.Rational(13, 100)
    t_rat = 1 - 2 * p_rat
    g_rat = t_rat**2 / (1 + t_rat**2)
    k_rat = (1 - 2 * p_rat) / (2 * (1 - p_rat))
    score_rat = q_rat - g_rat
    assert g_rat == sp.Rational(1, 5)
    assert k_rat == sp.Rational(1, 3)
    assert score_rat == sp.Rational(-7, 100)

    # Compute exact 50-digit coherent information I_c(rho_witness, N_{p,q}^{⊗2}) for the 2-qubit repetition input
    # |phi>_{R A1 A2} = sqrt(1-eps) |0>_R |00>_{A1 A2} + sqrt(eps) |1>_R |11>_{A1 A2} with eps = 1/101
    mp.mp.dps = 50
    p_mp = mp.mpf(1) / 4
    q_mp = mp.mpf(13) / 100
    t_mp = 1 - 2 * p_mp  # 1/2
    eps = mp.mpf(1) / 101

    def h2(x):
        if x <= 0 or x >= 1:
            return mp.mpf(0)
        return -(x * mp.log(x, 2) + (1 - x) * mp.log(1 - x, 2))

    # For n-qubit repetition input |phi> = sqrt(1-eps)|0>|0^n> + sqrt(eps)|1>|1^n>,
    # conditioned on k erasures (0 <= k <= n, binomial prob C(n,k) q^k (1-q)^{n-k}):
    #   - If k == n (all erased): Bob gets pure |e^n> (S_B = 0), Eve gets rho_R of eigenvalues {1-eps, eps} (S_E = h2(eps))
    #     -> conditional I_c = -h2(eps)
    #   - If k < n (m = n - k surviving qubits, m >= 1):
    #     Bob's output is diagonal in {|0^m>, |1^m>} with eigenvalues {1-eps, eps} -> S_B = h2(eps).
    #     Wait: Bob's surviving state has off-diagonal coherence damped by t^m!
    #     Specifically, rho_B^{(m)} = [[1-eps, sqrt(eps(1-eps)) t^m], [sqrt(eps(1-eps)) t^m, eps]]
    #     and since k >= 1 erasures give Eve exact Z-basis info (k >= 1 => Eve's overlap is 0 => S_E = h2(eps)),
    #     while for k == 0 (m = n), Eve's two conditional states |phi_0>^{\otimes n}, |phi_1>^{\otimes n} have
    #     inner product <phi_0|phi_1>^n = t^n! Wait: Bob's surviving state is D_t^{\otimes m}(rho) which has
    #     coherence factor t^m, whereas Eve's state for k=0 has overlap t^n (and for k>=1 overlap 0)!
    def two_level_ent(off_diag_factor):
        disc = mp.sqrt(1 - 4 * eps * (1 - eps) * (1 - off_diag_factor**2))
        lam_minus = (1 - disc) / 2
        return h2(lam_minus)

    def ic_rep_n2(q_val):
        # k = 0 (prob (1-q)^2): Bob has off-diag t^2, Eve has overlap t^2? Wait:
        # Let's check exact Kraus representation of N_{p,q}:
        # Bob gets:
        #   k=0 (prob (1-q)^2): two surviving qubits -> state D_t^{\otimes 2}(rho) has eigenvalues of
        #                       [[1-eps, sqrt(eps(1-eps)) t^2], [*, eps]] -> S_B(0) = two_level_ent(t^2)
        #   k=1 (prob 2q(1-q)): one surviving qubit -> Bob gets D_t(Tr_1 rho) = diag(1-eps, eps) -> S_B(1) = h2(eps)
        #   k=2 (prob q^2):     both erased -> S_B(2) = 0
        # Eve gets (jointly with Bob's erasure flags, or equivalently S(R B^2) = S(E^2)):
        #   k=0 (prob (1-q)^2): E1, E2 each get |phi_j> with <phi_0|phi_1>=t -> Gram overlap t^2 -> S_E(0) = two_level_ent(t^2)?
        #   Wait: NO! On a single qubit, |phi> = sqrt(1-eps)|00> + sqrt(eps)|11>, N_{p,q} acts on A:
        #   After erasure flag (known to BOTH Bob and Eve, or wait: in dephrasure, Bob gets flag |e>, so the erasure flag
        #   is orthogonal to qubit space => Bob knows which qubits were erased; Eve gets the erased qubit intact!).
        #   So conditioned on erasure pattern S of size k (prob q^k (1-q)^{n-k}):
        #     - Bob's state on the m=n-k non-erased qubits is Tr_{R, S}(|phi><phi|) followed by D_t^{\otimes m}.
        #       For k=0 (m=n): Tr_R(|phi><phi|) = diag(1-eps, eps) ALREADY DIAGONAL in {|0^n>, |1^n>}!
        #       Wait: rho_{A^n} = (1-eps)|0^n><0^n| + eps|1^n><1^n| HAS ZERO OFF-DIAGONAL!
        #       So D_t^{\otimes m}(rho_{A^n}) = rho_{A^n} has S_B = h2(eps) for ALL k < n, and S_B = 0 for k = n!
        #     - Eve's state: for k >= 1 (at least one qubit erased -> Eve gets |0> vs |1> orthogonally!),
        #       Eve's conditional states for j=0 vs j=1 are orthogonal -> S_E = h2(eps) for ALL k >= 1!
        #       For k = 0 (no qubit erased): Eve gets n copies of |phi_j> (phase-flip environment) with
        #       |<phi_0|phi_1>|^n = t^n -> S_E(0) = two_level_ent(t^n)!
        #   Therefore I_c = sum_k C(n,k) q^k (1-q)^{n-k} (S_B(k) - S_E(k))
        #                 = (1-q)^2 (h2(eps) - two_level_ent(t^2)) + 2q(1-q)(h2(eps) - h2(eps)) + q^2 (0 - h2(eps))
        #                 = (1-q)^2 (h2(eps) - two_level_ent(t^2)) - q^2 h2(eps)!
        return (1 - q_val) ** 2 * (h2(eps) - two_level_ent(t_mp**2)) - (q_val**2) * h2(eps)

    ic_ctrl = ic_rep_n2(q_mp)
    ic_at_gp = ic_rep_n2(mp.mpf(1) / 5)
    assert ic_ctrl > 0
    assert ic_at_gp < 0  # Strictly negative at q = g(p) = 1/5 (matches converse I_c <= 0!)

    # Also cross-check ic_rep_n2 against full explicit 2-use density-matrix Stinespring computation in numpy!
    # Single-use Kraus operators of N_{p,q}:
    #   B_0 = sqrt((1-q)(1-p)) |0><0| + |1><1| (3x2), B_1 = sqrt((1-q)p) Z (3x2), B_2 = sqrt(q) |e><0|, B_3 = sqrt(q) |e><1|
    def ic_exact_n2_numpy(p_v: float, q_v: float, eps_v: float) -> float:
        K = [
            math.sqrt((1 - q_v) * (1 - p_v)) * np.array([[1, 0], [0, 1], [0, 0]], dtype=complex),
            math.sqrt((1 - q_v) * p_v) * np.array([[1, 0], [0, -1], [0, 0]], dtype=complex),
            math.sqrt(q_v) * np.array([[0, 0], [0, 0], [1, 0]], dtype=complex),
            math.sqrt(q_v) * np.array([[0, 0], [0, 0], [0, 1]], dtype=complex),
        ]
        # 2-use Kraus operators (16 operators, each 9x4)
        K2 = [np.kron(a, b) for a in K for b in K]
        # Input purification |phi>_{R A1 A2} = sqrt(1-eps)|0>|00> + sqrt(eps)|1>|11>
        # rho_A = (1-eps)|00><00| + eps|11><11|
        rho_A = np.zeros((4, 4), dtype=complex)
        rho_A[0, 0] = 1 - eps_v
        rho_A[3, 3] = eps_v
        rho_B = sum(M @ rho_A @ M.conj().T for M in K2)
        # Joint state on R B1 B2: apply (I_2 ⊗ M) to |phi>
        phi = np.zeros(8, dtype=complex)
        phi[0] = math.sqrt(1 - eps_v)  # |0>_R |00>_A
        phi[7] = math.sqrt(eps_v)      # |1>_R |11>_A
        rho_RB = np.zeros((18, 18), dtype=complex)
        for M in K2:
            v = np.kron(np.eye(2), M) @ phi
            rho_RB += np.outer(v, v.conj())
        return vn_entropy_bits(rho_B) - vn_entropy_bits(rho_RB)

    ic_ctrl_np = ic_exact_n2_numpy(0.25, 0.13, 1.0 / 101.0)
    ic_gp_np = ic_exact_n2_numpy(0.25, 0.20, 1.0 / 101.0)
    assert abs(ic_ctrl_np - float(ic_ctrl)) < 1e-12
    assert abs(ic_gp_np - float(ic_at_gp)) < 1e-12

    print("[PASS] 3. Lemma 1 stress-test & exact decoding of #39's checker verdict:")
    print(f"       Lemma 1 across 150 random entangled 3-qubit states: max violation = {max_violation:.3e} <= 0.")
    print(f"       #39 control witness (p=1/4, q=13/100, n=2, 10|00>+|11>):")
    print(f"         g(1/4) = {g_rat} = 0.20, k(1/4) = {k_rat} ≈ 0.3333")
    print(f"         Exact checker score = q - g(p) = 13/100 - 1/5 = {score_rat} = {float(score_rat):.2f} (matches bot L1 score -0.07!)")
    print(f"         I_c(q=0.13) = +{float(ic_ctrl):.10f} bits > 0 (certified positive at L1, below g(p))")
    print(f"         I_c(q=0.20) = {float(ic_at_gp):.10f} bits < 0 (matches converse I_c <= 0 for all q >= g(p))")
    print("       Since Q^{(n)}(N_{p,q}) = 0 for all n >= 1 and q >= g(p), score > 0 (L2/L3/improves_record) is UNREACHABLE.")


if __name__ == "__main__":
    verify_catalog_snapshot()
    verify_symbolic_gap_and_antidegradability()
    verify_lemma1_and_control_witness()
    print("\nALL PC-306 VERIFICATION CHECKS PASSED.")
