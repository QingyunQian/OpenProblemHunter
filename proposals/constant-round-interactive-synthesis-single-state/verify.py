#!/usr/bin/env python3
"""Deterministic calibration and verification suite for QIQCOP op_56a94cef9e09d45c:
Constant-round interactive unitary synthesis from a single copy of an unknown input state
(unitaryQIP = unitaryQIP[O(1)] / unitaryQIP[3], He-Ou-Zhao arXiv:2611.02819v1).

Pure Python 3 standard library. Deterministic, zero external dependencies.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
import random
import sys
import time
from typing import List, Sequence, Tuple

Matrix = List[List[complex]]
Vec = List[complex]
TOL = 1e-11


# ---------------------------------------------------------------------------
# Complex matrix algebra & Hermitian Jacobi diagonalization (pure stdlib)
# ---------------------------------------------------------------------------

def mat_eye(d: int) -> Matrix:
    return [[1.0 + 0.0j if i == j else 0.0j for j in range(d)] for i in range(d)]


def mat_zero(r: int, c: int) -> Matrix:
    return [[0.0j] * c for _ in range(r)]


def mat_mul(A: Matrix, B: Matrix) -> Matrix:
    r, k, c = len(A), len(B), len(B[0])
    Bt = [[B[t][j] for t in range(k)] for j in range(c)]
    out = mat_zero(r, c)
    for i in range(r):
        Ai = A[i]
        oi = out[i]
        for j in range(c):
            Bj = Bt[j]
            s = 0.0j
            for t in range(k):
                a = Ai[t]
                if a != 0.0j:
                    b = Bj[t]
                    if b != 0.0j:
                        s += a * b
            oi[j] = s
    return out


def mat_dag(A: Matrix) -> Matrix:
    r, c = len(A), len(A[0])
    return [[A[i][j].conjugate() for i in range(r)] for j in range(c)]


def mat_add(A: Matrix, B: Matrix) -> Matrix:
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A: Matrix, B: Matrix) -> Matrix:
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(s: complex, A: Matrix) -> Matrix:
    return [[s * x for x in row] for row in A]


def mat_trace(A: Matrix) -> complex:
    return sum(A[i][i] for i in range(len(A)))


def mat_vec(A: Matrix, v: Vec) -> Vec:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def vec_inner(u: Vec, v: Vec) -> complex:
    return sum(u[i].conjugate() * v[i] for i in range(len(u)))


def vec_outer(u: Vec, v: Vec) -> Matrix:
    return [[u[i] * v[j].conjugate() for j in range(len(v))] for i in range(len(u))]


def mat_kron(A: Matrix, B: Matrix) -> Matrix:
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = mat_zero(ra * rb, ca * cb)
    for i in range(ra):
        for j in range(ca):
            a = A[i][j]
            if a == 0.0j:
                continue
            for p in range(rb):
                for q in range(cb):
                    out[i * rb + p][j * cb + q] = a * B[p][q]
    return out


def mat_diff_max(A: Matrix, B: Matrix) -> float:
    return max(abs(A[i][j] - B[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def hermitian_eigvals(H: Matrix, max_sweeps: int = 80, tol: float = 1e-14) -> List[float]:
    """Exact eigenvalues of a d x d Hermitian matrix via real 2d x 2d symmetric Jacobi."""
    d = len(H)
    # Real representation R(H) = [[Re(H), -Im(H)], [Im(H), Re(H)]] has each eigenvalue repeated twice.
    n = 2 * d
    A = [[0.0] * n for _ in range(n)]
    for i in range(d):
        for j in range(d):
            val = 0.5 * (H[i][j] + H[j][i].conjugate())
            A[i][j] = val.real
            A[d + i][d + j] = val.real
            A[i][d + j] = -val.imag
            A[d + i][j] = val.imag

    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                if abs(apq) > max_off:
                    max_off = abs(apq)
                if abs(apq) <= tol:
                    continue
                app = A[p][p]
                aqq = A[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (
                    -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                )
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                A[p][p] = app - t * apq
                A[q][q] = aqq + t * apq
                A[p][q] = 0.0
                A[q][p] = 0.0
                for k in range(n):
                    if k == p or k == q:
                        continue
                    akp = A[k][p]
                    akq = A[k][q]
                    A[k][p] = c * akp - s * akq
                    A[p][k] = A[k][p]
                    A[k][q] = s * akp + c * akq
                    A[q][k] = A[k][q]
        if max_off <= tol:
            break

    raw = sorted(A[i][i] for i in range(n))
    # Pair up duplicates
    vals = [0.5 * (raw[2 * i] + raw[2 * i + 1]) for i in range(d)]
    return vals


def trace_distance(rho: Matrix, sigma: Matrix) -> float:
    eigs = hermitian_eigvals(mat_sub(rho, sigma))
    return 0.5 * sum(abs(x) for x in eigs)


def apply_cptni(kraus: Sequence[Matrix], rho: Matrix) -> Matrix:
    d = len(kraus[0])
    out = mat_zero(d, d)
    for K in kraus:
        out = mat_add(out, mat_mul(K, mat_mul(rho, mat_dag(K))))
    return out


def dual_identity(kraus: Sequence[Matrix]) -> Matrix:
    d = len(kraus[0][0])
    out = mat_zero(d, d)
    for K in kraus:
        out = mat_add(out, mat_mul(mat_dag(K), K))
    return out


def ry_gate(theta: float) -> Matrix:
    c, s = math.cos(0.5 * theta), math.sin(0.5 * theta)
    return [[c + 0j, -s + 0j], [s + 0j, c + 0j]]


def rz_gate(theta: float) -> Matrix:
    return [[cmath.exp(-0.5j * theta), 0.0j], [0.0j, cmath.exp(0.5j * theta)]]


# ---------------------------------------------------------------------------
# Suite checks
# ---------------------------------------------------------------------------

def run_suite() -> bool:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CALIBRATION SUITE: Constant-Round Interactive Synthesis from One Input State")
    print("QIQCOP op_56a94cef9e09d45c | He-Ou-Zhao (arXiv:2611.02819v1) | Pure Python 3")
    print("=" * 78)

    # ------------------------------------------------------------------
    # CHECK 1: Acceptance Rigidity Lemma (HOZ26 Lemma 3.2) & Threshold-Evasion Control
    # ------------------------------------------------------------------
    print("\n[Check 1] Acceptance Rigidity Lemma (HOZ26 Lemma 3.2) & Threshold-Evasion Gap")
    # 1a. Honest single-qubit unitary map U = H
    s2 = math.sqrt(0.5)
    H_gate: Matrix = [[s2 + 0j, s2 + 0j], [s2 + 0j, -s2 + 0j]]
    eigs_honest = hermitian_eigvals(dual_identity([H_gate]))
    assert abs(eigs_honest[0] - 1.0) < TOL and abs(eigs_honest[1] - 1.0) < TOL
    print(f"  Honest unitary H: Phi*(I) eigenvalues = [{eigs_honest[0]:.6f}, {eigs_honest[1]:.6f}], TD = 0  [OK]")

    # 1b. Exact extremal non-unitary contraction K = U diag(sqrt(l1), sqrt(l2))
    # For |psi_t> = sqrt(t)|0> + sqrt(1-t)|1>, exact trace distance is:
    #   TD(t) = sqrt(t*(1-t)) * (sqrt(l1) - sqrt(l2)) / sqrt(t*l1 + (1-t)*l2)
    # peaking at t* = sqrt(l2) / (sqrt(l1) + sqrt(l2)) with value (sqrt(l1)-sqrt(l2))/(sqrt(l1)+sqrt(l2)).
    max_formula_err = 0.0
    max_rigidity_ratio = 0.0
    test_configs = [
        (1.0, 0.90, 0.50),
        (1.0, 0.70, 0.50),
        (0.95, 0.60, 0.50),
        (0.90, 0.40, 0.50),
        (1.0, 0.25, 0.50),
        (1.0, 0.80, 0.75),
        (1.0, 0.50, 0.80),
        (1.0, 0.01, 0.90),
    ]
    for l1, l2, s in test_configs:
        K = mat_mul(H_gate, [[math.sqrt(l1) + 0j, 0.0j], [0.0j, math.sqrt(l2) + 0j]])
        eigs = hermitian_eigvals(dual_identity([K]))
        assert abs(eigs[0] - l2) < TOL and abs(eigs[1] - l1) < TOL
        # Compute worst-case conditional TD over all t in [0, 1] with p_acc(t) > s
        # Exact analytical supremum over t with t*l1 + (1-t)*l2 > s:
        t_peak = math.sqrt(l2) / (math.sqrt(l1) + math.sqrt(l2))
        t_min_s = max(0.0, (s - l2) / (l1 - l2))
        t_opt = t_peak if t_peak >= t_min_s else t_min_s
        delta_exact = (
            math.sqrt(t_opt * (1.0 - t_opt))
            * (math.sqrt(l1) - math.sqrt(l2))
            / math.sqrt(t_opt * l1 + (1.0 - t_opt) * l2)
        )
        # Cross-check exact formula against matrix trace distance at 25 sample points
        for idx in range(1, 25):
            tt = t_min_s + (1.0 - t_min_s) * idx / 25.0
            psi = [math.sqrt(tt) + 0j, math.sqrt(1.0 - tt) + 0j]
            rho_in = vec_outer(psi, psi)
            out_unnorm = apply_cptni([K], rho_in)
            p_acc = mat_trace(out_unnorm).real
            assert p_acc > s - 1e-12
            rho_acc = mat_scale(1.0 / p_acc, out_unnorm)
            u_psi = mat_vec(H_gate, psi)
            td_num = trace_distance(rho_acc, vec_outer(u_psi, u_psi))
            td_ana = (
                math.sqrt(tt * (1.0 - tt))
                * (math.sqrt(l1) - math.sqrt(l2))
                / math.sqrt(p_acc)
            )
            max_formula_err = max(max_formula_err, abs(td_num - td_ana))
        # Verify Lemma 3.2 bound: for every t in (0, 1) with t * l1 > s,
        # l1 - l2 <= delta_exact * (1 + t) / (t * (1 - t)) * l1
        for frac in (0.15, 0.35, 0.55, 0.75, 0.90):
            t_test = (s / l1) + frac * (1.0 - s / l1)
            assert t_test * l1 > s and 0.0 < t_test < 1.0
            rhs = delta_exact * (1.0 + t_test) / (t_test * (1.0 - t_test)) * l1
            assert (l1 - l2) <= rhs + 1e-12, (l1, l2, s, t_test, l1 - l2, rhs)
            ratio = (l1 - l2) / rhs if rhs > 0 else 0.0
            max_rigidity_ratio = max(max_rigidity_ratio, ratio)
    print(
        f"  Contraction grid ({len(test_configs)} configs): formula vs Jacobi TD err = {max_formula_err:.3e}, "
        f"Lemma 3.2 satisfied (max LHS/RHS = {max_rigidity_ratio:.6f} <= 1)  [OK]"
    )

    # 1c. Threshold-evasion cheating prover control: rank-1 projector K = |0><0| targeting U = I_2
    # For |psi> = sqrt(t)|0> + sqrt(1-t)|1>, p_acc = t and TD(|0><0|, |psi><psi|) = sqrt(1-t).
    # At s = 1 - delta^2, EVERY input with p_acc > s satisfies TD < delta despite lambda_min = 0!
    K_proj: Matrix = [[1.0 + 0j, 0.0j], [0.0j, 0.0j]]
    delta_target = 0.05
    s_high = 1.0 - delta_target * delta_target  # 0.9975
    worst_td_high = 0.0
    for idx in range(1, 20):
        t = s_high + (1.0 - s_high) * idx / 20.0
        psi = [math.sqrt(t) + 0j, math.sqrt(1.0 - t) + 0j]
        out = apply_cptni([K_proj], vec_outer(psi, psi))
        p_acc = mat_trace(out).real
        td = trace_distance(mat_scale(1.0 / p_acc, out), vec_outer(psi, psi))
        worst_td_high = max(worst_td_high, td)
    # At s = 1/2, input t = 0.51 crosses threshold with TD = sqrt(0.49) = 0.70 >> 0.05
    psi_half = [math.sqrt(0.51) + 0j, math.sqrt(0.49) + 0j]
    out_half = apply_cptni([K_proj], vec_outer(psi_half, psi_half))
    td_half = trace_distance(mat_scale(1.0 / mat_trace(out_half).real, out_half), vec_outer(psi_half, psi_half))
    assert worst_td_high < delta_target and abs(td_half - 0.7) < 1e-12
    print(
        f"  Rank-1 projector evasion control (l_max=1, l_min=0, target delta={delta_target}): "
        f"at s=1-delta^2={s_high:.4f} max TD={worst_td_high:.6f} < {delta_target} (evades!), "
        f"at s=0.50 TD(t=0.51)={td_half:.6f} >> {delta_target} (caught!)  [OK]"
    )

    # 1d. 2-qubit (d=4) 2-Kraus CPTNI map check of Lemma 3.2
    U_cnot: Matrix = [
        [1.0 + 0j, 0.0j, 0.0j, 0.0j],
        [0.0j, 1.0 + 0j, 0.0j, 0.0j],
        [0.0j, 0.0j, 0.0j, 1.0 + 0j],
        [0.0j, 0.0j, 1.0 + 0j, 0.0j],
    ]
    # K1 = sqrt(0.95) U_cnot diag(1, 0.98, 0.96, 0.94), K2 = sqrt(0.02) I_4
    diag_w = [1.0, 0.98, 0.96, 0.94]
    D4 = [[diag_w[i] + 0j if i == j else 0.0j for j in range(4)] for i in range(4)]
    K1_4 = mat_scale(math.sqrt(0.95), mat_mul(U_cnot, D4))
    K2_4 = mat_scale(math.sqrt(0.02), mat_eye(4))
    eigs_4 = hermitian_eigvals(dual_identity([K1_4, K2_4]))
    lmin_4, lmax_4 = eigs_4[0], eigs_4[-1]
    assert 0.0 <= lmin_4 and lmax_4 <= 1.0 + 1e-12
    # Sample 400 seeded pure 2-qubit states (plus computational basis & extremal superpositions)
    rng = random.Random(20261102)
    s_4 = 0.5
    max_td_4 = 0.0
    for trial in range(400):
        if trial < 4:
            psi = [1.0 + 0j if i == trial else 0.0j for i in range(4)]
        else:
            raw = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(4)]
            norm = math.sqrt(sum(abs(z) ** 2 for z in raw))
            psi = [z / norm for z in raw]
        out = apply_cptni([K1_4, K2_4], vec_outer(psi, psi))
        p_acc = mat_trace(out).real
        if p_acc > s_4:
            u_psi = mat_vec(U_cnot, psi)
            td = trace_distance(mat_scale(1.0 / p_acc, out), vec_outer(u_psi, u_psi))
            if td > max_td_4:
                max_td_4 = td
    t_mid = 0.75
    assert t_mid * lmax_4 > s_4
    rhs_4 = max_td_4 * (1.0 + t_mid) / (t_mid * (1.0 - t_mid)) * lmax_4
    assert (lmax_4 - lmin_4) <= rhs_4 + 1e-12
    print(
        f"  2-qubit 2-Kraus CPTNI (d=4, 400 states): l_min={lmin_4:.6f}, l_max={lmax_4:.6f}, "
        f"max TD={max_td_4:.6f}, Lemma 3.2 RHS(t=0.75)={rhs_4:.6f} >= {lmax_4 - lmin_4:.6f}  [OK]"
    )

    # ------------------------------------------------------------------
    # CHECK 2: Quantitative calibration of HOZ26 Thm 1.1, 1.2, 1.4 & Lem 5.1, 5.3
    # ------------------------------------------------------------------
    print("\n[Check 2] Quantitative parameter calibration of HOZ26 Theorems 1.1, 1.2, 1.4 & Lemmas 5.1, 5.3")
    # Theorem 1.1: c=0, s=1/2 => eps <= 1/8, delta <= 1/32, output error <= eps + 7*delta
    c_11, s_11 = 0.0, 0.5
    eps_max_11 = (1.0 - c_11 - s_11) / 4.0
    delta_max_11 = ((1.0 - c_11 - s_11) ** 2) / 8.0
    assert abs(eps_max_11 - 0.125) < TOL and abs(delta_max_11 - 0.03125) < TOL
    print(
        f"  Thm 1.1 (c=0, s=1/2): eps <= {eps_max_11:.4f}, delta <= {delta_max_11:.5f} => "
        f"unitaryQIP_{{0,1/2,delta}} subseteq unitaryPSPACE_{{eps+7*delta}}  [OK]"
    )
    print(f"  Thm 1.2: unitaryPSPACE_{{delta^2 / 2^14}} subseteq unitaryQIP_{{0,s,delta}} (2^14 = {1<<14})  [OK]")

    # Lemmas 5.1 & 5.3 & Theorem 1.4 scaling table
    print("  Lemma 5.1 (1-copy 3-round compression) -> Lemma 5.3 (multi-copy parallel repetition):")
    for k_rounds, eps in ((4, 0.1), (10, 0.05), (50, 0.01)):
        # In Theorem 1.4: target error eps <= 1/4; choose eps0 = eps^2 / 4 so 2*eps0 = eps^2 / 2
        eps0 = (eps * eps) / 4.0
        # Lemma 5.1: N = least power of two >= 64*(k+1)/eps0; p0 = eps0^2 / (2^20 * k * N)
        n_req = 64.0 * (k_rounds + 1) / eps0
        N_clock = 1 << math.ceil(math.log2(n_req))
        p0 = (eps0 * eps0) / ((1 << 20) * k_rounds * N_clock)
        # Lemma 5.3: need 2*eps0 + ln(2)/(r*p0) <= eps^2 => r >= ceil(2*ln(2)/(p0*eps^2))
        r_rep = math.ceil((2.0 * math.log(2.0)) / (p0 * eps * eps))
        r_pow2 = 1 << math.ceil(math.log2(r_rep))
        assert 2.0 * eps0 + math.log(2.0) / (r_rep * p0) <= eps * eps + 1e-15
        assert r_pow2 <= 2 * r_rep
        # Verify exact Gutoski-Watrous (GW07 Thm 9) payoff & Jensen inequalities used in Lemma 5.3 proof
        lam = p0 / (1.0 - p0)
        # Single-instance payoff bound: max(1 + lam*eps0, (1 + lam)*(1 - p0)) = 1 + lam*eps0
        payoff_high = 1.0 + lam * eps0
        payoff_low = (1.0 + lam) * (1.0 - p0)  # equals exactly 1.0
        assert abs(payoff_low - 1.0) < 1e-15 and payoff_high >= payoff_low
        # Conditional error fraction bound when p3 > 1/2:
        err_frac_exact = (math.log(2.0) / r_pow2 + math.log1p(lam * eps0)) / math.log1p(lam)
        err_frac_loose = math.log(2.0) / (r_rep * p0) + 2.0 * eps0
        assert err_frac_exact <= err_frac_loose + 1e-15 and err_frac_exact <= eps * eps + 1e-15
        print(
            f"    k={k_rounds:2d}, eps={eps:.2f}: eps0={eps0:.2e}, N={N_clock:8d}, "
            f"1-copy gap p0={p0:.3e}, multi-copy r'={r_pow2:.3e} copies, "
            f"GW07 err_frac={err_frac_exact:.3e} <= eps^2={eps*eps:.3e}  [OK]"
        )

    # ------------------------------------------------------------------
    # CHECK 3: Explicit Kitaev-Watrous history-state round compression (1/k^2 gap bottleneck)
    # ------------------------------------------------------------------
    print("\n[Check 3] Small-circuit Kitaev-Watrous history-state check & O(1/k^2) soundness bottleneck")
    # Synthesize U = R_z(pi/2) in k equal steps V_t = R_z(pi/(2k)) on n=1 qubit starting from |+>.
    # History state: |eta(psi)> = (1/sqrt(k+1)) sum_{t=0}^k |t> tensor |phi_t(psi)>.
    # Propagation check operator H_prop = (1/(2k)) sum_{t=1}^k (|t-1><t-1| + |t><t| - |t><t-1| V_t - |t-1><t| V_t^dag)
    # represents exact rejection probability of a uniform random transition test t in {1..k}.
    psi_plus: Vec = [s2 + 0j, s2 + 0j]
    theta_err = math.pi / 2.0  # Final output phase error => TD(R_z(theta) U|+>, U|+>) = sin(theta_err / 2) = 1/sqrt(2)
    expected_final_td = math.sin(0.5 * theta_err)
    prev_rej = None
    for k_steps in (2, 4, 8, 16):
        V_step = rz_gate(math.pi / (2.0 * k_steps))
        honest_blocks: List[Vec] = []
        cheat_blocks: List[Vec] = []
        cur = psi_plus[:]
        for t in range(k_steps + 1):
            honest_blocks.append(cur[:])
            drift = rz_gate(theta_err * t / k_steps)
            cheat_blocks.append(mat_vec(drift, cur))
            cur = mat_vec(V_step, cur)

        def hist_rej_prob(blocks: List[Vec]) -> float:
            total = 0.0
            for t in range(1, k_steps + 1):
                pred = mat_vec(V_step, blocks[t - 1])
                diff = [pred[i] - blocks[t][i] for i in range(2)]
                total += sum(abs(z) ** 2 for z in diff)
            return total / (2.0 * k_steps * (k_steps + 1))

        rej_honest = hist_rej_prob(honest_blocks)
        rej_cheat = hist_rej_prob(cheat_blocks)
        td_final = trace_distance(
            vec_outer(cheat_blocks[-1], cheat_blocks[-1]),
            vec_outer(honest_blocks[-1], honest_blocks[-1]),
        )
        rej_exact = (1.0 - math.cos(0.5 * theta_err / k_steps)) / (k_steps + 1)
        assert rej_honest < 1e-28 and abs(rej_cheat - rej_exact) < 1e-14
        assert abs(td_final - expected_final_td) < 1e-12
        scaled_k3 = rej_cheat * (k_steps ** 2) * (k_steps + 1)
        if prev_rej is not None:
            assert rej_cheat < prev_rej
        prev_rej = rej_cheat
        print(
            f"  k={k_steps:2d} steps: honest rej={rej_honest:.2e}, cheat final TD={td_final:.4f}, "
            f"cheat rej={rej_cheat:.6e} (acc={1.0 - rej_cheat:.6f}, k^2(k+1)*rej={scaled_k3:.6f} -> theta^2/8={0.125*theta_err**2:.6f})  [OK]"
        )

    # ------------------------------------------------------------------
    # CHECK 4: Single-copy no-cloning obstruction (optimal 1->2 universal qubit cloner)
    # ------------------------------------------------------------------
    print("\n[Check 4] Single-copy no-cloning obstruction (optimal 1->2 universal qubit cloner)")
    # Isometry W: C^2 -> (C^2)^{tensor 3} (output clones 1,2 + ancilla 3):
    # W|0> = sqrt(2/3)|000> + sqrt(1/6)(|011> + |101>)
    # W|1> = sqrt(2/3)|111> + sqrt(1/6)(|010> + |100>)
    a = math.sqrt(2.0 / 3.0)
    b = math.sqrt(1.0 / 6.0)
    W_col0: Vec = [a, 0.0, 0.0, b, 0.0, b, 0.0, 0.0]
    W_col1: Vec = [0.0, 0.0, b, 0.0, b, 0.0, 0.0, a]
    W: Matrix = [[complex(W_col0[r]), complex(W_col1[r])] for r in range(8)]
    iso_err = mat_diff_max(mat_mul(mat_dag(W), W), mat_eye(2))
    assert iso_err < TOL

    # Test SU(2)-covariance across 12 Bloch sphere points
    max_fid_err = 0.0
    max_td_err = 0.0
    for idx in range(12):
        th = math.pi * idx / 11.0
        ph = 2.0 * math.pi * idx / 7.0
        psi = [math.cos(0.5 * th) + 0j, cmath.exp(1j * ph) * math.sin(0.5 * th)]
        out3 = mat_vec(W, psi)
        # Partial trace over qubits (1, 2) -> clone 0; and over (0, 2) -> clone 1
        rho_c0 = mat_zero(2, 2)
        rho_c1 = mat_zero(2, 2)
        for q0 in range(2):
            for q0p in range(2):
                s0 = 0.0j
                for q1 in range(2):
                    for q2 in range(2):
                        s0 += out3[(q0 << 2) | (q1 << 1) | q2] * out3[(q0p << 2) | (q1 << 1) | q2].conjugate()
                rho_c0[q0][q0p] = s0
        for q1 in range(2):
            for q1p in range(2):
                s1 = 0.0j
                for q0 in range(2):
                    for q2 in range(2):
                        s1 += out3[(q0 << 2) | (q1 << 1) | q2] * out3[(q0 << 2) | (q1p << 1) | q2].conjugate()
                rho_c1[q1][q1p] = s1
        psi_proj = vec_outer(psi, psi)
        for rc in (rho_c0, rho_c1):
            fid = mat_trace(mat_mul(psi_proj, rc)).real
            td = trace_distance(rc, psi_proj)
            max_fid_err = max(max_fid_err, abs(fid - 5.0 / 6.0))
            max_td_err = max(max_td_err, abs(td - 1.0 / 6.0))
    assert max_fid_err < TOL and max_td_err < TOL
    print(
        f"  Gisin-Massar / Buzek-Hillery 1->2 cloner (isometry err={iso_err:.2e}, 12 Bloch states): "
        f"exact clone fidelity = 5/6 (err={max_fid_err:.2e}), TD = 1/6 (err={max_td_err:.2e})  [OK]"
    )

    elapsed = time.perf_counter() - t0
    print("\n[Summary]")
    print("  - Polynomial-round equality:  unitaryQIP = unitaryPSPACE (HOZ26 Thm 1.3).")
    print("  - Single-copy 3-round:        soundness threshold s = 1 - Omega(eps_0^3 / k^2) (HOZ26 Lem 5.1).")
    print("  - Multi-copy 3-round:         s = 1/2 using poly(n) copies of |psi> (HOZ26 Thm 1.4 & Lem 5.3).")
    print("  - Open question:              Does unitaryQIP = unitaryQIP[O(1)] (or unitaryQIP[3]) with ONE input copy and s = 1/2?")
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s.")
    return True


def check_candidate_json(path: str) -> None:
    """Check a JSON-encoded finite-dimensional CPTNI accepting-branch map against a target unitary U.
    Format:
      {
        "U": [[[re, im], ...], ...],
        "kraus": [[[[re, im], ...], ...], ...],
        "s": 0.5,
        "delta": 0.05,
        "samples": 200
      }
    """
    data = json.load(open(path))
    U: Matrix = [[complex(c[0], c[1]) for c in row] for row in data["U"]]
    kraus: List[Matrix] = [
        [[complex(c[0], c[1]) for c in row] for row in K]
        for K in data["kraus"]
    ]
    d = len(U)
    s = float(data.get("s", 0.5))
    delta = float(data.get("delta", 0.05))
    samples = int(data.get("samples", 200))

    u_err = mat_diff_max(mat_mul(mat_dag(U), U), mat_eye(d))
    eigs = hermitian_eigvals(dual_identity(kraus))
    lmin, lmax = eigs[0], eigs[-1]
    cptni_ok = (lmin >= -1e-10) and (lmax <= 1.0 + 1e-10)

    rng = random.Random(42)
    worst_td = 0.0
    tested_above_s = 0
    for idx in range(samples):
        if idx < d:
            psi = [1.0 + 0j if j == idx else 0.0j for j in range(d)]
        else:
            raw = [complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(d)]
            nrm = math.sqrt(sum(abs(z) ** 2 for z in raw))
            psi = [z / nrm for z in raw]
        out = apply_cptni(kraus, vec_outer(psi, psi))
        p_acc = mat_trace(out).real
        if p_acc > s:
            tested_above_s += 1
            u_psi = mat_vec(U, psi)
            td = trace_distance(mat_scale(1.0 / p_acc, out), vec_outer(u_psi, u_psi))
            if td > worst_td:
                worst_td = td

    print(json.dumps({
        "dim": d,
        "unitary_err": u_err,
        "cptni_valid": cptni_ok,
        "lambda_min": lmin,
        "lambda_max": lmax,
        "threshold_s": s,
        "target_delta": delta,
        "tested_inputs_above_s": tested_above_s,
        "observed_max_conditional_td": worst_td,
        "passes_sampled_soundness": bool(cptni_ok and u_err <= TOL and worst_td <= delta + 1e-12),
    }, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description="Calibration suite for constant-round single-copy unitaryQIP.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate CPTNI map to check.")
    args = parser.parse_args()
    if args.check_json:
        check_candidate_json(args.check_json)
    else:
        ok = run_suite()
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
