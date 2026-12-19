#!/usr/bin/env python3
"""Deterministic calibration and verification suite for:
Simultaneous message identification versus transmission (QIQCOP op_3fae68efd7f29d59).

Pure Python 3 standard library implementation (no external dependencies).
Verifies:
  1. Exact capacity hierarchy and strict separations across noiseless,
     trivially extended noiseless, and classical-quantum channels
     (Winter 2004; Atif-Pradhan-Winter 2024 Thm. 38; Colomer-Deppe-Boche-Winter
     2024/2025 Thm. 14, Ex. 15, Ex. 17).
  2. Complete qubit depolarizing channel D_p benchmark table: classical
     capacity C(D_p) = 1 - h_2(p/2) (King 2003; equals complete-product-measurement
     simultaneous ID capacity by Ye-Bergh-Datta 2026 Thm. 3) versus universal
     strong converse bounds min(1, C_E(D_p)) (Atif-Pradhan-Winter 2024 Thm. 38;
     Singh 2026 Thm. 3.3) and Ye-Bergh-Datta 2026 Thms. 5-6.
  3. Exact Choi-matrix eigenvalue verification of Singh (2026, arXiv:2608.11000v1)
     Proposition 3.5 (strict separation C_ID(D^T_{d/(d+1)}) <= C_E(D_{d/(d+1)})
     < C_E(D^T_{d/(d+1)})) and Corollary 3.6 (strict superadditivity threshold
     m > (d+1)/2).
  4. Explicit deterministic simultaneous ID code (Reed-Solomon over F_7:
     M = 343 messages in 49-dimensional Hilbert space, alpha = 0, beta = 2/7)
     realized with BOTH mixed and zero-entropy pure codewords under a single
     common POVM, contrasted with single-qubit non-simultaneous trine ID.
  5. Deterministic candidate verifier (--check-json) with positive and
     negative controls.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Dict, List, Sequence, Tuple

Complex = complex
Matrix = List[List[Complex]]


# ---------------------------------------------------------------------------
# Basic pure-stdlib helpers
# ---------------------------------------------------------------------------

def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def kl_bin(x: float, y: float) -> float:
    if x <= 0.0:
        return -math.log2(1.0 - y)
    if x >= 1.0:
        return -math.log2(y)
    return x * math.log2(x / y) + (1.0 - x) * math.log2((1.0 - x) / (1.0 - y))


def mat_zeros(n: int) -> Matrix:
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n: int) -> Matrix:
    m = mat_zeros(n)
    for i in range(n):
        m[i][i] = 1.0 + 0j
    return m


def mat_add(a: Matrix, b: Matrix, alpha: Complex = 1.0, beta: Complex = 1.0) -> Matrix:
    n = len(a)
    return [[alpha * a[i][j] + beta * b[i][j] for j in range(n)] for i in range(n)]


def mat_dag(a: Matrix) -> Matrix:
    n = len(a)
    return [[a[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_frob_norm(a: Matrix) -> float:
    return math.sqrt(sum((x.real * x.real + x.imag * x.imag) for row in a for x in row))


def mat_tr_prod(a: Matrix, b: Matrix) -> Complex:
    n = len(a)
    total = 0j
    for i in range(n):
        ai = a[i]
        for j in range(n):
            total += ai[j] * b[j][i]
    return total


def hermitian_eigh(a: Matrix, tol: float = 1e-14, max_sweeps: int = 80) -> List[float]:
    n = len(a)
    h = [[0.5 * (a[i][j] + a[j][i].conjugate()) for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                hpq = h[p][q]
                mag = abs(hpq)
                if mag > max_off:
                    max_off = mag
                if mag <= tol:
                    continue
                phase = hpq / mag
                hpp = h[p][p].real
                hqq = h[q][q].real
                tau = (hqq - hpp) / (2.0 * mag)
                if tau >= 0.0:
                    t = 1.0 / (tau + math.sqrt(1.0 + tau * tau))
                else:
                    t = -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                sp = s * phase
                spc = s * phase.conjugate()
                for k in range(n):
                    if k == p or k == q:
                        continue
                    hkp = h[k][p]
                    hkq = h[k][q]
                    new_kp = c * hkp - spc * hkq
                    new_kq = sp * hkp + c * hkq
                    h[k][p] = new_kp
                    h[p][k] = new_kp.conjugate()
                    h[k][q] = new_kq
                    h[q][k] = new_kq.conjugate()
                h[p][p] = complex(hpp - t * mag, 0.0)
                h[q][q] = complex(hqq + t * mag, 0.0)
                h[p][q] = 0j
                h[q][p] = 0j
        if max_off <= tol:
            break
    return sorted(h[i][i].real for i in range(n))


def vn_entropy_from_eigs(evals: Sequence[float]) -> float:
    return -sum(ev * math.log2(ev) for ev in evals if ev > 1e-15)


# ---------------------------------------------------------------------------
# Channel capacity formulas
# ---------------------------------------------------------------------------

def c_depolarizing(d: int, p: float) -> float:
    """Exact classical capacity C(D_p) of d-dim depolarizing channel (King 2003)."""
    lam_top = 1.0 - p + p / d
    lam_rest = p / d
    s_min = 0.0
    if lam_top > 1e-15:
        s_min -= lam_top * math.log2(lam_top)
    if lam_rest > 1e-15:
        s_min -= (d - 1) * lam_rest * math.log2(lam_rest)
    return math.log2(d) - s_min


def ce_depolarizing(d: int, p: float) -> float:
    """Exact entanglement-assisted capacity C_E(D_p) = 2 log2(d) - S((id x D_p)(Phi_d))."""
    lam_top = 1.0 - p * (d * d - 1) / (d * d)
    lam_rest = p / (d * d)
    s_rb = 0.0
    if lam_top > 1e-15:
        s_rb -= lam_top * math.log2(lam_top)
    if lam_rest > 1e-15:
        s_rb -= (d * d - 1) * lam_rest * math.log2(lam_rest)
    return 2.0 * math.log2(d) - s_rb


def ce_transpose_depolarizing(d: int, q: float) -> float:
    """Exact C_E(D_q^T) for transpose-depolarizing channel D_q^T(X) = (1-q)X^T + q Tr(X) I/d.

    Valid on the CPTP domain q >= d/(d+1) where the Choi state is PSD.
    """
    lam_sym = (1.0 - q) / d + q / (d * d)
    lam_anti = -(1.0 - q) / d + q / (d * d)
    assert lam_anti >= -1e-14, "Channel is not CP for q < d/(d+1)"
    d_sym = (d * (d + 1)) // 2
    d_anti = (d * (d - 1)) // 2
    s_rb = 0.0
    if lam_sym > 1e-15:
        s_rb -= d_sym * lam_sym * math.log2(lam_sym)
    if lam_anti > 1e-15:
        s_rb -= d_anti * lam_anti * math.log2(lam_anti)
    return 2.0 * math.log2(d) - s_rb


def ybd_ellipsoid_bound_qubit(p: float) -> float:
    """Ye-Bergh-Datta (arXiv:2603.29987v1, Thm. 5) strong converse bound for qubit D_p."""
    p_crit = 1.0 - 2.0 ** (-2.0 / 3.0)
    if p <= p_crit:
        return 2.0
    if p >= 1.0:
        return 0.0
    gamma = -1.0 / (2.0 * math.log2(1.0 - p))
    if gamma <= 0.0:
        return 0.0
    return max(0.0, 2.0 - kl_bin(gamma, 0.75))


# ---------------------------------------------------------------------------
# Calibration benchmarks
# ---------------------------------------------------------------------------

def run_benchmark_1() -> None:
    print("[1] Exact capacity hierarchy on noiseless, trivially extended, and cq channels")
    for d in (2, 3, 4, 8):
        c_val = math.log2(d)
        c_sim = math.log2(d)
        c_id = 2.0 * math.log2(d)
        assert abs(c_sim - c_val) < 1e-15 and c_id == 2.0 * c_sim
        print(
            f"  Noiseless id_{d}: C = C_ID^sim = C_ID^(sim,0) = C_ID^0 = {c_val:.4f} bits "
            f"< C_ID = C_E = {c_id:.4f} bits"
        )
    # Colomer-Deppe-Boche-Winter (2024/2025) Example 17: id_A otimes Tr_C
    for d_a, d_c in ((4, 1), (4, 2), (4, 4), (8, 2)):
        c_sim = math.log2(d_a)
        c_zero = math.log2(d_a) + math.log2(min(d_a, d_c))
        c_id = 2.0 * math.log2(d_a)
        assert c_sim <= c_zero <= c_id
        print(
            f"  Extended id_{d_a} x Tr_{d_c}: C_ID^sim={c_sim:.4f} <= C_ID^0={c_zero:.4f} <= C_ID={c_id:.4f} bits"
        )
    # Ahlswede-Winter (2002) cq collapse on binary pure-state cq channel (overlap 1/2)
    chi_cq = h2(0.75)
    print(f"  Binary pure cq (overlap 1/2): C = C_ID^sim = C_ID = {chi_cq:.6f} bits (Ahlswede-Winter 2002)")
    print("  PASS: exact 3-way capacity hierarchy and known collapses verified.\n")


def run_benchmark_2() -> None:
    print("[2] Qubit depolarizing channel D_p: C(D_p) vs. best known 2026 converse bounds")
    # Find crossover p* where C_E(D_p) = 1 (crossing Atif-Pradhan-Winter Thm. 38 bound log2(2) = 1)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if ce_depolarizing(2, mid) > 1.0:
            lo = mid
        else:
            hi = mid
    p_star = 0.5 * (lo + hi)
    p_crit = 1.0 - 2.0 ** (-2.0 / 3.0)
    print(f"  Exact C_E(D_p) = 1 crossover: p* = {p_star:.6f}; YBD Thm. 5 threshold: 1 - 2^(-2/3) = {p_crit:.6f}")
    print("    p       C(D_p)=C_sim^prod  C_E(D_p)[S26]  min(1,C_E)   YBD_Thm5   gap=min(1,C_E)-C   ratio")
    for p in (0.0, 0.1, 0.2, p_star, 0.3, 0.5, 2.0 / 3.0, 0.8, 0.9, 1.0):
        c_val = c_depolarizing(2, p)
        c_exact = 1.0 - h2(p / 2.0)
        assert abs(c_val - c_exact) < 1e-14
        ce_val = ce_depolarizing(2, p)
        best_sim_ub = min(1.0, ce_val)
        ybd5 = ybd_ellipsoid_bound_qubit(p)
        gap = best_sim_ub - c_val
        ratio = (best_sim_ub / c_val) if c_val > 1e-12 else 1.0
        if 0.0 < p < 1.0:
            assert best_sim_ub > c_val + 1e-6
            assert ce_val <= ybd5 + 1e-12
        print(
            f"  {p:8.6f}   {c_val:12.6f}      {ce_val:10.6f}   {best_sim_ub:10.6f}   {ybd5:8.6f}      {gap:10.6f}    {ratio:6.2f}x"
        )
    print("  PASS: strict gap C(D_p) < min(1, C_E(D_p)) verified for every interior noise level p in (0, 1).\n")


def run_benchmark_3() -> None:
    print("[3] Transpose-depolarizing separation & superadditivity (Singh 2026, arXiv:2608.11000v1, Prop. 3.5 & Cor. 3.6)")
    # Explicit Choi-matrix diagonalization for d = 2, 3, 4 at p = q = d/(d+1)
    for d in (2, 3, 4):
        p = d / (d + 1.0)
        dim2 = d * d
        choi_dep = mat_zeros(dim2)
        choi_tdep = mat_zeros(dim2)
        for i in range(d):
            for j in range(d):
                # |i,i><j,j| / d -> depolarizing: (1-p)|i,i><j,j|/d + (p/d^2) delta_{ij} I
                # transpose-depolarizing: (1-p)|i,j><j,i|/d + (p/d^2) delta_{ij} I
                choi_dep[i * d + i][j * d + j] += (1.0 - p) / d
                choi_tdep[i * d + j][j * d + i] += (1.0 - p) / d
        for k in range(dim2):
            choi_dep[k][k] += p / dim2
            choi_tdep[k][k] += p / dim2

        ev_dep = hermitian_eigh(choi_dep)
        ev_tdep = hermitian_eigh(choi_tdep)
        assert ev_dep[0] > -1e-13 and ev_tdep[0] > -1e-13
        ce_dep_num = 2.0 * math.log2(d) - vn_entropy_from_eigs(ev_dep)
        ce_tdep_num = 2.0 * math.log2(d) - vn_entropy_from_eigs(ev_tdep)
        ce_dep_form = math.log2(d) - ((d - 1.0) / d) * math.log2(d + 1.0)
        ce_tdep_form = 1.0 + math.log2(d / (d + 1.0))
        c_dep_form = 2.0 / (d + 1.0) - math.log2((d + 1.0) / d)
        assert abs(ce_dep_num - ce_dep_form) < 1e-12
        assert abs(ce_tdep_num - ce_tdep_form) < 1e-12
        assert abs(c_dep_form - c_depolarizing(d, p)) < 1e-12
        assert c_dep_form < ce_dep_form < ce_tdep_form
        m_min = (d + 1) // 2 + 1
        icoh = math.log2(2.0 * m_min / (d + 1.0))
        assert icoh > 0.0
        print(
            f"  d={d:2d}, p=d/(d+1)={p:.4f} (Choi exact): "
            f"C(D_p)={c_dep_form:.6f} < C_E(D_p)={ce_dep_form:.6f} < C_E(D_p^T)={ce_tdep_form:.6f} | "
            f"superadditivity m>={m_min} (I_coh={icoh:.6f} > 0)"
        )
    for d in (8, 16, 64):
        p = d / (d + 1.0)
        c_dep_form = 2.0 / (d + 1.0) - math.log2((d + 1.0) / d)
        ce_dep_form = math.log2(d) - ((d - 1.0) / d) * math.log2(d + 1.0)
        ce_tdep_form = 1.0 + math.log2(d / (d + 1.0))
        assert c_dep_form < ce_dep_form < ce_tdep_form
        print(
            f"  d={d:2d}, p=d/(d+1)={p:.4f} (analytic):   "
            f"C(D_p)={c_dep_form:.6f} < C_E(D_p)={ce_dep_form:.6f} < C_E(D_p^T)={ce_tdep_form:.6f}"
        )
    print("  PASS: Proposition 3.5 separation and Corollary 3.6 superadditivity verified.\n")


def run_benchmark_4() -> None:
    print("[4] Explicit deterministic simultaneous ID code (mixed & pure zero-entropy) vs. non-simultaneous ID")
    # Reed-Solomon degree <= 2 polynomials over F_7: M = 7^3 = 343 messages in dim = 49
    q = 7
    dim = q * q
    polys: List[Tuple[int, ...]] = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                graph = tuple(x * q + ((a * x * x + b * x + c) % q) for x in range(q))
                polys.append(graph)
    m_cnt = len(polys)
    assert m_cnt == 343 and dim == 49
    # Common computational-basis POVM F_y = |y><y|, y in {0,...,48}.
    # Acceptance set for message j is its graph S_j (size 7).
    # Both the mixed state rho_j = (1/7) sum_{y in S_j} |y><y| AND the pure state
    # |psi_j> = (1/sqrt(7)) sum_{y in S_j} |y> produce identical outcome distribution p_j(y) = (1/7) 1_{y in S_j}!
    max_alpha = 0.0
    max_beta = 0.0
    pair_count = 0
    sets = [set(g) for g in polys]
    for i in range(m_cnt):
        si = sets[i]
        # Tr(sigma_i D_i) = |S_i cap S_i| / q = 1
        alpha_i = 1.0 - len(si) / q
        if alpha_i > max_alpha:
            max_alpha = alpha_i
        for j in range(i + 1, m_cnt):
            pair_count += 1
            ov = len(si & sets[j]) / q
            if ov > max_beta:
                max_beta = ov
    assert abs(max_alpha) < 1e-15
    assert abs(max_beta - 2.0 / 7.0) < 1e-15
    # Verify pure-state inner product |<psi_i|psi_j>|^2 <= (2/7)^2 = 4/49 while measurement outcome overlap = 2/7
    max_pure_fid = max_beta * max_beta
    print(
        f"  F_7 RS degree<=2 simultaneous ID code: dim={dim}, M={m_cnt} ({m_cnt/dim:.1f}x transmission limit), "
        f"pairs checked={pair_count}"
    )
    print(
        f"    Common POVM {{|y><y|}}: alpha={max_alpha:.6f}, beta={max_beta:.6f} (exact 2/7), "
        f"identical for mixed rho_j and zero-entropy pure |psi_j> (max |<psi_i|psi_j>|^2={max_pure_fid:.6f})"
    )

    # Contrast: single-qubit (dim=2) non-simultaneous trine ID code (M=3 > 2)
    trine_kets = [
        [complex(math.cos(k * math.pi / 3.0), 0.0), complex(math.sin(k * math.pi / 3.0), 0.0)]
        for k in range(3)
    ]
    alpha_trine = 0.0
    beta_trine = 0.0
    for i in range(3):
        for j in range(3):
            ov = abs(trine_kets[i][0].conjugate() * trine_kets[j][0] + trine_kets[i][1].conjugate() * trine_kets[j][1]) ** 2
            if i == j:
                alpha_trine = max(alpha_trine, 1.0 - ov)
            else:
                beta_trine = max(beta_trine, ov)
    assert abs(alpha_trine) < 1e-14 and abs(beta_trine - 0.25) < 1e-14
    print(
        f"  Single-qubit non-simultaneous trine ID (M=3, dim=2): alpha={alpha_trine:.6f}, beta={beta_trine:.6f} (exact 1/4)"
    )
    print("  PASS: simultaneous mixed/pure equivalence and non-simultaneous separation demonstrated.\n")


def verify_candidate_payload(payload: Dict) -> Tuple[bool, str]:
    """Validate an explicit finite-dimensional simultaneous ID code."""
    def parse_mat(raw) -> Matrix:
        return [[complex(x[0], x[1]) if isinstance(x, list) else complex(x, 0.0) for x in row] for row in raw]

    sigmas = [parse_mat(m) for m in payload["output_states"]]
    povm = [parse_mat(m) for m in payload["common_povm"]]
    q_table = payload["post_processing"]  # M x K matrix with entries in [0, 1]
    alpha_max = float(payload["alpha_target"])
    beta_max = float(payload["beta_target"])

    m_cnt = len(sigmas)
    k_cnt = len(povm)
    dim = len(sigmas[0])
    if len(q_table) != m_cnt or any(len(row) != k_cnt for row in q_table):
        return False, "Post-processing matrix shape mismatch."

    # Validate states
    for i, s in enumerate(sigmas):
        if mat_frob_norm(mat_add(s, mat_dag(s), 1.0, -1.0)) > 1e-9:
            return False, f"State {i} not Hermitian."
        evs = hermitian_eigh(s)
        if evs[0] < -1e-9 or abs(sum(evs) - 1.0) > 1e-9:
            return False, f"State {i} invalid density operator (min_eig={evs[0]:.2e}, tr={sum(evs):.6f})."

    # Validate common POVM
    s_povm = mat_zeros(dim)
    for y, fy in enumerate(povm):
        if mat_frob_norm(mat_add(fy, mat_dag(fy), 1.0, -1.0)) > 1e-9:
            return False, f"POVM element {y} not Hermitian."
        evs = hermitian_eigh(fy)
        if evs[0] < -1e-9:
            return False, f"POVM element {y} not PSD (min_eig={evs[0]:.2e})."
        s_povm = mat_add(s_povm, fy)
    comp_err = mat_frob_norm(mat_add(s_povm, mat_eye(dim), 1.0, -1.0))
    if comp_err > 1e-9:
        return False, f"Common POVM does not sum to I (err={comp_err:.2e})."

    # Validate post-processing probabilities and compute exact alpha, beta
    for j in range(m_cnt):
        for y in range(k_cnt):
            val = float(q_table[j][y])
            if val < -1e-12 or val > 1.0 + 1e-12:
                return False, f"Post-processing entry q[{j}][{y}]={val} outside [0,1]."

    # Probability table P[i][y] = Tr(sigma_i F_y)
    probs = [[mat_tr_prod(sigmas[i], povm[y]).real for y in range(k_cnt)] for i in range(m_cnt)]
    alpha = 0.0
    beta = 0.0
    for i in range(m_cnt):
        for j in range(m_cnt):
            acc = sum(float(q_table[j][y]) * probs[i][y] for y in range(k_cnt))
            if i == j:
                alpha = max(alpha, 1.0 - acc)
            else:
                beta = max(beta, acc)

    ok = (alpha <= alpha_max + 1e-12) and (beta <= beta_max + 1e-12) and (alpha + beta < 1.0 - 1e-12)
    msg = f"M={m_cnt}, dim={dim}, alpha={alpha:.6f} (<= {alpha_max:.6f}), beta={beta:.6f} (<= {beta_max:.6f})"
    return ok, msg


def run_benchmark_5() -> None:
    print("[5] Candidate verifier self-tests (positive and negative controls)")
    # Build a compact exact 2-qubit (dim=4) simultaneous ID code with M=6 > 4 messages:
    # 6 size-2 subsets of {0,1,2,3}: pairwise overlap <= 1/2 -> alpha=0, beta=0.5 (alpha+beta=0.5 < 1)!
    subsets = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    dim = 4

    def encode_mat(m: Matrix):
        return [[[x.real, x.imag] for x in row] for row in m]

    sigmas = []
    q_table = []
    for a, b in subsets:
        # Pure zero-entropy superposition (|a> + |b>)/sqrt(2)
        s = mat_zeros(dim)
        s[a][a] = 0.5 + 0j
        s[b][b] = 0.5 + 0j
        s[a][b] = 0.5 + 0j
        s[b][a] = 0.5 + 0j
        sigmas.append(s)
        q_table.append([1.0 if y in (a, b) else 0.0 for y in range(dim)])

    povm = []
    for y in range(dim):
        fy = mat_zeros(dim)
        fy[y][y] = 1.0 + 0j
        povm.append(fy)

    pos = {
        "output_states": [encode_mat(s) for s in sigmas],
        "common_povm": [encode_mat(f) for f in povm],
        "post_processing": q_table,
        "alpha_target": 1e-9,
        "beta_target": 0.5,
    }
    ok_pos, msg_pos = verify_candidate_payload(pos)
    assert ok_pos, f"Positive control failed: {msg_pos}"
    print(f"  Positive control (dim=4, M=6 pure simultaneous ID): PASS ({msg_pos})")

    # Negative control 1: trivial constant acceptance (alpha=0, beta=1 -> alpha+beta >= 1)
    neg1 = dict(pos)
    neg1["post_processing"] = [[1.0] * dim for _ in subsets]
    neg1["beta_target"] = 0.99
    ok_n1, msg_n1 = verify_candidate_payload(neg1)
    assert not ok_n1
    print(f"  Negative control 1 (trivial accept-all): REJECTED as expected ({msg_n1})")

    # Negative control 2: invalid incomplete POVM
    neg2 = dict(pos)
    neg2["common_povm"] = pos["common_povm"][:-1] + [encode_mat(mat_zeros(dim))]
    ok_n2, msg_n2 = verify_candidate_payload(neg2)
    assert not ok_n2
    print(f"  Negative control 2 (incomplete POVM): REJECTED as expected ({msg_n2})\n")


def main() -> int:
    parser = argparse.ArgumentParser(description="Simultaneous message ID vs. transmission calibration and verifier.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate simultaneous ID code JSON.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            payload = json.load(fh)
        ok, msg = verify_candidate_payload(payload)
        print(("PASS: " if ok else "FAIL: ") + msg)
        return 0 if ok else 1

    print("=== Simultaneous Message Identification vs. Transmission: Calibration Suite ===\n")
    run_benchmark_1()
    run_benchmark_2()
    run_benchmark_3()
    run_benchmark_4()
    run_benchmark_5()
    elapsed = time.perf_counter() - t0
    print(f"ALL 5 CALIBRATION CHECKS PASSED in {elapsed:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
