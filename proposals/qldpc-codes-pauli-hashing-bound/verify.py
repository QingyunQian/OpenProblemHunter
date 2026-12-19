#!/usr/bin/env python3
"""Deterministic calibration and candidate-checking suite for:
Quantum LDPC stabilizer codes at the Pauli hashing bound
(QIQCOP op_4830398d0c2feb5f).

Pure Python 3 standard library implementation (no third-party dependencies).
Verifies:
  1. Pauli hashing rate R_hash(p) = max{0, 1 - H(p)} vs CSS separate-decoding rate
     and finite-length benchmarks (depolarizing threshold, Kasai 2026 v2 point).
  2. Exact fixed-weight dephasing obstruction R <= 1 - h_2(q)/h_w < 1 - h_2(q)
     across (q, w) parameters, matching Guo (2026) QOP #41 item E.
  3. Exact brute-force entropy chain-rule and degeneracy accounting on the
     [[7, 1, 3]] Steane code under pure dephasing (128 errors) and depolarizing
     noise (16,384 Pauli errors).
  4. Exact 5-qubit repetition inner-code coherent information rate R_rep5(p)
     on depolarizing noise (DiVincenzo-Shor-Smolin 1998), cross-checked against
     brute-force enumeration of all 1,024 5-qubit Pauli errors, locating the
     exact positive-hashing-rate crossover p* = 0.1891460254... where concatenated
     qLDPC stabilizer codes already surpass R_hash(p) > 0.
  5. Concatenation rate/locality parameter algebra (Hamada 2002 + Leverrier-Zemor
     2022) and `--check-json` symplectic stabilizer / LDPC verifier with controls.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import defaultdict
from itertools import product
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Information-theoretic functions (base-2 bits)
# ---------------------------------------------------------------------------

def h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def H_dist(probs: Sequence[float]) -> float:
    return -sum(p * math.log2(p) for p in probs if p > 0.0)


def R_hash(p_vec: Tuple[float, float, float, float]) -> float:
    return max(0.0, 1.0 - H_dist(p_vec))


def R_css_separate(p_vec: Tuple[float, float, float, float]) -> float:
    """Rate achievable by separate bit/phase decoding of CSS codes:
    max{0, 1 - h_2(p_X + p_Y) - h_2(p_Z + p_Y)}.
    """
    _, px, py, pz = p_vec
    return max(0.0, 1.0 - h2(px + py) - h2(pz + py))


def depol_vec(p: float) -> Tuple[float, float, float, float]:
    return (1.0 - p, p / 3.0, p / 3.0, p / 3.0)


def dephasing_max_rate(q: float, w: int) -> Tuple[float, float]:
    """Fixed generator-weight w upper bound on pure dephasing (1-q, 0, 0, q):
    h_w = h_2((1 - (1 - 2q)^w)/2), R <= 1 - h_2(q)/h_w.
    """
    p_syn = 0.5 * (1.0 - (1.0 - 2.0 * q) ** w)
    hw = h2(p_syn)
    return hw, 1.0 - h2(q) / hw


def find_root_bisect(fn, lo: float, hi: float, iters: int = 80) -> float:
    f_lo = fn(lo)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if (fn(mid) > 0.0) == (f_lo > 0.0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# F_2 symplectic linear algebra for stabilizer codes
# ---------------------------------------------------------------------------

def gf2_rref(rows: Sequence[int], n_cols: int) -> Tuple[List[int], List[int]]:
    """Reduced row echelon form over F_2 for bitmask rows (bit j = col j)."""
    mat = list(rows)
    pivots: List[int] = []
    r = 0
    for col in range(n_cols):
        piv = None
        for i in range(r, len(mat)):
            if (mat[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        for i in range(len(mat)):
            if i != r and ((mat[i] >> col) & 1):
                mat[i] ^= mat[r]
        pivots.append(col)
        r += 1
    return mat[:r], pivots


def gf2_rank(rows: Sequence[int], n_cols: int) -> int:
    basis, _ = gf2_rref(rows, n_cols)
    return len(basis)


def symplectic_ip(x1: int, z1: int, x2: int, z2: int) -> int:
    return ((x1 & z2).bit_count() ^ (z1 & x2).bit_count()) & 1


def check_stabilizer_matrix(
    hx_rows: Sequence[Sequence[int]], hz_rows: Sequence[Sequence[int]]
) -> Tuple[bool, dict]:
    """Validate symplectic isotropy, compute rank/k/n, and compute LDPC (w, v)."""
    if len(hx_rows) != len(hz_rows) or not hx_rows:
        return False, {"reason": "HX and HZ must have identical nonzero row counts"}
    m = len(hx_rows)
    n = len(hx_rows[0])
    for row in list(hx_rows) + list(hz_rows):
        if len(row) != n or any(v not in (0, 1) for v in row):
            return False, {"reason": "All rows must be binary vectors of length n"}

    x_masks = [sum((v << j) for j, v in enumerate(row)) for row in hx_rows]
    z_masks = [sum((v << j) for j, v in enumerate(row)) for row in hz_rows]

    # Symplectic commutation check
    for i in range(m):
        for j in range(i + 1, m):
            if symplectic_ip(x_masks[i], z_masks[i], x_masks[j], z_masks[j]) != 0:
                return False, {
                    "reason": f"Anticommuting stabilizer generators at rows ({i}, {j})"
                }

    # Rank over F_2^{2n}
    full_rows = [x_masks[i] | (z_masks[i] << n) for i in range(m)]
    rank = gf2_rank(full_rows, 2 * n)
    k = n - rank
    if k < 0:
        return False, {"reason": f"Rank {rank} exceeds n={n}"}

    # LDPC parameters: row weight w = max Pauli support size; qubit degree v = max incidence
    row_weights = [(x_masks[i] | z_masks[i]).bit_count() for i in range(m)]
    col_degrees = [
        sum(((x_masks[i] | z_masks[i]) >> q) & 1 for i in range(m)) for q in range(n)
    ]
    w_max = max(row_weights) if row_weights else 0
    v_max = max(col_degrees) if col_degrees else 0

    # Rank-nullity decomposition r_x = dim pi_X(G), r_z = dim ker(pi_X|_G)
    r_x = gf2_rank(x_masks, n)
    r_z = rank - r_x

    return True, {
        "n": n,
        "k": k,
        "rate": k / n,
        "num_generators": m,
        "rank": rank,
        "r_x": r_x,
        "r_z": r_z,
        "max_check_weight_w": w_max,
        "max_qubit_degree_v": v_max,
    }


def exact_pauli_entropy_audit(
    hx_rows: Sequence[Sequence[int]],
    hz_rows: Sequence[Sequence[int]],
    p_vec: Tuple[float, float, float, float],
    pure_z_only: bool = False,
) -> dict:
    """Exact enumeration of Pauli errors on a small stabilizer code (n <= 8),
    computing H(E), H(S), H(L | S), H(E | S, L), and exact ML logical recovery fidelity.
    """
    ok, info = check_stabilizer_matrix(hx_rows, hz_rows)
    if not ok:
        raise ValueError(info["reason"])
    n = info["n"]
    k = info["k"]
    r = info["rank"]
    assert n <= 8, "Exact enumeration restricted to n <= 8"

    # Extract independent basis of stabilizer group G (size r)
    x_masks = [sum((v << j) for j, v in enumerate(row)) for row in hx_rows]
    z_masks = [sum((v << j) for j, v in enumerate(row)) for row in hz_rows]
    full_rows = [x_masks[i] | (z_masks[i] << n) for i in range(len(hx_rows))]
    g_basis, _ = gf2_rref(full_rows, 2 * n)
    assert len(g_basis) == r

    # Build the normalizer N(G) = G^{perp_symp} in F_2^{2n}
    # A vector (x, z) commutes with all g_i iff symplectic_ip(x, z, gx_i, gz_i) = 0
    # Equivalently H_symp * (x, z)^T = 0 where row i is (gz_i | gx_i)
    gx = [g & ((1 << n) - 1) for g in g_basis]
    gz = [g >> n for g in g_basis]
    # Construct basis of N(G) and logical coset representatives by finding vectors outside G
    norm_vecs: List[int] = []
    for vec in range(1 << (2 * n)):
        vx = vec & ((1 << n) - 1)
        vz = vec >> n
        if all(symplectic_ip(vx, vz, gx[i], gz[i]) == 0 for i in range(r)):
            norm_vecs.append(vec)
    assert len(norm_vecs) == (1 << (n + k))

    # Build symplectic dual basis for logical classes: pick 2k independent vectors in N(G) / G
    # Equivalently, construct parity-check rows extending g_basis to a Lagrangian + duals:
    # Easier and exact: generate the stabilizer subgroup G_set (size 2^r) and map each
    # error e -> syndrome s (r bits) and coset key min_{g in G} (e ^ g).
    G_set = [0]
    for g in g_basis:
        G_set += [u ^ g for u in G_set]
    assert len(G_set) == (1 << r)

    # For each syndrome, cosets of G partition all errors with that syndrome into 4^k classes
    # (for pure-Z errors, at most 2^k classes).
    pI, pX, pY, pZ = p_vec
    pauli_probs = [(0, 0, pI), (1, 0, pX), (1, 1, pY), (0, 1, pZ)]
    if pure_z_only:
        pauli_probs = [(0, 0, pI), (0, 1, pZ)]

    # Precompute stabilizer basis bitmasks for fast syndrome
    prob_S: Dict[int, float] = defaultdict(float)
    prob_SL: Dict[Tuple[int, int], float] = defaultdict(float)
    H_E = 0.0
    total_p = 0.0

    for seq in product(pauli_probs, repeat=n):
        prob = 1.0
        vx = 0
        vz = 0
        for q, (bx, bz, pq) in enumerate(seq):
            prob *= pq
            if bx:
                vx |= 1 << q
            if bz:
                vz |= 1 << q
        if prob == 0.0:
            continue
        total_p += prob
        H_E -= prob * math.log2(prob)
        vec = vx | (vz << n)
        syn = 0
        for i in range(r):
            if symplectic_ip(vx, vz, gx[i], gz[i]):
                syn |= 1 << i
        # Canonical coset representative modulo G (minimum integer in e ^ G)
        coset_rep = min(vec ^ g for g in G_set)
        prob_S[syn] += prob
        prob_SL[(syn, coset_rep)] += prob

    assert abs(total_p - 1.0) < 1e-12
    H_S = H_dist(list(prob_S.values()))
    H_SL = H_dist(list(prob_SL.values()))
    H_L_given_S = H_SL - H_S
    H_E_given_SL = H_E - H_SL

    # Exact ML logical fidelity F_e = sum_S max_L P(S, L)
    best_by_syn: Dict[int, float] = defaultdict(float)
    for (syn, _rep), p_sl in prob_SL.items():
        if p_sl > best_by_syn[syn]:
            best_by_syn[syn] = p_sl
    F_ml = sum(best_by_syn.values())

    return {
        "H_E": H_E,
        "H_S": H_S,
        "H_L_given_S": H_L_given_S,
        "H_E_given_SL": H_E_given_SL,
        "chain_rule_err": abs(H_E - (H_S + H_L_given_S + H_E_given_SL)),
        "F_ml": F_ml,
    }


# ---------------------------------------------------------------------------
# 5-qubit repetition inner code coherent information (DiVincenzo-Shor-Smolin 1998)
# ---------------------------------------------------------------------------

def rep_m_coherent_rate_closed_form(m: int, p: float) -> float:
    """Closed-form coherent information rate (1/m)[1 - sum_s P(s) H(q_s)]
    for the m-qubit phase-flip / bit-flip repetition code on depolarizing noise p.
    """
    def p_x_lz(w: int) -> Tuple[float, float]:
        tot = ((1.0 - 2.0 * p / 3.0) ** (m - w)) * ((2.0 * p / 3.0) ** w)
        diff = ((1.0 - 4.0 * p / 3.0) ** m) if w == 0 else 0.0
        return 0.5 * (tot + diff), 0.5 * (tot - diff)

    total_P = 0.0
    total_H = 0.0
    for w in range(m // 2 + 1):
        cnt = math.comb(m, w)
        if 2 * w == m:
            cnt //= 2
        pI, pZ = p_x_lz(w)
        pX, pY = p_x_lz(m - w)
        Ps = pI + pX + pY + pZ
        total_P += cnt * Ps
        total_H += cnt * Ps * H_dist([pI / Ps, pX / Ps, pY / Ps, pZ / Ps])
    assert abs(total_P - 1.0) < 1e-13
    return (1.0 - total_H) / m


def rep5_coherent_rate_bruteforce(p: float) -> float:
    """Brute-force enumeration over all 4^5 = 1024 Pauli errors on the [[5, 1]]
    repetition code (Z-stabilizers Z1Z2, Z2Z3, Z3Z4, Z4Z5).
    """
    hx = [[0, 0, 0, 0, 0] for _ in range(4)]
    hz = [
        [1, 1, 0, 0, 0],
        [0, 1, 1, 0, 0],
        [0, 0, 1, 1, 0],
        [0, 0, 0, 1, 1],
    ]
    res = exact_pauli_entropy_audit(hx, hz, depol_vec(p), pure_z_only=False)
    # Coherent information rate = (k - H(L | S)) / n
    return (1.0 - res["H_L_given_S"]) / 5.0


# ---------------------------------------------------------------------------
# Calibration suite
# ---------------------------------------------------------------------------

def run_calibration() -> int:
    t0 = time.perf_counter()
    print("=== Calibration: Quantum LDPC Stabilizer Codes at the Pauli Hashing Bound ===")
    print("Problem: QIQCOP op_4830398d0c2feb5f (exact attainment region in Pauli simplex)\n")

    # 1. Canonical Pauli hashing & CSS separate-decoding benchmarks
    p_hash_dep = find_root_bisect(lambda p: 1.0 - H_dist(depol_vec(p)), 0.1, 0.25)
    p_css_dep = find_root_bisect(lambda p: 1.0 - 2.0 * h2(2.0 * p / 3.0), 0.1, 0.25)
    r_hash_kasai_v2 = R_hash(depol_vec(0.0948))
    r_css_kasai_v2 = R_css_separate(depol_vec(0.0948))
    r_hash_kasai_v1 = R_hash(depol_vec(0.0945))
    assert abs(1.0 - H_dist(depol_vec(p_hash_dep))) < 1e-14
    assert abs(1.0 - 2.0 * h2(2.0 * p_css_dep / 3.0)) < 1e-14
    assert abs(p_hash_dep - 0.1892896249) < 1e-9
    assert abs(p_css_dep - 0.1650417967) < 1e-9
    assert r_css_kasai_v2 < 1.0 / 3.0 < r_hash_kasai_v2
    print("[PASS] 1. Depolarizing channel benchmarks:")
    print(f"          Zero-rate hashing threshold  p_hash = {p_hash_dep:.10f}")
    print(f"          Zero-rate CSS sep. threshold p_CSS  = {p_css_dep:.10f} (strictly lower)")
    print(f"          At p = 0.0948 (Kasai 2026 v2, R=1/3): R_hash = {r_hash_kasai_v2:.6f}, R_CSS = {r_css_kasai_v2:.6f}")
    print(f"          At p = 0.0945 (Kasai 2025 v1, R=1/3): R_hash = {r_hash_kasai_v1:.6f}")

    # 2. Exact fixed-weight dephasing obstruction (Guo 2026, QOP #41 item E)
    hw_01_6, rmax_01_6 = dephasing_max_rate(0.1, 6)
    rhash_01 = 1.0 - h2(0.1)
    assert abs(rhash_01 - 0.531004406410719) < 1e-12
    assert abs(rmax_01_6 - 0.506240087839313) < 1e-12
    print("\n[PASS] 2. Fixed-weight dephasing obstruction R <= 1 - h_2(q)/h_w < 1 - h_2(q):")
    for q in [0.05, 0.10, 0.11]:
        rh = 1.0 - h2(q)
        row_str = []
        for w in [4, 6, 8, 12]:
            _, rmax = dephasing_max_rate(q, w)
            assert rmax < rh
            row_str.append(f"w={w}: {rmax:.6f} (gap {rh - rmax:.6f})")
        print(f"          q={q:.2f} (R_hash={rh:.6f}): " + "; ".join(row_str))
    # Verify w=1 gives R_max = 0
    _, rmax_w1 = dephasing_max_rate(0.1, 1)
    assert abs(rmax_w1) < 1e-14

    # 3. Exact Steane [[7, 1, 3]] code entropy & degeneracy verification
    steane_h = [
        [1, 0, 1, 0, 1, 0, 1],
        [0, 1, 1, 0, 0, 1, 1],
        [0, 0, 0, 1, 1, 1, 1],
    ]
    zero_3 = [[0] * 7 for _ in range(3)]
    steane_hx = steane_h + zero_3
    steane_hz = zero_3 + steane_h
    ok_st, st_info = check_stabilizer_matrix(steane_hx, steane_hz)
    assert ok_st and st_info["n"] == 7 and st_info["k"] == 1
    assert st_info["r_x"] == 3 and st_info["r_z"] == 3 and st_info["max_check_weight_w"] == 4

    q_test = 0.1
    deph_res = exact_pauli_entropy_audit(
        steane_hx, steane_hz, (1.0 - q_test, 0.0, 0.0, q_test), pure_z_only=True
    )
    hw_st, _ = dephasing_max_rate(q_test, 4)
    assert deph_res["chain_rule_err"] < 1e-13
    assert deph_res["H_S"] <= st_info["r_x"] * hw_st + 1e-12
    assert deph_res["H_E_given_SL"] <= st_info["r_z"] * h2(q_test) + 1e-12

    dep_res = exact_pauli_entropy_audit(
        steane_hx, steane_hz, depol_vec(0.1), pure_z_only=False
    )
    assert dep_res["chain_rule_err"] < 1e-12
    assert dep_res["H_E_given_SL"] > 0.0  # nonzero stabilizer degeneracy entropy
    print("\n[PASS] 3. Exact [[7, 1, 3]] Steane code entropy & degeneracy audit:")
    print(
        f"          Dephasing (q=0.1, 128 errors): H(E)={deph_res['H_E']:.6f} = "
        f"H(S)={deph_res['H_S']:.6f} + H(L|S)={deph_res['H_L_given_S']:.6f} + "
        f"H(E|S,L)={deph_res['H_E_given_SL']:.6f} (err={deph_res['chain_rule_err']:.2e})"
    )
    print(
        f"          Bound checks: H(S) <= r_x*h_4 = {st_info['r_x']*hw_st:.6f}; "
        f"H(E|S,L) <= r_z*h_2(q) = {st_info['r_z']*h2(q_test):.6f}; F_ML = {deph_res['F_ml']:.6f}"
    )
    print(
        f"          Depolarizing (p=0.1, 16384 errors): H(E)={dep_res['H_E']:.6f}, "
        f"H(S)={dep_res['H_S']:.6f}, H(L|S)={dep_res['H_L_given_S']:.6f}, "
        f"H(E|S,L)={dep_res['H_E_given_SL']:.6f} (> 0), F_ML = {dep_res['F_ml']:.6f}"
    )

    # 4. Exact 5-qubit repetition code beating R_hash(p) > 0 on depolarizing noise
    p_cross = find_root_bisect(
        lambda p: rep_m_coherent_rate_closed_form(5, p) - (1.0 - H_dist(depol_vec(p))),
        0.18,
        p_hash_dep,
    )
    p_rep5_zero = find_root_bisect(
        lambda p: rep_m_coherent_rate_closed_form(5, p), p_hash_dep, 0.195
    )
    r_cross = R_hash(depol_vec(p_cross))
    # Cross-check closed form against brute-force 1024-error enumeration at p = 0.1892
    p_mid = 0.1892
    r5_cf = rep_m_coherent_rate_closed_form(5, p_mid)
    r5_bf = rep5_coherent_rate_bruteforce(p_mid)
    rh_mid = R_hash(depol_vec(p_mid))
    assert abs(r5_cf - r5_bf) < 1e-13
    assert r5_cf > rh_mid > 0.0
    print("\n[PASS] 4. Exact 5-qubit repetition code beating positive R_hash(p) on depolarizing noise:")
    print(f"          Exact crossover p* (R_rep5 = R_hash > 0): p* = {p_cross:.10f}, R_hash(p*) = {r_cross:.10f}")
    print(f"          Zero-rate rep5 threshold (DSS 1998)     : p_rep5 = {p_rep5_zero:.10f} (f = {1-p_rep5_zero:.6f})")
    print(f"          At p = {p_mid}: R_hash = {rh_mid:.8f} < R_rep5 = {r5_cf:.8f} (bruteforce diff = {abs(r5_cf - r5_bf):.2e})")
    print(f"          Positive-hashing-rate beating window: ({p_cross:.6f}, {p_hash_dep:.6f}) -> concatenated qLDPC > R_hash")

    # 5. Concatenation parameter accounting + validator controls
    # Example at p = 0.1892 with positive headroom Delta = r5_cf - rh_mid > 0:
    delta_headroom = r5_cf - rh_mid
    r_inner = r5_cf - 0.4 * delta_headroom
    r_outer = (rh_mid + 0.2 * delta_headroom) / r_inner
    assert 0.0 < r_outer < 1.0
    assert r_inner * r_outer > rh_mid

    # Validator controls: [[5, 1, 3]] perfect code (non-CSS!) vs anticommuting negative control
    five_hx = [
        [1, 0, 0, 1, 0],
        [0, 1, 0, 0, 1],
        [1, 0, 1, 0, 0],
        [0, 1, 0, 1, 0],
    ]
    five_hz = [
        [0, 1, 1, 0, 0],
        [0, 0, 1, 1, 0],
        [0, 0, 0, 1, 1],
        [1, 0, 0, 0, 1],
    ]
    ok5, info5 = check_stabilizer_matrix(five_hx, five_hz)
    assert ok5 and info5["n"] == 5 and info5["k"] == 1 and info5["max_check_weight_w"] == 4
    assert info5["r_x"] == 4 and info5["r_z"] == 0

    bad_hx = [[1, 0, 0], [0, 0, 0]]
    bad_hz = [[0, 0, 0], [1, 0, 0]]
    ok_bad, info_bad = check_stabilizer_matrix(bad_hx, bad_hz)
    assert not ok_bad and "Anticommuting" in info_bad["reason"]

    elapsed = time.perf_counter() - t0
    print("\n[PASS] 5. Concatenation algebra & symplectic stabilizer validator controls:")
    print(f"          Headroom concat at p=0.1892: R_inner={r_inner:.8f}, R_outer={r_outer:.6f} -> R_tot={r_inner*r_outer:.8f} > R_hash={rh_mid:.8f}")
    print(f"          Non-CSS [[5, 1, 3]] check  : ok={ok5}, k={info5['k']}, w={info5['max_check_weight_w']}, v={info5['max_qubit_degree_v']}, (r_x,r_z)=({info5['r_x']},{info5['r_z']})")
    print(f"          Anticommuting neg. control : ok={ok_bad} ({info_bad['reason']})")
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s.")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Calibration and candidate verifier for qLDPC codes at the Pauli hashing bound."
    )
    parser.add_argument(
        "--check-json",
        type=str,
        default=None,
        help="Path to JSON file with keys HX, HZ (binary matrices) and optional p_vec=[pI,pX,pY,pZ].",
    )
    args = parser.parse_args(argv)

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ok, info = check_stabilizer_matrix(data.get("HX", []), data.get("HZ", []))
        out = {"valid_stabilizer_code": ok, **info}
        if ok and "p_vec" in data:
            pv = tuple(float(x) for x in data["p_vec"])
            if len(pv) == 4 and abs(sum(pv) - 1.0) < 1e-9 and all(x >= 0.0 for x in pv):
                out["R_hash"] = R_hash(pv)
                out["R_css_separate"] = R_css_separate(pv)
                if info["n"] <= 8:
                    pure_z = (pv[1] == 0.0 and pv[2] == 0.0)
                    out["exact_pauli_audit"] = exact_pauli_entropy_audit(
                        data["HX"], data["HZ"], pv, pure_z_only=pure_z
                    )
        print(json.dumps(out, indent=2))
        return 0 if ok else 2

    return run_calibration()


if __name__ == "__main__":
    sys.exit(main())
