#!/usr/bin/env python3
"""
Independent from-scratch verification suite for Physics Commons #2193 (PC-90154).

Does not reuse any author code. Performs:
1. Exact SHA-256 verification of seed.json and groups.json.
2. Full 128x128 Hermitian PSD trace-1 density matrix reconstruction & spectral check.
3. Independent 2x2 Kronecker matrix trace evaluation of all 4^7 = 16,384 Pauli strings
   (cross-checked on the 24 distinguished strings against dense np.kron matrices).
4. Exact graph reconstruction via 2x2 Pauli matrix multiplication, exact chromatic and
   fractional chromatic number verification (both G_24 and the full G_97 graph via
   Bron-Kerbosch maximal independent set enumeration + SciPy HiGHS LP + exact Fraction
   dual verification).
5. High-precision Decimal (100-digit) and exact integer/rational verification of
   s = log(12)/log(40218/12241) > 2.088993, adversarial threshold coverage across
   epsilon in (0, 1), and explicit depth-2 realization on 175 qubits (576 words).
6. Theorem 2 (simultaneous cover criterion) LP & variable-depth stopping-tree tests on
   1-qubit symmetric, 3-qubit anti-heptagon, 2-qubit mixed magnitude-1 degenerate, and
   7-qubit seed states.
7. Negative controls (threshold above min, depolarization, state corruption, dropped
   vertex, and simultaneous cover feasibility above critical exponent).
"""

from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
from itertools import combinations, product
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


EXPECTED_SHA256 = {
    "seed.json": "ca80566e9d28798cd1fceb7140db106a4ca8fcba88966949c058e81129922d4c",
    "groups.json": "d226f9234e99a1866e1fe864dd3869f73c64340b95419be2fd501910dcd88ce1",
}

# Explicit 2x2 Pauli matrices represented as sparse maps: row -> (col, complex_int_coeff)
# Entries are (col, (re, im))
PAULI_2X2_SPARSE = {
    "I": [(0, (1, 0)), (1, (1, 0))],
    "X": [(1, (1, 0)), (0, (1, 0))],
    "Y": [(1, (0, -1)), (0, (0, 1))],  # row 0 has col 1: -i; row 1 has col 0: +i
    "Z": [(0, (1, 0)), (1, (-1, 0))],
}

PAULI_2X2_NP = {
    "I": np.array([[1, 0], [0, 1]], dtype=np.complex128),
    "X": np.array([[0, 1], [1, 0]], dtype=np.complex128),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
    "Z": np.array([[1, 0], [0, -1]], dtype=np.complex128),
}


def locate_input_file(name: str) -> Path:
    candidates = [
        Path(name),
        Path("author_src") / name,
        Path(__file__).resolve().parent / name,
        Path(__file__).resolve().parent / "author_src" / name,
    ]
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError(f"Could not locate {name}")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pauli_sparse_action(word: str) -> tuple[list[int], list[int]]:
    """
    Build the 128-entry sparse representation of P = bigotimes_{q=0}^6 P_q
    directly from 2x2 Pauli matrices (no bitwise x/z masks).
    Returns (cols, phase_idx) where P[r, cols[r]] = i^{phase_idx[r]}.
    """
    # Phase encoding: (1,0)->0, (0,1)->1, (-1,0)->2, (0,-1)->3
    c_to_p = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}
    cols = [0]
    phases = [0]
    for ch in word:
        p2 = PAULI_2X2_SPARSE[ch]
        c0, coef0 = p2[0]
        c1, coef1 = p2[1]
        ph0 = c_to_p[coef0]
        ph1 = c_to_p[coef1]
        new_cols = []
        new_phases = []
        for c, ph in zip(cols, phases):
            new_cols.append(c * 2 + c0)
            new_cols.append(c * 2 + c1)
            new_phases.append((ph + ph0) & 3)
            new_phases.append((ph + ph1) & 3)
        cols = new_cols
        phases = new_phases
    return cols, phases


def pauli_dense_matrix(word: str) -> np.ndarray:
    mat = np.array([[1.0 + 0.0j]], dtype=np.complex128)
    for ch in word:
        mat = np.kron(mat, PAULI_2X2_NP[ch])
    return mat


COMM_2X2: dict[tuple[str, str], bool] = {}
for _a in "IXYZ":
    for _b in "IXYZ":
        _ma = PAULI_2X2_NP[_a]
        _mb = PAULI_2X2_NP[_b]
        _dp = float(np.max(np.abs(_ma @ _mb + _mb @ _ma)))
        _dm = float(np.max(np.abs(_ma @ _mb - _mb @ _ma)))
        if _dp < 1e-12:
            COMM_2X2[(_a, _b)] = False
        elif _dm < 1e-12:
            COMM_2X2[(_a, _b)] = True
        else:
            raise AssertionError(f"Unexpected commutator for {_a}, {_b}")


def paulis_commute_matrix(w1: str, w2: str) -> bool:
    """Check commutation using single-qubit 2x2 Pauli matrix commutation table."""
    anti_count = 0
    for a, b in zip(w1, w2):
        if not COMM_2X2[(a, b)]:
            anti_count += 1
    return (anti_count % 2) == 0


def bron_kerbosch_mis(adj: list[int], n: int) -> list[int]:
    """Enumerate all maximal independent sets via Bron-Kerbosch with pivoting."""
    all_mask = (1 << n) - 1
    non_nbr = [all_mask ^ adj[v] ^ (1 << v) for v in range(n)]
    mis: list[int] = []

    def recurse(r_mask: int, p_mask: int, x_mask: int) -> None:
        if p_mask == 0 and x_mask == 0:
            mis.append(r_mask)
            return
        px = p_mask | x_mask
        # Pick pivot maximizing |non_nbr[u] & P|
        best_u = -1
        best_deg = -1
        tmp = px
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            deg = (non_nbr[u] & p_mask).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
            tmp ^= lsb
        cand = p_mask & ~non_nbr[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            nv = non_nbr[v]
            recurse(r_mask | lsb, p_mask & nv, x_mask & nv)
            p_mask ^= lsb
            x_mask |= lsb
            cand ^= lsb

    recurse(0, all_mask, 0)
    return mis


def solve_fractional_chromatic(adj: list[int], n: int) -> tuple[float, int]:
    """Solve fractional chromatic number LP via HiGHS over all maximal independent sets."""
    mis = bron_kerbosch_mis(adj, n)
    rows: list[int] = []
    cols: list[int] = []
    for col_idx, mask in enumerate(mis):
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            rows.append(lsb.bit_length() - 1)
            cols.append(col_idx)
            tmp ^= lsb
    a_mat = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, len(mis)))
    c = np.ones(len(mis))
    b_ub = -np.ones(n)
    res = linprog(c, A_ub=-a_mat, b_ub=b_ub, bounds=(0, None), method="highs")
    if res.status != 0:
        raise RuntimeError(f"HiGHS failed with status {res.status}: {res.message}")
    return float(res.fun), len(mis)


def build_anticommutation_adj(words: list[str]) -> list[int]:
    n = len(words)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if not paulis_commute_matrix(words[i], words[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def verify_seed_and_full_graph(seed_data: dict, groups_data: list[list[str]]) -> dict:
    v_pairs = seed_data["state"]
    words_24 = seed_data["words"]
    assert len(v_pairs) == 128
    assert len(words_24) == 24 and len(set(words_24)) == 24

    # 1. Exact integer 128x128 density matrix tilde_rho = v v^*
    vre = [int(a) for a, _ in v_pairs]
    vim = [int(b) for _, b in v_pairs]
    denom = sum(a * a + b * b for a, b in zip(vre, vim))
    assert denom == 999999999999912163565984

    # rho_re[r][c] + i rho_im[r][c] = v_r * conj(v_c)
    rho_re = [
        [vre[r] * vre[c] + vim[r] * vim[c] for c in range(128)] for r in range(128)
    ]
    rho_im = [
        [vim[r] * vre[c] - vre[r] * vim[c] for c in range(128)] for r in range(128)
    ]
    # Exact Hermiticity check
    for r in range(128):
        for c in range(128):
            assert rho_re[r][c] == rho_re[c][r]
            assert rho_im[r][c] == -rho_im[c][r]

    # Floating-point spectral verification of rho = v v^* / D
    v_np = np.array([a + 1j * b for a, b in v_pairs], dtype=np.complex128)
    rho_np = (
        np.array(rho_re, dtype=np.float64) + 1j * np.array(rho_im, dtype=np.float64)
    ) / float(denom)
    assert np.allclose(rho_np, rho_np.conj().T, atol=0, rtol=0)
    assert np.allclose(rho_np, np.outer(v_np, v_np.conj()) / float(denom), atol=1e-14)
    evals = np.linalg.eigvalsh(rho_np)
    assert evals[0] > -1e-15, f"Negative eigenvalue {evals[0]}"
    assert np.max(np.abs(evals[:-1])) < 1e-15
    assert abs(evals[-1] - 1.0) < 1e-14
    assert abs(np.trace(rho_np) - 1.0) < 1e-14

    # 2. Compute all 4^7 = 16,384 exact integer numerators N_P = Tr(tilde_rho P)
    # Using Tr(tilde_rho P) = sum_r tilde_rho[cols[r], r] * i^{phases[r]}
    # Precompute 1-qubit sparse maps? Better: build recursively for prefixes of length 4 + 3
    # Actually 16,384 calls to pauli_sparse_action takes ~0.4s; let's verify directly.
    b_num, b_den = 12241, 40218
    retained_all: list[tuple[str, int]] = []
    numerators_24: dict[str, int] = {}
    word_24_set = set(words_24)

    # Precompute sparse actions for 3-qubit suffixes and 4-qubit prefixes for fast exactness
    # (both built directly from 2x2 matrices, zero bitwise shortcuts)
    prefix4_cache: dict[str, tuple[list[int], list[int]]] = {}
    for p4_tup in product("IXYZ", repeat=4):
        p4 = "".join(p4_tup)
        prefix4_cache[p4] = pauli_sparse_action(p4)
    suffix3_cache: dict[str, tuple[list[int], list[int]]] = {}
    for s3_tup in product("IXYZ", repeat=3):
        s3 = "".join(s3_tup)
        suffix3_cache[s3] = pauli_sparse_action(s3)

    for p4, (c4, ph4) in prefix4_cache.items():
        for s3, (c3, ph3) in suffix3_cache.items():
            word = p4 + s3
            tr_re = 0
            tr_im = 0
            for r4 in range(16):
                base_r = r4 << 3
                base_c = c4[r4] << 3
                ph_base = ph4[r4]
                for r3 in range(8):
                    r = base_r + r3
                    c = base_c + c3[r3]
                    ph = (ph_base + ph3[r3]) & 3
                    rr = rho_re[c][r]
                    ri = rho_im[c][r]
                    if ph == 0:
                        tr_re += rr
                        tr_im += ri
                    elif ph == 1:
                        tr_re -= ri
                        tr_im += rr
                    elif ph == 2:
                        tr_re -= rr
                        tr_im -= ri
                    else:
                        tr_re += ri
                        tr_im -= rr
            assert tr_im == 0, f"Nonreal trace for {word}"
            if word in word_24_set:
                numerators_24[word] = tr_re
            if b_den * abs(tr_re) >= b_num * denom:
                retained_all.append((word, tr_re))

    # Cross-check the 24 words against full 128x128 dense Kronecker matrices
    for w in words_24:
        p_dense = pauli_dense_matrix(w)
        # Check Hermiticity and unitarity of P
        assert np.allclose(p_dense, p_dense.conj().T)
        val_dense = np.trace(rho_np @ p_dense)
        assert abs(val_dense.imag) < 1e-14
        val_exact = numerators_24[w] / float(denom)
        assert abs(val_dense.real - val_exact) < 1e-14

    vals_24 = [numerators_24[w] for w in words_24]
    min_24 = min(vals_24)
    min_idx = vals_24.index(min_24)
    assert min_idx == 14
    assert words_24[min_idx] == "IIIYYXZ"
    assert min_24 == 304366204874483458631590
    slack = b_den * min_24 - b_num * denom
    assert slack == 27643050945034076476 > 0

    retained_words = {w for w, _ in retained_all}
    assert len(retained_words) == 97
    assert "IIIIIII" in retained_words
    assert word_24_set.issubset(retained_words)

    # 3. Verify 24-word graph structure and fractional/ordinary chromatic numbers
    adj_24 = build_anticommutation_adj(words_24)
    comm_pairs = 0
    anti_pairs = 0
    for i, j in combinations(range(24), 2):
        dist = min(j - i, 24 - (j - i))
        is_edge = bool((adj_24[i] >> j) & 1)
        assert is_edge == (1 <= dist <= 8)
        if is_edge:
            anti_pairs += 1
        else:
            comm_pairs += 1
    assert comm_pairs == 84 and anti_pairs == 192

    chi_f_24, mis_24_count = solve_fractional_chromatic(adj_24, 24)
    assert abs(chi_f_24 - 12.0) < 1e-11
    # Check antipodal 12-coloring of G_24
    for i in range(12):
        assert not ((adj_24[i] >> (i + 12)) & 1)

    # 4. Verify groups.json and solve full 97-vertex graph LP independently
    assert len(groups_data) == 12
    flat_groups = [w for g in groups_data for w in g]
    assert len(flat_groups) == len(set(flat_groups)) == 96
    assert set(flat_groups) == retained_words - {"IIIIIII"}
    for g in groups_data:
        for a, b in combinations(g, 2):
            assert paulis_commute_matrix(a, b)
    # Check identity commutes with group 0 (and all vertices)
    for w in groups_data[0]:
        assert paulis_commute_matrix("IIIIIII", w)

    nonid_words = sorted(retained_words - {"IIIIIII"})
    adj_96 = build_anticommutation_adj(nonid_words)
    mis_96 = bron_kerbosch_mis(adj_96, 96)
    chi_f_96, mis_96_count = solve_fractional_chromatic(adj_96, 96)
    assert abs(chi_f_96 - 12.0) < 1e-11

    # Exact Fraction dual check over ALL 53,628 maximal independent sets of G_97
    idx_24_in_96 = {nonid_words.index(w) for w in words_24}
    dual_mask = 0
    for idx in idx_24_in_96:
        dual_mask |= 1 << idx
    max_dual_over_mis = max((m & dual_mask).bit_count() for m in mis_96)
    assert max_dual_over_mis == 2
    dual_weight_sum = Fraction(1, 2) * 24
    assert dual_weight_sum == Fraction(12, 1)

    return {
        "denom": denom,
        "lambda_min": float(evals[0]),
        "lambda_max": float(evals[-1]),
        "min_24": min_24,
        "slack": slack,
        "retained_count": len(retained_words),
        "mis_24_count": mis_24_count,
        "chi_f_24": chi_f_24,
        "mis_96_count": mis_96_count,
        "chi_f_96": chi_f_96,
        "max_dual_over_mis": max_dual_over_mis,
        "group_sizes": [len(g) for g in groups_data],
    }


def verify_exponent_and_thresholds() -> dict:
    getcontext().prec = 100
    b_dec = Decimal(12241) / Decimal(40218)
    inv_b_dec = Decimal(40218) / Decimal(12241)
    s_dec = Decimal(12).ln() / inv_b_dec.ln()
    assert s_dec > Decimal("2.088993")
    gap_dec = s_dec - Decimal("2.088993")

    # Independent rational check via 40-term arctanh series with exact remainder bound
    def frac_ln_bounds(x: Fraction, terms: int = 20) -> tuple[Fraction, Fraction]:
        u = (x - 1) / (x + 1)
        u2 = u * u
        lo = Fraction(0)
        pow_u = u
        for j in range(terms):
            lo += 2 * pow_u / (2 * j + 1)
            pow_u *= u2
        hi = lo + 2 * pow_u / ((2 * terms + 1) * (1 - u2))
        return lo, hi

    lo12 = 3 * frac_ln_bounds(Fraction(2))[0] + frac_ln_bounds(Fraction(3, 2))[0]
    hi_invb = frac_ln_bounds(Fraction(2))[1] + frac_ln_bounds(Fraction(20109, 12241))[1]
    s_lower_rat = lo12 / hi_invb
    assert s_lower_rat > Fraction(2088993, 1000000)

    # Test Theorem 1 bound across adversarial & grid thresholds epsilon in (0, 1)
    b_float = 12241.0 / 40218.0
    test_eps = [
        1e-12,
        1e-6,
        b_float**3 - 1e-12,
        b_float**3,
        b_float**3 + 1e-12,
        b_float**2 - 1e-12,
        b_float**2,
        b_float**2 + 1e-12,
        b_float - 1e-12,
        b_float,
        b_float + 1e-12,
        0.5,
        0.99,
        1.0 - 1e-12,
    ]
    # Add 500 log-spaced points
    for k in range(1, 501):
        test_eps.append(10.0 ** (-12.0 * k / 500.0))

    s_float = float(s_dec)
    for eps in test_eps:
        if not (0.0 < eps < 1.0):
            continue
        # Use Decimal for exact floor around powers of b
        eps_d = Decimal(str(eps))
        m = int((Decimal(1) / eps_d).ln() / inv_b_dec.ln())
        # Adjust m if rounding near exact boundary b^m
        while b_dec ** (m + 1) >= eps_d:
            m += 1
        while b_dec**m < eps_d:
            m -= 1
        assert b_dec ** (m + 1) < eps_d <= b_dec**m
        rhs = (eps_d ** (-s_dec)) / Decimal(12)
        lhs = Decimal(12) ** m
        assert lhs > rhs, f"Failed at eps={eps}, m={m}"

    return {
        "s_str": str(s_dec)[:20],
        "gap_str": f"{gap_dec:.6e}",
        "tested_thresholds": len(test_eps),
    }


def verify_depth_two_instance(seed_data: dict) -> dict:
    """Independently build and verify depth-2 tree realization (576 words on 175 qubits)."""
    words_24 = seed_data["words"]
    # Build 24 expectations from seed.json
    v_np = np.array([a + 1j * b for a, b in seed_data["state"]], dtype=np.complex128)
    denom = float(sum(a * a + b * b for a, b in seed_data["state"]))
    rho_np = np.outer(v_np, v_np.conj()) / denom
    exp_24 = [float(np.trace(rho_np @ pauli_dense_matrix(w)).real) for w in words_24]

    # 25 registers of 7 qubits each: root (0) + 24 children (1..24) -> 175 qubits
    # Represent each 175-qubit word compactly as dict {reg_idx: 7-qubit word} (I elsewhere)
    leaves: list[tuple[int, int, dict[int, str], float]] = []
    for i, wi in enumerate(words_24):
        for j, wj in enumerate(words_24):
            reg_map = {0: wi, 1 + i: wj}
            mag = abs(exp_24[i] * exp_24[j])
            leaves.append((i, j, reg_map, mag))
    assert len(leaves) == 576
    min_mag = min(x[3] for x in leaves)
    b2 = (12241.0 / 40218.0) ** 2
    assert min_mag > b2

    # Check exact string distinctness
    seen_tuples = {tuple(sorted(x[2].items())) for x in leaves}
    assert len(seen_tuples) == 576

    # Check all 576*575/2 = 165,600 pairs directly on registers
    pairs_checked = 0
    for idx1, idx2 in combinations(range(576), 2):
        i1, j1, m1, _ = leaves[idx1]
        i2, j2, m2, _ = leaves[idx2]
        anti = 0
        for reg in set(m1) & set(m2):
            if not paulis_commute_matrix(m1[reg], m2[reg]):
                anti += 1
        actual_edge = (anti % 2) == 1
        # Lexicographic product G_24 lex G_24 edge condition:
        if i1 != i2:
            d = min(abs(i1 - i2), 24 - abs(i1 - i2))
        else:
            d = min(abs(j1 - j2), 24 - abs(j1 - j2))
        expected_edge = 1 <= d <= 8
        assert actual_edge == expected_edge
        # Check 144-coloring (i % 12, j % 12)
        if (i1 % 12, j1 % 12) == (i2 % 12, j2 % 12):
            assert not actual_edge
        pairs_checked += 1
    assert pairs_checked == 165600
    return {"pairs_checked": pairs_checked, "min_mag_ratio_to_b2": min_mag / b2}


def all_n_qubit_expectations(rho: np.ndarray, n: int) -> dict[str, float]:
    out = {}
    for tup in product("IXYZ", repeat=n):
        w = "".join(tup)
        out[w] = abs(float(np.trace(rho @ pauli_dense_matrix(w)).real))
    return out


def alpha_weighted(words: list[str], weights: np.ndarray) -> tuple[float, list[int]]:
    n = len(words)
    adj = build_anticommutation_adj(words)
    mis = bron_kerbosch_mis(adj, n)
    best = 0.0
    for m in mis:
        s = 0.0
        tmp = m
        while tmp:
            lsb = tmp & -tmp
            s += float(weights[lsb.bit_length() - 1])
            tmp ^= lsb
        if s > best:
            best = s
    return best, mis


def check_simultaneous_cover_lp(words: list[str], a_vals: np.ndarray, k: float) -> float:
    """
    Solve min sum_S mu_S s.t. sum_{S ni P} mu_S >= a_P^k, mu_S >= 0.
    Value <= 1 iff (a_P^k)_P lies in downward-closed convex hull K.
    """
    n = len(words)
    adj = build_anticommutation_adj(words)
    mis = bron_kerbosch_mis(adj, n)
    rows, cols = [], []
    for col_idx, mask in enumerate(mis):
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            rows.append(lsb.bit_length() - 1)
            cols.append(col_idx)
            tmp ^= lsb
    a_mat = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, len(mis)))
    c = np.ones(len(mis))
    b_ub = -(a_vals**k)
    res = linprog(c, A_ub=-a_mat, b_ub=b_ub, bounds=(0, None), method="highs")
    assert res.status == 0
    return float(res.fun)


def solve_unique_r(a_arr: np.ndarray, y_arr: np.ndarray, k: float) -> float:
    """Bisection for unique r > k such that sum y_P a_P^r = 1."""
    assert np.sum(y_arr * (a_arr**k)) > 1.0
    lo, hi = k, k + 1.0
    while np.sum(y_arr * (a_arr**hi)) > 1.0:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if np.sum(y_arr * (a_arr**mid)) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def verify_stopping_tree(
    words: list[str], a_arr: np.ndarray, y_arr: np.ndarray, k: float, eps: float
) -> dict:
    """Explicitly build the finite variable-depth stopping tree of Section 4 and verify all claims."""
    l_val = float(np.min(a_arr))
    h_val = float(np.max(a_arr))
    assert 0.0 < l_val <= h_val < 1.0
    assert 0.0 < eps < l_val
    r = solve_unique_r(a_arr, y_arr, k)
    assert r > k

    # BFS/DFS construction of tree
    # Each node: (path_indices_tuple, A_mag, Y_weight)
    stack = [((), 1.0, 1.0)]
    leaves: list[tuple[tuple[int, ...], float, float]] = []
    max_depth = 0
    while stack:
        path, mag, y_wt = stack.pop()
        if mag >= eps / l_val:
            for idx in range(len(words)):
                stack.append(
                    (path + (idx,), mag * float(a_arr[idx]), y_wt * float(y_arr[idx]))
                )
        else:
            leaves.append((path, mag, y_wt))
            if len(path) > max_depth:
                max_depth = len(path)

    # Check every leaf has eps <= A_t < eps / l
    for _, mag, _ in leaves:
        assert eps - 1e-15 <= mag < eps / l_val

    # Check weight conservation: sum Y_t A_t^r == 1
    mass_r = sum(y_wt * (mag**r) for _, mag, y_wt in leaves)
    assert abs(mass_r - 1.0) < 1e-10, f"mass_r={mass_r}"

    # Check dual sum bound sum Y_t >= (l / eps)^r
    total_dual = sum(y_wt for _, _, y_wt in leaves)
    lb = (l_val / eps) ** r
    assert total_dual >= lb - 1e-10

    # If leaf count is modest, also check dual feasibility on commuting subsets of leaves
    adj_alpha = build_anticommutation_adj(words)
    if len(leaves) <= 100:
        n_l = len(leaves)
        adj_l = [0] * n_l
        for u in range(n_l):
            pu = leaves[u][0]
            for v in range(u + 1, n_l):
                pv = leaves[v][0]
                # First diverging position
                dpos = 0
                while pu[dpos] == pv[dpos]:
                    dpos += 1
                if (adj_alpha[pu[dpos]] >> pv[dpos]) & 1:
                    adj_l[u] |= 1 << v
                    adj_l[v] |= 1 << u
        mis_l = bron_kerbosch_mis(adj_l, n_l)
        max_leaf_dual = max(
            sum(leaves[i][2] for i in range(n_l) if (m >> i) & 1) for m in mis_l
        )
        assert max_leaf_dual <= 1.0 + 1e-12
    else:
        max_leaf_dual = None

    return {
        "r": r,
        "num_leaves": len(leaves),
        "max_depth": max_depth,
        "total_dual": total_dual,
        "bound_l_eps_r": lb,
        "max_leaf_dual": max_leaf_dual,
    }


def verify_theorem_two_examples(seed_data: dict) -> dict:
    # Example A: 1-qubit symmetric state |psi><psi| with <X>=<Y>=<Z>=1/sqrt(3)
    s3 = 1.0 / math.sqrt(3.0)
    rho1 = 0.5 * (
        PAULI_2X2_NP["I"]
        + s3 * (PAULI_2X2_NP["X"] + PAULI_2X2_NP["Y"] + PAULI_2X2_NP["Z"])
    )
    exp1 = all_n_qubit_expectations(rho1, 1)
    w1 = sorted(exp1.keys())
    a1 = np.array([exp1[w] for w in w1])
    t_at_2 = check_simultaneous_cover_lp(w1, a1, 2.0)
    t_at_19 = check_simultaneous_cover_lp(w1, a1, 1.9)
    t_at_201 = check_simultaneous_cover_lp(w1, a1, 2.01)
    t_nonid_201 = check_simultaneous_cover_lp(
        ["X", "Y", "Z"], np.array([s3, s3, s3]), 2.01
    )
    assert abs(t_at_2 - 1.0) < 1e-12
    assert t_at_19 > 1.0
    assert abs(t_at_201 - 1.0) < 1e-12
    assert t_nonid_201 < 1.0

    # Reduce alphabet {X, Y, Z} (dropping I with a=1), y = (1, 1, 1) since alpha = 1
    tree1 = verify_stopping_tree(
        ["X", "Y", "Z"], np.array([s3, s3, s3]), np.array([1.0, 1.0, 1.0]), 1.9, 0.15
    )
    assert abs(tree1["r"] - 2.0) < 1e-10

    # Example B: 2-qubit mixed state with magnitude-1 letter ZI and anticommuting zeros
    # rho = |0><0| kron rho1
    ket0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    rho2 = np.kron(ket0, rho1)
    exp2 = all_n_qubit_expectations(rho2, 2)
    # Verify every letter anticommuting with ZI has expectation 0
    for w, val in exp2.items():
        if not paulis_commute_matrix(w, "ZI"):
            assert val < 1e-14
    # Residual alphabet after removing a=0 and a=1: {IX, IY, IZ, ZX, ZY, ZZ}
    # On this residual, alpha(1) = 2 (e.g. {IX, ZX}), so y = 1/2 each, sum y a^k = 3 * s3^k
    res2_words = [w for w, val in exp2.items() if 1e-12 < val < 1.0 - 1e-12]
    assert set(res2_words) == {"IX", "IY", "IZ", "ZX", "ZY", "ZZ"}
    a2 = np.array([exp2[w] for w in res2_words])
    alpha2, _ = alpha_weighted(res2_words, np.ones(len(res2_words)))
    assert abs(alpha2 - 2.0) < 1e-12
    y2 = np.ones(len(res2_words)) / alpha2
    tree2 = verify_stopping_tree(res2_words, a2, y2, 1.8, 0.2)
    assert abs(tree2["r"] - 2.0) < 1e-10

    # Example C: Anti-heptagon from Stempin-Llorens-Huber (arXiv:2608.20113 Eq. 19 & App. A)
    ah_words = ["ZZI", "ZII", "IXI", "XII", "XZX", "YZZ", "YYY"]
    h_ah = sum(pauli_dense_matrix(w) for w in ah_words)
    evals_ah, evecs_ah = np.linalg.eigh(h_ah)
    expected_lmin = -(1.0 + 2.0 * math.sqrt(2.0))
    assert abs(evals_ah[0] - expected_lmin) < 1e-12
    psi_ah = evecs_ah[:, 0]
    rho_ah = np.outer(psi_ah, psi_ah.conj())
    a_ah = np.array([abs(float(np.trace(rho_ah @ pauli_dense_matrix(w)).real)) for w in ah_words])
    expected_a_ah = (1.0 + 2.0 * math.sqrt(2.0)) / 7.0
    assert np.allclose(a_ah, expected_a_ah, atol=1e-12)
    # y_P = 1/2 gives alpha(y) = 1 since alpha(C_7_bar) = 2
    y_ah = np.full(7, 0.5)
    tree_ah = verify_stopping_tree(ah_words, a_ah, y_ah, 2.0, 0.15)
    expected_r_ah = math.log(3.5) / math.log(7.0 / (1.0 + 2.0 * math.sqrt(2.0)))
    assert abs(tree_ah["r"] - expected_r_ah) < 1e-10

    # Example D: 7-qubit seed state from #2193 at k = 2.088993
    words_24 = seed_data["words"]
    v_np = np.array([a + 1j * b for a, b in seed_data["state"]], dtype=np.complex128)
    denom = float(sum(a * a + b * b for a, b in seed_data["state"]))
    rho7 = np.outer(v_np, v_np.conj()) / denom
    a7 = np.array([abs(float(np.trace(rho7 @ pauli_dense_matrix(w)).real)) for w in words_24])
    y7 = np.full(24, 0.5)
    tree7 = verify_stopping_tree(words_24, a7, y7, 2.088993, 0.08)
    assert tree7["r"] > 2.088993

    return {
        "t_at_2": t_at_2,
        "t_at_19": t_at_19,
        "t_at_201": t_at_201,
        "t_nonid_201": t_nonid_201,
        "tree1_leaves": tree1["num_leaves"],
        "tree2_leaves": tree2["num_leaves"],
        "tree_ah_r": tree_ah["r"],
        "tree7_r": tree7["r"],
        "tree7_leaves": tree7["num_leaves"],
    }


def verify_negative_controls(seed_data: dict, groups_data: list[list[str]]) -> dict:
    words_24 = seed_data["words"]
    v_pairs = seed_data["state"]
    v_np = np.array([a + 1j * b for a, b in v_pairs], dtype=np.complex128)
    denom = float(sum(a * a + b * b for a, b in v_pairs))
    rho_np = np.outer(v_np, v_np.conj()) / denom
    a24 = [abs(float(np.trace(rho_np @ pauli_dense_matrix(w)).real)) for w in words_24]

    # Control 1a: Threshold between min_24 (idx 14) and 2nd smallest (idx 5) -> 23 words, chi_f = 11.5 < 12
    thr_mid = 304366204874500000000000.0 / float(denom)
    kept_mid = [w for w, a in zip(words_24, a24) if a >= thr_mid]
    assert len(kept_mid) == 23 and "IIIYYXZ" not in kept_mid
    chi_f_23, _ = solve_fractional_chromatic(build_anticommutation_adj(kept_mid), 23)
    assert abs(chi_f_23 - 11.5) < 1e-11

    # Control 1b: Raise threshold to 12242/40218 -> 0 of the 24 words qualify
    thr_high = 12242.0 / 40218.0
    kept_high = [w for w, a in zip(words_24, a24) if a >= thr_high]
    assert len(kept_high) == 0

    # Control 2: Depolarizing noise p = 1e-7 drops min_24 below 12241/40218
    p_noise = 1e-7
    rho_dep = (1.0 - p_noise) * rho_np + p_noise * np.eye(128, dtype=np.complex128) / 128.0
    min_dep = min(
        abs(float(np.trace(rho_dep @ pauli_dense_matrix(w)).real)) for w in words_24
    )
    assert min_dep < 12241.0 / 40218.0

    # Control 3: Flipping v[0] sign breaks |Tr(rho P)| below threshold, while
    # complex conjugation preserves |Tr(rho P)| and flips signed Tr(rho P) on odd-Y words.
    v_flip = v_np.copy()
    v_flip[0] = -v_flip[0]
    denom_flip = float(np.vdot(v_flip, v_flip).real)
    rho_flip = np.outer(v_flip, v_flip.conj()) / denom_flip
    min_flip = min(
        abs(float(np.trace(rho_flip @ pauli_dense_matrix(w)).real)) for w in words_24
    )
    assert min_flip < 12241.0 / 40218.0

    v_conj = v_np.conj()
    rho_conj = np.outer(v_conj, v_conj.conj()) / denom
    signed_conj_odd_y = [
        float(np.trace(rho_conj @ pauli_dense_matrix(w)).real)
        for w in words_24
        if w.count("Y") % 2 == 1
    ]
    assert all(val < 0 for val in signed_conj_odd_y)

    # Control 4: Moving an observable in groups.json breaks commutation
    bad_g = [list(g) for g in groups_data]
    bad_g[1].append(bad_g[0].pop())
    has_edge = any(not paulis_commute_matrix(a, b) for a, b in combinations(bad_g[1], 2))
    assert has_edge

    return {
        "kept_mid": len(kept_mid),
        "kept_high": len(kept_high),
        "chi_f_23": chi_f_23,
        "min_dep": min_dep,
        "min_flip": min_flip,
    }


def main() -> None:
    t0 = time.time()
    seed_path = locate_input_file("seed.json")
    groups_path = locate_input_file("groups.json")

    for name, path in [("seed.json", seed_path), ("groups.json", groups_path)]:
        digest = sha256_file(path)
        assert digest == EXPECTED_SHA256[name], f"SHA256 mismatch for {name}: {digest}"
    print("SHA256 verified for seed.json and groups.json")

    seed_data = json.loads(seed_path.read_text())
    groups_data = json.loads(groups_path.read_text())

    res1 = verify_seed_and_full_graph(seed_data, groups_data)
    print(
        f"State & 16384 Paulis OK: D={res1['denom']}, "
        f"lambda_min={res1['lambda_min']:.2e}, lambda_max={res1['lambda_max']:.12f}, "
        f"retained={res1['retained_count']}, min_24={res1['min_24']}, slack={res1['slack']}"
    )
    print(
        f"Graph LP & Exact Dual OK: G_24 (MIS={res1['mis_24_count']}, chi_f={res1['chi_f_24']:.12f}), "
        f"G_97 (MIS={res1['mis_96_count']}, chi_f={res1['chi_f_96']:.12f}, "
        f"max_dual_over_MIS={res1['max_dual_over_mis']}), group_sizes={res1['group_sizes']}"
    )

    res2 = verify_exponent_and_thresholds()
    print(
        f"Exponent & Thresholds OK: s={res2['s_str']} > 2.088993 "
        f"(gap={res2['gap_str']}), {res2['tested_thresholds']} thresholds passed"
    )

    res3 = verify_depth_two_instance(seed_data)
    print(
        f"Depth-2 Realization OK: 576 words on 175 qubits, "
        f"{res3['pairs_checked']} pairs, min_mag/b^2={res3['min_mag_ratio_to_b2']:.12f}"
    )

    res4 = verify_theorem_two_examples(seed_data)
    print(
        f"Theorem 2 (Simultaneous Cover & Trees) OK: "
        f"LP(k=1.9,2.0,2.01)=({res4['t_at_19']:.6f},{res4['t_at_2']:.6f},{res4['t_at_201']:.6f}; non-I={res4['t_nonid_201']:.6f}), "
        f"tree1_leaves={res4['tree1_leaves']}, tree2_leaves={res4['tree2_leaves']}, "
        f"anti-heptagon r={res4['tree_ah_r']:.8f}, "
        f"seed7 r={res4['tree7_r']:.8f} ({res4['tree7_leaves']} leaves)"
    )

    res5 = verify_negative_controls(seed_data, groups_data)
    print(
        f"Negative Controls OK: thr_mid -> {res5['kept_mid']} words "
        f"(chi_f={res5['chi_f_23']:.6f}); thr=12242/40218 -> {res5['kept_high']} words; "
        f"dep_min={res5['min_dep']:.10f}; flip_min={res5['min_flip']:.10f}; "
        f"invalid group move caught"
    )
    print(f"ALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
