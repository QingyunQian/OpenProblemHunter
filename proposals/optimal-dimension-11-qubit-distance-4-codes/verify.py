#!/usr/bin/env python3
"""Deterministic calibration and candidate-verification suite for:
Optimal logical dimension of 11-qubit distance-4 quantum codes (QIQCOP op_3ca7a14810280d8c).

Pure Python 3 standard library only (no external packages).
Verifies:
  1. Explicit pure [[11, 2, 4]]_2 stabilizer / CWS code on the circulant graph C_11(1, 2),
     including exact bit-packed 2048 x 4 Hilbert-space Knill-Laflamme verification across
     all 4,984 eleven-qubit Pauli operators of weight <= 3, exact Shor-Laflamme weight
     enumerators (A, B, S), weight-4 logical negative control, and comparison with the
     shortened [[11, 1, 5]]_2 dodecacode (covering radius 3).
  2. Exact rational (fractions.Fraction) Krawtchouk-shadow LP dual certificate proving
     K <= 38/5 = 7.6 (hence K_max^(2)(11, 4) <= 7) for arbitrary degenerate/nonadditive
     codes, plus the neighboring n = 10, d = 4 certificate K <= 28/5 = 5.6.
  3. Exact integer LP-feasible pure weight enumerator at K = 7 (showing why shadow LP
     alone leaves K in {5, 6, 7} open).
  4. Positive and negative controls, plus --check-json candidate checking for stabilizer
     codes, explicit complex isometries V (2048 x K), and candidate weight enumerators.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from typing import Dict, List, Sequence, Tuple

N_QUBITS = 11
DIM_HILBERT = 1 << N_QUBITS  # 2048


# ============================================================================
# Pauli & Symplectic Utilities
# ============================================================================
def pauli_weight(xm: int, zm: int) -> int:
    return (xm | zm).bit_count()


def symp_inner(x1: int, z1: int, x2: int, z2: int) -> int:
    return ((x1 & z2).bit_count() ^ (z1 & x2).bit_count()) & 1


def pauli_to_str(xm: int, zm: int, n: int = N_QUBITS) -> str:
    return "".join("IXZY"[((xm >> j) & 1) | (((zm >> j) & 1) << 1)] for j in range(n))


def str_to_pauli(s: str) -> Tuple[int, int]:
    xm = zm = 0
    for j, ch in enumerate(s.strip().upper()):
        if ch == "I":
            continue
        elif ch == "X":
            xm |= 1 << j
        elif ch == "Z":
            zm |= 1 << j
        elif ch == "Y":
            xm |= 1 << j
            zm |= 1 << j
        else:
            raise ValueError(f"Invalid Pauli character {ch!r} in {s!r}")
    return xm, zm


def krawtchouk(j: int, i: int, n: int) -> int:
    """Quantum (q = 4) Krawtchouk polynomial K_j(i; n)."""
    total = 0
    for s in range(j + 1):
        if s <= i and j - s <= n - i:
            total += ((-1) ** s) * (3 ** (j - s)) * math.comb(i, s) * math.comb(n - i, j - s)
    return total


def macwilliams_and_shadow(A: Sequence[Fraction], n: int) -> Tuple[List[Fraction], List[Fraction]]:
    """Compute exact quantum MacWilliams transform B_j and shadow enumerator S_j."""
    denom = 1 << n
    B: List[Fraction] = []
    S: List[Fraction] = []
    for j in range(n + 1):
        bj = sum(krawtchouk(j, i, n) * A[i] for i in range(n + 1)) / denom
        sj = sum(((-1) ** i) * krawtchouk(j, i, n) * A[i] for i in range(n + 1)) / denom
        B.append(bj)
        S.append(sj)
    return B, S


# ============================================================================
# Check 1: Explicit Pure [[11, 2, 4]]_2 Code on Circulant Graph C_11(1, 2)
# ============================================================================
def build_c11_12_code() -> Dict[str, object]:
    """Construct the pure [[11, 2, 4]]_2 graph-stabilizer code on C_11(1, 2)."""
    adj = [0] * N_QUBITS
    for i in range(N_QUBITS):
        for step in (1, 2):
            adj[i] |= (1 << ((i + step) % N_QUBITS)) | (1 << ((i - step) % N_QUBITS))

    # Two Z-type logical word generators (orthogonal complement defines the 9 stabilizer gens)
    u = int("00010111101", 2)  # {0, 2, 3, 4, 5, 7}
    v = int("01001010111", 2)  # {0, 1, 2, 4, 6, 9}
    words = [0, u, v, u ^ v]

    # Basis of {u, v}^perp in F_2^{11} -> 9 independent stabilizer generators
    basis_h: List[int] = []
    for h in range(1, DIM_HILBERT):
        if (h & u).bit_count() % 2 == 0 and (h & v).bit_count() % 2 == 0:
            x = h
            for b in basis_h:
                x = min(x, x ^ b)
            if x:
                basis_h.append(x)
                basis_h.sort(reverse=True)
                if len(basis_h) == 9:
                    break
    assert len(basis_h) == 9

    gens: List[Tuple[int, int]] = []
    for h in basis_h:
        zm = 0
        for i in range(N_QUBITS):
            if (h >> i) & 1:
                zm ^= adj[i]
        gens.append((h, zm))

    return {"adj": adj, "words": words, "gens": gens}


def check_pure_11_2_4_code() -> Dict[str, object]:
    code = build_c11_12_code()
    adj: List[int] = code["adj"]  # type: ignore[assignment]
    words: List[int] = code["words"]  # type: ignore[assignment]
    gens: List[Tuple[int, int]] = code["gens"]  # type: ignore[assignment]

    # 1a. Verify commutativity and full stabilizer group size 2^9 = 512
    for i in range(9):
        for j in range(i + 1, 9):
            assert symp_inner(*gens[i], *gens[j]) == 0, "Generators do not commute"

    stab = [(0, 0)]
    for gx, gz in gens:
        stab += [(x ^ gx, z ^ gz) for x, z in stab]
    stab_set = set(stab)
    assert len(stab_set) == 512

    A_int = [0] * (N_QUBITS + 1)
    for x, z in stab_set:
        A_int[pauli_weight(x, z)] += 16  # normalized A_0 = K^2 = 16
    assert A_int == [16, 0, 0, 0, 32, 112, 576, 1776, 2256, 1744, 1216, 464]
    A_frac = [Fraction(a) for a in A_int]
    B_frac, S_frac = macwilliams_and_shadow(A_frac, N_QUBITS)
    assert B_frac[0] == 4 and B_frac[1] == 0 and B_frac[2] == 0 and B_frac[3] == 0
    assert B_frac[4] == 272  # 68 weight-4 normalizer elements * K=4
    assert all(4 * B_frac[j] >= A_frac[j] for j in range(N_QUBITS + 1))
    assert all(s >= 0 for s in S_frac)

    # 1b. Exact bit-packed 2048 x 4 Hilbert-space Knill-Laflamme check on ALL 4,984 Paulis of wt <= 3!
    # Graph state |G> has real amplitudes (+1/-1)/sqrt(2048):
    #   sign(x) = (-1)^{sum_{i<j, (i,j) in E} x_i x_j}
    # Word codeword |psi_a> = Z^{words[a]} |G> has sign_a(x) = sign(x) * (-1)^{words[a] . x}.
    base_sign = [0] * DIM_HILBERT
    edges = [(i, j) for i in range(N_QUBITS) for j in range(i + 1, N_QUBITS) if (adj[i] >> j) & 1]
    for x in range(DIM_HILBERT):
        parity = 0
        for i, j in edges:
            parity ^= ((x >> i) & 1) & ((x >> j) & 1)
        base_sign[x] = parity  # 0 means +1, 1 means -1

    # Build 2048-bit integer masks for the 4 basis codewords (bit x is 1 iff amplitude is -2^{-11/2})
    cw_bits: List[int] = []
    for w in words:
        mask = 0
        for x in range(DIM_HILBERT):
            bit = base_sign[x] ^ ((w & x).bit_count() & 1)
            if bit:
                mask |= 1 << x
        cw_bits.append(mask)

    # Verify V^\dagger V = I_4 exactly
    for a in range(4):
        for b in range(4):
            diff = (cw_bits[a] ^ cw_bits[b]).bit_count()
            ip_num = DIM_HILBERT - 2 * diff  # exact numerator over 2048
            expected = DIM_HILBERT if a == b else 0
            assert ip_num == expected, f"Orthonormality failed at ({a},{b}): {ip_num}"

    # Precompute single-qubit Z-sign masks (bit x is 1 iff bit j of x is 1)
    z_single_mask = [0] * N_QUBITS
    for j in range(N_QUBITS):
        m = 0
        for x in range(DIM_HILBERT):
            if (x >> j) & 1:
                m |= 1 << x
        z_single_mask[j] = m

    # Verify ALL 4,983 nonidentity Paulis E = i^{wt(x&z)} X^x Z^z with 1 <= wt(x|z) <= 3!
    # Note: for fixed X-mask xm, E |psi_b> has entry at index x equal to:
    #   i^{wt(xm & zm)} * (-1)^{(zm & (x ^ xm)) + bit_b(x ^ xm)}
    # Up to the global scalar phase i^{wt(xm & zm)} * (-1)^{wt(xm & zm)}, the exact overlap
    # <psi_a | X^xm Z^zm | psi_b> (scaled by 2048) is determined by XORing cw_bits[a],
    # permuted cw_bits[b](x ^ xm), and the Z-phase mask for zm!
    # We iterate over all 232 X-masks xm of weight 0..3, permute cw_bits once per xm,
    # and test every Z-mask zm such that 1 <= wt(xm | zm) <= 3.
    total_tested = 0
    max_kl_err = 0

    def permute_mask(bits: int, xm: int) -> int:
        if xm == 0:
            return bits
        out = 0
        for x in range(DIM_HILBERT):
            if (bits >> (x ^ xm)) & 1:
                out |= 1 << x
        return out

    x_masks: List[int] = [0]
    for w in range(1, 4):
        for pos in combinations(range(N_QUBITS), w):
            m = 0
            for p in pos:
                m |= 1 << p
            x_masks.append(m)
    assert len(x_masks) == 1 + 11 + 55 + 165  # 232

    for xm in x_masks:
        wx = xm.bit_count()
        perm_cw = [permute_mask(cb, xm) for cb in cw_bits]
        # Choose support of zm: can overlap with xm (giving Y) plus up to (3 - wx) extra qubits outside xm
        x_bits = [j for j in range(N_QUBITS) if (xm >> j) & 1]
        non_x_bits = [j for j in range(N_QUBITS) if not ((xm >> j) & 1)]
        # Generate all subsets of x_bits (size 0..wx) and subsets of non_x_bits of size 0..(3-wx)
        x_subs: List[Tuple[int, int]] = [(0, 0)]
        for r in range(1, len(x_bits) + 1):
            for comb in combinations(x_bits, r):
                zm_part = 0
                pm_part = 0
                for j in comb:
                    zm_part |= 1 << j
                    pm_part ^= z_single_mask[j]
                x_subs.append((zm_part, pm_part))

        nx_subs: List[Tuple[int, int]] = [(0, 0)]
        for r in range(1, 3 - wx + 1):
            for comb in combinations(non_x_bits, r):
                zm_part = 0
                pm_part = 0
                for j in comb:
                    zm_part |= 1 << j
                    pm_part ^= z_single_mask[j]
                nx_subs.append((zm_part, pm_part))

        for zm1, pm1 in x_subs:
            for zm2, pm2 in nx_subs:
                zm = zm1 | zm2
                if xm == 0 and zm == 0:
                    continue
                pm = pm1 ^ pm2
                # Check all 16 entries <psi_a | X^xm Z^zm | psi_b> == 0 (pure code!)
                for a in range(4):
                    ba = cw_bits[a] ^ pm
                    for b in range(4):
                        diff = (ba ^ perm_cw[b]).bit_count()
                        ip_num = DIM_HILBERT - 2 * diff
                        if abs(ip_num) > max_kl_err:
                            max_kl_err = abs(ip_num)
                total_tested += 1

    assert total_tested == 33 + 495 + 4455  # 4,983
    assert max_kl_err == 0, f"Knill-Laflamme failure: max integer numerator = {max_kl_err}"

    # 1c. Weight-4 negative control: find an explicit weight-4 logical operator and verify KL violation
    w4_logical: Tuple[int, int] | None = None
    w4_comm_count = 0
    for pos in combinations(range(N_QUBITS), 4):
        for vals in product((1, 2, 3), repeat=4):
            xm = zm = 0
            for p, val in zip(pos, vals):
                if val & 1:
                    xm |= 1 << p
                if val & 2:
                    zm |= 1 << p
            if all(symp_inner(xm, zm, gx, gz) == 0 for gx, gz in gens):
                w4_comm_count += 1
                if (xm, zm) not in stab_set and w4_logical is None:
                    w4_logical = (xm, zm)
    assert w4_comm_count == 68 and w4_logical is not None
    # Directly verify V^\dagger E_4 V != c I_4 on the 2048 x 4 isometry
    lx, lz = w4_logical
    perm_l = [permute_mask(cb, lx) for cb in cw_bits]
    pm_l = 0
    for j in range(N_QUBITS):
        if (lz >> j) & 1:
            pm_l ^= z_single_mask[j]
    mat_l = [
        [DIM_HILBERT - 2 * ((cw_bits[a] ^ pm_l ^ perm_l[b]).bit_count()) for b in range(4)]
        for a in range(4)
    ]
    diag_l = [mat_l[a][a] for a in range(4)]
    off_l = max(abs(mat_l[a][b]) for a in range(4) for b in range(4) if a != b)
    is_scalar_l = (off_l == 0) and (len(set(diag_l)) == 1)
    assert not is_scalar_l, "Weight-4 logical operator unexpectedly satisfied KL!"

    # 1d. Shortened [[11, 1, 5]]_2 dodecacode covering-radius-3 calibration (CRSS98)
    g12 = str_to_pauli("ZXIXIIXIIXIX")
    def rot12(m: int, k: int) -> int:
        return ((m << k) | (m >> (12 - k))) & 0xFFF
    gens12 = [(rot12(g12[0], k), rot12(g12[1], k)) for k in range(12)]
    st12 = [(0, 0)]
    for gx, gz in gens12:
        st12 += [(x ^ gx, z ^ gz) for x, z in st12]
    st12_set = set(st12)
    assert len(st12_set) == 4096
    s11 = [(x & 0x7FF, z & 0x7FF) for x, z in st12_set if ((x >> 11) & 1) == 0 and ((z >> 11) & 1) == 0]
    assert len(s11) == 1024
    basis10: List[int] = []
    for x, z in s11:
        v_int = (x << 11) | z
        for b in basis10:
            v_int = min(v_int, v_int ^ b)
        if v_int:
            basis10.append(v_int)
            basis10.sort(reverse=True)
    gens10 = [(b >> 11, b & 0x7FF) for b in basis10]
    assert len(gens10) == 10
    A_dodec_11 = [0] * 12
    for x, z in s11:
        A_dodec_11[pauli_weight(x, z)] += 1
    assert A_dodec_11 == [1, 0, 0, 0, 0, 0, 198, 0, 495, 0, 330, 0]
    # Check covering radius 3: all 1024 syndromes are hit by weight <= 3
    seen_syn = {0}
    for w in range(1, 4):
        for pos in combinations(range(11), w):
            for vals in product((1, 2, 3), repeat=w):
                xm = zm = 0
                for p, val in zip(pos, vals):
                    if val & 1:
                        xm |= 1 << p
                    if val & 2:
                        zm |= 1 << p
                syn = 0
                for idx, (gx, gz) in enumerate(gens10):
                    if symp_inner(xm, zm, gx, gz):
                        syn |= 1 << idx
                seen_syn.add(syn)
    assert len(seen_syn) == 1024

    return {
        "generators": [pauli_to_str(gx, gz) for gx, gz in gens],
        "A": A_int,
        "B": [int(x) for x in B_frac],
        "S_nonneg": all(s >= 0 for s in S_frac),
        "tested_paulis_le3": total_tested,
        "max_kl_int_error": max_kl_err,
        "w4_commuting": w4_comm_count,
        "w4_logical_example": pauli_to_str(*w4_logical),
        "w4_logical_offdiag_int": off_l,
        "w4_logical_diag_int": diag_l,
        "dodecacode_11_1_5_A": A_dodec_11,
        "dodecacode_11_1_5_syndromes_wt_le3": len(seen_syn),
    }


# ============================================================================
# Check 2: Exact Rational Krawtchouk-Shadow LP Dual Certificates
# ============================================================================
def check_exact_lp_certificates() -> Dict[str, object]:
    # 2a. Target (n = 11, d = 4): exact certificate proving K <= 38/5 = 7.6 (no purity/additivity)
    c11 = [19, 9, 3, 1]
    s11 = [14, 4, 2]
    H11 = [
        sum(c11[j] * krawtchouk(j, i, 11) for j in range(4))
        - ((-1) ** i) * sum(s11[j] * krawtchouk(j, i, 11) for j in range(3))
        for i in range(12)
    ]
    assert H11 == [5120, 5120, 2048, 2048, 512, 512, 0, 0, 0, 0, 0, 0]
    # Exact coefficients in: sum_{i=0}^{11} (K*H11[i]/2048 - c11[i]) A_i + K*(14 S_0 + 4 S_1 + 2 S_2) = 0
    # At K > 38/5: check strict positivity of A_0 term and nonnegativity of all remaining terms!
    K_crit_11 = Fraction(2048 * c11[0], H11[0])
    assert K_crit_11 == Fraction(38, 5)
    for i in range(1, 4):
        thresh_i = Fraction(2048 * c11[i], H11[i])
        assert thresh_i < K_crit_11, f"Coeff i={i} threshold {thresh_i} not below {K_crit_11}"
    assert all(h >= 0 for h in H11[4:])
    # Explicitly verify contradiction at K = 8 (smallest excluded integer)
    K_test = Fraction(8, 1)
    coeffs_at_8 = [K_test * Fraction(H11[i], 2048) - (c11[i] if i < 4 else 0) for i in range(12)]
    assert coeffs_at_8[0] == Fraction(1, 1) and all(c >= 0 for c in coeffs_at_8)

    # 2b. Neighboring (n = 10, d = 4): exact certificate proving K <= 28/5 = 5.6
    c10 = [28, 12, 4, 1]
    s10 = [8, 4]
    H10 = [
        sum(c10[j] * krawtchouk(j, i, 10) for j in range(4))
        - ((-1) ** i) * sum(s10[j] * krawtchouk(j, i, 10) for j in range(2))
        for i in range(11)
    ]
    assert H10 == [5120, 3584, 2048, 1280, 512, 256, 0, 0, 0, 0, 0]
    K_crit_10 = Fraction(1024 * c10[0], H10[0])
    assert K_crit_10 == Fraction(28, 5)
    for i in range(1, 4):
        assert Fraction(1024 * c10[i], H10[i]) < K_crit_10
    assert all(h >= 0 for h in H10[4:])

    # 2c. Exact integer LP-feasible pure weight enumerator at K = 7 for (11, 4)
    A7 = [Fraction(x) for x in [49, 0, 0, 0, 0, 0, 1134, 3360, 4095, 2800, 1890, 1008]]
    B7, S7 = macwilliams_and_shadow(A7, 11)
    assert sum(A7) == 2048 * 7
    assert [int(x) for x in B7] == [7, 0, 0, 0, 840, 2772, 7770, 17220, 26145, 25900, 15414, 4284]
    assert all(7 * B7[j] == A7[j] for j in range(4))
    assert all(7 * B7[j] >= A7[j] for j in range(4, 12))
    assert all(s >= 0 for s in S7)
    # Cross-check that our exact dual identity evaluates identically to 0 on (K=7, A7, S7)!
    lhs_check = sum((Fraction(7) * Fraction(H11[i], 2048) - (c11[i] if i < 4 else 0)) * A7[i] for i in range(12))
    lhs_check += Fraction(7) * (14 * S7[0] + 4 * S7[1] + 2 * S7[2])
    assert lhs_check == 0

    return {
        "H11": H11,
        "K_LP_11_4": str(K_crit_11),
        "K_LP_11_4_float": float(K_crit_11),
        "K_LP_11_4_int_bound": 7,
        "coeffs_at_K8": [str(x) for x in coeffs_at_8],
        "H10": H10,
        "K_LP_10_4": str(K_crit_10),
        "K_LP_10_4_float": float(K_crit_10),
        "K7_feasible_A": [int(x) for x in A7],
        "K7_feasible_B": [int(x) for x in B7],
        "K7_feasible_S": [str(x) for x in S7],
    }


# ============================================================================
# Candidate Checker (--check-json) & Internal Positive/Negative Controls
# ============================================================================
def verify_candidate_dict(data: Dict[str, object], tol: float = 1e-8) -> Tuple[bool, str]:
    ctype = data.get("type")
    if ctype == "stabilizer":
        gen_strs = data.get("generators")
        if not isinstance(gen_strs, list) or not gen_strs:
            return False, "Missing non-empty 'generators' list"
        gens = [str_to_pauli(str(s)) for s in gen_strs]
        if any(len(str(s).strip()) != N_QUBITS for s in gen_strs):
            return False, f"Every generator must have length {N_QUBITS}"
        # Check pairwise commutativity
        for i in range(len(gens)):
            for j in range(i + 1, len(gens)):
                if symp_inner(*gens[i], *gens[j]) != 0:
                    return False, f"Generators {i} and {j} anticommute"
        # Check linear independence over F_2
        stab = [(0, 0)]
        for gx, gz in gens:
            stab += [(x ^ gx, z ^ gz) for x, z in stab]
        stab_set = set(stab)
        if len(stab_set) != (1 << len(gens)):
            return False, "Generators are not linearly independent"
        K = 1 << (N_QUBITS - len(gens))
        # Check all weight 1..3 Paulis: every commuting Pauli must lie in stab_set
        for w in range(1, 4):
            for pos in combinations(range(N_QUBITS), w):
                for vals in product((1, 2, 3), repeat=w):
                    xm = zm = 0
                    for p, val in zip(pos, vals):
                        if val & 1:
                            xm |= 1 << p
                        if val & 2:
                            zm |= 1 << p
                    if all(symp_inner(xm, zm, gx, gz) == 0 for gx, gz in gens):
                        if (xm, zm) not in stab_set:
                            return False, f"Undetected weight-{w} logical error {pauli_to_str(xm, zm)}"
        min_stab_w = min(pauli_weight(x, z) for x, z in stab_set if (x, z) != (0, 0))
        purity = "pure" if min_stab_w >= 4 else f"impure (min stabilizer weight {min_stab_w})"
        return True, f"Valid [[11, {N_QUBITS - len(gens)}, >=4]]_2 stabilizer code (K={K}, {purity})"

    elif ctype == "isometry":
        # Explicit 2048 x K complex matrix V = V_real + i V_imag (list of 2048 rows of length K)
        Vr = data.get("V_real")
        Vi = data.get("V_imag")
        if not isinstance(Vr, list) or len(Vr) != DIM_HILBERT:
            return False, f"V_real must be a list of {DIM_HILBERT} rows"
        K = len(Vr[0])
        if K <= 0:
            return False, "Logical dimension K must be positive"
        if Vi is None:
            Vi = [[0.0] * K for _ in range(DIM_HILBERT)]
        V = [[complex(float(Vr[r][c]), float(Vi[r][c])) for c in range(K)] for r in range(DIM_HILBERT)]
        # Check V^\dagger V = I_K
        max_ortho = 0.0
        for a in range(K):
            for b in range(K):
                ip = sum(V[x][a].conjugate() * V[x][b] for x in range(DIM_HILBERT))
                target = 1.0 if a == b else 0.0
                max_ortho = max(max_ortho, abs(ip - target))
        if max_ortho > tol:
            return False, f"Isometry check failed: max |V^dag V - I_K| = {max_ortho:.3e}"
        # Check all 4,983 nonidentity Paulis of weight <= 3
        max_kl = 0.0
        for w in range(1, 4):
            for pos in combinations(range(N_QUBITS), w):
                for vals in product((1, 2, 3), repeat=w):
                    xm = zm = 0
                    for p, val in zip(pos, vals):
                        if val & 1:
                            xm |= 1 << p
                        if val & 2:
                            zm |= 1 << p
                    # Compute M_{ab} = <v_a | X^xm Z^zm | v_b> (global phase i^{wt(xm&zm)} cancels in scalar check)
                    M = [[0j] * K for _ in range(K)]
                    for x in range(DIM_HILBERT):
                        y = x ^ xm
                        sgn = -1.0 if ((zm & y).bit_count() & 1) else 1.0
                        vx = V[x]
                        vy = V[y]
                        for a in range(K):
                            ca = vx[a].conjugate() * sgn
                            if ca == 0j:
                                continue
                            row_a = M[a]
                            for b in range(K):
                                row_a[b] += ca * vy[b]
                    tr_val = sum(M[a][a] for a in range(K)) / K
                    for a in range(K):
                        for b in range(K):
                            err = abs(M[a][b] - (tr_val if a == b else 0.0))
                            if err > max_kl:
                                max_kl = err
                    if max_kl > tol:
                        return False, f"KL failed at weight-{w} Pauli {pauli_to_str(xm, zm)}: err={max_kl:.3e}"
        return True, f"Valid ((11, {K}, >=4))_2 quantum code isometry (max_ortho={max_ortho:.2e}, max_KL={max_kl:.2e})"

    elif ctype == "enumerator":
        K_val = Fraction(str(data["K"]))
        A_raw = data["A"]
        if not isinstance(A_raw, list) or len(A_raw) != N_QUBITS + 1:
            return False, f"A must have length {N_QUBITS + 1}"
        A = [Fraction(str(x)) for x in A_raw]
        if A[0] != K_val * K_val:
            return False, f"A_0 must equal K^2 = {K_val * K_val}, got {A[0]}"
        if any(a < 0 for a in A):
            return False, "A_i must be nonnegative"
        if sum(A) != DIM_HILBERT * K_val:
            return False, f"sum(A) must equal 2048*K = {DIM_HILBERT * K_val}, got {sum(A)}"
        B, S = macwilliams_and_shadow(A, N_QUBITS)
        for j in range(4):
            if K_val * B[j] != A[j]:
                return False, f"Knill-Laflamme violated at j={j}: K*B_j={K_val*B[j]} != A_j={A[j]}"
        for j in range(4, N_QUBITS + 1):
            if K_val * B[j] < A[j]:
                return False, f"Cauchy-Schwarz violated at j={j}: K*B_j={K_val*B[j]} < A_j={A[j]}"
        for j in range(N_QUBITS + 1):
            if S[j] < 0:
                return False, f"Shadow negativity at j={j}: S_j={S[j]}"
        return True, f"LP-feasible weight enumerator for ((11, {K_val}, >=4))_2"

    return False, f"Unknown candidate type {ctype!r}; expected 'stabilizer', 'isometry', or 'enumerator'"


def run_controls(code_res: Dict[str, object], lp_res: Dict[str, object]) -> Dict[str, str]:
    gens = code_res["generators"]
    # Positive control 1: valid [[11, 2, 4]]_2 stabilizer
    ok_pos1, msg_pos1 = verify_candidate_dict({"type": "stabilizer", "generators": gens})
    assert ok_pos1, f"Positive control 1 failed: {msg_pos1}"

    # Positive control 2: LP-feasible K=7 enumerator
    ok_pos2, msg_pos2 = verify_candidate_dict({"type": "enumerator", "K": 7, "A": lp_res["K7_feasible_A"]})
    assert ok_pos2, f"Positive control 2 failed: {msg_pos2}"

    # Negative control 1: drop one generator -> [[11, 3, d]]_2 (K=8), must fail d>=4!
    ok_neg1, msg_neg1 = verify_candidate_dict({"type": "stabilizer", "generators": gens[:-1]})
    assert not ok_neg1, "Negative control 1 unexpectedly passed!"

    # Negative control 2: K=8 enumerator with exact normalization sum(A) = 2048*8 = 16384,
    # must still fail Knill-Laflamme / shadow constraints by the exact K <= 38/5 certificate!
    A8_bad = [64, 0, 0, 0, 0, 0, 1134, 3360, 4095, 2800, 1890, 3041]
    ok_neg2, msg_neg2 = verify_candidate_dict({"type": "enumerator", "K": 8, "A": A8_bad})
    assert not ok_neg2, "Negative control 2 unexpectedly passed!"

    return {
        "positive_stabilizer_11_2_4": msg_pos1,
        "positive_enumerator_K7": msg_pos2,
        "negative_dropped_gen_K8": msg_neg1,
        "negative_enumerator_K8": msg_neg2,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify calibration benchmarks and candidates for ((11, K, 4))_2 codes.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate file to verify.")
    args = parser.parse_args()

    if args.check_json:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            cand = json.load(fh)
        ok, msg = verify_candidate_dict(cand)
        print(f"CANDIDATE_CHECK: {'PASS' if ok else 'FAIL'} — {msg}")
        return 0 if ok else 1

    t0 = time.perf_counter()
    print("=== Calibration Suite: Optimal Dimension of 11-Qubit Distance-4 Quantum Codes ===")
    print(f"Parameters: n = {N_QUBITS}, delta = 4 (detecting all 4,983 nonidentity Paulis of weight 1..3)")
    print()

    code_res = check_pure_11_2_4_code()
    print("[1] Explicit Pure [[11, 2, 4]]_2 Graph-Stabilizer Code (Lower Bound K >= 4)")
    print("    Graph: 4-regular circulant C_11(1, 2); word generators u = 00010111101, v = 01001010111")
    for idx, g in enumerate(code_res["generators"]):
        print(f"    g{idx}: {g}")
    print(f"    Shor-Laflamme A (A_0 = K^2 = 16): {code_res['A']}")
    print(f"    MacWilliams   B (B_0 = K = 4):    {code_res['B']}")
    print(f"    Shadow enumerator S >= 0:         {code_res['S_nonneg']}")
    print(f"    Exact bit-packed 2048x4 KL check: {code_res['tested_paulis_le3']} nonidentity Paulis (wt 1..3), max int error = {code_res['max_kl_int_error']}")
    print(f"    Weight-4 normalizer count:        {code_res['w4_commuting']} (2 stabilizers + 66 nontrivial logicals)")
    print(f"    Weight-4 negative control:        {code_res['w4_logical_example']} -> diag={code_res['w4_logical_diag_int']}, max_offdiag={code_res['w4_logical_offdiag_int']} (non-scalar)")
    print(f"    Shortened [[11, 1, 5]]_2 dodecacode A_S: {code_res['dodecacode_11_1_5_A']}")
    print(f"    [[11, 1, 5]]_2 covering radius 3: {code_res['dodecacode_11_1_5_syndromes_wt_le3']}/1024 syndromes hit by wt <= 3 (no [[11,2,4]] subcode)")
    print()

    lp_res = check_exact_lp_certificates()
    print("[2] Exact Rational Krawtchouk-Shadow LP Dual Certificates (No Purity/Additivity Assumed)")
    print("    n = 11, delta = 4 dual polynomial:")
    print("      H_11(i) = (19 K_0 + 9 K_1 + 3 K_2 + K_3)(i; 11) - (-1)^i (14 K_0 + 4 K_1 + 2 K_2)(i; 11)")
    print(f"      H_11(0..11) = {lp_res['H11']}")
    print(f"      Exact LP ceiling: K <= {lp_res['K_LP_11_4']} = {lp_res['K_LP_11_4_float']:.4f} => K_max^(2)(11, 4) <= {lp_res['K_LP_11_4_int_bound']} (excludes K >= 8 and [[11, 3, 4]]_2)")
    print(f"      Contradiction coefficients at K = 8 (A_0..A_11): {lp_res['coeffs_at_K8']}")
    print("    Neighboring n = 10, delta = 4 dual polynomial:")
    print("      H_10(i) = (28 K_0 + 12 K_1 + 4 K_2 + K_3)(i; 10) - (-1)^i (8 K_0 + 4 K_1)(i; 10)")
    print(f"      H_10(0..10) = {lp_res['H10']}")
    print(f"      Exact LP ceiling: K <= {lp_res['K_LP_10_4']} = {lp_res['K_LP_10_4_float']:.4f} (allows K = 5 in LP; rational SDP of AMH26 proves K_max^(2)(10, 4) = 4)")
    print()

    print("[3] Exact Integer Shadow-LP Feasibility at K = 7 for (11, 4)")
    print(f"    A^(7) = {lp_res['K7_feasible_A']} (sum = 14336 = 2048 * 7)")
    print(f"    B^(7) = {lp_res['K7_feasible_B']}")
    print(f"    S^(7) = {lp_res['K7_feasible_S']} (all >= 0; dual identity residual = 0)")
    print("    Status: shadow LP and AMH26 rational SDP leave K_max^(2)(11, 4) in {4, 5, 6, 7}.")
    print()

    ctrl = run_controls(code_res, lp_res)
    print("[4] Positive & Negative Controls (--check-json Engine)")
    for k, v in ctrl.items():
        print(f"    {k}: {v}")

    dt = time.perf_counter() - t0
    print()
    print(f"ALL CHECKS PASSED in {dt:.4f} s (pure Python 3 stdlib, exact integer & Fraction arithmetic).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
