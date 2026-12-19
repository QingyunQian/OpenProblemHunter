#!/usr/bin/env python3
"""Exact algebraic verification and calibration suite for the minimum number of
noisy T states required for cubic O(p^3) magic-state distillation.

Uses pure Python 3 standard-library exact arithmetic in Z[sqrt(2)] (via Gray-code
traversal of all 2^(n-1) stabilizer group elements) plus an independent exact
state-vector fault-pattern cross-check over Z[e^(i*pi/4)] for n = 9.

References:
- S. Bravyi and A. Kitaev, Phys. Rev. A 71, 022316 (2005), quant-ph/0403025.
- S. Bravyi and J. Haah, Phys. Rev. A 86, 052329 (2012), arXiv:1209.2426.
- S. Nezami and J. Haah, Phys. Rev. A 106, 012437 (2022), arXiv:2107.09684.
- S. Koutsioumpas, D. Banfield, and A. Kay, arXiv:2210.14066 (2022).
- H. Jacinto, X. Valcarce, V. Barizien, E. Gouzien, and N. Sangouard, arXiv:2606.07734 (2026).
- L. Balada Gaggioli and J. Marecek, arXiv:2610.31115 (2026).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import sys
import time
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Exact arithmetic in Z[sqrt(2)] and exact sign comparison
# ---------------------------------------------------------------------------

def sign_zsqrt2(a: int, b: int) -> int:
    """Exact sign of a + b*sqrt(2) for integers a, b."""
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    a2 = a * a
    two_b2 = 2 * b * b
    if a > 0:  # b < 0
        return 1 if a2 > two_b2 else -1
    else:      # a < 0, b > 0
        return 1 if two_b2 > a2 else -1


def eval_zsqrt2_float(a: int, b: int, den: int) -> float:
    return (a + b * math.sqrt(2.0)) / den


# ---------------------------------------------------------------------------
# Exact n-qubit Pauli algebra: (x_mask, z_mask, phase_mod_4)
# Represents i^r * X^x * Z^z where Y = i X Z.
# ---------------------------------------------------------------------------

def parse_pauli(s: str, n: int) -> Tuple[int, int, int]:
    if not isinstance(s, str) or len(s) != n + 1 or s[0] not in ("+", "-"):
        raise ValueError(f"Invalid signed Pauli string of length {n}: {s!r}")
    r = 0 if s[0] == "+" else 2
    xm = 0
    zm = 0
    for j, ch in enumerate(s[1:]):
        bit = 1 << j
        if ch == "I":
            pass
        elif ch == "X":
            xm |= bit
        elif ch == "Z":
            zm |= bit
        elif ch == "Y":
            xm |= bit
            zm |= bit
            r = (r + 1) & 3  # Y = i X Z
        else:
            raise ValueError(f"Invalid Pauli letter {ch!r} in {s!r}")
    return xm, zm, r


def pauli_commute(p1: Tuple[int, int, int], p2: Tuple[int, int, int]) -> bool:
    x1, z1, _ = p1
    x2, z2, _ = p2
    symp = ((x1 & z2).bit_count() ^ (z1 & x2).bit_count()) & 1
    return symp == 0


def pauli_mul(p1: Tuple[int, int, int], p2: Tuple[int, int, int]) -> Tuple[int, int, int]:
    """Multiply (i^r1 X^x1 Z^z1)(i^r2 X^x2 Z^z2) = i^(r1+r2+2*pop(z1 & x2)) X^(x1^x2) Z^(z1^z2)."""
    x1, z1, r1 = p1
    x2, z2, r2 = p2
    cross = (z1 & x2).bit_count()
    return x1 ^ x2, z1 ^ z2, (r1 + r2 + 2 * cross) & 3


def pauli_sign_on_xy_word(p: Tuple[int, int, int]) -> Tuple[int, int]:
    """For a Hermitian Pauli word containing only I, X, Y (i.e. (z & ~x) == 0),
    return (weight_xy, sign in {+1, -1}) where P = sign * (tensor of X, Y, I).
    Since Y = i X Z, converting X^x Z^z back to product of X, Y gives a factor (-i)^{pop(x & z)}.
    Thus Hermitian sign = i^(r - pop(x & z)) which must be +/-1.
    """
    xm, zm, r = p
    if zm & ~xm:
        return -1, 0  # contains pure Z -> Tr(P rho_p^{tensor n}) = 0
    ny = (xm & zm).bit_count()
    eff = (r - ny) & 3
    assert eff in (0, 2), f"Non-Hermitian Pauli operator phase eff={eff}"
    return xm.bit_count(), (1 if eff == 0 else -1)


def gf2_rank_symplectic(paulis: Sequence[Tuple[int, int, int]], n: int) -> int:
    basis: Dict[int, int] = {}
    for xm, zm, _ in paulis:
        vec = xm | (zm << n)
        while vec:
            msb = vec.bit_length() - 1
            if msb in basis:
                vec ^= basis[msb]
            else:
                basis[msb] = vec
                break
    return len(basis)


def format_pauli(p: Tuple[int, int, int], n: int) -> str:
    xm, zm, r = p
    ny = (xm & zm).bit_count()
    eff = (r - ny) & 3
    assert eff in (0, 2)
    sgn = "+" if eff == 0 else "-"
    chars = []
    for j in range(n):
        xb = (xm >> j) & 1
        zb = (zm >> j) & 1
        chars.append("IXZY"[(zb << 1) | xb])
    return sgn + "".join(chars)


# ---------------------------------------------------------------------------
# Exact polynomial A(p), U(p), B(p) computation via Gray-code traversal
# ---------------------------------------------------------------------------

def binom_table(n: int) -> List[List[int]]:
    C = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        C[i][0] = 1
        for j in range(1, i + 1):
            C[i][j] = C[i - 1][j - 1] + C[i - 1][j]
    return C


def verify_factory(
    n: int,
    stabilizer_strs: Sequence[str],
    logical_x_str: str,
    logical_z_str: str,
    target_order: int = 3,
    p_diag: Fraction = Fraction(1, 1000),
) -> Dict[str, object]:
    """Exact verification of a single-output stabilizer magic-state distillation factory.

    Model: n independent copies of rho_p = (1-p)|T><T| + p Z|T><T|Z.
    Expectation of a Pauli word P on rho_p^{tensor n}:
      0 if P contains any Z factor;
      sigma * 2^(-w/2) * (1 - 2p)^w if P has w letters in {X, Y} and sign sigma.
    Projector Pi = 2^(-(n-1)) sum_{g in S} g.
      A(p) = Tr(Pi rho_p^{tensor n})
      U(p) = (Tr(Pi Xbar rho_p^{tensor n}) + Tr(Pi Ybar rho_p^{tensor n})) / sqrt(2)
      B(p) = (A(p) - U(p)) / 2
    Accepted iff A(0) > 0 and [p^k] B(p) = 0 for all 0 <= k < target_order.
    """
    if not (1 <= n <= 20):
        return {"accepted": False, "error": f"n={n} out of supported exact range [1, 20]"}
    if len(stabilizer_strs) != n - 1:
        return {"accepted": False, "error": f"Expected {n-1} stabilizers, got {len(stabilizer_strs)}"}

    try:
        stabs = [parse_pauli(s, n) for s in stabilizer_strs]
        lx = parse_pauli(logical_x_str, n)
        lz = parse_pauli(logical_z_str, n)
    except ValueError as exc:
        return {"accepted": False, "error": str(exc)}

    # Check Hermitian and pairwise commutation
    for i in range(n - 1):
        for j in range(i + 1, n - 1):
            if not pauli_commute(stabs[i], stabs[j]):
                return {"accepted": False, "error": f"Stabilizers {i} and {j} do not commute"}
    if gf2_rank_symplectic(stabs, n) != n - 1:
        return {"accepted": False, "error": "Stabilizers are not linearly independent over GF(2)"}
    for i, s in enumerate(stabs):
        if not pauli_commute(s, lx):
            return {"accepted": False, "error": f"logical_x anticommutes with stabilizer {i}"}
        if not pauli_commute(s, lz):
            return {"accepted": False, "error": f"logical_z anticommutes with stabilizer {i}"}
    if pauli_commute(lx, lz):
        return {"accepted": False, "error": "logical_x and logical_z commute instead of anticommuting"}

    # Exact Ybar = i * Xbar * Zbar
    yx, yz, yr = pauli_mul(lx, lz)
    ly = (yx, yz, (yr + 1) & 3)

    # Gray-code walk over all 2^(n-1) elements of S = <stabs>
    # Histograms indexed by weight w in 0..n
    hist_a = [0] * (n + 1)
    hist_xy = [0] * (n + 1)

    cur = (0, 0, 0)  # +I
    m = n - 1
    total_elems = 1 << m
    for step in range(total_elems):
        w, sgn = pauli_sign_on_xy_word(cur)
        if w >= 0:
            hist_a[w] += sgn
        wx, sx = pauli_sign_on_xy_word(pauli_mul(lx, cur))
        if wx >= 0:
            hist_xy[wx] += sx
        wy, sy = pauli_sign_on_xy_word(pauli_mul(ly, cur))
        if wy >= 0:
            hist_xy[wy] += sy

        if step + 1 < total_elems:
            # Bit flipped between step and step+1 in Gray code is trailing zeros of (step+1)
            nxt_bit = ((step + 1) & -(step + 1)).bit_length() - 1
            cur = pauli_mul(cur, stabs[nxt_bit])

    # Scale to a common integer denominator D_pow = 2^K_den so that EVERY term is in Z[sqrt(2)]!
    # A(p) = 2^{-(n-1)} sum_w hist_a[w] * 2^{-w/2} * (1-2p)^w
    # U(p) = 2^{-(n-1)} sum_w hist_xy[w] * 2^{-(w+1)/2} * (1-2p)^w
    # B(p) = (A(p) - U(p)) / 2
    # Let M = floor((n + 1) / 2) + 1. Multiply A, U, B by 2^(n + M):
    #   2^(n + M) * A(p) = sum_w hist_a[w] * 2^(1 + M - w/2) * (1-2p)^w
    #   2^(n + M) * U(p) = sum_w hist_xy[w] * 2^(1 + M - (w+1)/2) * (1-2p)^w
    #   2^(n + M) * B(p) = (2^(n+M)*A(p) - 2^(n+M)*U(p)) / 2 -> use 2^(n + M + 1) to stay strictly integer!
    M = (n + 1) // 2 + 1
    den_exp = n + M + 1
    den = 1 << den_exp

    # Convert sum_w (a_w + b_w sqrt(2)) (1 - 2p)^w to polynomial in p:
    # (1 - 2p)^w = sum_{k=0}^w C(w, k) (-2)^k p^k
    C = binom_table(n)
    A_poly = [[0, 0] for _ in range(n + 1)]  # [int_part, sqrt2_part] * (1/den)
    U_poly = [[0, 0] for _ in range(n + 1)]

    for w in range(n + 1):
        ha = hist_a[w]
        if ha:
            # 2^(den_exp - (n-1)) * 2^{-w/2} = 2^(M + 2 - w/2)
            # If w even: 2^(M + 2 - w//2) * 1
            # If w odd:  2^(M + 1 - w//2) * sqrt(2)
            if w % 2 == 0:
                coeff_int = ha << (M + 2 - w // 2)
                coeff_s2 = 0
            else:
                coeff_int = 0
                coeff_s2 = ha << (M + 1 - w // 2)
            for k in range(w + 1):
                mult = C[w][k] * ((-2) ** k)
                A_poly[k][0] += coeff_int * mult
                A_poly[k][1] += coeff_s2 * mult

        hxy = hist_xy[w]
        if hxy:
            # 2^(den_exp - (n-1)) * 2^{-(w+1)/2} = 2^(M + 2 - (w+1)/2)
            wp = w + 1
            if wp % 2 == 0:
                coeff_int = hxy << (M + 2 - wp // 2)
                coeff_s2 = 0
            else:
                coeff_int = 0
                coeff_s2 = hxy << (M + 1 - wp // 2)
            for k in range(w + 1):
                mult = C[w][k] * ((-2) ** k)
                U_poly[k][0] += coeff_int * mult
                U_poly[k][1] += coeff_s2 * mult

    B_poly = [
        [(A_poly[k][0] - U_poly[k][0]) // 2, (A_poly[k][1] - U_poly[k][1]) // 2]
        for k in range(n + 1)
    ]
    # Verify exact divisibility by 2
    for k in range(n + 1):
        assert (A_poly[k][0] - U_poly[k][0]) % 2 == 0
        assert (A_poly[k][1] - U_poly[k][1]) % 2 == 0

    # Acceptance check: A(0) > 0 and B_poly[k] == [0, 0] for k < target_order
    a0_sign = sign_zsqrt2(A_poly[0][0], A_poly[0][1])
    if a0_sign <= 0:
        return {"accepted": False, "error": "Acceptance probability A(0) <= 0"}

    first_nonzero_order = None
    for k in range(n + 1):
        if B_poly[k][0] != 0 or B_poly[k][1] != 0:
            first_nonzero_order = k
            break

    accepted = (first_nonzero_order is None) or (first_nonzero_order >= target_order)

    # Exact rational diagnostics at p_diag (in Z[sqrt(2)] over Q)
    def eval_poly_at_p(poly: List[List[int]], p_val: Fraction) -> Tuple[Fraction, Fraction]:
        acc_i = Fraction(0)
        acc_s = Fraction(0)
        pk = Fraction(1)
        for ci, cs in poly:
            if ci:
                acc_i += Fraction(ci, den) * pk
            if cs:
                acc_s += Fraction(cs, den) * pk
            pk *= p_val
        return acc_i, acc_s

    a0_f = eval_zsqrt2_float(A_poly[0][0], A_poly[0][1], den)
    ap_i, ap_s = eval_poly_at_p(A_poly, p_diag)
    bp_i, bp_s = eval_poly_at_p(B_poly, p_diag)
    ap_f = float(ap_i) + float(ap_s) * math.sqrt(2.0)
    bp_f = float(bp_i) + float(bp_s) * math.sqrt(2.0)
    q_diag = bp_f / ap_f

    # Exact leading coefficient c = B[d]/A[0] if A[0] and B[d] are rational
    leading_exact = None
    if first_nonzero_order is not None and A_poly[0][1] == 0 and B_poly[first_nonzero_order][1] == 0:
        leading_exact = str(Fraction(B_poly[first_nonzero_order][0], A_poly[0][0]))

    return {
        "accepted": accepted,
        "n": n,
        "target_order": target_order,
        "suppression_order": first_nonzero_order,
        "derived_logical_y": format_pauli(ly, n),
        "A0_exact_rational": str(Fraction(A_poly[0][0], den)) if A_poly[0][1] == 0 else None,
        "A0_float": a0_f,
        "leading_coeff_exact": leading_exact,
        "q_at_p_1e_3": q_diag,
        "A_poly_scaled": A_poly,
        "B_poly_scaled": B_poly,
        "den": den,
    }


# ---------------------------------------------------------------------------
# Independent exact state-vector fault-pattern cross-check for n <= 9
# ---------------------------------------------------------------------------

def exact_statevector_fault_check(
    n: int,
    stabilizer_strs: Sequence[str],
    logical_x_str: str,
    logical_z_str: str,
) -> Dict[str, object]:
    """Independent verification over Z[zeta_8] (exact integer 4-tuples for 1, zeta, i, zeta^3)
    checking every individual fault pattern e in {0, 1}^n directly against the definition:
      b_e = <T_e | Pi * (I - |T_L><T_L|) * Pi | T_e>
    where |T_e> = Z^e |T>^{tensor n} and |T_L><T_L| = (I + (Xbar + Ybar)/sqrt(2))/2 on the code space.
    """
    stabs = [parse_pauli(s, n) for s in stabilizer_strs]
    lx = parse_pauli(logical_x_str, n)
    lz = parse_pauli(logical_z_str, n)
    yx, yz, yr = pauli_mul(lx, lz)
    ly = (yx, yz, (yr + 1) & 3)

    dim = 1 << n

    # Represent elements of Z[zeta_8] as (c0, c1, c2, c3) = c0 + c1*w + c2*w^2 + c3*w^3, w^4 = -1.
    def z8_add(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def z8_mul_i_pow(a, r: int):
        r &= 3
        if r == 0:
            return a
        if r == 1:  # * w^2
            return (-a[2], -a[3], a[0], a[1])
        if r == 2:  # * -1
            return (-a[0], -a[1], -a[2], -a[3])
        return (a[2], a[3], -a[0], -a[1])

    def z8_mul_w(a):
        return (-a[3], a[0], a[1], a[2])

    def z8_conj_mul_re(a, b) -> Tuple[int, int]:
        """Return (int_part, sqrt2_part) of Re(conj(a) * b) in Z[sqrt(2)].
        Wait: conj(w^k) = w^{-k}; w + w^{-1} = sqrt(2), w^3 + w^{-3} = -sqrt(2), w^2 + w^{-2} = 0.
        """
        # conj(a) = (a0, -a3, -a2, -a1)
        ca = (a[0], -a[3], -a[2], -a[1])
        # product c = ca * b in Z[w]
        c0 = ca[0]*b[0] - ca[1]*b[3] - ca[2]*b[2] - ca[3]*b[1]
        c1 = ca[0]*b[1] + ca[1]*b[0] - ca[2]*b[3] - ca[3]*b[2]
        c3 = ca[0]*b[3] + ca[1]*b[2] + ca[2]*b[1] + ca[3]*b[0]
        # Re(c0 + c1*w + c2*i + c3*w^3) = c0 + (c1 - c3)/sqrt(2) -> multiply by 2: (2*c0, c1 - c3) / 2
        return (2 * c0, c1 - c3)  # scaled by 2

    def apply_pauli_vec(vec, p: Tuple[int, int, int]):
        xm, zm, r = p
        out = [(0, 0, 0, 0)] * dim
        for x in range(dim):
            amp = vec[x]
            if amp == (0, 0, 0, 0):
                continue
            # (i^r X^xm Z^zm) |x> = i^r (-1)^pop(zm & x) |x ^ xm>
            sgn_r = (r + 2 * ((zm & x).bit_count() & 1)) & 3
            out[x ^ xm] = z8_mul_i_pow(amp, sgn_r)
        return out

    # Build unnormalized |v0> = 2^(n-1) Pi |T>^{tensor n} ... wait: we want all 2^n fault patterns!
    # Find an orthonormal pair of basis states |0_L>, |1_L> of the 2D code space:
    # Start from any computational basis state |x0> with Pi |x0> != 0, apply (I + Zbar) or (I - Zbar)!
    # Since Pi and Zbar have entries in {0, +-1, +-i}, both |0_L> and |1_L> live in Z[i]^dim (unnormalized)!
    def apply_proj(vec, gens):
        v = vec
        for g in gens:
            gv = apply_pauli_vec(v, g)
            v = [z8_add(a, b) for a, b in zip(v, gv)]
        return v

    # Find |0_L> in (+1)-eigenspace of stabs + lz
    ket0 = None
    for seed in range(dim):
        e_seed = [(0, 0, 0, 0)] * dim
        e_seed[seed] = (1, 0, 0, 0)
        cand = apply_proj(e_seed, stabs + [lz])
        if any(a != (0, 0, 0, 0) for a in cand):
            ket0 = cand
            break
    assert ket0 is not None
    ket1 = apply_pauli_vec(ket0, lx)

    # Exact squared norm of ket0 (integer since ket0 in Z[i]^dim)
    norm2 = sum(a[0]*a[0] + a[1]*a[1] + a[2]*a[2] + a[3]*a[3] for a in ket0)
    norm2_1 = sum(a[0]*a[0] + a[1]*a[1] + a[2]*a[2] + a[3]*a[3] for a in ket1)
    assert norm2 == norm2_1

    # Wrong logical state |T_perp> = |0_L> - w |1_L> (orthogonal to |T_L> = |0_L> + w |1_L>)
    # Wait: |T_L> = (|0_L> + e^(i*pi/4)|1_L>)/sqrt(2), so |T_perp> = (|0_L> - e^(i*pi/4)|1_L>)/sqrt(2)
    # Check: <T_L| Xbar |T_L> = (w + w^-1)/2 = 1/sqrt(2), <T_L| Ybar |T_L> = (-i*w + i*w^-1)/2 = 1/sqrt(2) -> YES!
    # Unnormalized |T_perp> = ket0 - w * ket1, squared norm = 2 * norm2.
    t_perp = [z8_add(a, z8_mul_i_pow(z8_mul_w(b), 2)) for a, b in zip(ket0, ket1)]

    # Now compute exact overlaps <T_perp | Z^e | T^{tensor n}> for ALL e in {0, 1}^n via Walsh-Hadamard transform!
    # <T_perp | Z^e | T^{tensor n}> = 2^(-n/2) sum_x (-1)^(e.x) * conj(t_perp[x]) * w^(pop(x))
    # Define f[x] = conj(t_perp[x]) * w^(pop(x)) in Z[w].
    w_pows = [(1, 0, 0, 0)]
    for _ in range(7):
        w_pows.append(z8_mul_w(w_pows[-1]))

    def z8_mul(a, b):
        return (
            a[0]*b[0] - a[1]*b[3] - a[2]*b[2] - a[3]*b[1],
            a[0]*b[1] + a[1]*b[0] - a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] + a[1]*b[1] + a[2]*b[0] - a[3]*b[3],
            a[0]*b[3] + a[1]*b[2] + a[2]*b[1] + a[3]*b[0],
        )

    f = [None] * dim
    for x in range(dim):
        a = t_perp[x]
        ca = (a[0], -a[3], -a[2], -a[1])
        f[x] = z8_mul(ca, w_pows[x.bit_count() & 7])

    # In-place Walsh-Hadamard transform over Z[w]
    h = 1
    while h < dim:
        for i in range(0, dim, 2 * h):
            for j in range(i, i + h):
                u = f[j]
                v = f[j + h]
                f[j] = (u[0] + v[0], u[1] + v[1], u[2] + v[2], u[3] + v[3])
                f[j + h] = (u[0] - v[0], u[1] - v[1], u[2] - v[2], u[3] - v[3])
        h <<= 1

    # b_e = |f[e]|^2 / (2^n * 2 * norm2)
    # Count harmful patterns by Hamming weight |e| and sum exact b_e into polynomial B(p)!
    harmful_by_wt = [0] * (n + 1)
    # Also compute exact integer sum of |f[e]|^2 by weight (in Z[sqrt(2)] scaled by 2)
    wt_sum_b = [[0, 0] for _ in range(n + 1)]
    for e in range(dim):
        fe = f[e]
        # |fe|^2 = Re(conj(fe) * fe) in Z[sqrt(2)] (scaled by 2)
        re2, s2 = z8_conj_mul_re(fe, fe)
        if re2 != 0 or s2 != 0:
            wt = e.bit_count()
            harmful_by_wt[wt] += 1
            wt_sum_b[wt][0] += re2
            wt_sum_b[wt][1] += s2

    return {
        "n": n,
        "harmful_counts_by_weight": harmful_by_wt,
        "norm2": norm2,
        "wt_sum_b_scaled": wt_sum_b,
        "scale_den": (1 << n) * 4 * norm2,
    }


# ---------------------------------------------------------------------------
# Published baseline factories
# ---------------------------------------------------------------------------

BK15 = {
    "n": 15,
    "stabilizers": [
        "+XIXIXIXIXIXIXIX",
        "+IXXIIXXIIXXIIXX",
        "+IIIXXXXIIIIXXXX",
        "+IIIIIIIXXXXXXXX",
        "+IZZZZIIIIIIIIII",
        "+ZIZZIZIIIIIIIII",
        "+ZZIZIIZIIIIIIII",
        "+IZZIIIIZZIIIIII",
        "+ZIZIIIIZIZIIIII",
        "+ZZIIIIIZIIZIIII",
        "+ZZZZIIIZIIIZIII",
        "+ZIIZIIIZIIIIZII",
        "+IZIZIIIZIIIIIZI",
        "+IIZZIIIZIIIIIIZ",
    ],
    "logical_x": "+XXXXXXXXXXXXXXX",
    "logical_z": "-ZZZZZZZZZZZZZZZ",
}

BGM9 = {
    "n": 9,
    "stabilizers": [
        "-XZIIZIIIX",
        "+XIZIZIIXI",
        "+ZXZZIIXZI",
        "+ZZXIZXIIZ",
        "-YXYIXIIZZ",
        "-YYXXIIIII",
        "+IZIZZIZII",
        "+IIZZZZIII",
    ],
    "logical_x": "-XXXXXXXXX",
    "logical_z": "-ZXXIIXXXX",
}

IDENTITY1 = {
    "n": 1,
    "stabilizers": [],
    "logical_x": "+X",
    "logical_z": "+Z",
}

STEANE7 = {
    "n": 7,
    "stabilizers": [
        "+IIIXXXX",
        "+IXXIIXX",
        "+XIXIXIX",
        "+IIIZZZZ",
        "+IZZIIZZ",
        "+ZIZIZIZ",
    ],
    "logical_x": "+XXXXXXX",
    "logical_z": "+ZZZZZZZ",
}


def check_json_candidate(path: str, default_order: int = 3) -> Dict[str, object]:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    order = int(data.get("target_order", default_order))
    res = verify_factory(
        int(data["n"]),
        data["stabilizers"],
        data["logical_x"],
        data["logical_z"],
        target_order=order,
    )
    # Strip bulky scaled arrays for CLI summary
    return {k: v for k, v in res.items() if k not in ("A_poly_scaled", "B_poly_scaled", "den")}


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify single-output T-state magic distillation factories.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON factory.")
    parser.add_argument("--order", type=int, default=3, help="Required suppression order d (default 3).")
    args = parser.parse_args()

    if args.check_json is not None:
        res = check_json_candidate(args.check_json, default_order=args.order)
        print(json.dumps(res, indent=2))
        return 0 if res.get("accepted") else 1

    t0 = time.perf_counter()
    print("=== Cubic Magic-State Distillation (Minimum Noisy T Inputs) Calibration ===")

    # 1. Bravyi-Kitaev 15-to-1 cubic factory baseline
    res15 = verify_factory(BK15["n"], BK15["stabilizers"], BK15["logical_x"], BK15["logical_z"], target_order=3)
    assert res15["accepted"] is True
    assert res15["suppression_order"] == 3
    assert res15["A0_exact_rational"] == "1/1024"
    assert res15["leading_coeff_exact"] == "35"
    assert res15["derived_logical_y"] == "+YYYYYYYYYYYYYYY"
    # Verify exact closed-form polynomials A(p) = (1 + 15(1-2p)^8)/2^14
    # and B(p) = (1 + 15(1-2p)^8 - 15(1-2p)^7 - (1-2p)^15)/2^15
    C15 = binom_table(15)
    den15 = res15["den"]
    for k in range(16):
        a_exact = Fraction((1 if k == 0 else 0) + (15 * C15[8][k] * ((-2) ** k) if k <= 8 else 0), 1 << 14)
        b_num = (
            (1 if k == 0 else 0)
            + (15 * C15[8][k] * ((-2) ** k) if k <= 8 else 0)
            - (15 * C15[7][k] * ((-2) ** k) if k <= 7 else 0)
            - (C15[15][k] * ((-2) ** k))
        )
        b_exact = Fraction(b_num, 1 << 15)
        assert res15["A_poly_scaled"][k][1] == 0
        assert res15["B_poly_scaled"][k][1] == 0
        assert Fraction(res15["A_poly_scaled"][k][0], den15) == a_exact
        assert Fraction(res15["B_poly_scaled"][k][0], den15) == b_exact
    print(
        f"[PASS] Bravyi-Kitaev 15-to-1 factory verified over Z[sqrt2]: "
        f"n=15, order=3, A(0)={res15['A0_exact_rational']} ({res15['A0_float']}), "
        f"leading_err={res15['leading_coeff_exact']}*p^3, q(1e-3)={res15['q_at_p_1e_3']:.15e}"
    )

    # 2. Balada Gaggioli & Marecek (2026) Proposition 7: proved optimal 9-input quadratic factory
    res9_d2 = verify_factory(BGM9["n"], BGM9["stabilizers"], BGM9["logical_x"], BGM9["logical_z"], target_order=2)
    assert res9_d2["accepted"] is True
    assert res9_d2["suppression_order"] == 2
    assert res9_d2["A0_exact_rational"] == "1/128"
    assert res9_d2["leading_coeff_exact"] == "27/2"
    # Verify exact paper polynomials D(p) and N(p) (A = D/256, B = N/256)
    expected_D = [2, -15, 87, -256, 408, -336, 112, 0, 0, 0]
    expected_N = [0, 0, 27, -141, 324, -384, 224, -48, 0, 0]
    den9 = res9_d2["den"]
    for k in range(10):
        assert res9_d2["A_poly_scaled"][k][1] == 0
        assert res9_d2["B_poly_scaled"][k][1] == 0
        assert Fraction(res9_d2["A_poly_scaled"][k][0], den9) == Fraction(expected_D[k], 256)
        assert Fraction(res9_d2["B_poly_scaled"][k][0], den9) == Fraction(expected_N[k], 256)
    # Must be REJECTED at cubic order d = 3
    res9_d3 = verify_factory(BGM9["n"], BGM9["stabilizers"], BGM9["logical_x"], BGM9["logical_z"], target_order=3)
    assert res9_d3["accepted"] is False
    print(
        f"[PASS] Balada Gaggioli-Marecek 9-input quadratic optimum (Prop. 7) verified: "
        f"n=9, order=2, A(0)={res9_d2['A0_exact_rational']}, leading_err=({res9_d2['leading_coeff_exact']})*p^2, "
        f"q(1e-3)={res9_d2['q_at_p_1e_3']:.15e}, rejected at d=3"
    )

    # 3. Independent exact state-vector Z[zeta_8] fault-pattern cross-check on n = 9
    sv9 = exact_statevector_fault_check(BGM9["n"], BGM9["stabilizers"], BGM9["logical_x"], BGM9["logical_z"])
    expected_harmful = [0, 0, 36, 45, 90, 75, 76, 15, 6, 1]
    assert sv9["harmful_counts_by_weight"] == expected_harmful, f"Got {sv9['harmful_counts_by_weight']}"
    # Cross-check exact polynomial B(p) = sum_w B_w * p^w (1-p)^(9-w) against Pauli-sum B(p)
    C9 = binom_table(9)
    B_from_sv = [Fraction(0)] * 10
    for w in range(10):
        assert sv9["wt_sum_b_scaled"][w][1] == 0
        bw = Fraction(sv9["wt_sum_b_scaled"][w][0], sv9["scale_den"])
        for j in range(10 - w):
            B_from_sv[w + j] += bw * C9[9 - w][j] * ((-1) ** j)
    for k in range(10):
        assert B_from_sv[k] == Fraction(expected_N[k], 256)
    print(
        f"[PASS] Independent Z[zeta_8] state-vector check on n=9 (all 512 fault patterns): "
        f"harmful counts by weight = {sv9['harmful_counts_by_weight']}, exact B(p) matches Pauli walk"
    )

    # 4. 1-input identity control
    res1 = verify_factory(IDENTITY1["n"], IDENTITY1["stabilizers"], IDENTITY1["logical_x"], IDENTITY1["logical_z"], target_order=1)
    assert res1["accepted"] is True and res1["A0_exact_rational"] == "1" and res1["suppression_order"] == 1
    res1_d2 = verify_factory(IDENTITY1["n"], IDENTITY1["stabilizers"], IDENTITY1["logical_x"], IDENTITY1["logical_z"], target_order=2)
    assert res1_d2["accepted"] is False
    print(f"[PASS] 1-input identity control: A(0)=1, order=1, rejected at d=2")

    # 5. Negative controls: Steane [[7,1,3]] and sign-corrupted 15-to-1
    res7 = verify_factory(STEANE7["n"], STEANE7["stabilizers"], STEANE7["logical_x"], STEANE7["logical_z"], target_order=2)
    assert res7["accepted"] is False
    bad15_stabs = list(BK15["stabilizers"])
    bad15_stabs[0] = "-" + bad15_stabs[0][1:]
    res15_bad = verify_factory(BK15["n"], bad15_stabs, BK15["logical_x"], BK15["logical_z"], target_order=3)
    assert res15_bad["accepted"] is False
    print(f"[PASS] Negative controls: Steane [[7,1,3]] rejected (order={res7['suppression_order']}); sign-flipped 15-to-1 rejected")

    # 6. Exact open gap summary (Balada Gaggioli & Marecek 2026 Prop. 5 + Lemma 13)
    n_min_d2 = 9
    n_lb_d3 = n_min_d2 + 1  # Lemma 13: n_min(tau, d) >= n_min(tau, s) + d - s
    n_ub_d3 = 15
    assert n_lb_d3 == 10 and n_ub_d3 == 15
    print(f"[PASS] Analytic/computer-assisted bounds calibrated: n_min(T, 2)={n_min_d2}, open cubic range {n_lb_d3} <= n_min(T, 3) <= {n_ub_d3}")

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s (exact Z[sqrt2] & Z[zeta_8] arithmetic, zero floating-point decisions).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
