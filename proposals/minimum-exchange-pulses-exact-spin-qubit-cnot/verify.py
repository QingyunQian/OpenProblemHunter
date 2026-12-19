#!/usr/bin/env python3
"""Exact algebraic verification and calibration suite for the minimum exchange-pulse
exact CNOT problem on a linear chain of six spin-1/2 particles (two 3-spin DFS qubits).

Uses pure Python 3 standard-library exact rational arithmetic over K = Q[x]/(f(x))
and K(i) with zero floating-point decisions.

References:
- D. P. DiVincenzo et al., Nature 408, 339-342 (2000), quant-ph/0005116.
- B. H. Fong and S. M. Wandzura, Quantum Inf. Comput. 11, 1003-1018 (2011), arXiv:1102.2909.
- D. Zeuch and N. E. Bonesteel, Phys. Rev. A 93, 010303 (2016), arXiv:1508.07524.
- V. N. Ivanova-Rohling, N. Rohling, and G. Burkard, arXiv:2402.10559 (2024).
- J. D. Chadwick et al., arXiv:2412.14918 (2024/2025).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import sys
import time
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q and number field K = Q[x]/(f(x))
# ---------------------------------------------------------------------------

def poly_trim(p: List[Fraction]) -> List[Fraction]:
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    return poly_trim(res)


def poly_sub(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    return poly_trim(res)


def poly_neg(a: Sequence[Fraction]) -> List[Fraction]:
    return [-c for c in a]


def poly_mul(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                res[i + j] += ca * cb
    return poly_trim(res)


def poly_divmod(a: Sequence[Fraction], b: Sequence[Fraction]) -> Tuple[List[Fraction], List[Fraction]]:
    b = poly_trim(list(b))
    if not b:
        raise ZeroDivisionError("Polynomial division by zero")
    rem = poly_trim(list(a))
    deg_b = len(b) - 1
    lead_b = b[-1]
    if len(rem) - 1 < deg_b:
        return [], rem
    quot = [Fraction(0)] * (len(rem) - deg_b)
    while len(rem) - 1 >= deg_b:
        shift = len(rem) - 1 - deg_b
        coeff = rem[-1] / lead_b
        quot[shift] = coeff
        for i in range(deg_b + 1):
            rem[shift + i] -= coeff * b[i]
        poly_trim(rem)
    return poly_trim(quot), rem


def poly_gcd(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    x = poly_trim(list(a))
    y = poly_trim(list(b))
    while y:
        _, r = poly_divmod(x, y)
        x, y = y, r
    if x:
        lead = x[-1]
        x = [c / lead for c in x]
    return x


def poly_deriv(p: Sequence[Fraction]) -> List[Fraction]:
    if len(p) <= 1:
        return []
    return poly_trim([p[i] * i for i in range(1, len(p))])


def poly_eval(p: Sequence[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_xgcd(a: Sequence[Fraction], b: Sequence[Fraction]) -> Tuple[List[Fraction], List[Fraction], List[Fraction]]:
    r0, r1 = poly_trim(list(a)), poly_trim(list(b))
    s0, s1 = [Fraction(1)], []
    t0, t1 = [], [Fraction(1)]
    while r1:
        q, r2 = poly_divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, poly_sub(s0, poly_mul(q, s1))
        t0, t1 = t1, poly_sub(t0, poly_mul(q, t1))
    if r0:
        lead = r0[-1]
        r0 = [c / lead for c in r0]
        s0 = [c / lead for c in s0]
        t0 = [c / lead for c in t0]
    return r0, s0, t0


def sturm_root_count(f: Sequence[Fraction], lo: Fraction, hi: Fraction) -> int:
    """Exact number of distinct real roots of square-free polynomial f in (lo, hi]."""
    f = poly_trim(list(f))
    if len(f) <= 1:
        return 0
    # Ensure square-free part
    df = poly_deriv(f)
    g = poly_gcd(f, df)
    if len(g) > 1:
        f, _ = poly_divmod(f, g)
    seq = [f, poly_deriv(f)]
    while len(seq[-1]) > 1:
        _, r = poly_divmod(seq[-2], seq[-1])
        if not r:
            break
        seq.append(poly_neg(r))

    def variations(x: Fraction) -> int:
        signs = []
        for p in seq:
            v = poly_eval(p, x)
            if v > 0:
                signs.append(1)
            elif v < 0:
                signs.append(-1)
        cnt = 0
        for i in range(len(signs) - 1):
            if signs[i] != signs[i + 1]:
                cnt += 1
        return cnt

    return variations(lo) - variations(hi)


def closed_interval_root_count(f: Sequence[Fraction], lo: Fraction, hi: Fraction) -> int:
    if not (lo < hi):
        raise ValueError("Require lo < hi")
    cnt = sturm_root_count(f, lo, hi)
    if poly_eval(f, lo) == 0:
        cnt += 1
    return cnt


class NumberField:
    """Exact real number field K = Q[x]/(f(x)) with an isolated real root in [lo, hi]."""

    def __init__(self, poly: Sequence[Fraction], lo: Fraction, hi: Fraction):
        p = poly_trim(list(poly))
        if len(p) < 2:
            raise ValueError("Minimal polynomial must have degree >= 1")
        # Make monic
        lead = p[-1]
        self.mod = [c / lead for c in p]
        self.deg = len(self.mod) - 1
        self.lo = Fraction(lo)
        self.hi = Fraction(hi)
        # Square-free check
        g = poly_gcd(self.mod, poly_deriv(self.mod))
        if len(g) > 1:
            raise ValueError("Polynomial is not square-free")
        if closed_interval_root_count(self.mod, self.lo, self.hi) != 1:
            raise ValueError(f"Expected exactly one real root in [{lo}, {hi}]")
        # Precompute reduction table for x^k (0 <= k < 2*deg - 1)
        self._red_rows: List[Tuple[Fraction, ...]] = []
        for k in range(2 * self.deg - 1):
            vec = [Fraction(0)] * (k + 1)
            vec[k] = Fraction(1)
            _, r = poly_divmod(vec, self.mod)
            r += [Fraction(0)] * (self.deg - len(r))
            self._red_rows.append(tuple(r))

    def zero(self) -> Tuple[Fraction, ...]:
        return (Fraction(0),) * self.deg

    def one(self) -> Tuple[Fraction, ...]:
        return (Fraction(1),) + (Fraction(0),) * (self.deg - 1)

    def from_rational(self, q: Fraction) -> Tuple[Fraction, ...]:
        return (Fraction(q),) + (Fraction(0),) * (self.deg - 1)

    def from_coeffs(self, coeffs: Sequence[Fraction]) -> Tuple[Fraction, ...]:
        if len(coeffs) > self.deg:
            _, r = poly_divmod(list(coeffs), self.mod)
            coeffs = r
        out = [Fraction(c) for c in coeffs] + [Fraction(0)] * (self.deg - len(coeffs))
        return tuple(out)

    def add(self, a: Tuple[Fraction, ...], b: Tuple[Fraction, ...]) -> Tuple[Fraction, ...]:
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a: Tuple[Fraction, ...], b: Tuple[Fraction, ...]) -> Tuple[Fraction, ...]:
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a: Tuple[Fraction, ...]) -> Tuple[Fraction, ...]:
        return tuple(-x for x in a)

    def scale(self, a: Tuple[Fraction, ...], q: Fraction) -> Tuple[Fraction, ...]:
        if q == 0:
            return self.zero()
        return tuple(x * q for x in a)

    def mul(self, a: Tuple[Fraction, ...], b: Tuple[Fraction, ...]) -> Tuple[Fraction, ...]:
        prod = [Fraction(0)] * (2 * self.deg - 1)
        for i, ca in enumerate(a):
            if ca == 0:
                continue
            for j, cb in enumerate(b):
                if cb != 0:
                    prod[i + j] += ca * cb
        out = [Fraction(0)] * self.deg
        for k, pk in enumerate(prod):
            if pk == 0:
                continue
            row = self._red_rows[k]
            for j in range(self.deg):
                if row[j] != 0:
                    out[j] += pk * row[j]
        return tuple(out)

    def inv(self, a: Tuple[Fraction, ...]) -> Tuple[Fraction, ...]:
        ap = poly_trim(list(a))
        if not ap:
            raise ZeroDivisionError("Inversion of zero in number field")
        g, s, _ = poly_xgcd(ap, self.mod)
        if len(g) != 1:
            raise ZeroDivisionError("Element is not invertible (polynomial may be reducible)")
        return self.from_coeffs(s)

    def sign_at_root(self, a: Tuple[Fraction, ...]) -> int:
        """Exact sign (+1, -1, 0) of element a evaluated at the isolated real root alpha."""
        ap = poly_trim(list(a))
        if not ap:
            return 0
        # If a is a rational constant:
        if len(ap) == 1:
            return 1 if ap[0] > 0 else -1
        # Check if alpha is a root of a (only possible if polynomial wasn't irreducible)
        g = poly_gcd(ap, self.mod)
        if len(g) > 1 and closed_interval_root_count(g, self.lo, self.hi) > 0:
            return 0
        # Bracket alpha via exact rational bisection and evaluate a with interval arithmetic
        lo, hi = self.lo, self.hi
        flo = poly_eval(self.mod, lo)
        fhi = poly_eval(self.mod, hi)
        if flo == 0:
            val = poly_eval(ap, lo)
            return 1 if val > 0 else (-1 if val < 0 else 0)
        if fhi == 0:
            val = poly_eval(ap, hi)
            return 1 if val > 0 else (-1 if val < 0 else 0)
        for _ in range(200):
            # Interval arithmetic for polynomial ap on [lo, hi]
            # Power intervals [lo, hi]^k
            p_lo, p_hi = Fraction(1), Fraction(1)
            s_lo, s_hi = ap[0], ap[0]
            for k in range(1, len(ap)):
                cands = (p_lo * lo, p_lo * hi, p_hi * lo, p_hi * hi)
                p_lo, p_hi = min(cands), max(cands)
                ck = ap[k]
                if ck > 0:
                    s_lo += ck * p_lo
                    s_hi += ck * p_hi
                elif ck < 0:
                    s_lo += ck * p_hi
                    s_hi += ck * p_lo
            if s_lo > 0:
                return 1
            if s_hi < 0:
                return -1
            mid = (lo + hi) / 2
            fmid = poly_eval(self.mod, mid)
            if fmid == 0:
                val = poly_eval(ap, mid)
                return 1 if val > 0 else (-1 if val < 0 else 0)
            if (flo > 0) == (fmid > 0):
                lo, flo = mid, fmid
            else:
                hi, fhi = mid, fmid
        raise RuntimeError("Failed to separate sign of number-field element")


# Elements of K(i) are pairs (re, im) of K-elements
def ki_zero(K: NumberField):
    z = K.zero()
    return (z, z)


def ki_one(K: NumberField):
    return (K.one(), K.zero())


def ki_add(K: NumberField, x, y):
    return (K.add(x[0], y[0]), K.add(x[1], y[1]))


def ki_sub(K: NumberField, x, y):
    return (K.sub(x[0], y[0]), K.sub(x[1], y[1]))


def ki_mul(K: NumberField, x, y):
    re = K.sub(K.mul(x[0], y[0]), K.mul(x[1], y[1]))
    im = K.add(K.mul(x[0], y[1]), K.mul(x[1], y[0]))
    return (re, im)


def ki_conj(K: NumberField, x):
    return (x[0], K.neg(x[1]))


def ki_scale_q(K: NumberField, x, q: Fraction):
    return (K.scale(x[0], q), K.scale(x[1], q))


def ki_is_zero(K: NumberField, x) -> bool:
    z = K.zero()
    return x[0] == z and x[1] == z


def ki_inv(K: NumberField, x):
    norm = K.add(K.mul(x[0], x[0]), K.mul(x[1], x[1]))
    inv_norm = K.inv(norm)
    return (K.mul(x[0], inv_norm), K.mul(K.neg(x[1]), inv_norm))


# ---------------------------------------------------------------------------
# 6-spin linear chain & 3-spin DFS encoding (Fong-Wandzura Eqs. 1-4)
# ---------------------------------------------------------------------------

SPIN_NAMES = ["A3", "A2", "A1", "B1", "B2", "B3"]
SPIN_IDX = {name: i for i, name in enumerate(SPIN_NAMES)}
ALLOWED_EDGES = {
    ("A3", "A2"), ("A2", "A3"),
    ("A2", "A1"), ("A1", "A2"),
    ("A1", "B1"), ("B1", "A1"),
    ("B1", "B2"), ("B2", "B1"),
    ("B2", "B3"), ("B3", "B2"),
}


def single_qubit_integer_kets(roles: Tuple[int, int, int]) -> List[Dict[int, int]]:
    """Return unnormalized integer basis vectors for one 3-spin DFS qubit.

    Order: 0:(l=0, up), 1:(l=0, down), 2:(l=1, up), 3:(l=1, down).
    Squared norms: 2, 2, 6, 6.
    roles = (idx_q1, idx_q2, idx_q3) in 6-spin bit positions (0..5).
    """
    q1, q2, q3 = roles

    def ket(b1: int, b2: int, b3: int) -> int:
        return (b1 << q1) | (b2 << q2) | (b3 << q3)

    v_0u = {ket(0, 1, 0): 1, ket(1, 0, 0): -1}
    v_0d = {ket(0, 1, 1): 1, ket(1, 0, 1): -1}
    v_1u = {ket(0, 0, 1): 2, ket(0, 1, 0): -1, ket(1, 0, 0): -1}
    v_1d = {ket(0, 1, 1): 1, ket(1, 0, 1): 1, ket(1, 1, 0): -2}
    return [v_0u, v_0d, v_1u, v_1d]


def build_encoded_columns(
    roles_a: Tuple[int, int, int] = (1, 2, 0),  # (A2, A1, A3)
    roles_b: Tuple[int, int, int] = (4, 3, 5),  # (B2, B1, B3)
) -> Tuple[List[Dict[int, int]], List[int]]:
    """Return 16 unnormalized integer encoded columns ordered by
    logical (lA, lB) in [(0,0), (0,1), (1,0), (1,1)] and gauge (gA, gB) in [(0,0),(0,1),(1,0),(1,1)].
    Index = 4*(2*lA + lB) + (2*gA + gB).
    Also returns squared norms N2[c] in {4, 12, 36}.
    """
    qa = single_qubit_integer_kets(roles_a)
    qb = single_qubit_integer_kets(roles_b)
    norm2_single = [2, 2, 6, 6]
    cols: List[Dict[int, int]] = []
    n2s: List[int] = []
    for lA in (0, 1):
        for lB in (0, 1):
            for gA in (0, 1):
                for gB in (0, 1):
                    ia = 2 * lA + gA
                    ib = 2 * lB + gB
                    d: Dict[int, int] = {}
                    for ba, ca in qa[ia].items():
                        for bb, cb in qb[ib].items():
                            d[ba | bb] = d.get(ba | bb, 0) + ca * cb
                    cols.append(d)
                    n2s.append(norm2_single[ia] * norm2_single[ib])
    return cols, n2s


def check_spin_structure(cols: List[Dict[int, int]], n2s: List[int]) -> Dict[str, object]:
    """Verify exact orthogonality of 16 encoded columns and S^2 = 3/4 on each 3-spin qubit."""
    # Orthogonality and norms
    for i in range(16):
        for j in range(16):
            ip = sum(cols[i].get(b, 0) * cols[j].get(b, 0) for b in cols[i])
            expected = n2s[i] if i == j else 0
            assert ip == expected, f"Inner product mismatch ({i},{j}): {ip} != {expected}"

    # Verify S_A^2 |v> = (3/4) |v> and S_B^2 |v> = (3/4) |v>
    # Using S_tot^2 on 3 spins = (3/4) I + (1/2) sum_{p<q} (2 SWAP_{p,q} - I)
    # Wait: S_p . S_q = (1/2) SWAP_{p,q} - (1/4) I, so
    # (S_1 + S_2 + S_3)^2 = 3*(3/4)I + 2*(S_1.S_2 + S_1.S_3 + S_2.S_3)
    #                     = (9/4 - 3/2)I + (SWAP_12 + SWAP_13 + SWAP_23)
    #                     = (3/4)I + (SWAP_12 + SWAP_13 + SWAP_23)
    # Wait: for S=1/2, (S_1+S_2+S_3)^2 = 3/4 => SWAP_12 + SWAP_13 + SWAP_23 = 0!
    def apply_swap(vec: Dict[int, int], p: int, q: int) -> Dict[int, int]:
        out: Dict[int, int] = {}
        for b, c in vec.items():
            bp = (b >> p) & 1
            bq = (b >> q) & 1
            nb = b ^ ((bp ^ bq) << p) ^ ((bp ^ bq) << q)
            out[nb] = out.get(nb, 0) + c
        return out

    for c_idx, vec in enumerate(cols):
        for triple in ((0, 1, 2), (3, 4, 5)):
            p, q, r = triple
            s1 = apply_swap(vec, p, q)
            s2 = apply_swap(vec, p, r)
            s3 = apply_swap(vec, q, r)
            keys = set(s1) | set(s2) | set(s3)
            for b in keys:
                tot = s1.get(b, 0) + s2.get(b, 0) + s3.get(b, 0)
                assert tot == 0, f"Spin-1/2 check failed on col {c_idx}, triple {triple}"

    # Verify total S_z distribution across the 16 encoded columns:
    # gA, gB in {+1/2, -1/2} => total Sz in {+1 (4 cols), 0 (8 cols), -1 (4 cols)}
    sz_counts: Dict[int, int] = {}
    for vec in cols:
        popcounts = {bin(b).count("1") for b in vec}
        assert len(popcounts) == 1
        n_down = next(iter(popcounts))
        sz2 = 6 - 2 * n_down  # 2 * S_z in {-6..+6}
        sz_counts[sz2] = sz_counts.get(sz2, 0) + 1
    assert sz_counts == {2: 4, 0: 8, -2: 4}, f"Unexpected Sz counts: {sz_counts}"
    return {"encoded_dim": 16, "hilbert_dim": 64, "leakage_dim": 48, "sz_sectors_2Sz": sz_counts}


def compute_layers(edges: Sequence[Tuple[int, int]]) -> int:
    """Earliest-layer scheduling where disjoint edges may share a layer."""
    last_layer = [0] * 6
    max_layer = 0
    for u, v in edges:
        lay = max(last_layer[u], last_layer[v]) + 1
        last_layer[u] = lay
        last_layer[v] = lay
        if lay > max_layer:
            max_layer = lay
    return max_layer


def verify_pulse_sequence(
    K: NumberField,
    pulses: Sequence[Tuple[Tuple[str, str], Tuple[Tuple[Fraction, ...], Tuple[Fraction, ...]]]],
    roles_a: Tuple[int, int, int] = (1, 2, 0),
    roles_b: Tuple[int, int, int] = (4, 3, 5),
) -> Dict[str, object]:
    """Exact algebraic verification in K(i) of an exchange-pulse sequence.

    Each pulse is ((spin_u, spin_v), (re_K, im_K)) with z = re + i*im on unit circle.
    Exchange operator: U_uv(z) = (1+z)/2 * I + (1-z)/2 * SWAP_uv.
    """
    # Rule 0 & Rule 2: edges valid and unit circle re^2 + im^2 == 1
    edge_indices: List[Tuple[int, int]] = []
    half = Fraction(1, 2)
    one_ki = ki_one(K)
    pulse_coeffs = []
    for idx, (edge, z) in enumerate(pulses):
        if edge not in ALLOWED_EDGES:
            return {"accepted": False, "failed_rule": "Rule 0 (edge)", "detail": f"Invalid edge {edge} at pulse {idx}"}
        norm = K.add(K.mul(z[0], z[0]), K.mul(z[1], z[1]))
        if norm != K.one():
            return {"accepted": False, "failed_rule": "Rule 2 (unit circle)", "detail": f"re^2 + im^2 != 1 at pulse {idx}"}
        u, v = SPIN_IDX[edge[0]], SPIN_IDX[edge[1]]
        edge_indices.append((u, v))
        c_id = ki_scale_q(K, ki_add(K, one_ki, z), half)
        c_sw = ki_scale_q(K, ki_sub(K, one_ki, z), half)
        pulse_coeffs.append((u, v, c_id, c_sw))

    cols, n2s = build_encoded_columns(roles_a, roles_b)
    zero_ki = ki_zero(K)

    # Apply pulses to each of the 16 unnormalized encoded columns in sparse/sector-preserving dict form
    out_vecs: List[Dict[int, Tuple[Tuple[Fraction, ...], Tuple[Fraction, ...]]]] = []
    for c_idx in range(16):
        state: Dict[int, Tuple[Tuple[Fraction, ...], Tuple[Fraction, ...]]] = {
            b: (K.from_rational(Fraction(val)), K.zero()) for b, val in cols[c_idx].items()
        }
        for u, v, c_id, c_sw in pulse_coeffs:
            nxt: Dict[int, Tuple[Tuple[Fraction, ...], Tuple[Fraction, ...]]] = {}
            for b, amp in state.items():
                if ki_is_zero(K, amp):
                    continue
                bu = (b >> u) & 1
                bv = (b >> v) & 1
                if bu == bv:
                    # SWAP fixes |00>, |11>, so U_uv acts as (c_id + c_sw) = 1!
                    nxt[b] = ki_add(K, nxt[b], amp) if b in nxt else amp
                else:
                    nb = b ^ (1 << u) ^ (1 << v)
                    t_id = ki_mul(K, c_id, amp)
                    t_sw = ki_mul(K, c_sw, amp)
                    nxt[b] = ki_add(K, nxt[b], t_id) if b in nxt else t_id
                    nxt[nb] = ki_add(K, nxt[nb], t_sw) if nb in nxt else t_sw
            state = {b: a for b, a in nxt.items() if not ki_is_zero(K, a)}
        out_vecs.append(state)

    # Project onto encoded columns:
    # Unnormalized overlap M_raw[r][c] = <col_r | U | col_c> / ||col_r||^2
    # So U |col_c> = sum_r M_raw[r][c] |col_r> iff no leakage!
    # In normalized basis |e_r> = |col_r>/sqrt(N2[r]),
    # U_norm[r][c] = <e_r | U | e_c> = M_raw[r][c] * sqrt(N2[r] / N2[c]).
    M_raw = [[zero_ki for _ in range(16)] for _ in range(16)]
    for c in range(16):
        vec = out_vecs[c]
        # Compute expansion coefficients
        for r in range(16):
            acc = zero_ki
            for b, coeff_r in cols[r].items():
                if b in vec:
                    acc = ki_add(K, acc, ki_scale_q(K, vec[b], Fraction(coeff_r)))
            if not ki_is_zero(K, acc):
                M_raw[r][c] = ki_scale_q(K, acc, Fraction(1, n2s[r]))
        # Rule 3: No leakage => vec == sum_r M_raw[r][c] * cols[r]
        reconstructed: Dict[int, Tuple[Tuple[Fraction, ...], Tuple[Fraction, ...]]] = {}
        for r in range(16):
            mr = M_raw[r][c]
            if ki_is_zero(K, mr):
                continue
            for b, coeff_r in cols[r].items():
                term = ki_scale_q(K, mr, Fraction(coeff_r))
                reconstructed[b] = ki_add(K, reconstructed[b], term) if b in reconstructed else term
        all_keys = set(vec) | set(reconstructed)
        for b in all_keys:
            diff = ki_sub(K, vec.get(b, zero_ki), reconstructed.get(b, zero_ki))
            if not ki_is_zero(K, diff):
                return {
                    "accepted": False,
                    "failed_rule": "Rule 3 (no leakage)",
                    "detail": f"Nonzero leakage from encoded column {c} onto basis state |{b:06b}>",
                }

    # Rule 4 & Rule 5: Check U_norm == CNOT (x) V (exact, with sign check for sqrt(3))
    # Recall index = 4 * L + G where L in {0:(00), 1:(01), 2:(10), 3:(11)}, G in {0..3}.
    # CNOT permutes L: 0->0, 1->1, 2->3, 3->2.
    # For fixed (g_out, g_in), the 4x4 logical block U_norm[4*L_out + g_out][4*L_in + g_in]
    # must vanish except at (0,0), (1,1), (3,2), (2,3), where all four normalized entries equal V[g_out, g_in].
    # Relations between M_raw and U_norm = M_raw * sqrt(N2[r]/N2[c]):
    # N2 for L=0,1,2,3 are 4, 12, 12, 36.
    # Notice:
    #   (0,0): N2[0]/N2[0] = 4/4 = 1     => U_norm[0,0] = M_raw[0,0]
    #   (1,1): N2[1]/N2[1] = 12/12 = 1   => U_norm[1,1] = M_raw[1,1]
    #   (3,2): N2[3]/N2[2] = 36/12 = 3   => U_norm[3,2] = M_raw[3,2] * sqrt(3)
    #   (2,3): N2[2]/N2[3] = 12/36 = 1/3 => U_norm[2,3] = M_raw[2,3] / sqrt(3)
    # Therefore:
    #   1) M_raw[0,0] == M_raw[1,1] == V[g_out, g_in]
    #   2) M_raw[2,3] == 3 * M_raw[3,2]
    #   3) M_raw[0,0] == s3 * M_raw[3,2]  where s3 in K satisfies s3^2 == 3 and s3(alpha) > 0!
    cnot_pairs = {(0, 0), (1, 1), (3, 2), (2, 3)}
    s3_candidate = None  # element of K(i) that must equal (+sqrt(3), 0)
    nonzero_v_entries = 0

    for g_out in range(4):
        for g_in in range(4):
            # Check all forbidden logical slots vanish
            for l_out in range(4):
                for l_in in range(4):
                    if (l_out, l_in) not in cnot_pairs:
                        if not ki_is_zero(K, M_raw[4 * l_out + g_out][4 * l_in + g_in]):
                            return {
                                "accepted": False,
                                "failed_rule": "Rule 4 (logical form)",
                                "detail": f"Nonzero off-CNOT entry at logical ({l_out},{l_in}), gauge ({g_out},{g_in})",
                            }
            m00 = M_raw[4 * 0 + g_out][4 * 0 + g_in]
            m11 = M_raw[4 * 1 + g_out][4 * 1 + g_in]
            m32 = M_raw[4 * 3 + g_out][4 * 2 + g_in]
            m23 = M_raw[4 * 2 + g_out][4 * 3 + g_in]
            if m00 != m11:
                return {
                    "accepted": False,
                    "failed_rule": "Rule 4 (logical form)",
                    "detail": f"M[00,00] != M[01,01] at gauge ({g_out},{g_in})",
                }
            if m23 != ki_scale_q(K, m32, Fraction(3)):
                return {
                    "accepted": False,
                    "failed_rule": "Rule 4 (logical form)",
                    "detail": f"M[10,11] != 3*M[11,10] at gauge ({g_out},{g_in})",
                }
            z00 = ki_is_zero(K, m00)
            z32 = ki_is_zero(K, m32)
            if z00 != z32:
                return {
                    "accepted": False,
                    "failed_rule": "Rule 4 (logical form)",
                    "detail": f"Zero/nonzero mismatch between lA=0 and lA=1 blocks at gauge ({g_out},{g_in})",
                }
            if not z00:
                nonzero_v_entries += 1
                ratio = ki_mul(K, m00, ki_inv(K, m32))
                if s3_candidate is None:
                    s3_candidate = ratio
                elif ratio != s3_candidate:
                    return {
                        "accepted": False,
                        "failed_rule": "Rule 4 (logical form)",
                        "detail": f"Inconsistent sqrt(3) ratio across gauge entries at ({g_out},{g_in})",
                    }

    if s3_candidate is None or nonzero_v_entries == 0:
        return {"accepted": False, "failed_rule": "Rule 4 (logical form)", "detail": "Degenerate gauge matrix V = 0"}

    # Must have s3_candidate = (s3, 0) with s3^2 = 3 in K
    if s3_candidate[1] != K.zero() or K.mul(s3_candidate[0], s3_candidate[0]) != K.from_rational(Fraction(3)):
        return {
            "accepted": False,
            "failed_rule": "Rule 4 (logical form)",
            "detail": "Relative lA=0 / lA=1 factor is not +-sqrt(3) (not CNOT (x) V)",
        }

    # Rule 5: Exact sign check s3(alpha) > 0 via rational interval arithmetic
    sgn = K.sign_at_root(s3_candidate[0])
    if sgn <= 0:
        return {
            "accepted": False,
            "failed_rule": "Rule 5 (orientation)",
            "detail": "Sign of sqrt(3) is negative at alpha: implements CNOT.(Z (x) I) (x) V instead of CNOT (x) V",
        }

    # Check if V is proportional to I_4
    v00 = M_raw[0][0]
    v_is_scalar_id = all(
        M_raw[g_out][g_in] == (v00 if g_out == g_in else zero_ki)
        for g_out in range(4) for g_in in range(4)
    )

    return {
        "accepted": True,
        "pulses": len(pulses),
        "layers": compute_layers(edge_indices),
        "field_degree": K.deg,
        "gauge_is_scalar_identity": v_is_scalar_id,
    }


# ---------------------------------------------------------------------------
# Fong-Wandzura 22-pulse, 13-layer sequence over Q(sqrt(2) + sqrt(3))
# ---------------------------------------------------------------------------

def make_fong_wandzura_sequence(interval: Tuple[Fraction, Fraction] = (Fraction(3), Fraction(4))):
    """Construct exact Fong-Wandzura (2011) Fig. 1 sequence in K = Q[x]/(x^4 - 10x^2 + 1).

    At alpha = sqrt(2) + sqrt(3) in [3, 4]:
      sqrt(2) = (alpha^3 - 9*alpha) / 2
      sqrt(3) = (11*alpha - alpha^3) / 2
      sqrt(6) = (alpha^2 - 5) / 2
    p1 = arccos(-1/sqrt(3))/pi => z(p1)  = -sqrt(3)/3 + i*sqrt(6)/3
    p2 = arcsin(1/3)/pi        => z(p2)  =  2*sqrt(2)/3 + i/3
    1 - p2                     => z(1-p2) = -2*sqrt(2)/3 + i/3
    """
    poly = [Fraction(1), Fraction(0), Fraction(-10), Fraction(0), Fraction(1)]
    K = NumberField(poly, interval[0], interval[1])

    s2 = K.from_coeffs([Fraction(0), Fraction(-9, 2), Fraction(0), Fraction(1, 2)])
    s3 = K.from_coeffs([Fraction(0), Fraction(11, 2), Fraction(0), Fraction(-1, 2)])
    s6 = K.from_coeffs([Fraction(-5, 2), Fraction(0), Fraction(1, 2), Fraction(0)])
    assert K.mul(s2, s2) == K.from_rational(Fraction(2))
    assert K.mul(s3, s3) == K.from_rational(Fraction(3))
    assert K.mul(s6, s6) == K.from_rational(Fraction(6))

    z_1 = (K.from_rational(Fraction(-1)), K.zero())            # p = 1
    z_half = (K.zero(), K.one())                               # p = +1/2
    z_mhalf = (K.zero(), K.from_rational(Fraction(-1)))        # p = -1/2
    z_p1 = (K.scale(s3, Fraction(-1, 3)), K.scale(s6, Fraction(1, 3)))
    z_mp1 = (K.scale(s3, Fraction(-1, 3)), K.scale(s6, Fraction(-1, 3)))
    z_p2 = (K.scale(s2, Fraction(2, 3)), K.from_rational(Fraction(1, 3)))
    z_1mp2 = (K.scale(s2, Fraction(-2, 3)), K.from_rational(Fraction(1, 3)))

    # Exact 22 pulses in time order from Fong & Wandzura (2011) Fig. 1 (13 layers)
    pulses = [
        (("B1", "B2"), z_p1),      # Layer 1
        (("A1", "B1"), z_half),    # Layer 2
        (("B2", "B3"), z_p2),      # Layer 2
        (("B1", "B2"), z_1),       # Layer 3
        (("A1", "B1"), z_mhalf),   # Layer 4
        (("B2", "B3"), z_mhalf),   # Layer 4
        (("A2", "A1"), z_1),       # Layer 5
        (("B1", "B2"), z_mhalf),   # Layer 5
        (("A1", "B1"), z_mhalf),   # Layer 6
        (("B2", "B3"), z_1),       # Layer 6
        (("A2", "A1"), z_mhalf),   # Layer 7
        (("B1", "B2"), z_half),    # Layer 7
        (("A1", "B1"), z_mhalf),   # Layer 8
        (("B2", "B3"), z_1),       # Layer 8
        (("A2", "A1"), z_1),       # Layer 9
        (("B1", "B2"), z_mhalf),   # Layer 9
        (("A1", "B1"), z_mhalf),   # Layer 10
        (("B2", "B3"), z_mhalf),   # Layer 10
        (("B1", "B2"), z_1),       # Layer 11
        (("A1", "B1"), z_half),    # Layer 12
        (("B2", "B3"), z_1mp2),    # Layer 12
        (("B1", "B2"), z_mp1),     # Layer 13
    ]
    return K, pulses


def check_json_candidate(path: str) -> Dict[str, object]:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    if not isinstance(data, dict) or set(data.keys()) != {"field", "pulses"}:
        return {"accepted": False, "failed_rule": "Rule 0 (format)", "detail": "Top-level keys must be {'field', 'pulses'}"}
    fld = data["field"]
    poly = [Fraction(s) for s in fld["poly"]]
    lo, hi = Fraction(fld["interval"][0]), Fraction(fld["interval"][1])
    if not (1 <= len(poly) - 1 <= 32):
        return {"accepted": False, "failed_rule": "Rule 0 (format)", "detail": "Field degree out of range [1, 32]"}
    try:
        K = NumberField(poly, lo, hi)
    except Exception as exc:
        return {"accepted": False, "failed_rule": "Rule 1 (field)", "detail": str(exc)}
    raw_pulses = data["pulses"]
    if not (1 <= len(raw_pulses) <= 64):
        return {"accepted": False, "failed_rule": "Rule 0 (format)", "detail": "Pulse count out of range [1, 64]"}
    parsed = []
    for p in raw_pulses:
        edge = (str(p["edge"][0]), str(p["edge"][1]))
        re_k = K.from_coeffs([Fraction(s) for s in p["re"]])
        im_k = K.from_coeffs([Fraction(s) for s in p["im"]])
        parsed.append((edge, (re_k, im_k)))
    return verify_pulse_sequence(K, parsed)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify exchange-only 6-spin CNOT pulse sequences.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON pulse sequence.")
    args = parser.parse_args()

    if args.check_json is not None:
        res = check_json_candidate(args.check_json)
        print(json.dumps(res, indent=2))
        return 0 if res.get("accepted") else 1

    t0 = time.perf_counter()
    print("=== Exchange-Only Spin-Qubit Exact CNOT Calibration & Verification ===")

    # 1. Spin structure & DFS encoding verification
    cols, n2s = build_encoded_columns()
    spin_info = check_spin_structure(cols, n2s)
    print(f"[PASS] 3-spin DFS encoding verified: {spin_info}")

    # 2. Fong-Wandzura 22-pulse, 13-layer exact CNOT over Q(sqrt(2) + sqrt(3))
    K_fw, fw_pulses = make_fong_wandzura_sequence((Fraction(3), Fraction(4)))
    res_fw = verify_pulse_sequence(K_fw, fw_pulses)
    assert res_fw["accepted"] is True
    assert res_fw["pulses"] == 22
    assert res_fw["layers"] == 13
    assert res_fw["gauge_is_scalar_identity"] is True
    print(
        f"[PASS] Fong-Wandzura (2011) Fig. 1 exact CNOT verified in Q(sqrt2+sqrt3): "
        f"pulses={res_fw['pulses']}, layers={res_fw['layers']}, "
        f"gauge_is_scalar_identity={res_fw['gauge_is_scalar_identity']}"
    )

    # 3. Positive Galois-conjugate control: interval [0, 1] -> alpha = sqrt(3) - sqrt(2) (sqrt(3) > 0, sqrt(2) < 0)
    K_pos_conj, fw_pos_conj = make_fong_wandzura_sequence((Fraction(0), Fraction(1)))
    res_pos_conj = verify_pulse_sequence(K_pos_conj, fw_pos_conj)
    assert res_pos_conj["accepted"] is True and res_pos_conj["pulses"] == 22
    print(
        f"[PASS] Galois conjugate alpha=sqrt3-sqrt2 in [0,1] preserves sqrt3>0: "
        f"accepted={res_pos_conj['accepted']}, pulses={res_pos_conj['pulses']}, layers={res_pos_conj['layers']}"
    )

    # 4. Negative control: Galois conjugate [-4, -3] flips sqrt(3) -> -sqrt(3), yielding CNOT.(Z (x) I)
    K_neg_conj, fw_neg_conj = make_fong_wandzura_sequence((Fraction(-4), Fraction(-3)))
    res_neg_conj = verify_pulse_sequence(K_neg_conj, fw_neg_conj)
    assert res_neg_conj["accepted"] is False and "Rule 5" in str(res_neg_conj["failed_rule"])
    print(f"[PASS] Negative control (Galois conjugate [-4,-3] flips sqrt3): rejected by {res_neg_conj['failed_rule']}")

    # 5. Negative control: Zeuch-Bonesteel 18-pulse, 11-layer locally-equivalent core
    # Remove the 4 non-Clifford-angle pulses (indices 0, 2, 20, 21: p1, p2, 1-p2, -p1)
    core_18 = [p for i, p in enumerate(fw_pulses) if i not in (0, 2, 20, 21)]
    assert len(core_18) == 18
    assert compute_layers([(SPIN_IDX[e[0]], SPIN_IDX[e[1]]) for e, _ in core_18]) == 11
    res_core18 = verify_pulse_sequence(K_fw, core_18)
    assert res_core18["accepted"] is False and "Rule 4" in str(res_core18["failed_rule"])
    print(
        f"[PASS] Negative control (Zeuch-Bonesteel 18-pulse, 11-layer locally-equivalent core): "
        f"zero leakage, rejected by {res_core18['failed_rule']}"
    )

    # 6. Negative control: B-qubit reversed singlet convention (q1=B1, q2=B2, q3=B3)
    res_rev_b = verify_pulse_sequence(K_fw, fw_pulses, roles_a=(1, 2, 0), roles_b=(3, 4, 5))
    assert res_rev_b["accepted"] is False and "Rule 5" in str(res_rev_b["failed_rule"])
    print(f"[PASS] Negative control (reversed B singlet convention q1=B1): rejected by {res_rev_b['failed_rule']}")

    # 7. Negative control: single-pulse deletion (drop pulse 0)
    res_del = verify_pulse_sequence(K_fw, fw_pulses[1:])
    assert res_del["accepted"] is False
    print(f"[PASS] Negative control (21-pulse deletion of pulse 0): rejected by {res_del['failed_rule']}")

    # 8. Negative control: non-unit-circle phase
    bad_pulses = list(fw_pulses)
    bad_pulses[0] = (("B1", "B2"), (K_fw.from_rational(Fraction(1, 2)), K_fw.from_rational(Fraction(1, 2))))
    res_bad_z = verify_pulse_sequence(K_fw, bad_pulses)
    assert res_bad_z["accepted"] is False and "Rule 2" in str(res_bad_z["failed_rule"])
    print(f"[PASS] Negative control (non-unit-circle phase): rejected by {res_bad_z['failed_rule']}")

    # 9. Verify unused outer spin A3 property of Fong-Wandzura
    touched = {s for (u, v), _ in fw_pulses for s in (u, v)}
    assert "A3" not in touched and touched == {"A2", "A1", "B1", "B2", "B3"}
    print(f"[PASS] Fong-Wandzura support check: active spins={sorted(touched)} (A3 untouched)")

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s (exact Q(sqrt2+sqrt3) arithmetic, zero floating-point decisions).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
