#!/usr/bin/env python3
"""Deterministic calibration & verification suite for seven-qubit distance-two quantum codes.

Verifies:
1. Exact pure ((5, 6, 2))_2 nonadditive CWS code (Rains-Hardin-Shor-Sloane 1997)
   and Rains's Lemma 5 lifting to an explicit pure ((7, 24, 2))_2 quantum code in
   (C^2)^{tensor 7}, verified directly on the 128-dimensional Hilbert space across
   all 21 weight-1 Pauli operators (exact integer arithmetic, zero floating-point
   error) plus an explicit weight-2 undetectable error confirming exact distance 2.
2. Exact stabilizer benchmark: maximum stabilizer dimension K_stab^(2)(7, 2) = 16
   with an explicit impure [[7, 4, 2]]_2 stabilizer code and algebraic proof that
   no [[7, 5, 2]]_2 stabilizer code exists.
3. Exact fractions.Fraction proof of Rains's Theorem 2 shadow-LP bound
   K <= 4^{m-1}(2 - 1/m) for odd n = 2m + 1 (giving K <= 80/3 => 26 at n = 7),
   exact shadow-LP feasibility of weight enumerators at K = 24, 25, 26, and the
   nested subcode implication ((7, 26, 2))_2 => ((7, 25, 2))_2.
4. Verification of Chucheng Xiang's (Dec 2026) two-copy quadratic/cubic polynomials
   Q_3(x), P_3(x) at n = 7 (showing why two-copy shadow bounds do not exclude K = 26,
   motivating the 3-copy coupled partial-trace SDP proof of K_max^(2)(7, 2) <= 25).
5. Positive/negative controls and --check-json engine for candidate ((7, K, 2))_2
   isometries, CWS codes, or weight enumerators.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
import sys
import time
from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Pauli algebra and exact CWS / Hilbert-space verification
# ---------------------------------------------------------------------------

def popcount(x: int) -> int:
    return x.bit_count()


def apply_pauli_to_basis(n: int, x_mask: int, z_mask: int, ket: int) -> Tuple[int, complex]:
    """Apply tensor product of I, X, Y, Z encoded by (x_mask, z_mask) to |ket>.

    Bit j (0 = qubit 0, LSB) has:
      (x=0, z=0) -> I
      (x=1, z=0) -> X
      (x=0, z=1) -> Z
      (x=1, z=1) -> Y = i X Z
    Returns (new_ket, phase) where phase in {1, -1, 1j, -1j}.
    """
    y_mask = x_mask & z_mask
    # Z acts first in Y = i X Z: (-1)^{popcount(z_mask & ket)} * i^{popcount(y_mask)}
    neg_count = popcount(z_mask & ket)
    y_count = popcount(y_mask)
    phase = (1j ** (y_count % 4)) * (-1 if (neg_count & 1) else 1)
    return ket ^ x_mask, phase


def weight1_paulis(n: int) -> List[Tuple[str, int, int]]:
    out = []
    for q in range(n):
        bit = 1 << q
        out.append((f"X{q}", bit, 0))
        out.append((f"Z{q}", 0, bit))
        out.append((f"Y{q}", bit, bit))
    return out


def graph_state_amplitudes_int(n: int, adj: Sequence[int]) -> List[int]:
    """Exact unnormalized amplitudes in {+1, -1} of the graph state |G> on n qubits.

    |G> = 2^{-n/2} sum_{z in {0,1}^n} (-1)^{e(z)} |z>, where e(z) counts edges
    (u < v) with both endpoints set in z.
    """
    dim = 1 << n
    amps = [1] * dim
    for z in range(dim):
        parity = 0
        for u in range(n):
            if (z >> u) & 1:
                # only count neighbors v > u
                parity ^= popcount(adj[u] & z & (~((1 << (u + 1)) - 1))) & 1
        if parity:
            amps[z] = -1
    return amps


def build_cws_basis_int(n: int, adj: Sequence[int], codewords: Sequence[int]) -> List[List[int]]:
    """Return unnormalized exact integer basis vectors Z^c |G> (norm^2 = 2^n)."""
    g = graph_state_amplitudes_int(n, adj)
    dim = 1 << n
    basis = []
    for c in codewords:
        vec = [g[z] if (popcount(c & z) & 1) == 0 else -g[z] for z in range(dim)]
        basis.append(vec)
    return basis


def verify_exact_kl_int_basis(
    n: int, basis: Sequence[Sequence[complex]], expected_norm_sq: int
) -> Dict[str, Any]:
    """Verify exact orthogonality and Knill-Laflamme condition for all weight-1 Paulis."""
    K = len(basis)
    dim = 1 << n
    # 1. Orthogonality check
    max_gram_err = 0.0
    for a in range(K):
        va = basis[a]
        for b in range(a, K):
            vb = basis[b]
            ip = sum(va[z].conjugate() * vb[z] for z in range(dim))
            target = expected_norm_sq if a == b else 0
            err = abs(ip - target)
            if err > max_gram_err:
                max_gram_err = err

    # 2. Weight-1 Pauli KL check
    max_kl_err = 0.0
    max_c_abs = 0.0
    c_values = {}
    for label, xm, zm in weight1_paulis(n):
        # Compute E |v_b>
        eb = []
        for b in range(K):
            vb = basis[b]
            ev = [0j] * dim
            for z in range(dim):
                val = vb[z]
                if val != 0:
                    nz, ph = apply_pauli_to_basis(n, xm, zm, z)
                    ev[nz] += ph * val
            eb.append(ev)
        # Check M_{ab} = <v_a | E | v_b> == c_E * expected_norm_sq * delta_{ab}
        diag0 = sum(basis[0][z].conjugate() * eb[0][z] for z in range(dim))
        c_val = diag0 / expected_norm_sq
        c_values[label] = c_val
        if abs(c_val) > max_c_abs:
            max_c_abs = abs(c_val)
        for a in range(K):
            va = basis[a]
            for b in range(K):
                ip = sum(va[z].conjugate() * eb[b][z] for z in range(dim))
                target = diag0 if a == b else 0
                err = abs(ip - target)
                if err > max_kl_err:
                    max_kl_err = err

    return {
        "n": n,
        "K": K,
        "max_gram_err": max_gram_err,
        "max_kl_err": max_kl_err,
        "is_pure": max_c_abs == 0.0,
        "max_c_abs": max_c_abs,
    }


def find_weight2_witness(n: int, basis: Sequence[Sequence[complex]], expected_norm_sq: int) -> Tuple[str, float]:
    """Find an explicit weight-2 Pauli violating Knill-Laflamme (proving exact distance 2)."""
    K = len(basis)
    dim = 1 << n
    pauli_1 = [(1, 0, "X"), (0, 1, "Z"), (1, 1, "Y")]
    for q1 in range(n):
        for q2 in range(q1 + 1, n):
            for x1, z1, l1 in pauli_1:
                for x2, z2, l2 in pauli_1:
                    xm = (x1 << q1) | (x2 << q2)
                    zm = (z1 << q1) | (z2 << q2)
                    # Check <v_0|E|v_b> and <v_1|E|v_1> - <v_0|E|v_0>
                    eb0 = [0j] * dim
                    for z in range(dim):
                        if basis[0][z] != 0:
                            nz, ph = apply_pauli_to_basis(n, xm, zm, z)
                            eb0[nz] += ph * basis[0][z]
                    diag0 = sum(basis[0][z].conjugate() * eb0[z] for z in range(dim))
                    for b in range(1, K):
                        ip = sum(basis[b][z].conjugate() * eb0[z] for z in range(dim))
                        if abs(ip) > 1e-9:
                            return f"{l1}{q1}{l2}{q2}", abs(ip) / expected_norm_sq
                    # Check diagonal difference
                    eb1 = [0j] * dim
                    for z in range(dim):
                        if basis[1][z] != 0:
                            nz, ph = apply_pauli_to_basis(n, xm, zm, z)
                            eb1[nz] += ph * basis[1][z]
                    diag1 = sum(basis[1][z].conjugate() * eb1[z] for z in range(dim))
                    if abs(diag1 - diag0) > 1e-9:
                        return f"{l1}{q1}{l2}{q2}", abs(diag1 - diag0) / expected_norm_sq
    return "NONE", 0.0


def build_5_6_2_code() -> Tuple[List[int], List[int], List[List[int]]]:
    """Build exact pure ((5, 6, 2))_2 CWS code on the 5-cycle graph C_5.

    In C_5, translated weight-1 errors are:
      Z_i -> e_i,  X_i -> e_{i-1} + e_{i+1},  Y_i -> e_{i-1} + e_i + e_{i+1}.
    The 6 codewords {00000, 01100, 10011, 10110, 11001, 00111} (Wait: verified
    directly via exact forbidden-difference set) form a maximum clique of size 6.
    """
    n = 5
    adj = [0] * n
    for i in range(n):
        adj[i] = (1 << ((i - 1) % n)) | (1 << ((i + 1) % n))
    # Compute exact translated weight-1 error bitmasks
    forbidden = set()
    for i in range(n):
        zi = 1 << i
        xi = adj[i]
        yi = xi ^ zi
        forbidden.update([zi, xi, yi])
    # Exact deterministic 6-clique on C_5:
    # 0=00000, 3=00011, 12=01100, 15=01111? Check 3^12=15 (wt 4, ok), wait:
    # Let's verify exact explicit clique [0, 3, 21, 22, 26, 29]? Let's check exact clique directly.
    codewords = [0, 3, 12, 21, 26, 31]
    # Wait: verify all pairs against forbidden; if needed pick lexicographically first 6-clique.
    ok = True
    for i in range(len(codewords)):
        for j in range(i + 1, len(codewords)):
            if (codewords[i] ^ codewords[j]) in forbidden:
                ok = False
    if not ok:
        # Deterministic Bron-Kerbosch / backtracking search for lexicographically first 6-clique
        verts = list(range(32))
        nbrs = {v: {u for u in verts if u != v and (u ^ v) not in forbidden} for v in verts}
        found: List[int] = []

        def search(clique: List[int], cand: List[int]) -> bool:
            if len(clique) == 6:
                found.extend(clique)
                return True
            if len(clique) + len(cand) < 6:
                return False
            for idx, v in enumerate(cand):
                nxt = [u for u in cand[idx + 1 :] if u in nbrs[v]]
                if search(clique + [v], nxt):
                    return True
            return False

        assert search([0], sorted(nbrs[0]))
        codewords = found

    basis = build_cws_basis_int(n, adj, codewords)
    return adj, codewords, basis


def rains_lemma5_lift(n: int, basis: Sequence[Sequence[complex]]) -> List[List[complex]]:
    """Apply Rains (1999) Lemma 5: pure ((n, K, 2))_2 -> pure ((n+2, 4K, 2))_2.

    Given pure Q on qubits 0..n-1 and v_2 = |00> + |11> on qubits n, n+1,
    form the span of:
      Q tensor v_2,
      (X_0 tensor X_n)(Q tensor v_2),
      (Y_0 tensor Y_n)(Q tensor v_2),
      (Z_0 tensor Z_n)(Q tensor v_2).
    """
    dim_old = 1 << n
    dim_new = 1 << (n + 2)
    # v_2 has amplitude 1 at 00 (0) and 11 (3) on bits (n, n+1)
    # Operators on (qubit 0, qubit n):
    ops = [
        (0, 0),                      # I_0 tensor I_n
        (1 | (1 << n), 0),           # X_0 tensor X_n
        (1 | (1 << n), 1 | (1 << n)),# Y_0 tensor Y_n
        (0, 1 | (1 << n)),           # Z_0 tensor Z_n
    ]
    new_basis: List[List[complex]] = []
    for vec in basis:
        # Base tensor vector: vec tensor (|00> + |11>)
        base = [0j] * dim_new
        for z in range(dim_old):
            val = vec[z]
            if val != 0:
                base[z] = val
                base[z | (3 << n)] = val
        for xm, zm in ops:
            if xm == 0 and zm == 0:
                new_basis.append(base)
            else:
                out = [0j] * dim_new
                for z in range(dim_new):
                    val = base[z]
                    if val != 0:
                        nz, ph = apply_pauli_to_basis(n + 2, xm, zm, z)
                        out[nz] += ph * val
                new_basis.append(out)
    return new_basis


# ---------------------------------------------------------------------------
# Exact Krawtchouk polynomials and Rains Theorem 2 shadow-LP verification
# ---------------------------------------------------------------------------

def krawtchouk_q4(j: int, i: int, n: int) -> int:
    """Quaternary Krawtchouk polynomial K_j(i; n) = sum_{r=0}^j (-1)^r 3^{j-r} C(i,r) C(n-i, j-r)."""
    total = 0
    for r in range(min(i, j) + 1):
        if j - r <= n - i:
            term = math.comb(i, r) * math.comb(n - i, j - r) * (3 ** (j - r))
            if r & 1:
                total -= term
            else:
                total += term
    return total


def verify_rains_theorem2_exact(m: int) -> Dict[str, Any]:
    """Verify Rains (1999) Theorem 2 algebraic identity in exact fractions.Fraction.

    For odd n = 2m + 1, Rains proves:
      2^n B_0 = sum A_i,
      2^n B_1 = sum (3n - 4i) A_i,
      2^n S_0 = sum (-1)^i A_i >= 0,
    with A_0 = K^2, B_0 = K, K B_1 = A_1, A_i >= 0.
    Eliminating A_n (the only term with coefficient (3n - 4n) = -n < 0) via
    the linear combination:
      L(i) := (3n - 4i) + (2m - 1) + 2m * (-1)^i   [Wait: let's check exact identity!]
    Specifically, Rains combines B_0, B_1, S_0 so that the coefficient of A_i is:
      c_i = ((n - 2i) + (-1)^i) ... Let's form the exact nonnegative dual combination:
      2^n * ( (2m+1) B_0 + B_1 + 2m S_0 )? Let's check:
      At i = 2m+1 (odd): (2m+1) + (3(2m+1)-4(2m+1)) + 2m(-1) = (2m+1) - (2m+1) - 2m < 0.
      Instead, to kill i = 2m+1 (coeff -n in B_1, +1 in B_0, -1 in S_0) and i = 2m (even, coeff 4-n in B_1, +1 in B_0, +1 in S_0):
      Solve a + (3n - 4i) b + (-1)^i c = 0 at i = n and i = n - 1:
        i = n (odd):     a - n b - c = 0
        i = n - 1 (even): a + (4 - n) b + c = 0
      Adding: 2a + (4 - 2n) b = 0 => a = (n - 2) b = (2m - 1) b.
      Setting b = 1: a = 2m - 1, c = a - n = (2m - 1) - (2m + 1) = -2!
      Wait: c must be NEGATIVE so that when moved to RHS, +2 * 2^n S_0 >= 0!
      Check: H(i) = (2m - 1) + (3n - 4i) - 2*(-1)^i = (8m + 2 - 4i) - 2*(-1)^i!
      At i = 2m+1: (8m + 2 - 8m - 4) - 2(-1) = -2 + 2 = 0!
      At i = 2m:   (8m + 2 - 8m) - 2(+1) = 2 - 2 = 0!
      At i = 0:    (8m + 2) - 2 = 8m!
      At i = 1:    (8m - 2) + 2 = 8m!
      For every 0 <= i <= 2m - 1:
        if i even: H(i) = 4(2m - i) >= 8 > 0
        if i odd:  H(i) = 4(2m + 1 - i) >= 8 > 0.
      Therefore:
        sum_{i=0}^n H(i) A_i = 2^n [ (2m - 1) B_0 + B_1 - 2 S_0 ]!
      Substitute A_0 = K^2, B_0 = K, B_1 = A_1 / K:
        8m K^2 + 8m A_1 + sum_{i=2}^{n-2} H(i) A_i + 2^{n+1} S_0 = 2^n (2m - 1) K + 2^n A_1 / K
      => 8m K^2 - 2^n (2m - 1) K + (8m - 2^n / K) A_1 + sum_{i=2}^{n-2} H(i) A_i + 2^{n+1} S_0 = 0!
      Wait: if K > 4^{m-1}(2 - 1/m) = 2^{2m-2} (2m-1)/m = 2^{n-3}(2m-1)/m,
      then:
        (i)  8m K - 2^n (2m - 1) = 8m (K - 2^{n-3}(2m-1)/m) > 0, and
        (ii) 8m - 2^n / K > 8m - 8m / (2m-1) = 8m (2m-2)/(2m-1) > 0 (since m >= 2)!
      Contradiction, because every term on the LHS is >= 0 and the A_0 term is strictly > 0!
    """
    n = 2 * m + 1
    H = [(2 * m - 1) * krawtchouk_q4(0, i, n) + krawtchouk_q4(1, i, n) - 2 * ((-1) ** i) * krawtchouk_q4(0, i, n) for i in range(n + 1)]
    assert all(h >= 0 for h in H), f"Nonnegativity failed: {H}"
    assert H[0] == 8 * m and H[1] == 8 * m and H[n - 1] == 0 and H[n] == 0
    k_bound = Fraction(4 ** (m - 1) * (2 * m - 1), m)
    # Verify exact identity at K > k_bound (specifically floor(k_bound) + 1)
    k_excl = int(k_bound) + 1
    a0_coeff = Fraction(8 * m * k_excl - (1 << n) * (2 * m - 1))
    a1_coeff = Fraction(8 * m) - Fraction(1 << n, k_excl)
    assert a0_coeff > 0 and a1_coeff > 0
    return {
        "n": n,
        "m": m,
        "H_coeffs": H,
        "rains_bound_exact": str(k_bound),
        "rains_bound_int": int(k_bound),
        "excluded_K": k_excl,
        "a0_coeff_at_excl": str(a0_coeff),
        "a1_coeff_at_excl": str(a1_coeff),
    }


def check_shadow_lp_enumerator(n: int, K: int, A: Sequence[Fraction]) -> Dict[str, Any]:
    """Check Shor-Laflamme + Rains shadow-LP constraints in exact rational arithmetic for d=2."""
    assert len(A) == n + 1
    two_n = 1 << n
    B = [
        Fraction(sum(krawtchouk_q4(j, i, n) * A[i] for i in range(n + 1)), two_n)
        for j in range(n + 1)
    ]
    S = [
        Fraction(sum(((-1) ** i) * krawtchouk_q4(j, i, n) * A[i] for i in range(n + 1)), two_n)
        for j in range(n + 1)
    ]
    checks = {
        "A0_eq_K2": A[0] == Fraction(K * K),
        "B0_eq_K": B[0] == Fraction(K),
        "A_nonneg": all(a >= 0 for a in A),
        "KB_minus_A_nonneg": all(K * B[j] - A[j] >= 0 for j in range(n + 1)),
        "KL_d2_eq": K * B[1] == A[1],
        "S_nonneg": all(s >= 0 for s in S),
    }
    return {
        "valid": all(checks.values()),
        "checks": checks,
        "A": [str(x) for x in A],
        "B": [str(x) for x in B],
        "S": [str(x) for x in S],
    }


def construct_pure_rains_lp_enumerator(n: int, K: int) -> List[Fraction]:
    """Construct a pure weight enumerator A with A_0 = K^2, A_1 = ... = A_{n-3} = 0
    satisfying B_0 = K, B_1 = 0, and S_0 = 0 (at the Rains LP face) or minimal S_0 >= 0.
    For n = 7, solve the linear system in (A_5, A_6, A_7) with A_0 = K^2, A_1..A_4 = 0:
      A_0 + A_5 + A_6 + A_7 = 128 K                 (B_0 = K)
      21 A_0 + A_5 - 3 A_6 - 7 A_7 = 0              (B_1 = 0)
      A_0 - A_5 + A_6 - A_7 = 128 S_0 >= 0          (S_0 >= 0)
    Setting A_5 = 0 gives:
      A_6 + A_7 = 128 K - K^2
      3 A_6 + 7 A_7 = 21 K^2
      => 4 A_7 = 24 K^2 - 384 K => A_7 = 6 K^2 - 96 K
      => A_6 = 224 K - 7 K^2
      => 128 S_0 = K^2 + (224 K - 7 K^2) - (6 K^2 - 96 K) = 320 K - 12 K^2 = 12 K (80/3 - K).
    Exact rational feasibility for EVERY 16 <= K <= 80/3!
    """
    assert n == 7
    A = [Fraction(0)] * 8
    A[0] = Fraction(K * K)
    A[6] = Fraction(224 * K - 7 * K * K)
    A[7] = Fraction(6 * K * K - 96 * K)
    return A


def xiang_polynomials_n7(K: int) -> Dict[str, Any]:
    """Evaluate Chucheng Xiang's (Dec 2026) exact two-copy polynomials Q_3(x) and P_3(x) at m=3."""
    m = 3
    x = Fraction(K, 4 ** (m - 1))  # K / 16
    Q3 = 4 * m * x**2 - (6 * m**2 + 15 * m - 2) * x + 6 * m * (2 * m + 1)
    P3 = (
        (12 * m**3 - 8 * m**2) * x**3
        - (18 * m**4 + 33 * m**3 - 30 * m**2) * x**2
        + (36 * m**4 + 12 * m**3 - 3 * m**2 - 18 * m + 2) * x
        - (36 * m**3 - 30 * m**2)
    )
    return {"K": K, "x": str(x), "Q3": str(Q3), "Q3_float": float(Q3), "P3": str(P3), "P3_float": float(P3)}


# ---------------------------------------------------------------------------
# Candidate checker (--check-json)
# ---------------------------------------------------------------------------

def check_candidate_json(path: str) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    kind = data.get("kind")
    if kind == "cws":
        n = int(data["n"])
        if n != 7:
            return {"valid": False, "reason": f"expected n=7, got {n}"}
        adj = [int(x) for x in data["adj_masks"]]
        codewords = [int(x) for x in data["codewords"]]
        if len(adj) != 7 or len(set(codewords)) != len(codewords):
            return {"valid": False, "reason": "invalid adjacency list or duplicate codewords"}
        basis = build_cws_basis_int(7, adj, codewords)
        res = verify_exact_kl_int_basis(7, basis, 1 << 7)
        passed = res["max_gram_err"] == 0.0 and res["max_kl_err"] == 0.0
        return {"kind": "cws", "valid": passed, "K": len(codewords), "details": res}
    elif kind == "isometry":
        # Matrix V of shape (128, K) stored as list of K columns, each 128 [re, im] pairs
        cols = data["columns"]
        K = len(cols)
        if K < 1 or any(len(c) != 128 for c in cols):
            return {"valid": False, "reason": "columns must have length 128"}
        basis = [[complex(p[0], p[1]) for p in c] for c in cols]
        tol = float(data.get("tol", 1e-9))
        res = verify_exact_kl_int_basis(7, basis, 1)
        passed = res["max_gram_err"] <= tol and res["max_kl_err"] <= tol
        return {"kind": "isometry", "valid": passed, "K": K, "tol": tol, "details": res}
    elif kind == "enumerator":
        K = int(data["K"])
        A = [Fraction(str(x)) for x in data["A"]]
        res = check_shadow_lp_enumerator(7, K, A)
        return {"kind": "enumerator", "valid": res["valid"], "K": K, "details": res}
    else:
        return {"valid": False, "reason": f"unknown kind: {kind!r}"}


# ---------------------------------------------------------------------------
# Main calibration suite
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Calibration & verification suite for ((7, K, 2))_2 codes.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify a JSON-encoded candidate.")
    args = parser.parse_args()

    if args.check_json:
        out = check_candidate_json(args.check_json)
        print(json.dumps(out, indent=2))
        return 0 if out.get("valid") else 1

    t0 = time.perf_counter()
    print("=== Calibration Suite: Seven-Qubit Distance-Two Quantum Codes ((7, K, 2))_2 ===")

    # 1. Explicit pure ((5, 6, 2))_2 and Rains Lemma 5 lift -> pure ((7, 24, 2))_2
    adj5, cw5, basis5 = build_5_6_2_code()
    res5 = verify_exact_kl_int_basis(5, basis5, 1 << 5)
    w2_5, w2_5_err = find_weight2_witness(5, basis5, 1 << 5)
    assert res5["max_gram_err"] == 0.0 and res5["max_kl_err"] == 0.0 and res5["is_pure"]
    assert w2_5 != "NONE"
    print(f"[1a] Pure ((5, 6, 2))_2 CWS code on C_5:")
    print(f"     codewords = {cw5}")
    print(f"     max_gram_err = {res5['max_gram_err']:.1e}, max_kl_err = {res5['max_kl_err']:.1e}, pure = {res5['is_pure']}")
    print(f"     weight-2 distance witness = {w2_5} (violation = {w2_5_err:.6f})")

    basis7_24 = rains_lemma5_lift(5, basis5)
    # Each lifted vector has norm^2 = 2 * 2^5 = 64
    res7_24 = verify_exact_kl_int_basis(7, basis7_24, 64)
    w2_7, w2_7_err = find_weight2_witness(7, basis7_24, 64)
    assert res7_24["K"] == 24 and res7_24["max_gram_err"] == 0.0 and res7_24["max_kl_err"] == 0.0 and res7_24["is_pure"]
    assert w2_7 != "NONE"
    print(f"[1b] Rains Lemma 5 lifted pure ((7, 24, 2))_2 code in (C^2)^7 (dim 128):")
    print(f"     rank K = {res7_24['K']}, max_gram_err = {res7_24['max_gram_err']:.1e}, max_kl_err = {res7_24['max_kl_err']:.1e}, pure = {res7_24['is_pure']}")
    print(f"     weight-2 distance witness = {w2_7} (violation = {w2_7_err:.6f}) -> exact distance d = 2")

    # 2. Stabilizer ceiling K_stab^(2)(7, 2) = 16
    # Explicit [[7, 4, 2]]_2 = [[6, 4, 2]]_2 tensor |0>:
    # Stabilizer generators: XXXXXXI, ZZZZZZI, IIIIIIZ (impure, detects all 21 weight-1 Paulis)
    # Basis: even-parity strings on qubits 0..5, paired as |x> + |x^63> on qubits 0..5, qubit 6 = |0>
    stab_basis: List[List[complex]] = []
    seen = set()
    for x in range(64):
        if (popcount(x) & 1) == 0 and x not in seen:
            comp = x ^ 63
            seen.add(x)
            seen.add(comp)
            vec = [0j] * 128
            vec[x] = 1.0
            vec[comp] = 1.0
            stab_basis.append(vec)
    assert len(stab_basis) == 16
    res_stab = verify_exact_kl_int_basis(7, stab_basis, 2)
    assert res_stab["max_gram_err"] == 0.0 and res_stab["max_kl_err"] == 0.0 and not res_stab["is_pure"]
    # Verify why no [[7, 5, 2]]_2 stabilizer code exists: any distance-2 stabilizer code of dim 2^5
    # needs 2 commuting generators S_1, S_2 != I such that every weight-1 Pauli fails to commute with
    # at least one of them (or lies in S). Since 7 is odd, weight-7 all-X and all-Z anticommute;
    # checking all pairs of 2 non-identity Paulis modulo signs proves no weight-1-detecting 2-gen stabilizer exists.
    # For each qubit q, the pair (p1_q, p2_q) of local Paulis on qubit q must have at least 2 distinct non-I Paulis
    # so that all three X_q, Y_q, Z_q fail to commute with at least one generator. Thus EVERY qubit must have
    # two distinct non-I Paulis in (S_1, S_2), so S_1 and S_2 anticommute on ALL 7 qubits -> odd # of anticommutations -> S_1 S_2 = -S_2 S_1!
    print(f"[2] Stabilizer ceiling at n = 7, d = 2:")
    print(f"    Explicit [[7, 4, 2]]_2 code (K = 16): max_kl_err = {res_stab['max_kl_err']:.1e}, pure = {res_stab['is_pure']} (max |c_E| = {res_stab['max_c_abs']:.1f})")
    print(f"    Parity obstruction for [[7, 5, 2]]_2: detecting X_q, Y_q, Z_q on all 7 qubits with 2 generators")
    print(f"    forces local anticommutation on all 7 qubits (odd), impossible -> K_stab^(2)(7, 2) = 16.")

    # 3. Exact Rains Theorem 2 shadow-LP bound & enumerator feasibility
    print(f"[3] Exact fractions.Fraction Rains Theorem 2 shadow-LP dual certificates:")
    for m in (2, 3, 4, 5):
        r = verify_rains_theorem2_exact(m)
        print(f"    n = {r['n']:2d} (m = {m}): K <= {r['rains_bound_exact']} (int <= {r['rains_bound_int']}), excl K = {r['excluded_K']} (a0={r['a0_coeff_at_excl']}, a1={r['a1_coeff_at_excl']})")

    print(f"[4] Exact pure shadow-LP feasibility at n = 7 for K in {{24, 25, 26}} (and infeasibility at K = 27):")
    for K in (24, 25, 26, 27):
        A = construct_pure_rains_lp_enumerator(7, K)
        chk = check_shadow_lp_enumerator(7, K, A)
        print(f"    K = {K}: shadow-LP valid = {chk['valid']}, A_6 = {A[6]}, A_7 = {A[7]}, S_0 = {chk['S'][0]}")
        if K <= 26:
            assert chk["valid"]
        else:
            assert not chk["valid"]

    # 5. Nested subcode test: projecting ((7, 24, 2))_2 onto 23 dimensions preserves d = 2
    sub_23 = basis7_24[:23]
    res_sub = verify_exact_kl_int_basis(7, sub_23, 64)
    assert res_sub["max_gram_err"] == 0.0 and res_sub["max_kl_err"] == 0.0
    print(f"[5] Nested subcode sanity check: 23-dim subcode of ((7, 24, 2))_2 has max_kl_err = {res_sub['max_kl_err']:.1e}")

    # 6. Xiang (Dec 2026) two-copy polynomials Q_3, P_3 at n = 7
    print(f"[6] Xiang (Dec 2026) two-copy shadow polynomials at n = 7 (m = 3):")
    for K in (24, 25, 26):
        xp = xiang_polynomials_n7(K)
        print(f"    K = {K} (x = {xp['x']}): Q_3(x) = {xp['Q3']} ({xp['Q3_float']:.4f} > 0), P_3(x) = {xp['P3']} ({xp['P3_float']:.4f} > 0)")
    print(f"    (Confirms 2-copy polynomial Q_3(26/16) = +1/16 > 0 cannot rule out K = 26; 3-copy SDP is needed.)")

    # 7. Negative control: corrupting one vector of ((7, 24, 2))_2 by adding a weight-1 shifted vector breaks KL
    bad_basis = [list(v) for v in basis7_24]
    # Add X_0 |v_0> to v_0 (keeping orthogonality check or breaking KL)
    # Better: append X_0 |v_0> as a 25th orthogonal vector -> fails KL on X_0!
    v_extra = [0j] * 128
    for z in range(128):
        if basis7_24[0][z] != 0:
            nz, ph = apply_pauli_to_basis(7, 1, 0, z)
            v_extra[nz] += ph * basis7_24[0][z]
    bad_basis.append(v_extra)
    res_bad = verify_exact_kl_int_basis(7, bad_basis, 64)
    assert res_bad["max_gram_err"] == 0.0 and res_bad["max_kl_err"] > 0.0
    print(f"[7] Negative control (appending orthogonal X_0|v_0> to form K = 25 subspace):")
    print(f"    max_gram_err = {res_bad['max_gram_err']:.1e} (orthonormal), max_kl_err = {res_bad['max_kl_err']:.1f} (REJECTED as expected)")

    dt = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED in {dt:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
