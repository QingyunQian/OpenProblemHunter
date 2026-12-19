#!/usr/bin/env python3
"""Exact verification and calibration suite for the minimum exact bounded-fan-in
classical circuit depth of the 2D Hidden Linear Function (2D HLF) problem.

Pure Python 3 standard library using exact bit-sliced evaluation over all 2^s
grid-supported symmetric binary matrices (up to 2^21 = 2,097,152 matrices for 3x3),
Gray-code traversal of all 2^n - 1 nonzero vectors x in {0,1}^n, an exhaustive
zero-heuristic proof of depth-1 impossibility on 2x2, an explicit depth-2 8-gate
exact circuit for 2x2 (refuting the unqualified log_2(s) = 3 formula), an oblivious
Gauss-Jordan exact circuit compiler verified on 2x2, 2x3, 2x4, and 3x3, and an
exact constant-depth quantum circuit simulation verifying probability-1 quantum
correctness.

References:
- S. Bravyi, D. Gosset, and R. Konig, Science 362, 308-311 (2018), arXiv:1704.00690.
- S. Zhang et al., arXiv:2103.00693 (2021).
- S. Kumar, E. Rosenberg, ..., Google Quantum AI, Science 394, 870-874 (2026), arXiv:2512.02284.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# 2D grid geometry and exact bit-sliced HLF verifier over all 2^s matrices
# ---------------------------------------------------------------------------

def grid_spec(rows: int, cols: int) -> Tuple[int, List[Tuple[int, int]], int]:
    """Return (n_vertices, edges, s_inputs) in row-major order.

    Input numbering:
      0..n-1: diagonal bits d_v for v = r*cols + c
      n..s-1: for each v in 0..n-1, right edge (v, v+1) then down edge (v, v+cols) if present.
    """
    n = rows * cols
    edges: List[Tuple[int, int]] = []
    for r in range(rows):
        for c in range(cols):
            v = r * cols + c
            if c + 1 < cols:
                edges.append((v, v + 1))
            if r + 1 < rows:
                edges.append((v, v + cols))
    s = n + len(edges)
    return n, edges, s


def build_input_bitplanes(s: int) -> Tuple[List[int], int]:
    """Build s bit-sliced integers of length 2^s bits where bit m of inp[i] is (m >> i) & 1."""
    N = 1 << s
    all_ones = (1 << N) - 1
    inps: List[int] = []
    # Fast doubling construction of periodic bit patterns:
    # Bit i has period 2^(i+1): 2^i zeros followed by 2^i ones, repeated.
    for i in range(s):
        block_ones = (1 << (1 << i)) - 1
        unit = block_ones << (1 << i)  # 0^(2^i) then 1^(2^i) in LSB..MSB
        # Tile unit to width N by repeated doubling
        val = unit
        width = 1 << (i + 1)
        while width < N:
            val |= val << width
            width <<= 1
        inps.append(val)
    return inps, all_ones


def table_depends(tt: str) -> Tuple[bool, bool]:
    """Return (depends_on_a, depends_on_b) for 4-char truth table t00t01t10t11."""
    if not isinstance(tt, str) or len(tt) != 4 or any(c not in ("0", "1") for c in tt):
        raise ValueError(f"Invalid 2-input truth table {tt!r}")
    t00, t01, t10, t11 = tt
    dep_a = (t00 != t10) or (t01 != t11)
    dep_b = (t00 != t01) or (t10 != t11)
    return dep_a, dep_b


def eval_gate_bits(a: int, b: int, tt: str, all_ones: int) -> int:
    """Bit-sliced evaluation of arbitrary 2-input Boolean gate t00t01t10t11."""
    t00, t01, t10, t11 = tt
    if tt == "0000":
        return 0
    if tt == "1111":
        return all_ones
    if tt == "0001":
        return a & b
    if tt == "0110":
        return a ^ b
    if tt == "0111":
        return a | b
    if tt == "0010":
        return a & (~b & all_ones)
    if tt == "0100":
        return (~a & all_ones) & b
    if tt == "1001":
        return (~(a ^ b)) & all_ones
    if tt == "1100":
        return (~a) & all_ones
    if tt == "1010":
        return (~b) & all_ones
    if tt == "0011":
        return a
    if tt == "0101":
        return b
    na = (~a) & all_ones
    nb = (~b) & all_ones
    out = 0
    if t00 == "1":
        out |= na & nb
    if t01 == "1":
        out |= na & b
    if t10 == "1":
        out |= a & nb
    if t11 == "1":
        out |= a & b
    return out


def circuit_depth_and_gates(
    s: int, gates: Sequence[Tuple[int, int, str]], outputs: Sequence[int]
) -> Tuple[int, int]:
    """Compute exact (depth, essential_2input_gates_in_output_cones).

    Inputs and constants have depth 0; unary gates (copy/NOT) preserve depth and
    cost 0; gates depending on both inputs add +1 depth and +1 gate count.
    """
    sig_depth = [0] * (s + len(gates))
    deps: List[Tuple[bool, bool]] = []
    for g_idx, (a, b, tt) in enumerate(gates):
        if not (0 <= a < s + g_idx and 0 <= b < s + g_idx):
            raise ValueError(f"Gate {g_idx} references out-of-range signal ({a}, {b})")
        da, db = table_depends(tt)
        deps.append((da, db))
        if da and db:
            sig_depth[s + g_idx] = 1 + max(sig_depth[a], sig_depth[b])
        elif da:
            sig_depth[s + g_idx] = sig_depth[a]
        elif db:
            sig_depth[s + g_idx] = sig_depth[b]
        else:
            sig_depth[s + g_idx] = 0

    depth = max((sig_depth[o] for o in outputs), default=0)

    # Trace essential cone backward from outputs
    visited = set()
    stack = list(outputs)
    ess_gates = 0
    while stack:
        sig = stack.pop()
        if sig in visited or sig < s:
            continue
        visited.add(sig)
        g_idx = sig - s
        a, b, _ = gates[g_idx]
        da, db = deps[g_idx]
        if da and db:
            ess_gates += 1
        if da:
            stack.append(a)
        if db:
            stack.append(b)
    return depth, ess_gates


def verify_hlf_circuit(
    rows: int,
    cols: int,
    gates: Sequence[Tuple[int, int, str]],
    outputs: Sequence[int],
    inps_cache: Optional[Tuple[List[int], int]] = None,
) -> Dict[str, object]:
    """Exact bit-sliced verification over ALL 2^s matrices of the R x C grid."""
    n, edges, s = grid_spec(rows, cols)
    if len(outputs) != n:
        return {"accepted": False, "error": f"Expected {n} outputs, got {len(outputs)}"}
    depth, ess_gates = circuit_depth_and_gates(s, gates, outputs)

    if inps_cache is None:
        inps, all_ones = build_input_bitplanes(s)
    else:
        inps, all_ones = inps_cache

    # Evaluate circuit over all 2^s matrices in parallel
    sigs = list(inps)
    for a, b, tt in gates:
        sigs.append(eval_gate_bits(sigs[a], sigs[b], tt, all_ones))
    z_bits = [sigs[o] for o in outputs]

    # Build adjacency lists: adj[v] = list of (neighbor u, edge_input_plane)
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    for e_idx, (u, v) in enumerate(edges):
        ep = inps[n + e_idx]
        adj[u].append((v, ep))
        adj[v].append((u, ep))

    # Gray-code walk over all 2^n - 1 nonzero vectors x in {0, 1}^n:
    # Maintain for all 2^s matrices simultaneously:
    #   ax[v]: bitplane of (A x)_v mod 2
    #   q0, q1: bitplanes of q(x) = q0 + 2*q1 mod 4
    #   zx: bitplane of (z . x) mod 2
    # Flipping bit j of x (x -> x ^ e_j):
    #   q(x ^ e_j) = q(x) + d_j + 2 * (Ax)_j (mod 4)  [valid both for 0->1 and 1->0 since d_j, 2(Ax)_j mod 4!]
    # Wait: check 1->0! If x_j=1 -> 0: x_new = x - e_j.
    #   q(x - e_j) = q(x) + d_j - 2(Ax)_j? Check:
    #   (x - e_j)^T A (x - e_j) = x^T A x - 2 x^T A e_j + e_j^T A e_j = q(x) + d_j - 2(Ax)_j.
    #   Since -2 == +2 (mod 4), q(x ^ e_j) = q(x) + d_j + 2*(Ax)_j (mod 4) ALWAYS holds when x_j=0->1,
    #   AND WAIT: what about x_j=1->0?! Let's check:
    #   If x_j = 1, (Ax)_j includes d_j * 1!
    #   q(x - e_j) = q(x) - d_j - 2 * sum_{u != j} A_{ju} x_u (mod 4).
    #   Wait: d_j + 2*(Ax)_j = d_j + 2*d_j + 2*sum_{u!=j} A_{ju} x_u = 3*d_j + 2*sum_{u!=j} A_{ju} x_u
    #                       == -d_j - 2*sum_{u!=j} A_{ju} x_u (mod 4)!!
    #   YES!! Because 3 == -1 (mod 4) and +2 == -2 (mod 4), THE EXACT SAME UPDATE
    #     q_new = q_old + d_j + 2 * ax[j] (mod 4)
    #   HOLDS IDENTICALLY FOR BOTH 0 -> 1 AND 1 -> 0!!
    ax = [0] * n
    q0 = 0
    q1 = 0
    zx = 0
    failed = 0

    total_x = 1 << n
    for step in range(1, total_x):
        # Bit j flipped in Gray code at step
        j = (step & -step).bit_length() - 1
        dj = inps[j]
        axj = ax[j]
        # q_new = (q0 + 2*q1) + dj + 2*axj (mod 4)
        carry = q0 & dj
        q0 = q0 ^ dj
        q1 = q1 ^ carry ^ axj
        # Update ax: flip col j
        ax[j] ^= dj
        for u, ep in adj[j]:
            ax[u] ^= ep
        # Update zx
        zx ^= z_bits[j]

        # Matrix is in ker(A) for current x iff ax[0] == ... == ax[n-1] == 0
        any_ax = 0
        for v in range(n):
            any_ax |= ax[v]
        in_ker = (~any_ax) & all_ones
        # On in_ker, q0 is guaranteed 0; failure iff q1 != zx
        failed |= in_ker & (q1 ^ zx)

    fail_count = failed.bit_count()
    smallest_fail = (failed & -failed).bit_length() - 1 if fail_count > 0 else None
    return {
        "accepted": fail_count == 0,
        "grid": f"{rows}x{cols}",
        "n": n,
        "edges": len(edges),
        "s": s,
        "matrices": 1 << s,
        "depth": depth,
        "gates": ess_gates,
        "failing_matrices": fail_count,
        "smallest_failing_matrix": smallest_fail,
    }


# ---------------------------------------------------------------------------
# Exact depth-2, 8-gate circuit for 2x2 AND exhaustive depth-1 impossibility proof
# ---------------------------------------------------------------------------

def build_2x2_depth2_8gate() -> Tuple[List[Tuple[int, int, str]], List[int]]:
    """Explicit depth-2, 8-gate exact classical circuit for 2x2 HLF (s = 8):
      z_0 = (~d_0) & (e_01 & e_02)
      z_1 = (~d_1) & (e_01 & e_13)
      z_2 = (~d_2) & (e_02 & e_23)
      z_3 = (~d_3) & (e_13 & e_23)
    Input indices: 0:d0, 1:d1, 2:d2, 3:d3, 4:e01, 5:e02, 6:e13, 7:e23.
    Truth table "0100" computes (~a) & b; "0001" computes a & b.
    """
    gates = [
        (4, 5, "0001"),  # 8:  e01 & e02
        (4, 6, "0001"),  # 9:  e01 & e13
        (5, 7, "0001"),  # 10: e02 & e23
        (6, 7, "0001"),  # 11: e13 & e23
        (0, 8, "0100"),  # 12: ~d0 & (e01 & e02)
        (1, 9, "0100"),  # 13: ~d1 & (e01 & e13)
        (2, 10, "0100"), # 14: ~d2 & (e02 & e23)
        (3, 11, "0100"), # 15: ~d3 & (e13 & e23)
    ]
    outputs = [12, 13, 14, 15]
    return gates, outputs


def prove_2x2_depth1_impossible() -> Dict[str, object]:
    """Exhaustive, zero-heuristic proof that NO depth-1 circuit of arbitrary 2-input
    gates solves all 256 matrices of the 2x2 HLF grid.
    """
    n, edges, s = grid_spec(2, 2)
    inps, all_ones = build_input_bitplanes(s)

    # Compute exact valid z bitmask (in 0..15) for each of the 256 matrices
    valid = []
    for mat in range(256):
        d = [(mat >> i) & 1 for i in range(4)]
        e = [(mat >> (4 + i)) & 1 for i in range(4)]
        eqs = []
        for x in range(1, 16):
            xb = [(x >> v) & 1 for v in range(4)]
            ok = True
            for v in range(4):
                acc = d[v] * xb[v]
                for idx, (u, w) in enumerate(edges):
                    if e[idx]:
                        if u == v:
                            acc ^= xb[w]
                        elif w == v:
                            acc ^= xb[u]
                if acc & 1:
                    ok = False
                    break
            if not ok:
                continue
            q = sum(d[v] * xb[v] for v in range(4)) + 2 * sum(
                e[idx] * (xb[u] & xb[w]) for idx, (u, w) in enumerate(edges)
            )
            eqs.append((x, (q >> 1) & 1))
        vm = 0
        for z in range(16):
            if all((((z & x).bit_count() & 1) == rhs) for x, rhs in eqs):
                vm |= 1 << z
        valid.append(vm)

    # All distinct depth-1 Boolean functions on 8 inputs (including constants, inputs, NOTs, all 16 tables)
    d1_set = set()
    for i in range(8):
        for j in range(i, 8):
            a, b = inps[i], inps[j]
            na, nb = (~a) & all_ones, (~b) & all_ones
            for tt in range(16):
                val = 0
                if tt & 1:
                    val |= na & nb
                if tt & 2:
                    val |= na & b
                if tt & 4:
                    val |= a & nb
                if tt & 8:
                    val |= a & b
                d1_set.add(val)

    # Forced-bit masks per vertex
    forced0 = [0] * 4
    forced1 = [0] * 4
    for m in range(256):
        vm = valid[m]
        for v in range(4):
            has0 = any(((vm >> z) & 1) and not ((z >> v) & 1) for z in range(16))
            has1 = any(((vm >> z) & 1) and ((z >> v) & 1) for z in range(16))
            if not has1:
                forced0[v] |= 1 << m
            if not has0:
                forced1[v] |= 1 << m

    cands = [
        [val for val in d1_set if (val & forced0[v]) == 0 and ((~val) & forced1[v]) == 0]
        for v in range(4)
    ]

    # Exact pair projection filters on (z0, z1) and (z2, z3)
    forb01 = [0] * 4
    forb23 = [0] * 4
    forb_all = [0] * 16
    for m in range(256):
        vm = valid[m]
        v01 = 0
        v23 = 0
        for z in range(16):
            if (vm >> z) & 1:
                v01 |= 1 << (z & 3)
                v23 |= 1 << (z >> 2)
            else:
                forb_all[z] |= 1 << m
        for p in range(4):
            if not ((v01 >> p) & 1):
                forb01[p] |= 1 << m
            if not ((v23 >> p) & 1):
                forb23[p] |= 1 << m

    def filter_pairs(ca: Sequence[int], cb: Sequence[int], forb: Sequence[int]) -> List[Tuple[int, int]]:
        out = []
        for fa in ca:
            nfa = (~fa) & all_ones
            for fb in cb:
                nfb = (~fb) & all_ones
                if (
                    ((nfa & nfb) & forb[0])
                    or ((fa & nfb) & forb[1])
                    or ((nfa & fb) & forb[2])
                    or ((fa & fb) & forb[3])
                ):
                    continue
                out.append((fa, fb))
        return out

    pairs01 = filter_pairs(cands[0], cands[1], forb01)
    pairs23 = filter_pairs(cands[2], cands[3], forb23)

    # Exhaustively test all surviving (pairs01 x pairs23)
    for f0, f1 in pairs01:
        b01 = [
            (~f0 & ~f1) & all_ones,
            (f0 & ~f1) & all_ones,
            (~f0 & f1) & all_ones,
            (f0 & f1) & all_ones,
        ]
        for f2, f3 in pairs23:
            b23 = [
                (~f2 & ~f3) & all_ones,
                (f2 & ~f3) & all_ones,
                (~f2 & f3) & all_ones,
                (f2 & f3) & all_ones,
            ]
            ok = True
            for p23 in range(4):
                m23 = b23[p23]
                for p01 in range(4):
                    if (b01[p01] & m23) & forb_all[p01 | (p23 << 2)]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                raise AssertionError("Unexpected depth-1 solution found on 2x2!")

    return {
        "unique_depth1_functions": len(d1_set),
        "candidates_per_output": [len(c) for c in cands],
        "surviving_pairs": (len(pairs01), len(pairs23)),
        "depth1_solution_exists": False,
    }


# ---------------------------------------------------------------------------
# Oblivious Gauss-Jordan classical circuit compiler for arbitrary R x C grids
# ---------------------------------------------------------------------------

class CircuitBuilder:
    def __init__(self, s: int):
        self.s = s
        self.gates: List[Tuple[int, int, str]] = []
        self.const0 = self._raw(0, 0, "0000")
        self.const1 = self._raw(0, 0, "1111")
        self._cache: Dict[Tuple[int, int, str], int] = {}

    def _raw(self, a: int, b: int, tt: str) -> int:
        idx = self.s + len(self.gates)
        self.gates.append((a, b, tt))
        return idx

    def gate(self, a: int, b: int, tt: str) -> int:
        # Constant folding for common gates
        if tt == "0001":  # AND
            if a == self.const0 or b == self.const0:
                return self.const0
            if a == self.const1:
                return b
            if b == self.const1:
                return a
            if a == b:
                return a
            if a > b:
                a, b = b, a
        elif tt == "0110":  # XOR
            if a == self.const0:
                return b
            if b == self.const0:
                return a
            if a == b:
                return self.const0
            if a > b:
                a, b = b, a
        elif tt == "0111":  # OR
            if a == self.const1 or b == self.const1:
                return self.const1
            if a == self.const0:
                return b
            if b == self.const0:
                return a
            if a == b:
                return a
            if a > b:
                a, b = b, a
        elif tt == "0100":  # (~a) & b
            if a == self.const1 or b == self.const0 or a == b:
                return self.const0
            if a == self.const0:
                return b
        key = (a, b, tt)
        if key in self._cache:
            return self._cache[key]
        sig = self._raw(a, b, tt)
        self._cache[key] = sig
        return sig

    def band(self, a: int, b: int) -> int:
        return self.gate(a, b, "0001")

    def bor(self, a: int, b: int) -> int:
        return self.gate(a, b, "0111")

    def bxor(self, a: int, b: int) -> int:
        return self.gate(a, b, "0110")

    def band_not_a(self, a: int, b: int) -> int:
        return self.gate(a, b, "0100")

    def balanced_op(self, sigs: List[int], tt: str, identity: int) -> int:
        items = [x for x in sigs if x != identity]
        if not items:
            return identity
        while len(items) > 1:
            nxt = []
            for i in range(0, len(items), 2):
                if i + 1 < len(items):
                    nxt.append(self.gate(items[i], items[i + 1], tt))
                else:
                    nxt.append(items[i])
            items = nxt
        return items[0]


def compile_gauss_jordan_hlf(rows: int, cols: int) -> Tuple[List[Tuple[int, int, str]], List[int]]:
    """Compile an exact oblivious Gauss-Jordan circuit solving 2D HLF on an R x C grid."""
    n, edges, s = grid_spec(rows, cols)
    cb = CircuitBuilder(s)

    # Build symmetric n x n matrix M initialized to A
    M = [[cb.const0 for _ in range(n)] for _ in range(n)]
    for v in range(n):
        M[v][v] = v  # diagonal input d_v
    for e_idx, (u, v) in enumerate(edges):
        M[u][v] = n + e_idx
        M[v][u] = n + e_idx

    used = [cb.const0 for _ in range(n)]
    has_piv = [cb.const0 for _ in range(n)]
    # piv_mark[r][c] = 1 iff row r was chosen as pivot for column c
    piv_mark = [[cb.const0 for _ in range(n)] for _ in range(n)]

    for c in range(n):
        elig = [cb.band_not_a(used[r], M[r][c]) for r in range(n)]
        # Prefix OR of elig
        first = [cb.const0] * n
        or_prev = cb.const0
        for r in range(n):
            first[r] = cb.band_not_a(or_prev, elig[r])
            or_prev = cb.bor(or_prev, elig[r])
        has_piv[c] = or_prev
        for r in range(n):
            piv_mark[r][c] = first[r]
            used[r] = cb.bor(used[r], first[r])

        # Extract pivot row M_piv[j] for j >= c
        piv_row = [cb.const0] * n
        for j in range(c, n):
            terms = [cb.band(first[r], M[r][j]) for r in range(n)]
            piv_row[j] = cb.balanced_op(terms, "0110", cb.const0)

        # Eliminate column c in all other rows
        for r in range(n):
            elim = cb.band_not_a(first[r], M[r][c])
            M[r][c] = cb.bxor(M[r][c], cb.band(elim, piv_row[c]))
            for j in range(c + 1, n):
                M[r][j] = cb.bxor(M[r][j], cb.band(elim, piv_row[j]))

    # For each free column f (~has_piv[f]), form kernel basis vector b^(f) and set z_f = q(b^(f))/2 mod 2
    outputs = [cb.const0] * n
    for f in range(n):
        b = [cb.const0] * n
        for p in range(n):
            if p == f:
                # b_f = 1 if free (~has_piv[f])
                b[p] = cb.gate(has_piv[f], cb.const1, "0100")  # ~has_piv[f]
            elif p < f:
                # Column p was processed earlier; if p is pivot of row r, b_p = M[r][f] (when f is free)
                terms = [cb.band(piv_mark[r][p], M[r][f]) for r in range(n)]
                bp = cb.balanced_op(terms, "0110", cb.const0)
                b[p] = cb.band_not_a(has_piv[f], bp)
            else:
                b[p] = cb.const0

        # Compute q(b)/2 mod 2 = XOR_{u < w} (d_u b_u & d_w b_w) ^ XOR_{(u,w) in E} (e_uw & b_u & b_w)
        db = [cb.band(v, b[v]) for v in range(n)]
        xor_terms: List[int] = []
        for u in range(n):
            for w in range(u + 1, n):
                xor_terms.append(cb.band(db[u], db[w]))
        for e_idx, (u, v) in enumerate(edges):
            xor_terms.append(cb.band(n + e_idx, cb.band(b[u], b[v])))
        qf_half = cb.balanced_op(xor_terms, "0110", cb.const0)
        outputs[f] = cb.band_not_a(has_piv[f], qf_half)

    return cb.gates, outputs


# ---------------------------------------------------------------------------
# Exact constant-depth quantum circuit check on 2x2 (all 256 matrices)
# ---------------------------------------------------------------------------

def verify_quantum_constant_depth_2x2() -> Dict[str, object]:
    """Simulate the exact constant-depth BGK quantum circuit
      |psi(A)> = H^{tensor n} (prod_e CZ_e^{a_e}) (prod_v S_v^{d_v}) H^{tensor n} |0^n>
    in exact Gaussian-integer arithmetic on all 256 matrices of the 2x2 grid,
    verifying every nonzero-probability output z is a valid HLF solution (success prob = 1).
    """
    n, edges, s = grid_spec(2, 2)
    dim = 1 << n  # 16
    checked_matrices = 0
    total_nonzero_outcomes = 0

    for mat in range(1 << s):
        d = [(mat >> i) & 1 for i in range(n)]
        e = [(mat >> (n + i)) & 1 for i in range(len(edges))]
        # Before final Hadamard: amp[x] = i^(q(x)) where q(x) = sum d_v x_v + 2 sum e_uv x_u x_v mod 4
        # Represent amp as (re, im) integers!
        re = [0] * dim
        im = [0] * dim
        for x in range(dim):
            xb = [(x >> v) & 1 for v in range(n)]
            q = sum(d[v] * xb[v] for v in range(n))
            for idx, (u, w) in enumerate(edges):
                if e[idx] and xb[u] and xb[w]:
                    q += 2
            q &= 3
            if q == 0:
                re[x] = 1
            elif q == 1:
                im[x] = 1
            elif q == 2:
                re[x] = -1
            else:
                im[x] = -1

        # Exact Walsh-Hadamard transform (unnormalized H^{tensor n})
        h = 1
        while h < dim:
            for i in range(0, dim, 2 * h):
                for j in range(i, i + h):
                    ru, rv = re[j], re[j + h]
                    iu, iv = im[j], im[j + h]
                    re[j], re[j + h] = ru + rv, ru - rv
                    im[j], im[j + h] = iu + iv, iu - iv
            h <<= 1

        # Parseval check: sum (re^2 + im^2) == dim^2 = 256
        norm2 = sum(re[z] * re[z] + im[z] * im[z] for z in range(dim))
        assert norm2 == dim * dim

        # Verify EVERY outcome z with nonzero amplitude satisfies x^T A x == 2 z.x (mod 4) on ker(A)
        ker_eqs = []
        for x in range(1, dim):
            xb = [(x >> v) & 1 for v in range(n)]
            ok = True
            for v in range(n):
                acc = d[v] * xb[v]
                for idx, (u, w) in enumerate(edges):
                    if e[idx]:
                        if u == v:
                            acc ^= xb[w]
                        elif w == v:
                            acc ^= xb[u]
                if acc & 1:
                    ok = False
                    break
            if ok:
                q = sum(d[v] * xb[v] for v in range(n)) + 2 * sum(
                    e[idx] * (xb[u] & xb[w]) for idx, (u, w) in enumerate(edges)
                )
                ker_eqs.append((x, (q >> 1) & 1))

        for z in range(dim):
            if re[z] != 0 or im[z] != 0:
                total_nonzero_outcomes += 1
                for x, rhs in ker_eqs:
                    assert ((z & x).bit_count() & 1) == rhs
        checked_matrices += 1

    return {"matrices_checked": checked_matrices, "nonzero_outcomes_verified": total_nonzero_outcomes, "success_probability": 1.0}


def check_json_candidate(path: str, rows: int, cols: int) -> Dict[str, object]:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    r = int(data.get("rows", rows))
    c = int(data.get("cols", cols))
    gates = [(int(g[0]), int(g[1]), str(g[2])) for g in data["gates"]]
    outputs = [int(o) for o in data["outputs"]]
    return verify_hlf_circuit(r, c, gates, outputs)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify exact classical circuits for the 2D Hidden Linear Function problem.")
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON circuit.")
    parser.add_argument("--rows", type=int, default=3, help="Grid rows for --check-json (default 3).")
    parser.add_argument("--cols", type=int, default=3, help="Grid cols for --check-json (default 3).")
    args = parser.parse_args()

    if args.check_json is not None:
        res = check_json_candidate(args.check_json, args.rows, args.cols)
        print(json.dumps(res, indent=2))
        return 0 if res.get("accepted") else 1

    t0 = time.perf_counter()
    print("=== Minimum Exact Classical Circuit Depth for 2D HLF Calibration ===")

    # 1. All-zero control across 2x2, 2x3, 2x4, 3x3 (matches exact literature/QArena counts)
    expected_zero_fails = {
        (2, 2): 14,
        (2, 3): 701,
        (2, 4): 30358,
        (3, 3): 281721,
    }
    caches: Dict[Tuple[int, int], Tuple[List[int], int]] = {}
    for (r, c), exp_fail in expected_zero_fails.items():
        n, _, s = grid_spec(r, c)
        caches[(r, c)] = build_input_bitplanes(s)
        zero_gates = [(0, 0, "0000")]
        zero_outs = [s] * n
        res0 = verify_hlf_circuit(r, c, zero_gates, zero_outs, inps_cache=caches[(r, c)])
        assert res0["accepted"] is False and res0["failing_matrices"] == exp_fail
        pct_ok = 100.0 * (1.0 - exp_fail / (1 << s))
        print(
            f"[PASS] All-zero control on {r}x{c} (s={s}, 2^s={1<<s}): "
            f"fails on {exp_fail} matrices (trivially valid on {pct_ok:.2f}%)"
        )

    # 2. Complete exact resolution of 2x2 grid: D_exact(2, 2) = 2 < log_2(8) = 3
    d1_proof = prove_2x2_depth1_impossible()
    assert d1_proof["depth1_solution_exists"] is False
    print(
        f"[PASS] Exhaustive 2x2 depth-1 impossibility proved: "
        f"{d1_proof['unique_depth1_functions']} depth-1 functions -> "
        f"cands={d1_proof['candidates_per_output']}, pairs={d1_proof['surviving_pairs']} -> 0 solutions"
    )

    g22, o22 = build_2x2_depth2_8gate()
    res22 = verify_hlf_circuit(2, 2, g22, o22, inps_cache=caches[(2, 2)])
    assert res22["accepted"] is True and res22["depth"] == 2 and res22["gates"] == 8
    print(
        f"[PASS] Explicit 2x2 exact circuit verified on all 256 matrices: "
        f"depth={res22['depth']} (< log2(8)={math.log2(8):.1f}), gates={res22['gates']}, "
        f"failing_matrices=0 (each output depends on 3 of 8 inputs)"
    )

    # 3. Exact constant-depth quantum circuit verification on all 256 matrices of 2x2
    q22 = verify_quantum_constant_depth_2x2()
    assert q22["success_probability"] == 1.0
    print(
        f"[PASS] Exact constant-depth quantum circuit on 2x2: "
        f"{q22['matrices_checked']}/256 matrices, {q22['nonzero_outcomes_verified']} nonzero outcomes, 100% valid"
    )

    # 4. Compiled oblivious Gauss-Jordan exact baseline across all four grids (up to 2,097,152 matrices on 3x3)
    for r, c in ((2, 2), (2, 3), (2, 4), (3, 3)):
        gg, oo = compile_gauss_jordan_hlf(r, c)
        res_gj = verify_hlf_circuit(r, c, gg, oo, inps_cache=caches[(r, c)])
        assert res_gj["accepted"] is True
        print(
            f"[PASS] Compiled oblivious Gauss-Jordan on {r}x{c} (2^{res_gj['s']}={res_gj['matrices']} matrices): "
            f"depth={res_gj['depth']}, gates={res_gj['gates']}, failing_matrices=0"
        )

    # 5. Negative control: corrupt one gate in the 2x2 depth-2 circuit
    bad_g22 = list(g22)
    bad_g22[4] = (0, 8, "0001")  # flip ~d0 & (e01&e02) to d0 & (e01&e02)
    res_bad = verify_hlf_circuit(2, 2, bad_g22, o22, inps_cache=caches[(2, 2)])
    assert res_bad["accepted"] is False and res_bad["failing_matrices"] > 0
    print(
        f"[PASS] Negative control (corrupted 2x2 depth-2 gate): "
        f"rejected with {res_bad['failing_matrices']} failing matrices (first={res_bad['smallest_failing_matrix']})"
    )

    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s (exact bit-sliced exhaustive verification).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
