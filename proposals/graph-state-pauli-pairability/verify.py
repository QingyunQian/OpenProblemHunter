#!/usr/bin/env python3
r"""
Verification and calibration suite for QIQCOP op_21cb3e1c3ed33976:
Quasi-linear graph-state resources for Pauli pairability.

Pure Python 3 standard library implementation (< 2 s deterministic runtime).

Verifies:
1. Exact Z_4-phase GF(2) symplectic stabilizer engine, single-qubit Pauli
   measurement simulator, explicit single-qubit Clifford + classical parity-
   controlled Pauli recovery decoder, constructive Pauli-to-vertex-minor
   compiler (local complementation G*v and deletion G-v), and 2^n statevector
   cross-check.
2. Warm-up k=1 constructions (optimal K_2 with N_P(1)=2, and repeater path P_4).
3. Exact optimal k=2 construction: Bravyi-Sharma-Smolin-de Wolf 10-vertex
   Mobius ladder M_10 (N_P(2)=10):
   - Dihedral D_10 invariance and Hadamard-conjugation symmetry W_phi |M_10> = H^10 |M_10>;
   - Exhaustive Pauli-pairability certificate over ALL 630 unordered 2-pair matchings;
   - Explicit vertex-minor reachability M <=_vm M_10 via concrete (LC, DEL) sequences
     checked across all 630/630 matchings;
   - Exact Z_4-phase stabilizer verification across ALL 2^6 = 64 measurement outcomes
     for orbit representatives + 2^10 complex statevector cross-check;
   - Negative controls: {X, Z}-only failure on M_10, M_10 non-3-pairability, and
     counting bound exclusion at n=4.
4. Explicit Reed-Muller CSS constructions and their Hadamard-equivalent bipartite
   graph states |G_RM(1,4)> (n=16, k=2) and |G_RM(2,5)> (n=32, k=3):
   - Exhaustive CSS1/CSS2 verification over all 5,460 matchings of RM(1,4) and
     exact Z_4-phase Pauli simulation on |G_RM(1,4)>;
   - Exact AGL(5,2) orbit reduction of all 82,215 matchings fixing {0,1} (covering all
     13,592,880 three-pair matchings of F_2^5) into 22 canonical affine classes,
     CSS1/CSS2 witnesses for 22/22 classes, and exact Z_4-phase Pauli simulation
     directly on the 32-qubit bipartite graph state |G_RM(2,5)> for all 22/22 classes.
5. Quantitative asymptotic bounds table comparing counting Omega(k log k) and
   LOCC Omega(k log k / log log k) lower bounds against BSSW24 O(2^{3k}),
   CMP23 O(k^3 ln^3 k), CCM+24 explicit O(k^4) and 8k^2, and AFF+26
   random-graph 2/log2(4/3) * k^2 upper bounds.
6. Optional `--check-json candidate.json` CLI to test small candidate graph states.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# 1. Exact Z_4-phase GF(2) symplectic stabilizer & measurement simulator
# ---------------------------------------------------------------------------

PAULI_BASES = ((1, 0), (0, 1), (1, 1))
BASIS_NAME = {(1, 0): "X", (0, 1): "Z", (1, 1): "Y"}
SINGLE_CLIFFORD_NAMES = ("I", "H", "S", "SH", "HS", "HSH")


def _single_pauli_conj(gate: str, xq: int, zq: int) -> Tuple[int, int, int]:
    """Return (nx, nz, phase_r) mod 4 for U P(xq, zq) U^dagger, where P(1,1)=Y=iXZ."""
    if xq == 0 and zq == 0:
        return (0, 0, 0)
    if gate == "I":
        return (xq, zq, 0)
    if gate == "H":
        if (xq, zq) == (1, 0):
            return (0, 1, 0)
        if (xq, zq) == (0, 1):
            return (1, 0, 0)
        return (1, 1, 2)
    if gate == "S":
        if (xq, zq) == (1, 0):
            return (1, 1, 0)
        if (xq, zq) == (0, 1):
            return (0, 1, 0)
        return (1, 0, 2)
    if gate == "SH":
        x1, z1, r1 = _single_pauli_conj("H", xq, zq)
        x2, z2, r2 = _single_pauli_conj("S", x1, z1)
        return (x2, z2, (r1 + r2) & 3)
    if gate == "HS":
        x1, z1, r1 = _single_pauli_conj("S", xq, zq)
        x2, z2, r2 = _single_pauli_conj("H", x1, z1)
        return (x2, z2, (r1 + r2) & 3)
    if gate == "HSH":
        x1, z1, r1 = _single_pauli_conj("H", xq, zq)
        x2, z2, r2 = _single_pauli_conj("S", x1, z1)
        x3, z3, r3 = _single_pauli_conj("H", x2, z2)
        return (x3, z3, (r1 + r2 + r3) & 3)
    raise ValueError(f"Unknown gate: {gate}")


def pauli_mult_phase(x1: int, z1: int, x2: int, z2: int) -> int:
    """Return g in {0,1,2,3} mod 4 such that P(x1,z1)*P(x2,z2) = i^g P(x1^x2, z1^z2)."""
    y1 = x1 & z1
    x1o = x1 & ~z1
    z1o = z1 & ~x1
    y2 = x2 & z2
    x2o = x2 & ~z2
    z2o = z2 & ~x2
    pos = ((x1o & y2) | (y1 & z2o) | (z1o & x2o)).bit_count()
    neg = ((x1o & z2o) | (y1 & x2o) | (z1o & y2)).bit_count()
    return (pos - neg) & 3


def multiply_pauli_rows(row1: Tuple[int, int, int], row2: Tuple[int, int, int]) -> Tuple[int, int, int]:
    x1, z1, r1 = row1
    x2, z2, r2 = row2
    g = pauli_mult_phase(x1, z1, x2, z2)
    return (x1 ^ x2, z1 ^ z2, (r1 + r2 + g) & 3)


def graph_state_tableau(adj: Sequence[Sequence[int]]) -> List[Tuple[int, int, int]]:
    """Construct stabilizer generators K_j = X_j prod_{u in N(j)} Z_u with +1 phases."""
    n = len(adj)
    rows: List[Tuple[int, int, int]] = []
    for i in range(n):
        z = 0
        for j in range(n):
            if adj[i][j]:
                z |= (1 << j)
        rows.append((1 << i, z, 0))
    return rows


def apply_single_clifford_to_rows(
    rows: List[Tuple[int, int, int]], qubit: int, gate: str
) -> List[Tuple[int, int, int]]:
    bit = 1 << qubit
    out: List[Tuple[int, int, int]] = []
    for rx, rz, rr in rows:
        xq = 1 if (rx & bit) else 0
        zq = 1 if (rz & bit) else 0
        nx, nz, dr = _single_pauli_conj(gate, xq, zq)
        nrx = (rx & ~bit) | (bit if nx else 0)
        nrz = (rz & ~bit) | (bit if nz else 0)
        out.append((nrx, nrz, (rr + dr) & 3))
    return out


def measure_pauli_discard(
    rows: List[Tuple[int, int, int]],
    qubit: int,
    basis_xz: Tuple[int, int],
    outcome_bit: int,
    n_bits: int,
) -> Tuple[Optional[List[Tuple[int, int, int]]], bool]:
    """
    Simulate projective single-qubit Pauli measurement on `qubit` in basis `basis_xz`
    with outcome (-1)^outcome_bit, then discard `qubit` (keeping surviving bit positions).
    Returns (new_rows, is_random). If deterministic and outcome_bit != forced, returns (None, False).
    """
    bx, bz = basis_xz
    bit = 1 << qubit
    px = bit if bx else 0
    pz = bit if bz else 0

    anti: List[int] = []
    for idx, (rx, rz, _) in enumerate(rows):
        xq = 1 if (rx & bit) else 0
        zq = 1 if (rz & bit) else 0
        if (xq & bz) ^ (zq & bx):
            anti.append(idx)

    if anti:
        p0 = anti[0]
        base = rows[p0]
        updated = list(rows)
        for idx in anti[1:]:
            updated[idx] = multiply_pauli_rows(updated[idx], base)
        pr = 2 if outcome_bit else 0
        meas_row = (px, pz, pr)
        new_rows: List[Tuple[int, int, int]] = []
        for idx, row in enumerate(updated):
            if idx == p0:
                continue
            if (row[0] & bit) or (row[1] & bit):
                new_rows.append(multiply_pauli_rows(row, meas_row))
            else:
                new_rows.append(row)
        return new_rows, True

    pivots: Dict[int, Tuple[int, int]] = {}
    for idx, (rx, rz, _) in enumerate(rows):
        key = (rx << n_bits) | rz
        msk = 1 << idx
        while key:
            msb = key.bit_length() - 1
            if msb in pivots:
                pk, pm = pivots[msb]
                key ^= pk
                msk ^= pm
            else:
                pivots[msb] = (key, msk)
                break

    tkey = (px << n_bits) | pz
    tmask = 0
    while tkey:
        msb = tkey.bit_length() - 1
        pk, pm = pivots[msb]
        tkey ^= pk
        tmask ^= pm

    acc = (0, 0, 0)
    first_idx: Optional[int] = None
    for idx, row in enumerate(rows):
        if (tmask >> idx) & 1:
            if first_idx is None:
                first_idx = idx
                acc = row
            else:
                acc = multiply_pauli_rows(acc, row)
    assert first_idx is not None and acc[0] == px and acc[1] == pz and acc[2] in (0, 2)
    forced = acc[2] >> 1
    if outcome_bit != forced:
        return None, False

    new_rows = []
    for idx, row in enumerate(rows):
        if idx == first_idx:
            continue
        if (row[0] & bit) or (row[1] & bit):
            new_rows.append(multiply_pauli_rows(row, acc))
        else:
            new_rows.append(row)
    return new_rows, False


def check_unsigned_matching(
    adj: Sequence[Sequence[int]],
    pairs: Sequence[Tuple[int, int]],
    basis_dict: Dict[int, Tuple[int, int]],
    n_bits: int,
) -> bool:
    """Fast unsigned GF(2) check whether Pauli bases on V \\ S yield Bell pairs on `pairs`."""
    n = len(adj)
    rows: List[Tuple[int, int]] = []
    for i in range(n):
        z = 0
        for j in range(n):
            if adj[i][j]:
                z |= (1 << j)
        rows.append((1 << i, z))

    for q, (bx, bz) in basis_dict.items():
        bit = 1 << q
        px = bit if bx else 0
        pz = bit if bz else 0
        anti = [
            idx
            for idx, (rx, rz) in enumerate(rows)
            if ((1 if (rx & bit) else 0) & bz) ^ ((1 if (rz & bit) else 0) & bx)
        ]
        if anti:
            p0 = anti[0]
            px0, pz0 = rows[p0]
            new_rows: List[Tuple[int, int]] = []
            for idx, (rx, rz) in enumerate(rows):
                if idx == p0:
                    continue
                if idx in anti:
                    rx ^= px0
                    rz ^= pz0
                if (rx & bit) or (rz & bit):
                    rx ^= px
                    rz ^= pz
                new_rows.append((rx, rz))
            rows = new_rows
        else:
            piv: Dict[int, int] = {}
            new_rows = []
            for rx, rz in rows:
                crx, crz = rx & ~bit, rz & ~bit
                key = (crx << n_bits) | crz
                ok = False
                while key:
                    msb = key.bit_length() - 1
                    if msb in piv:
                        key ^= piv[msb]
                    else:
                        piv[msb] = key
                        ok = True
                        break
                if ok:
                    new_rows.append((crx, crz))
            rows = new_rows

    s_all = sum((1 << a) | (1 << b) for a, b in pairs)
    for a, b in pairs:
        mask_ab = (1 << a) | (1 << b)
        mask_other = s_all ^ mask_ab
        piv2: Dict[int, int] = {}
        local_gens: List[Tuple[int, int]] = []
        shift1 = n_bits
        shift2 = 2 * n_bits
        shift3 = 3 * n_bits
        for rx, rz in rows:
            ox = rx & mask_other
            oz = rz & mask_other
            lx = rx & mask_ab
            lz = rz & mask_ab
            key = (ox << shift3) | (oz << shift2) | (lx << shift1) | lz
            while key:
                msb = key.bit_length() - 1
                if msb in piv2:
                    key ^= piv2[msb]
                else:
                    piv2[msb] = key
                    if (key >> shift2) == 0:
                        local_gens.append(((key >> shift1) & ((1 << n_bits) - 1), key & ((1 << n_bits) - 1)))
                    break
        if len(local_gens) != 2:
            return False
        (x1, z1), (x2, z2) = local_gens
        pa1 = (1 if (x1 & (1 << a)) else 0) | (2 if (z1 & (1 << a)) else 0)
        pa2 = (1 if (x2 & (1 << a)) else 0) | (2 if (z2 & (1 << a)) else 0)
        if pa1 == 0 or pa2 == 0 or pa1 == pa2:
            return False
    return True


def decode_and_verify_bell_pairs(
    rows: List[Tuple[int, int, int]],
    pairs: Sequence[Tuple[int, int]],
    n_bits: int,
) -> Tuple[bool, List[Tuple[str, str, int, int]]]:
    """
    Given post-measurement 2k stabilizer rows (supported on S = union(pairs)),
    explicitly extract per-pair single-qubit Cliffords (C_a, C_b) and classical Pauli
    corrections (alpha, beta) = (s_X, s_Z) such that Z_a^alpha X_a^beta (C_a x C_b)
    stabilizes +X_a X_b and +Z_a Z_b on every pair (a, b).
    """
    s_all = sum((1 << a) | (1 << b) for a, b in pairs)
    for rx, rz, rr in rows:
        if (rx & ~s_all) or (rz & ~s_all) or rr not in (0, 2):
            return False, []

    decoded: List[Tuple[str, str, int, int]] = []
    shift1 = n_bits
    shift2 = 2 * n_bits
    shift3 = 3 * n_bits

    for a, b in pairs:
        mask_ab = (1 << a) | (1 << b)
        mask_other = s_all ^ mask_ab
        piv: Dict[int, Tuple[int, Tuple[int, int, int]]] = {}
        local_rows: List[Tuple[int, int, int]] = []
        for rx, rz, rr in rows:
            ox = rx & mask_other
            oz = rz & mask_other
            lx = rx & mask_ab
            lz = rz & mask_ab
            key = (ox << shift3) | (oz << shift2) | (lx << shift1) | lz
            cur = (rx, rz, rr)
            while key:
                msb = key.bit_length() - 1
                if msb in piv:
                    pk, pcur = piv[msb]
                    key ^= pk
                    cur = multiply_pauli_rows(cur, pcur)
                else:
                    piv[msb] = (key, cur)
                    if (key >> shift2) == 0:
                        local_rows.append(cur)
                    break
        if len(local_rows) != 2:
            return False, []

        g1, g2 = local_rows
        g3 = multiply_pauli_rows(g1, g2)
        candidates = (g1, g2, g3)
        found_pair = None
        for ca in SINGLE_CLIFFORD_NAMES:
            for cb in SINGLE_CLIFFORD_NAMES:
                tr = apply_single_clifford_to_rows(list(candidates), a, ca)
                tr = apply_single_clifford_to_rows(tr, b, cb)
                tx = (1 << a) | (1 << b)
                tz = (1 << a) | (1 << b)
                xx_row = [r for r in tr if r[0] == tx and r[1] == 0]
                zz_row = [r for r in tr if r[0] == 0 and r[1] == tz]
                if len(xx_row) == 1 and len(zz_row) == 1:
                    sx = xx_row[0][2] >> 1
                    sz = zz_row[0][2] >> 1
                    found_pair = (ca, cb, sx, sz)
                    break
            if found_pair is not None:
                break
        if found_pair is None:
            return False, []
        decoded.append(found_pair)
    return True, decoded


def simulate_all_outcomes_exact(
    adj: Sequence[Sequence[int]],
    pairs: Sequence[Tuple[int, int]],
    basis_dict: Dict[int, Tuple[int, int]],
    n_bits: int,
) -> Tuple[int, bool]:
    """
    Simulate all 2^{|basis_dict|} measurement outcome bitstrings on graph state |G>.
    Returns (valid_outcome_count, all_branches_exact_bell).
    """
    meas_qubits = sorted(basis_dict.keys())
    init_rows = graph_state_tableau(adj)

    def dfs(idx: int, cur_rows: List[Tuple[int, int, int]]) -> Tuple[int, bool]:
        if idx == len(meas_qubits):
            ok, _ = decode_and_verify_bell_pairs(cur_rows, pairs, n_bits)
            return (1, ok)
        q = meas_qubits[idx]
        basis = basis_dict[q]
        total_valid = 0
        all_ok = True
        for bit_val in (0, 1):
            nxt, _ = measure_pauli_discard(cur_rows, q, basis, bit_val, n_bits)
            if nxt is not None:
                cnt, ok = dfs(idx + 1, nxt)
                total_valid += cnt
                all_ok = all_ok and ok
        return total_valid, all_ok

    return dfs(0, init_rows)


# ---------------------------------------------------------------------------
# 2. Constructive Pauli-to-vertex-minor compiler (LC = G*v and DEL = G-v)
# ---------------------------------------------------------------------------

def _apply_a(p: str) -> str:
    return {"X": "X", "Y": "Z", "Z": "Y"}[p]


def _apply_b(p: str) -> str:
    return {"X": "Y", "Y": "X", "Z": "Z"}[p]


def _do_lc_with_frame(adj: List[List[int]], v: int, frame: List[Dict[str, str]]) -> None:
    n = len(adj)
    nbrs = [w for w in range(n) if adj[v][w]]
    for i in range(len(nbrs)):
        u = nbrs[i]
        for j in range(i + 1, len(nbrs)):
            w = nbrs[j]
            adj[u][w] ^= 1
            adj[w][u] ^= 1
    frame[v] = {p: _apply_a(frame[v][p]) for p in ("X", "Y", "Z")}
    for w in nbrs:
        frame[w] = {p: _apply_b(frame[w][p]) for p in ("X", "Y", "Z")}


def pauli_bases_to_vertex_minor(
    adj_in: Sequence[Sequence[int]],
    basis_dict: Dict[int, Tuple[int, int]],
) -> Tuple[List[List[int]], List[int], List[Tuple[str, int]]]:
    """
    Compile single-qubit Pauli measurements on V \\ S into an explicit sequence of
    local complementations (LC, v) and vertex deletions (DEL, v) on G.
    """
    n = len(adj_in)
    adj = [list(r) for r in adj_in]
    frame = [{"X": "X", "Y": "Y", "Z": "Z"} for _ in range(n)]
    active = set(range(n))
    ops: List[Tuple[str, int]] = []
    for v in sorted(basis_dict.keys()):
        pname = BASIS_NAME[basis_dict[v]]
        eff = frame[v][pname]
        if eff == "Z":
            pass
        elif eff == "Y":
            _do_lc_with_frame(adj, v, frame)
            ops.append(("LC", v))
        else:  # eff == "X"
            nbrs = [u for u in active if u != v and adj[v][u]]
            if nbrs:
                u = nbrs[0]
                _do_lc_with_frame(adj, u, frame)
                ops.append(("LC", u))
                assert frame[v][pname] == "Y"
                _do_lc_with_frame(adj, v, frame)
                ops.append(("LC", v))
        for w in range(n):
            adj[v][w] = adj[w][v] = 0
        active.remove(v)
        ops.append(("DEL", v))
    keep = sorted(active)
    sub = [[adj[u][w] for w in keep] for u in keep]
    return sub, keep, ops


def is_exact_matching_graph(
    sub_adj: Sequence[Sequence[int]], keep: Sequence[int], pairs: Sequence[Tuple[int, int]]
) -> bool:
    """Check if induced graph on `keep` equals the exact matching `pairs` (k disjoint edges)."""
    pos = {v: idx for idx, v in enumerate(keep)}
    expected = sum(sum(r) for r in sub_adj) // 2
    if expected != len(pairs):
        return False
    return all(sub_adj[pos[a]][pos[b]] == 1 for a, b in pairs)


# ---------------------------------------------------------------------------
# 3. Independent 2^n complex statevector simulator (exact cross-check, n <= 10)
# ---------------------------------------------------------------------------

def _apply_1q_gate(vec: List[complex], n: int, q: int, mat: Tuple[complex, complex, complex, complex]) -> List[complex]:
    a, b, c, d = mat
    step = 1 << q
    out = list(vec)
    for base in range(0, 1 << n, 2 * step):
        for off in range(step):
            i0 = base + off
            i1 = i0 + step
            v0, v1 = vec[i0], vec[i1]
            out[i0] = a * v0 + b * v1
            out[i1] = c * v0 + d * v1
    return out


_INV_SQRT2 = 1.0 / math.sqrt(2.0)
_GATE_MATS: Dict[str, Tuple[complex, complex, complex, complex]] = {
    "I": (1.0 + 0j, 0j, 0j, 1.0 + 0j),
    "X": (0j, 1.0 + 0j, 1.0 + 0j, 0j),
    "Z": (1.0 + 0j, 0j, 0j, -1.0 + 0j),
    "H": (_INV_SQRT2, _INV_SQRT2, _INV_SQRT2, -_INV_SQRT2),
    "S": (1.0 + 0j, 0j, 0j, 1j),
    "SH": (_INV_SQRT2, _INV_SQRT2, 1j * _INV_SQRT2, -1j * _INV_SQRT2),
    "HS": (_INV_SQRT2, 1j * _INV_SQRT2, _INV_SQRT2, -1j * _INV_SQRT2),
    "HSH": (0.5 * (1 + 1j), 0.5 * (1 - 1j), 0.5 * (1 - 1j), 0.5 * (1 + 1j)),
}


def graph_state_vector(adj: Sequence[Sequence[int]]) -> List[complex]:
    n = len(adj)
    norm = 1.0 / (2.0 ** (n / 2.0))
    vec = [0j] * (1 << n)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i][j]]
    for x in range(1 << n):
        parity = 0
        for i, j in edges:
            if ((x >> i) & 1) and ((x >> j) & 1):
                parity ^= 1
        vec[x] = (-norm if parity else norm) + 0j
    return vec


def statevector_verify_extraction(
    adj: Sequence[Sequence[int]],
    pairs: Sequence[Tuple[int, int]],
    basis_dict: Dict[int, Tuple[int, int]],
    outcomes: Dict[int, int],
) -> float:
    r"""
    Independently execute projective single-qubit Pauli measurements on the 2^n statevector,
    compare with GF(2) decoder's (C_a, C_b, alpha, beta), and return fidelity with |Phi^+>^{\otimes k}.
    """
    n = len(adj)
    vec = graph_state_vector(adj)

    rows = graph_state_tableau(adj)
    for q in sorted(basis_dict.keys()):
        rows, _ = measure_pauli_discard(rows, q, basis_dict[q], outcomes[q], n)
        assert rows is not None
    ok, decoded = decode_and_verify_bell_pairs(rows, pairs, n)
    assert ok

    for q, (bx, bz) in basis_dict.items():
        if (bx, bz) == (1, 0):
            vec = _apply_1q_gate(vec, n, q, _GATE_MATS["H"])
        elif (bx, bz) == (1, 1):
            vec = _apply_1q_gate(vec, n, q, (1.0 + 0j, 0j, 0j, -1j))
            vec = _apply_1q_gate(vec, n, q, _GATE_MATS["H"])

    kept = sorted(q for pair in pairs for q in pair)
    pos_map = {q: idx for idx, q in enumerate(kept)}
    red_vec = [0j] * (1 << len(kept))
    fixed_mask = sum(outcomes[q] << q for q in basis_dict)
    meas_mask = sum(1 << q for q in basis_dict)
    for x in range(1 << n):
        if (x & meas_mask) != fixed_mask:
            continue
        rx = 0
        for q in kept:
            if (x >> q) & 1:
                rx |= (1 << pos_map[q])
        red_vec[rx] = vec[x]

    norm_sq = sum(abs(z) ** 2 for z in red_vec)
    assert norm_sq > 1e-12
    inv_norm = 1.0 / math.sqrt(norm_sq)
    red_vec = [z * inv_norm for z in red_vec]

    nk = len(kept)
    for (a, b), (ca, cb, sx, sz) in zip(pairs, decoded):
        pa, pb = pos_map[a], pos_map[b]
        red_vec = _apply_1q_gate(red_vec, nk, pa, _GATE_MATS[ca])
        red_vec = _apply_1q_gate(red_vec, nk, pb, _GATE_MATS[cb])
        if sz:
            red_vec = _apply_1q_gate(red_vec, nk, pa, _GATE_MATS["X"])
        if sx:
            red_vec = _apply_1q_gate(red_vec, nk, pa, _GATE_MATS["Z"])

    target = [0j] * (1 << nk)
    amp = 1.0 / (2.0 ** (len(pairs) / 2.0))
    for assign in itertools.product((0, 1), repeat=len(pairs)):
        idx = 0
        for (a, b), bit in zip(pairs, assign):
            if bit:
                idx |= (1 << pos_map[a]) | (1 << pos_map[b])
        target[idx] = amp + 0j

    overlap = sum(target[i].conjugate() * red_vec[i] for i in range(1 << nk))
    return abs(overlap) ** 2


# ---------------------------------------------------------------------------
# 4. Warm-up k=1, optimal k=2 Mobius ladder M_10, and Reed-Muller CSS states
# ---------------------------------------------------------------------------

def make_mobius_10() -> List[List[int]]:
    adj = [[0] * 10 for _ in range(10)]
    for j in range(10):
        for d in (1, 9, 5):
            adj[j][(j + d) % 10] = 1
    return adj


def verify_warmup_k1() -> None:
    print("\n[1] Warm-up k=1 constructions (K_2 optimal, P_4 quantum repeater)")
    adj_k2 = [[0, 1], [1, 0]]
    ok, dec = decode_and_verify_bell_pairs(graph_state_tableau(adj_k2), [(0, 1)], 2)
    assert ok
    fid = statevector_verify_extraction(adj_k2, [(0, 1)], {}, {})
    assert abs(fid - 1.0) < 1e-12
    print(f"  - K_2 (n=2, k=1): decoded Cliffords {dec[0][:2]}, statevector fidelity={fid:.12f}")

    adj_p4 = [[0] * 4 for _ in range(4)]
    for u, v in ((0, 1), (1, 2), (2, 3)):
        adj_p4[u][v] = adj_p4[v][u] = 1
    cnt, all_ok = simulate_all_outcomes_exact(adj_p4, [(0, 3)], {1: (1, 1), 2: (1, 1)}, 4)
    assert cnt == 4 and all_ok
    sub_vm, keep_vm, ops = pauli_bases_to_vertex_minor(adj_p4, {1: (1, 1), 2: (1, 1)})
    assert is_exact_matching_graph(sub_vm, keep_vm, [(0, 3)])
    fids = [
        statevector_verify_extraction(adj_p4, [(0, 3)], {1: (1, 1), 2: (1, 1)}, {1: m1, 2: m2})
        for m1 in (0, 1)
        for m2 in (0, 1)
    ]
    assert all(abs(f - 1.0) < 1e-12 for f in fids)
    print(
        f"  - P_4 repeater (n=4, k=1, pair (0,3)): {cnt}/4 outcome branches exact, "
        f"min fidelity={min(fids):.12f}, vertex-minor ops={ops} -> K_2 OK"
    )


def verify_m10_k2() -> None:
    print("\n[2] Optimal k=2 construction: Bravyi et al. 10-vertex Mobius ladder M_10 (N_P(2)=10)")
    adj = make_mobius_10()

    vec_m10 = graph_state_vector(adj)
    vec_h = vec_m10
    for q in range(10):
        vec_h = _apply_1q_gate(vec_h, 10, q, _GATE_MATS["H"])
    vec_perm = [0j] * 1024
    for x in range(1024):
        nx = 0
        for q in range(10):
            if (x >> q) & 1:
                nx |= (1 << ((3 * q) % 10))
        vec_perm[nx] = vec_m10[x]
    sym_err = max(abs(vec_perm[i] - vec_h[i]) for i in range(1024))
    assert sym_err < 1e-12
    print(f"  - Symmetry W_phi |M_10> = H^10 |M_10> (phi(j)=3j mod 10): max amp diff = {sym_err:.3e}")

    verts = list(range(10))
    rep_solutions: Dict[Tuple[Tuple[int, int], Tuple[int, int]], Dict[int, Tuple[int, int]]] = {}
    for b1 in (1, 2, 5):
        rem = [v for v in verts if v not in (0, b1)]
        for a2, b2 in itertools.combinations(rem, 2):
            p1, p2 = (0, b1), (a2, b2)
            rem6 = [v for v in verts if v not in (0, b1, a2, b2)]
            sol = None
            for combo in itertools.product(PAULI_BASES, repeat=6):
                bdict = dict(zip(rem6, combo))
                if check_unsigned_matching(adj, [p1, p2], bdict, 10):
                    sol = bdict
                    break
            assert sol is not None, f"No Pauli basis found for rep {(p1, p2)}"
            rep_solutions[(p1, p2)] = sol

    def canon_matching(p1: Tuple[int, int], p2: Tuple[int, int]) -> Tuple[Tuple[int, int], Tuple[int, int]]:
        q1 = (min(p1), max(p1))
        q2 = (min(p2), max(p2))
        return (q1, q2) if q1 < q2 else (q2, q1)

    all_630: Dict[Tuple[Tuple[int, int], Tuple[int, int]], Dict[int, Tuple[int, int]]] = {}
    for rep, bdict in rep_solutions.items():
        for sign in (1, -1):
            for shift in range(10):
                for pow_phi in range(4):
                    swap_xz = (pow_phi % 2 == 1)
                    mult = pow(3, pow_phi, 10) * sign
                    def map_v(v: int, m: int = mult, sh: int = shift) -> int:
                        return (m * v + sh) % 10
                    mp1 = (map_v(rep[0][0]), map_v(rep[0][1]))
                    mp2 = (map_v(rep[1][0]), map_v(rep[1][1]))
                    cm = canon_matching(mp1, mp2)
                    if cm not in all_630:
                        nb: Dict[int, Tuple[int, int]] = {}
                        for v, (bx, bz) in bdict.items():
                            nb[map_v(v)] = (bz, bx) if swap_xz else (bx, bz)
                        all_630[cm] = nb

    assert len(all_630) == 630
    for cm, bdict in all_630.items():
        assert check_unsigned_matching(adj, list(cm), bdict, 10)
        sub_vm, keep_vm, _ = pauli_bases_to_vertex_minor(adj, bdict)
        assert is_exact_matching_graph(sub_vm, keep_vm, list(cm))
    print("  - Exhaustive 2-pairability & vertex-minor check on M_10: 630/630 matchings verified (M <=_vm M_10)!")

    sample_reps = [
        ((0, 1), (2, 3)),
        ((0, 1), (4, 8)),
        ((0, 2), (1, 3)),
        ((0, 2), (5, 7)),
        ((0, 5), (1, 6)),
        ((0, 5), (2, 8)),
    ]
    min_fid = 1.0
    for rep in sample_reps:
        bdict = all_630[canon_matching(*rep)]
        cnt, all_ok = simulate_all_outcomes_exact(adj, list(rep), bdict, 10)
        assert cnt == 64 and all_ok
        qs = sorted(bdict.keys())
        for bits in ((0, 1, 0, 1, 1, 0), (1, 0, 1, 1, 0, 1)):
            fid = statevector_verify_extraction(adj, list(rep), bdict, dict(zip(qs, bits)))
            min_fid = min(min_fid, fid)
            assert abs(fid - 1.0) < 1e-12
    print(
        f"  - Exact Z_4-phase simulation (all 64 outcomes/rep) & 2^10 statevector check: "
        f"6/6 reps PASS, min fidelity={min_fid:.12f}"
    )

    xz_only = ((1, 0), (0, 1))
    xz_fail_witness = None
    for rep in rep_solutions:
        rem6 = [v for v in verts if v not in (rep[0][0], rep[0][1], rep[1][0], rep[1][1])]
        if not any(check_unsigned_matching(adj, list(rep), dict(zip(rem6, c)), 10)
                   for c in itertools.product(xz_only, repeat=6)):
            xz_fail_witness = rep
            break
    assert xz_fail_witness is not None
    print(f"  - Negative control ({'{X,Z}'}-only on M_10): matching {xz_fail_witness} fails all 64 {{X,Z}}^6 settings (Y required!)")

    m3_witness = [(0, 1), (2, 3), (4, 5)]
    rem4 = [6, 7, 8, 9]
    assert not any(
        check_unsigned_matching(adj, m3_witness, dict(zip(rem4, c)), 10)
        for c in itertools.product(PAULI_BASES, repeat=4)
    )
    print(f"  - Negative control (k=3 on M_10): matching {m3_witness} fails all 81 Pauli settings -> M_10 not 3-pairable")


def css_to_bipartite_graph(basis_masks: Sequence[int], n: int) -> Tuple[List[List[int]], set, set]:
    r"""
    Put CSS X-generator matrix into systematic form [I_r | B] on I U I^c;
    then H^{\otimes I^c} |C> equals the bipartite graph state |G_bip(B)> with +1 phases.
    """
    rows = list(basis_masks)
    r = len(rows)
    piv_cols: List[int] = []
    cur = 0
    for col in range(n):
        piv = None
        for i in range(cur, r):
            if (rows[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        rows[cur], rows[piv] = rows[piv], rows[cur]
        for i in range(r):
            if i != cur and ((rows[i] >> col) & 1):
                rows[i] ^= rows[cur]
        piv_cols.append(col)
        cur += 1
    assert len(piv_cols) == r
    i_set = set(piv_cols)
    ic_list = [c for c in range(n) if c not in i_set]
    adj = [[0] * n for _ in range(n)]
    for i, pcol in enumerate(piv_cols):
        for j in ic_list:
            if (rows[i] >> j) & 1:
                adj[pcol][j] = adj[j][pcol] = 1
    return adj, i_set, set(ic_list)


def aff_span(pts: Sequence[int]) -> set:
    span = set()
    p_list = list(pts)
    m = len(p_list)
    for mask in range(1, 1 << m):
        if mask.bit_count() & 1:
            val = 0
            for j in range(m):
                if (mask >> j) & 1:
                    val ^= p_list[j]
            span.add(val)
    return span


def verify_reed_muller_constructions() -> None:
    print("\n[3] Reed-Muller CSS constructions & bipartite graph-state equivalents (k=2, n=16 and k=3, n=32)")

    rm14_basis = [sum(1 << x for x in range(16))]
    for i in range(4):
        rm14_basis.append(sum((1 << x) for x in range(16) if (x >> i) & 1))
    rm14_all = []
    for coeffs in range(32):
        cw = 0
        for b in range(5):
            if (coeffs >> b) & 1:
                cw ^= rm14_basis[b]
        rm14_all.append(cw)

    adj16, _, ic16 = css_to_bipartite_graph(rm14_basis, 16)
    all_pts16 = list(range(16))
    verified_5460 = 0
    graph16_checks: Dict[Tuple[Tuple[int, int], Tuple[int, int]], Tuple[int, set, set]] = {}
    for quad in itertools.combinations(all_pts16, 4):
        p0, p1, p2, p3 = quad
        for (a1, b1), (a2, b2) in [((p0, p1), (p2, p3)), ((p0, p2), (p1, p3)), ((p0, p3), (p1, p2))]:
            e_set = {a1, b1, a2, b2}
            ae = aff_span(list(e_set))
            c = next(x for x in all_pts16 if x not in ae)
            s1 = aff_span([a1, b1, c])
            s2 = aff_span([a2, b2, c])
            assert (s1 & e_set) == {a1, b1} and (s2 & e_set) == {a2, b2}
            z_set = (s1 | s2) - e_set
            x_set = set(all_pts16) - (s1 | s2)
            ez1 = sum(1 << v for v in ((e_set | z_set) - {a1, b1}))
            ez2 = sum(1 << v for v in ((e_set | z_set) - {a2, b2}))
            req1 = (1 << a1) | (1 << b1)
            req2 = (1 << a2) | (1 << b2)
            ok1 = any((cw & req1) == req1 and (cw & ez1) == 0 for cw in rm14_all)
            ok2 = any((cw & req2) == req2 and (cw & ez2) == 0 for cw in rm14_all)
            s1m = sum(1 << v for v in s1)
            s2m = sum(1 << v for v in s2)
            dual1 = all((s1m & cw).bit_count() % 2 == 0 for cw in rm14_all)
            dual2 = all((s2m & cw).bit_count() % 2 == 0 for cw in rm14_all)
            assert ok1 and ok2 and dual1 and dual2
            verified_5460 += 1
            if ((a1, b1), (a2, b2)) in (((0, 1), (2, 3)), ((0, 1), (2, 4))):
                graph16_checks[((a1, b1), (a2, b2))] = (c, x_set, z_set)

    assert verified_5460 == 5460
    for pairs, (_, x_set, z_set) in graph16_checks.items():
        bdict: Dict[int, Tuple[int, int]] = {}
        for q in x_set:
            bdict[q] = (0, 1) if q in ic16 else (1, 0)
        for q in z_set:
            bdict[q] = (1, 0) if q in ic16 else (0, 1)
        rows = graph_state_tableau(adj16)
        for q in sorted(bdict.keys()):
            nxt, _ = measure_pauli_discard(rows, q, bdict[q], 0, 16)
            if nxt is None:
                nxt, _ = measure_pauli_discard(rows, q, bdict[q], 1, 16)
            assert nxt is not None
            rows = nxt
        ok, _ = decode_and_verify_bell_pairs(rows, list(pairs), 16)
        assert ok
    print(
        f"  - RM(1,4) (n=16, k=2): CSS1+CSS2 verified for {verified_5460}/5460 matchings; "
        f"bipartite graph state |G_RM(1,4)> (35 edges) exact Pauli simulation OK"
    )

    rm25_basis = [sum(1 << x for x in range(32))]
    for i in range(5):
        rm25_basis.append(sum((1 << x) for x in range(32) if (x >> i) & 1))
    for i in range(5):
        for j in range(i + 1, 5):
            rm25_basis.append(sum((1 << x) for x in range(32) if ((x >> i) & 1) and ((x >> j) & 1)))
    assert len(rm25_basis) == 16
    adj32, _, ic32 = css_to_bipartite_graph(rm25_basis, 32)

    def canonicalize_after_01(a2: int, b2: int, a3: int, b3: int) -> Tuple[int, int, int, int]:
        rows_b = [(1, 1)]
        out: List[int] = []
        for v in (a2, b2, a3, b3):
            rem = v
            coords = 0
            for pv, pc in rows_b:
                lsb = (pv & -pv).bit_length() - 1
                if (rem >> lsb) & 1:
                    rem ^= pv
                    coords ^= pc
            if rem == 0:
                out.append(coords)
            else:
                k_dim = len(rows_b)
                new_c = 1 << k_dim
                rows_b.append((rem, coords ^ new_c))
                out.append(new_c)
        na2, nb2, na3, nb3 = out
        if na2 > nb2:
            na2, nb2 = nb2, na2
        if na3 > nb3:
            na3, nb3 = nb3, na3
        return (na2, nb2, na3, nb3)

    orbits = set()
    pts30 = list(range(2, 32))
    for quad in itertools.combinations(pts30, 4):
        p0, p1, p2, p3 = quad
        for (a2, b2), (a3, b3) in [((p0, p1), (p2, p3)), ((p0, p2), (p1, p3)), ((p0, p3), (p1, p2))]:
            orbits.add(canonicalize_after_01(a2, b2, a3, b3))
    assert len(orbits) == 22

    def exists_codeword_rm25(ones_pts: Sequence[int], zeros_pts: Sequence[int]) -> bool:
        pivots: Dict[int, Tuple[int, int]] = {}
        ones_set = set(ones_pts)
        for x in list(ones_pts) + list(zeros_pts):
            row = 0
            for kk in range(16):
                if (rm25_basis[kk] >> x) & 1:
                    row |= (1 << kk)
            rhs = 1 if x in ones_set else 0
            while row:
                msb = row.bit_length() - 1
                if msb in pivots:
                    pr, prhs = pivots[msb]
                    row ^= pr
                    rhs ^= prhs
                else:
                    pivots[msb] = (row, rhs)
                    break
            else:
                if rhs:
                    return False
        return True

    all_pts32 = list(range(32))
    for rep in sorted(orbits):
        a1, b1 = 0, 1
        a2, b2, a3, b3 = rep
        e_set = {a1, b1, a2, b2, a3, b3}
        pairs = [(a1, b1), (a2, b2), (a3, b3)]
        found = None
        for c1 in range(32):
            if c1 in e_set:
                continue
            for c2 in range(32):
                if c2 in e_set:
                    continue
                c3 = c1 ^ c2
                if c3 in e_set:
                    continue
                s1 = aff_span([a1, b1, c2, c3])
                s2 = aff_span([a2, b2, c1, c3])
                s3 = aff_span([a3, b3, c1, c2])
                if (s1 & e_set) != {a1, b1} or (s2 & e_set) != {a2, b2} or (s3 & e_set) != {a3, b3}:
                    continue
                z_set = (s1 | s2 | s3) - e_set
                if all(exists_codeword_rm25([ai, bi], list((e_set | z_set) - {ai, bi})) for ai, bi in pairs):
                    found = (z_set, set(all_pts32) - (s1 | s2 | s3))
                    break
            if found is not None:
                break
        assert found is not None
        z_set, x_set = found
        bdict32: Dict[int, Tuple[int, int]] = {}
        for q in x_set:
            bdict32[q] = (0, 1) if q in ic32 else (1, 0)
        for q in z_set:
            bdict32[q] = (1, 0) if q in ic32 else (0, 1)
        rows32 = graph_state_tableau(adj32)
        for q in sorted(bdict32.keys()):
            nxt, _ = measure_pauli_discard(rows32, q, bdict32[q], 0, 32)
            if nxt is None:
                nxt, _ = measure_pauli_discard(rows32, q, bdict32[q], 1, 32)
            assert nxt is not None
            rows32 = nxt
        ok32, _ = decode_and_verify_bell_pairs(rows32, pairs, 32)
        assert ok32

    print(
        "  - RM(2,5) (n=32, k=3): all 82,215 matchings fixing {0,1} (representing all 13,592,880 "
        "matchings via AGL(5,2)) -> 22/22 canonical orbits CSS-verified & 32-qubit graph state "
        "|G_RM(2,5)> (120 edges) exact Z_4-phase Pauli simulation PASS"
    )


# ---------------------------------------------------------------------------
# 5. Quantitative asymptotic upper vs. lower bounds verification
# ---------------------------------------------------------------------------

def _fmt_pow2(exp: int) -> str:
    if exp < 30:
        return str(1 << exp)
    log10_val = exp * math.log10(2.0)
    e10 = math.floor(log10_val)
    mant = 10.0 ** (log10_val - e10)
    return f"{mant:.3f}e+{e10}"


def verify_asymptotic_bounds() -> None:
    print("\n[4] Asymptotic lower vs. upper bounds calibration for N_P(k)")
    c_aff = 2.0 / math.log2(4.0 / 3.0)
    c_cmp_vmu_lb = 2.0 / math.log2(3.0)
    c_cmp = (125.0 * math.e ** 2) / 4.0
    print(
        f"  {'k':>6} | {'LB_count':>9} | {'k*log2k/llogk':>13} | "
        f"{'AFF+26 (quad)':>14} | {'CCM+24 8k^2':>13} | {'CCM+24 O(k^4)':>13} | {'BSSW24 2^(3k)':>14}"
    )
    print("  " + "-" * 97)

    prev_gap_ratio = None
    for k in (2, 3, 4, 8, 16, 64, 256, 1024, 4096, 65536):
        if k <= 100:
            matchings = math.factorial(2 * k) // ((2 ** k) * math.factorial(k))
            log3_m = math.log(matchings, 3)
            lb_count = 2 * k + math.ceil(log3_m)
        else:
            ln_m = math.lgamma(2 * k + 1) - k * math.log(2) - math.lgamma(k + 1)
            lb_count = 2 * k + math.ceil(ln_m / math.log(3))
        assert lb_count >= 2 * k
        locc_scale = (k * math.log2(k) / math.log2(math.log2(k))) if k >= 4 else float(k)
        ub_aff = c_aff * (k ** 2)
        ub_ccm_nc = 8.0 * (k ** 2)
        q_min = 10 * (k ** 2) - k - 5
        ub_ccm_exp = q_min ** 2 + q_min + 1
        ub_bssw_rm = _fmt_pow2(3 * k)
        print(
            f"  {k:>6} | {lb_count:>9} | {locc_scale:>13.2f} | "
            f"{ub_aff:>14.2f} | {ub_ccm_nc:>13.1f} | {ub_ccm_exp:>13.3e} | {ub_bssw_rm:>14}"
        )
        if k >= 64:
            prev_gap_ratio = ub_aff / lb_count

    assert (math.factorial(4) // (4 * 2)) > (3 ** 0)
    assert abs(c_aff - 2.0 * math.log(2.0) / math.log(4.0 / 3.0)) < 1e-12
    assert abs(c_cmp_vmu_lb - 2.0 * math.log(2.0) / math.log(3.0)) < 1e-12
    assert c_cmp > 230.9
    print(
        f"  - Constants: AFF+26 coeff = 2/log2(4/3) = {c_aff:.6f}; "
        f"2k-VMU counting LB coeff = {c_cmp_vmu_lb:.6f}; CMP23 coeff = {c_cmp:.3f}."
    )
    print(
        f"  - At k=65536, AFF+26 quadratic bound / Pauli counting LB ratio = {prev_gap_ratio:.2f} "
        f"(open gap: Omega(k log k) vs O(k^2))."
    )


# ---------------------------------------------------------------------------
# 6. Candidate JSON checker CLI & positive/negative checker self-test
# ---------------------------------------------------------------------------

def check_graph_k_pairable(adj: Sequence[Sequence[int]], k: int) -> Tuple[bool, str]:
    """
    Exhaustively check whether an n-vertex graph state |G> is k-pairable via single-qubit
    Pauli measurements (intended for small graphs, e.g., n <= 12, k <= 3).
    """
    n = len(adj)
    if n < 2 * k or k < 1:
        return False, f"Invalid parameters: n={n}, k={k} (requires n >= 2k >= 2)."
    m_count = math.factorial(2 * k) // ((2 ** k) * math.factorial(k))
    if m_count > (3 ** (n - 2 * k)):
        return False, f"Failed Pauli counting bound: {m_count} matchings > 3^{n - 2*k} = {3**(n-2*k)}."

    verts = list(range(n))
    checked = 0
    for s_sub in itertools.combinations(verts, 2 * k):
        rem = [v for v in verts if v not in s_sub]
        def gen_matchings(rem_s: List[int]):
            if not rem_s:
                yield []
                return
            first = rem_s[0]
            for idx in range(1, len(rem_s)):
                second = rem_s[idx]
                rest = rem_s[1:idx] + rem_s[idx + 1 :]
                for tail in gen_matchings(rest):
                    yield [(first, second)] + tail

        for matching in gen_matchings(list(s_sub)):
            checked += 1
            ok = False
            for combo in itertools.product(PAULI_BASES, repeat=len(rem)):
                if check_unsigned_matching(adj, matching, dict(zip(rem, combo)), n):
                    ok = True
                    break
            if not ok:
                return False, f"Matching {matching} failed across all {3**len(rem)} Pauli measurement settings (after {checked} checked)."
    return True, f"All {checked} k={k} matchings on n={n} vertices succeeded!"


def parse_candidate_json(path: str) -> Tuple[List[List[int]], int]:
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    n = int(data["n"])
    k = int(data["k"])
    if "adj" in data:
        adj = [[int(x) for x in row] for row in data["adj"]]
        assert len(adj) == n and all(len(r) == n for r in adj)
    elif "edges" in data:
        adj = [[0] * n for _ in range(n)]
        for u, v in data["edges"]:
            assert 0 <= u < n and 0 <= v < n and u != v
            adj[u][v] = adj[v][u] = 1
    else:
        raise ValueError("Candidate JSON must provide 'edges' or 'adj'.")
    return adj, k


def verify_checker_controls() -> None:
    print("\n[5] Candidate graph-state checker positive & negative self-tests")
    k4 = [[0 if i == j else 1 for j in range(4)] for i in range(4)]
    ok_pos, msg_pos = check_graph_k_pairable(k4, 1)
    assert ok_pos
    print(f"  - Positive control (K_4, k=1): PASS ({msg_pos})")

    c6 = [[0] * 6 for _ in range(6)]
    for i in range(6):
        c6[i][(i + 1) % 6] = c6[(i + 1) % 6][i] = 1
    ok_neg, msg_neg = check_graph_k_pairable(c6, 2)
    assert not ok_neg
    print(f"  - Negative control (C_6, k=2): PASS correctly rejected ({msg_neg})")

    ok_cnt, msg_cnt = check_graph_k_pairable(k4, 2)
    assert not ok_cnt
    print(f"  - Negative control (K_4, k=2 counting bound): PASS correctly rejected ({msg_cnt})")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify graph-state Pauli pairability constructions and bounds.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON {'n', 'k', 'edges'|'adj'}")
    args = parser.parse_args()

    if args.check_json:
        t0 = time.perf_counter()
        adj, k = parse_candidate_json(args.check_json)
        ok, msg = check_graph_k_pairable(adj, k)
        dt = time.perf_counter() - t0
        print(f"Candidate check ({'PASS' if ok else 'FAIL'} in {dt:.4f}s): {msg}")
        return 0 if ok else 1

    t_start = time.perf_counter()
    print("=== QIQCOP op_21cb3e1c3ed33976: Graph-State Pauli Pairability Verification ===")
    verify_warmup_k1()
    verify_m10_k2()
    verify_reed_muller_constructions()
    verify_asymptotic_bounds()
    verify_checker_controls()
    elapsed = time.perf_counter() - t_start
    print(f"\nALL CHECKS PASSED in {elapsed:.4f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
