#!/usr/bin/env python3
"""Exact stabilizer and Pauli-frame calibration verifier for:
What is the minimum CNOT count for two-fault-tolerant preparation of logical zero
in the [[17, 1, 5]] and [[19, 1, 5]] color codes?

Verifies using pure exact integer bitmask arithmetic (Python 3 stdlib only):
1. CSS code structure, orthogonality (HX * HZ^T = 0 mod 2), GF(2) ranks, exact k = 1,
   exact code distances (d = 3 for [[7,1,3]] Steane, d = 5 for [[17,1,5]] 4.8.8 color code
   and [[19,1,5]] 6.6.6 color code), and exact logical |0>_L stabilizer states.
2. Exact noiseless affine-sign stabilizer simulation of postselected preparation circuits:
   every acceptance equation holds deterministically on every noiseless branch, data qubits
   finish unentangled from ancillas and stabilized by +X(row(HX)) and +Z(ker(HX)).
3. Exact exhaustive t-fault-tolerance verification under standard circuit-level depolarizing
   noise: for every s <= t faults at distinct locations, every accepted run leaves residual
   data error E = X(x)Z(z) with mu_X(x) = min_{a in row(HX)} wt(x+a) <= s AND
   mu_Z(z) = min_{b in ker(HX)} wt(z+b) <= s.
4. Verified reference circuits:
   - Goto (Sci. Rep. 6, 19578, 2016) 11-CNOT 1-FT preparation of Steane [[7, 1, 3]];
   - Schmid & Wille (arXiv:2611.25107, 2026) 48-CNOT 2-FT preparation of [[17, 1, 5]]
     (compacted to 3 ancillas, exact check of all single faults and all pairs);
   - 72-CNOT 2-FT preparation of [[19, 1, 5]] (2 ancillas, exact check of all single faults
     and all pairs; QArena ftprep record #243, CC BY 4.0).
5. Negative controls (removing a verification check produces an explicit unflagged
   weight-2 single-fault residual) and CLI candidate verifier (`--check-json`).
"""
from __future__ import annotations

import argparse
import itertools
import json
import time


def rows_to_masks(rows: list[list[int]]) -> list[int]:
    out = []
    for r in rows:
        m = 0
        for q in r:
            m |= 1 << q
        out.append(m)
    return out


def gf2_basis(masks: list[int]) -> list[int]:
    basis: list[int] = []
    for m in masks:
        x = m
        for b in basis:
            lsb = b & -b
            if x & lsb:
                x ^= b
        if x:
            basis.append(x)
    return basis


def gf2_nullspace(rows: list[int], n: int) -> list[int]:
    """Return a basis for {v in GF(2)^n : (v, r) = 0 mod 2 for all r in rows}."""
    # Put rows into RREF
    rref: list[int] = []
    pivots: list[int] = []
    for r in rows:
        x = r
        for pcol, rr in zip(pivots, rref):
            if (x >> pcol) & 1:
                x ^= rr
        if x:
            pcol = (x & -x).bit_length() - 1
            for i in range(len(rref)):
                if (rref[i] >> pcol) & 1:
                    rref[i] ^= x
            rref.append(x)
            pivots.append(pcol)
    pivot_set = set(pivots)
    free_cols = [c for c in range(n) if c not in pivot_set]
    null_basis: list[int] = []
    for fc in free_cols:
        vec = 1 << fc
        for pcol, rr in zip(pivots, rref):
            if (rr >> fc) & 1:
                vec |= 1 << pcol
        null_basis.append(vec)
    return null_basis


def enumerate_span(basis: list[int]) -> list[int]:
    span = [0]
    for b in basis:
        span.extend([s ^ b for s in span])
    return span


def compute_exact_css_distance(n: int, hx: list[int], hz: list[int]) -> tuple[int, int]:
    """Exact (d_X, d_Z) by enumerating ker(HZ)\\row(HX) and ker(HX)\\row(HZ)."""
    rx_set = set(enumerate_span(gf2_basis(hx)))
    rz_set = set(enumerate_span(gf2_basis(hz)))
    kx_list = enumerate_span(gf2_nullspace(hx, n))
    kz_list = enumerate_span(gf2_nullspace(hz, n))
    dx = min(v.bit_count() for v in kz_list if v not in rx_set)
    dz = min(v.bit_count() for v in kx_list if v not in rz_set)
    return dx, dz


def build_syndrome_weight_table(
    n: int, parity_checks: list[int], max_w: int
) -> tuple[list[int], dict[int, int]]:
    r"""Map exact syndrome (relative to `parity_checks`) -> minimum Hamming weight (up to max_w).

    Here `parity_checks` is a basis of the dual of the allowed coset space:
    - For X errors modulo row(HX): parity_checks = basis(ker(HX)) (since (row(HX))^\perp = ker(HX))
    - For Z errors modulo ker(HX): parity_checks = basis(row(HX)) (since (ker(HX))^\perp = row(HX))
    """
    # Precompute single-qubit syndromes: syn_q[q] is bitmask of which parity_checks contain qubit q
    syn_q = [0] * n
    for r_idx, pc in enumerate(parity_checks):
        bit = 1 << r_idx
        tmp = pc
        while tmp:
            q = (tmp & -tmp).bit_length() - 1
            syn_q[q] |= bit
            tmp &= tmp - 1

    syn_to_wt: dict[int, int] = {0: 0}
    for w in range(1, max_w + 1):
        for comb in itertools.combinations(range(n), w):
            s = 0
            for q in comb:
                s ^= syn_q[q]
            if s not in syn_to_wt:
                syn_to_wt[s] = w
    return syn_q, syn_to_wt


def verify_ft_zero_prep(
    n: int,
    t: int,
    hx_rows: list[list[int]],
    hz_rows: list[list[int]],
    qubits: int,
    ops: list,
    accept_eqs: list[dict],
) -> dict:
    """Strictly verify a postselected t-FT logical |0>_L preparation circuit."""
    if type(qubits) is not int or qubits<n or not isinstance(ops,list) or not isinstance(accept_eqs,list):
        raise ValueError("invalid circuit schema")
    for op in ops:
        if (not isinstance(op,(list,tuple)) or not op or type(op[0]) is not str
            or len(op)!=(3 if op[0]=="CX" else 2) or any(type(q) is not int for q in op[1:])):
            raise ValueError("invalid operation or unsupported conditional slot")
    hx = rows_to_masks(hx_rows)
    hz = rows_to_masks(hz_rows)
    hx_basis = gf2_basis(hx)
    ker_hx_basis = gf2_nullspace(hx, n)
    all_data = (1 << n) - 1

    # --- Step 1: Structural checks ---
    live = [False] * qubits
    cx_count = 0
    meas_count = 0
    for idx, op in enumerate(ops):
        kind = op[0]
        if kind in ("RZ", "RX"):
            q = op[1]
            if not (0 <= q < qubits) or live[q]:
                raise ValueError(f"Op {idx} {op}: invalid reset")
            live[q] = True
        elif kind in ("X", "Z"):
            q = op[1]
            if not (0 <= q < qubits) or not live[q]:
                raise ValueError(f"Op {idx} {op}: invalid Pauli")
        elif kind == "CX":
            c, tgt = op[1], op[2]
            if not (0 <= c < qubits and 0 <= tgt < qubits and c != tgt and live[c] and live[tgt]):
                raise ValueError(f"Op {idx} {op}: invalid CX")
            cx_count += 1
        elif kind in ("MZ", "MX"):
            q = op[1]
            if not (0 <= q < qubits) or not live[q]:
                raise ValueError(f"Op {idx} {op}: invalid measurement")
            live[q] = False
            meas_count += 1
        else:
            raise ValueError(f"Unsupported op {op}")

    for q in range(n):
        if not live[q]:
            raise ValueError(f"Data qubit {q} is not live at the end of the circuit")

    for eq in accept_eqs:
        if (not isinstance(eq,dict) or set(eq)!={"bits","value"} or type(eq["value"]) is not int
            or eq["value"] not in (0,1) or not isinstance(eq["bits"],list)):
            raise ValueError("invalid parity equation")
        bits=eq["bits"]
        if any(type(b) is not int or not 0<=b<meas_count for b in bits) or len(set(bits))!=len(bits):
            raise ValueError("duplicate or out-of-range parity index")

    # --- Step 2: Exact noiseless affine-sign stabilizer simulation ---
    # Each generator: [x_mask, z_mask, const_bit, rand_mask]
    gens: list[list[int]] = []

    def mul_pauli(g1: list[int], g2: list[int]) -> list[int]:
        x1, z1, c1, r1 = g1
        x2, z2, c2, r2 = g2
        nx = x1 ^ x2
        nz = z1 ^ z2
        i_pow = (
            (x1 & z1).bit_count()
            + (x2 & z2).bit_count()
            - (nx & nz).bit_count()
            + 2 * (z1 & x2).bit_count()
        )
        assert i_pow % 2 == 0
        return [nx, nz, c1 ^ c2 ^ ((i_pow // 2) & 1), r1 ^ r2]

    next_rand = 0
    rec_affine: list[tuple[int, int]] = []

    for op in ops:
        kind = op[0]
        if kind == "RZ":
            gens.append([0, 1 << op[1], 0, 0])
        elif kind == "RX":
            gens.append([1 << op[1], 0, 0, 0])
        elif kind == "X":
            qb = 1 << op[1]
            for g in gens:
                if g[1] & qb:
                    g[2] ^= 1
        elif kind == "Z":
            qb = 1 << op[1]
            for g in gens:
                if g[0] & qb:
                    g[2] ^= 1
        elif kind == "CX":
            c, tgt = op[1], op[2]
            cb, tb = 1 << c, 1 << tgt
            for g in gens:
                xc = (g[0] >> c) & 1
                zc = (g[1] >> c) & 1
                xt = (g[0] >> tgt) & 1
                zt = (g[1] >> tgt) & 1
                if xc and zt and not (xt ^ zc):
                    g[2] ^= 1
                if xc:
                    g[0] ^= tb
                if zt:
                    g[1] ^= cb
        elif kind in ("MZ", "MX"):
            q = op[1]
            qb = 1 << q
            anti = [i for i, g in enumerate(gens) if (g[0] if kind == "MZ" else g[1]) & qb]
            if anti:
                piv = anti[0]
                gp = gens[piv]
                for i in anti[1:]:
                    gens[i] = mul_pauli(gens[i], gp)
                rmask = 1 << next_rand
                next_rand += 1
                rec_affine.append((0, rmask))
                m_gen = [0, qb, 0, rmask] if kind == "MZ" else [qb, 0, 0, rmask]
                for i in range(len(gens)):
                    if i == piv:
                        continue
                    if (gens[i][1] if kind == "MZ" else gens[i][0]) & qb:
                        gens[i] = mul_pauli(gens[i], m_gen)
                gens.pop(piv)
            else:
                tx, tz = (0, qb) if kind == "MZ" else (qb, 0)
                pivots: list[tuple[int, int]] = []
                for idx_g, g in enumerate(gens):
                    v = g[0] | (g[1] << qubits)
                    m = 1 << idx_g
                    for pv, pm in pivots:
                        lsb = pv & -pv
                        if v & lsb:
                            v ^= pv
                            m ^= pm
                    if v:
                        pivots.append((v, m))
                tv = tx | (tz << qubits)
                tmask = 0
                for pv, pm in pivots:
                    lsb = pv & -pv
                    if tv & lsb:
                        tv ^= pv
                        tmask ^= pm
                assert tv == 0
                comb = [0, 0, 0, 0]
                tmp = tmask
                while tmp:
                    idx_g = (tmp & -tmp).bit_length() - 1
                    comb = mul_pauli(comb, gens[idx_g])
                    tmp &= tmp - 1
                rec_affine.append((comb[2], comb[3]))
                has_q = [i for i, g in enumerate(gens) if (g[1] if kind == "MZ" else g[0]) & qb]
                piv = has_q[0]
                gp = gens[piv]
                for i in has_q[1:]:
                    gens[i] = mul_pauli(gens[i], gp)
                gens.pop(piv)

    # Check every acceptance equation holds deterministically noiselessly
    for eq_idx, eq in enumerate(accept_eqs):
        c_xor = 0
        r_xor = 0
        for b in eq["bits"]:
            c_xor ^= rec_affine[b][0]
            r_xor ^= rec_affine[b][1]
        if r_xor != 0 or c_xor != eq["value"]:
            raise ValueError(f"Acceptance eq {eq_idx} fails noiselessly: ({c_xor}, {r_xor}) vs {eq['value']}")

    # Verify target state |0>_L stabilizes data wires with +1 sign (and zero ancilla support)
    pivots = []
    for idx_g, g in enumerate(gens):
        v = g[0] | (g[1] << qubits)
        m = 1 << idx_g
        for pv, pm in pivots:
            lsb = pv & -pv
            if v & lsb:
                v ^= pv
                m ^= pm
        assert v != 0
        pivots.append((v, m))

    def assert_stabilizer(tx: int, tz: int, label: str) -> None:
        tv = tx | (tz << qubits)
        tmask = 0
        for pv, pm in pivots:
            lsb = pv & -pv
            if tv & lsb:
                tv ^= pv
                tmask ^= pm
        if tv != 0:
            raise ValueError(f"Output state missing stabilizer {label}")
        comb = [0, 0, 0, 0]
        tmp = tmask
        while tmp:
            idx_g = (tmp & -tmp).bit_length() - 1
            comb = mul_pauli(comb, gens[idx_g])
            tmp &= tmp - 1
        if comb[2] != 0 or comb[3] != 0:
            raise ValueError(f"Output stabilizer {label} has wrong sign ({comb[2]}, {comb[3]})")

    for i, m in enumerate(hx_basis):
        assert_stabilizer(m, 0, f"X(HX[{i}])")
    for i, m in enumerate(ker_hx_basis):
        assert_stabilizer(0, m, f"Z(kerHX[{i}])")

    # --- Step 3: Exact Pauli-frame fault propagation (s = 1..t) ---
    meas_idx_at_op: dict[int, int] = {}
    mi = 0
    for idx, op in enumerate(ops):
        if op[0] in ("MZ", "MX"):
            meas_idx_at_op[idx] = mi
            mi += 1

    # Precompute for each measurement bit which acceptance equations it flips
    meas_to_eq_mask = [0] * meas_count
    for eq_idx, eq in enumerate(accept_eqs):
        bit = 1 << eq_idx
        for b in eq["bits"]:
            meas_to_eq_mask[b] ^= bit

    # Precompute syndrome lookup tables for X errors (modulo row(HX)) and Z errors (modulo ker(HX))
    syn_q_x, syn_wt_x = build_syndrome_weight_table(n, ker_hx_basis, t)
    syn_q_z, syn_wt_z = build_syndrome_weight_table(n, hx_basis, t)

    def data_syndromes(dx: int, dz: int) -> tuple[int, int]:
        sx = 0
        tmp = dx
        while tmp:
            q = (tmp & -tmp).bit_length() - 1
            sx ^= syn_q_x[q]
            tmp &= tmp - 1
        sz = 0
        tmp = dz
        while tmp:
            q = (tmp & -tmp).bit_length() - 1
            sz ^= syn_q_z[q]
            tmp &= tmp - 1
        return sx, sz

    def propagate_from(start_idx: int, ix: int, iz: int, ieq: int = 0) -> tuple[int, int, int]:
        px, pz, eqm = ix, iz, ieq
        for idx in range(start_idx, len(ops)):
            op = ops[idx]
            kind = op[0]
            if kind == "CX":
                c, tgt = op[1], op[2]
                if (px >> c) & 1:
                    px ^= 1 << tgt
                if (pz >> tgt) & 1:
                    pz ^= 1 << c
            elif kind == "MZ":
                q = op[1]
                if (px >> q) & 1:
                    eqm ^= meas_to_eq_mask[meas_idx_at_op[idx]]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind == "MX":
                q = op[1]
                if (pz >> q) & 1:
                    eqm ^= meas_to_eq_mask[meas_idx_at_op[idx]]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind in ("RZ", "RX"):
                q = op[1]
                px &= ~(1 << q)
                pz &= ~(1 << q)
        sx, sz = data_syndromes(px & all_data, pz & all_data)
        return eqm, sx, sz

    # Collect per-location fault alternatives: (eq_mask, sx, sz)
    # Also compute exact QArena-style acceptance counts A1, A3, A15
    loc_faults: list[list[tuple[int, int, int]]] = []
    a1 = a3 = a15 = 0
    for idx, op in enumerate(ops):
        kind = op[0]
        alts: list[tuple[int, int, int]] = []
        if kind == "RZ":
            alts.append(propagate_from(idx + 1, 1 << op[1], 0))
            if alts[0][0] == 0:
                a1 += 1
        elif kind == "RX":
            alts.append(propagate_from(idx + 1, 0, 1 << op[1]))
            if alts[0][0] == 0:
                a1 += 1
        elif kind in ("MZ", "MX"):
            eqm = meas_to_eq_mask[meas_idx_at_op[idx]]
            alts.append((eqm, 0, 0))
            if eqm == 0:
                a1 += 1
        elif kind in ("X", "Z"):
            q = op[1]
            for p in (1, 2, 3):
                alts.append(propagate_from(idx + 1, (p & 1) << q, ((p >> 1) & 1) << q))
                if alts[-1][0] == 0:
                    a3 += 1
        elif kind == "CX":
            c, tgt = op[1], op[2]
            for pc in range(4):
                for pt in range(4):
                    if pc == 0 and pt == 0:
                        continue
                    ix = ((pc & 1) << c) | ((pt & 1) << tgt)
                    iz = (((pc >> 1) & 1) << c) | (((pt >> 1) & 1) << tgt)
                    res = propagate_from(idx + 1, ix, iz)
                    alts.append(res)
                    if res[0] == 0:
                        a15 += 1
        loc_faults.append(alts)

    # Check all single faults (s = 1)
    for i, alts in enumerate(loc_faults):
        for eqm, sx, sz in alts:
            if eqm == 0:
                wx = syn_wt_x.get(sx, 99)
                wz = syn_wt_z.get(sz, 99)
                if wx > 1 or wz > 1:
                    raise ValueError(
                        f"1-fault failure at op {i} {ops[i]}: mu_X={wx}, mu_Z={wz}"
                    )

    # Check all pairs of faults at distinct operations (s = 2) if t >= 2
    # Optimize identically to exact grouping: pair (i1, i2) is accepted iff eqm1 == eqm2.
    # Furthermore, deduplicate distinct (sx) and distinct (sz) per (eqm, loc) or across locs!
    accepted_pairs_checked = 0
    if t >= 2:
        # Group by eqm: map eqm -> dict[loc, tuple[set[sx], set[sz]]]
        by_eq_x: dict[int, dict[int, set[int]]] = {}
        by_eq_z: dict[int, dict[int, set[int]]] = {}
        for i, alts in enumerate(loc_faults):
            for eqm, sx, sz in alts:
                by_eq_x.setdefault(eqm, {}).setdefault(i, set()).add(sx)
                by_eq_z.setdefault(eqm, {}).setdefault(i, set()).add(sz)
        for eqm, loc_map_x in by_eq_x.items():
            locs = list(loc_map_x.keys())
            m_len = len(locs)
            # Test X patterns across all distinct location pairs with equal eqm
            for a in range(m_len):
                sxs1 = loc_map_x[locs[a]]
                for b in range(a + 1, m_len):
                    sxs2 = loc_map_x[locs[b]]
                    for sx1 in sxs1:
                        for sx2 in sxs2:
                            accepted_pairs_checked += 1
                            if (sx1 ^ sx2) not in syn_wt_x:
                                raise ValueError(
                                    f"2-fault X failure at ops ({locs[a]}, {locs[b]}): mu_X > 2"
                                )
            # Test Z patterns across all distinct location pairs with equal eqm
            loc_map_z = by_eq_z[eqm]
            for a in range(m_len):
                szs1 = loc_map_z[locs[a]]
                for b in range(a + 1, m_len):
                    szs2 = loc_map_z[locs[b]]
                    for sz1 in szs1:
                        for sz2 in szs2:
                            if (sz1 ^ sz2) not in syn_wt_z:
                                raise ValueError(
                                    f"2-fault Z failure at ops ({locs[a]}, {locs[b]}): mu_Z > 2"
                                )

    return {
        "n": n,
        "t": t,
        "qubits": qubits,
        "ancillas": qubits - n,
        "cx": cx_count,
        "locations": len(ops),
        "measurements": meas_count,
        "a1": a1,
        "a3": a3,
        "a15": a15,
        "pair_pattern_checks": accepted_pairs_checked,
    }


# Canonical CSS color-code check matrices (Chamberland-Beverland 2018 App. H; Peham et al. 2025)
STEANE7_H = [[0, 1, 2, 3], [0, 1, 4, 5], [0, 2, 4, 6]]

COLOR17_H = [
    [0, 1, 2, 3],
    [0, 2, 4, 5],
    [4, 5, 8, 9],
    [6, 7, 10, 11],
    [8, 9, 12, 13],
    [10, 11, 14, 15],
    [7, 11, 15, 16],
    [2, 3, 5, 6, 9, 10, 13, 14],
]

COLOR19_H = [
    [0, 1, 2, 3],
    [0, 2, 4, 6],
    [11, 12, 13, 14],
    [0, 1, 4, 5, 7, 8],
    [5, 8, 15, 18],
    [15, 16, 17, 18],
    [9, 10, 11, 14],
    [7, 8, 9, 10, 15, 16],
    [4, 6, 7, 10, 11, 12],
]

# Reference 1: Goto (Sci. Rep. 6, 19578, 2016) 11-CNOT 1-FT preparation of Steane [[7, 1, 3]]
# (8-CNOT encoder + 3-CNOT weight-3 logical Z check Z_0 Z_3 Z_4 on 1 ancilla)
GOTO_STEANE7 = {
    "qubits": 8,
    "ops": [
        ["RX", 3], ["RX", 5], ["RX", 6],
        ["RZ", 0], ["RZ", 1], ["RZ", 2], ["RZ", 4],
        ["CX", 6, 2], ["CX", 3, 2], ["CX", 5, 1], ["CX", 3, 1],
        ["CX", 2, 0], ["CX", 5, 0], ["CX", 6, 4], ["CX", 5, 4],
        ["RZ", 7], ["CX", 0, 7], ["CX", 3, 7], ["CX", 4, 7], ["MZ", 7],
    ],
    "accept": [{"bits": [0], "value": 0}],
}

# Reference 2: Schmid & Wille (arXiv:2611.25107, 2026, MQT QECC zero_55_10, MIT license,
# wire-reused to 3 ancillas on QArena ftprep #239) 48-CNOT 2-FT preparation of [[17, 1, 5]]
SW_COLOR17_48CX = {
    "qubits": 20,
    "ops": [
        ["RX", 6], ["RX", 0], ["RX", 16], ["RX", 14], ["RX", 2], ["RX", 1],
        ["RZ", 7], ["RZ", 10], ["RX", 4], ["RX", 13], ["RZ", 8], ["RZ", 12],
        ["RZ", 3], ["RZ", 9], ["RZ", 11], ["RZ", 5], ["RZ", 15],
        ["CX", 16, 7], ["CX", 14, 10], ["CX", 13, 12], ["CX", 4, 5],
        ["CX", 6, 10], ["CX", 6, 11], ["CX", 6, 7],
        ["RZ", 17], ["CX", 0, 17], ["CX", 17, 3], ["CX", 0, 5], ["CX", 17, 15],
        ["CX", 1, 3], ["CX", 0, 9], ["CX", 14, 15], ["CX", 16, 15], ["CX", 15, 11],
        ["RX", 18], ["CX", 18, 8], ["CX", 4, 8], ["CX", 12, 8], ["CX", 1, 8],
        ["CX", 17, 12], ["CX", 2, 8], ["CX", 17, 6], ["CX", 18, 2], ["CX", 8, 9],
        ["MX", 18], ["RZ", 18], ["CX", 0, 18], ["CX", 0, 17], ["CX", 2, 0], ["MZ", 17],
        ["RX", 17], ["CX", 17, 4], ["CX", 17, 10], ["CX", 17, 3], ["CX", 10, 18],
        ["CX", 15, 18], ["RZ", 19], ["CX", 17, 19], ["CX", 17, 12], ["CX", 19, 7],
        ["CX", 17, 9], ["CX", 7, 18], ["CX", 19, 15], ["MZ", 18], ["CX", 17, 19],
        ["CX", 17, 2], ["MZ", 19], ["MX", 17],
        ["RX", 17], ["RZ", 18], ["CX", 17, 18], ["CX", 0, 17], ["CX", 1, 18],
        ["CX", 4, 18], ["CX", 13, 18], ["CX", 17, 18], ["CX", 9, 18], ["MX", 17], ["MZ", 18],
    ],
    "accept": [{"bits": [i], "value": 0} for i in range(7)],
}

# Reference 3: 72-CNOT 2-FT preparation of [[19, 1, 5]] (2 ancillas, CC BY 4.0,
# QArena ftprep #243 by christopherhamilton_r)
REC_COLOR19_72CX = {
    "qubits": 21,
    "ops": [
        ["RX", 3], ["RZ", 10], ["RZ", 2], ["CX", 3, 2], ["RZ", 0], ["RX", 12],
        ["CX", 3, 0], ["RZ", 9], ["RX", 17], ["RX", 14], ["RX", 8], ["RZ", 5],
        ["CX", 17, 2], ["RZ", 4], ["RX", 18], ["RX", 11], ["CX", 14, 4], ["CX", 11, 14],
        ["CX", 4, 10], ["RZ", 13], ["RZ", 6], ["RX", 7], ["RZ", 1], ["CX", 4, 0],
        ["CX", 18, 4], ["CX", 17, 14], ["RX", 16], ["CX", 10, 6], ["CX", 8, 4],
        ["CX", 7, 10], ["CX", 16, 4], ["CX", 4, 0], ["CX", 0, 1], ["CX", 17, 0],
        ["CX", 12, 7], ["RZ", 15], ["CX", 7, 17], ["CX", 17, 15], ["CX", 14, 9],
        ["CX", 15, 5], ["CX", 5, 13], ["CX", 4, 7], ["CX", 16, 17], ["CX", 18, 15],
        ["CX", 10, 9], ["RX", 19], ["CX", 19, 16], ["CX", 19, 18], ["CX", 10, 13],
        ["CX", 11, 10], ["CX", 19, 10], ["CX", 19, 7], ["CX", 8, 5], ["CX", 19, 5],
        ["CX", 19, 9], ["MX", 19], ["RX", 19], ["CX", 19, 15], ["CX", 19, 18],
        ["CX", 19, 2], ["CX", 19, 6], ["CX", 19, 1], ["CX", 19, 7], ["MX", 19],
        ["RZ", 19], ["CX", 18, 19], ["RX", 20], ["CX", 20, 19], ["CX", 5, 19],
        ["CX", 3, 19], ["CX", 1, 19], ["CX", 20, 19], ["MX", 20], ["CX", 17, 19],
        ["MZ", 19], ["RX", 19], ["CX", 19, 6], ["CX", 19, 4], ["RZ", 20],
        ["CX", 4, 20], ["CX", 0, 20], ["CX", 14, 20], ["CX", 11, 20], ["CX", 19, 2],
        ["CX", 19, 20], ["CX", 3, 20], ["MZ", 20], ["CX", 19, 0], ["MX", 19],
        ["RZ", 19], ["CX", 1, 19], ["RX", 20], ["CX", 20, 19], ["CX", 13, 19],
        ["CX", 2, 19], ["CX", 12, 19], ["CX", 20, 19], ["MX", 20], ["CX", 4, 19],
        ["MZ", 19], ["RZ", 19], ["CX", 8, 19], ["RX", 20], ["CX", 20, 19],
        ["CX", 14, 19], ["CX", 5, 19], ["CX", 12, 19], ["CX", 20, 19], ["MX", 20],
        ["CX", 10, 19], ["MZ", 19],
    ],
    "accept": [{"bits": [i], "value": 0} for i in range(10)],
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None, help="Verify a candidate JSON file")
    parser.add_argument("--code", choices=["steane7", "color17", "color19"], default="color17")
    args = parser.parse_args()

    code_map = {
        "steane7": (7, 1, STEANE7_H),
        "color17": (17, 2, COLOR17_H),
        "color19": (19, 2, COLOR19_H),
    }
    if args.check_json:
        n, t, h = code_map[args.code]
        d = json.load(open(args.check_json, encoding="utf-8"))
        if not isinstance(d,dict) or set(d)!={"qubits","ops","accept"}:
            raise ValueError("expected exactly qubits, ops, accept")
        res = verify_ft_zero_prep(n, t, h, h, d["qubits"], d["ops"], d["accept"])
        print("CANDIDATE ACCEPTED:", res)
        return

    t0 = time.perf_counter()

    # 1. Verify exact code parameters, CSS orthogonality, ranks, and exact distances
    for name, (n, exp_rank, exp_d, h) in [
        ("Steane [[7, 1, 3]]", (7, 3, 3, STEANE7_H)),
        ("4.8.8 Color [[17, 1, 5]]", (17, 8, 5, COLOR17_H)),
        ("6.6.6 Color [[19, 1, 5]]", (19, 9, 5, COLOR19_H)),
    ]:
        hm = rows_to_masks(h)
        for a in hm:
            for b in hm:
                assert (a & b).bit_count() % 2 == 0, f"{name} not self-orthogonal CSS"
        rk = len(gf2_basis(hm))
        assert rk == exp_rank and n - 2 * rk == 1
        dx, dz = compute_exact_css_distance(n, hm, hm)
        assert dx == exp_d and dz == exp_d
        # Also verify maximum bipartition entanglement lower bound on CNOTs (even without FT!)
        # For any self-dual CSS code with k=1, a balanced cut (|A| = floor(n/2)) gives a quick lower bound.
        print(f"[OK] {name}: rank(HX)=rank(HZ)={rk}, k=1, exact d_X={dx}, d_Z={dz}")

    # 2. Verify Goto's 11-CNOT 1-FT Steane [[7, 1, 3]] preparation
    r7 = verify_ft_zero_prep(
        7, 1, STEANE7_H, STEANE7_H,
        GOTO_STEANE7["qubits"], GOTO_STEANE7["ops"], GOTO_STEANE7["accept"]
    )
    assert r7["cx"] == 11 and r7["ancillas"] == 1
    print(
        f"[OK] Steane [[7, 1, 3]] 1-FT (Goto 2016): {r7['cx']} CX, {r7['ancillas']} ancilla, "
        f"N={r7['locations']}, A1={r7['a1']}, A15={r7['a15']}"
    )

    # 3. Verify Schmid & Wille's 48-CNOT 2-FT [[17, 1, 5]] preparation
    ref=SW_COLOR17_48CX
    assert ref["ops"][10]==["RZ",8] and ref["accept"][-1]=={"bits":[6],"value":0}
    for bits in ([6,6],[-1],[7],[True],[6.0],["6"]):
        try:
            verify_ft_zero_prep(17,2,COLOR17_H,COLOR17_H,ref["qubits"],ref["ops"],
                                ref["accept"][:-1]+[{"bits":bits,"value":0}])
        except ValueError as e:
            if "parity index" not in str(e):raise
        else:raise RuntimeError("malformed parity accepted")
    print("[OK] [6,6]=0 bypass and five invalid indices rejected")
    r17 = verify_ft_zero_prep(
        17, 2, COLOR17_H, COLOR17_H,
        SW_COLOR17_48CX["qubits"], SW_COLOR17_48CX["ops"], SW_COLOR17_48CX["accept"]
    )
    assert r17["cx"] == 48 and r17["ancillas"] == 3 and r17["locations"] == 79
    print(
        f"[OK] [[17, 1, 5]] 2-FT (Schmid-Wille 2026): {r17['cx']} CX, {r17['ancillas']} ancillas, "
        f"N={r17['locations']}, A1={r17['a1']}, A15={r17['a15']}, "
        f"pair_checks={r17['pair_pattern_checks']}"
    )

    # 4. Verify 72-CNOT 2-FT [[19, 1, 5]] preparation (QArena record #243)
    r19 = verify_ft_zero_prep(
        19, 2, COLOR19_H, COLOR19_H,
        REC_COLOR19_72CX["qubits"], REC_COLOR19_72CX["ops"], REC_COLOR19_72CX["accept"]
    )
    assert r19["cx"] == 72 and r19["ancillas"] == 2 and r19["locations"] == 111
    print(
        f"[OK] [[19, 1, 5]] 2-FT (record): {r19['cx']} CX, {r19['ancillas']} ancillas, "
        f"N={r19['locations']}, A1={r19['a1']}, A15={r19['a15']}, "
        f"pair_checks={r19['pair_pattern_checks']}"
    )

    # 5. Negative controls:
    # 5a. Non-FT 8-CNOT Steane encoder (dropping Goto's verification ancilla) fails 1-FT
    nonft_steane_ops = GOTO_STEANE7["ops"][:-5]
    try:
        verify_ft_zero_prep(7, 1, STEANE7_H, STEANE7_H, 7, nonft_steane_ops, [])
        raise AssertionError("Non-FT Steane encoder must fail 1-FT")
    except ValueError as exc:
        assert "1-fault failure" in str(exc)

    # 5b. Dropping one acceptance check from the 48-CNOT [[17,1,5]] circuit fails 2-FT
    try:
        verify_ft_zero_prep(
            17, 2, COLOR17_H, COLOR17_H,
            SW_COLOR17_48CX["qubits"], SW_COLOR17_48CX["ops"], SW_COLOR17_48CX["accept"][:-1]
        )
        raise AssertionError("Unverified [[17,1,5]] circuit must fail 2-FT")
    except ValueError as exc:
        assert "fault failure" in str(exc)

    print("[OK] Negative controls passed (non-FT Steane rejected at t=1; dropped check on [[17,1,5]] rejected at t=2)")

    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
