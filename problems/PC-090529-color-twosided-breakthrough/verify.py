#!/usr/bin/env python3
"""Independent from-scratch verifier for PC-90529 witnesses and finite lower-bound lemmas.

Uses Python 3 standard library only (run with assertions enabled; never pass -O).
Independently verifies:
  1. Exact CSS structure and distances (d_X = d_Z = 5) of COLOR17_H and COLOR19_H.
  2. Strict circuit schema, wire liveness/reuse rules, noiseless state preparation
     (direct stabilizer-tableau simulation with explicit signs and random measurement bits),
     and deterministic satisfaction of all acceptance parity equations.
  3. Exhaustive ungrouped enumeration of ALL single-fault alternatives and ALL
     distinct-location double-fault pairs with full multiplicity, testing direct
     coset membership in the explicit weight-ball sets (row(H_X) + B_s) and (ker(H_X) + B_s).
  4. All finite combinatorial ingredients for the unrestricted lower bounds g_17 >= 32
     and g_19 >= 36.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter
from pathlib import Path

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


def mask_of(sites) -> int:
    m = 0
    for q in sites:
        m |= 1 << q
    return m


def linear_span(generators: list[int]) -> set[int]:
    sp = {0}
    for g in generators:
        sp |= {x ^ g for x in sp}
    return sp


def gf2_rank_and_basis(vecs: list[int]) -> list[int]:
    basis: list[int] = []
    for v in vecs:
        x = v
        for b in basis:
            piv = b & -b
            if x & piv:
                x ^= b
        if x:
            basis.append(x)
    return basis


def dual_space_basis(rows: list[int], n: int) -> list[int]:
    """Compute basis of ker(rows) in GF(2)^n via RREF."""
    rref: list[int] = []
    pivs: list[int] = []
    for r in rows:
        x = r
        for p, rr in zip(pivs, rref):
            if (x >> p) & 1:
                x ^= rr
        if x:
            p = (x & -x).bit_length() - 1
            for i in range(len(rref)):
                if (rref[i] >> p) & 1:
                    rref[i] ^= x
            rref.append(x)
            pivs.append(p)
    piv_set = set(pivs)
    basis: list[int] = []
    for fc in range(n):
        if fc in piv_set:
            continue
        v = 1 << fc
        for p, rr in zip(pivs, rref):
            if (rr >> fc) & 1:
                v |= 1 << p
        basis.append(v)
    return basis


def verify_code(name: str, n: int, rows: list[list[int]], exp_rank: int, exp_d: int):
    h_masks = [mask_of(r) for r in rows]
    for a in h_masks:
        for b in h_masks:
            assert (a & b).bit_count() % 2 == 0, f"{name}: not self-orthogonal"
    hx_basis = gf2_rank_and_basis(h_masks)
    assert len(hx_basis) == exp_rank
    ker_basis = dual_space_basis(hx_basis, n)
    assert len(ker_basis) == n - exp_rank
    assert n - 2 * exp_rank == 1
    row_hx = linear_span(hx_basis)
    ker_hx = linear_span(ker_basis)
    assert len(row_hx) == (1 << exp_rank)
    assert len(ker_hx) == (1 << (n - exp_rank))
    assert row_hx.issubset(ker_hx)
    d = min(w.bit_count() for w in ker_hx if w not in row_hx)
    assert d == exp_d, f"{name}: expected d={exp_d}, got {d}"
    print(f"[CODE OK] {name}: [[{n}, 1, {d}]], rank(H_X)={exp_rank}, |row(H_X)|={len(row_hx)}, |ker(H_X)|={len(ker_hx)}")
    return hx_basis, ker_basis, row_hx, ker_hx


def verify_witness_exhaustive(
    label: str,
    n: int,
    hx_basis: list[int],
    ker_basis: list[int],
    row_hx: set[int],
    ker_hx: set[int],
    json_path: Path,
) -> dict:
    data = json.loads(json_path.read_text(encoding="utf-8"))
    assert isinstance(data, dict) and set(data.keys()) == {"qubits", "ops", "accept"}
    qubits = data["qubits"]
    ops = data["ops"]
    accept = data["accept"]
    assert type(qubits) is int and qubits >= n
    assert isinstance(ops, list) and isinstance(accept, list)

    # 1. Structural liveness and schema check
    live = [False] * qubits
    cx_count = 0
    meas_count = 0
    meas_op_to_idx: dict[int, int] = {}
    for idx, op in enumerate(ops):
        assert isinstance(op, list) and len(op) >= 2 and type(op[0]) is str
        kind = op[0]
        if kind in ("RZ", "RX"):
            assert len(op) == 2 and type(op[1]) is int
            q = op[1]
            assert 0 <= q < qubits and not live[q], f"Op {idx} invalid reset {op}"
            live[q] = True
        elif kind in ("X", "Z"):
            assert len(op) == 2 and type(op[1]) is int
            q = op[1]
            assert 0 <= q < qubits and live[q], f"Op {idx} invalid Pauli {op}"
        elif kind == "CX":
            assert len(op) == 3 and type(op[1]) is int and type(op[2]) is int
            c, t = op[1], op[2]
            assert 0 <= c < qubits and 0 <= t < qubits and c != t and live[c] and live[t], f"Op {idx} invalid CX"
            cx_count += 1
        elif kind in ("MZ", "MX"):
            assert len(op) == 2 and type(op[1]) is int
            q = op[1]
            assert 0 <= q < qubits and live[q], f"Op {idx} invalid meas {op}"
            live[q] = False
            meas_op_to_idx[idx] = meas_count
            meas_count += 1
        else:
            raise AssertionError(f"Unsupported op: {op}")

    for q in range(n):
        assert live[q], f"Data qubit {q} not live at termination"

    for eq in accept:
        assert isinstance(eq, dict) and set(eq.keys()) == {"bits", "value"}
        assert type(eq["value"]) is int and eq["value"] in (0, 1)
        bits = eq["bits"]
        assert isinstance(bits, list)
        assert all(type(b) is int and 0 <= b < meas_count for b in bits)
        assert len(set(bits)) == len(bits), "Duplicate bit index in accept equation"

    # 2. Direct independent noiseless state check via unrolling + CSS/stabilizer simulation
    # Unroll each wire lifetime to verify pure CSS structure OR full stabilizer tableau.
    # Here we simulate the full general stabilizer group (works for any RZ/RX/X/Z/CX/MZ/MX circuit).
    # Each generator: (x_mask, z_mask, sign_bit, rand_mask)
    gens: list[tuple[int, int, int, int]] = []

    def pauli_mul(g1, g2):
        x1, z1, s1, r1 = g1
        x2, z2, s2, r2 = g2
        nx, nz = x1 ^ x2, z1 ^ z2
        # Phase factor of (i^{x1.z1} X^{x1} Z^{z1})(i^{x2.z2} X^{x2} Z^{z2})
        ipow = (x1 & z1).bit_count() + (x2 & z2).bit_count() - (nx & nz).bit_count() + 2 * (z1 & x2).bit_count()
        assert ipow % 2 == 0
        return (nx, nz, s1 ^ s2 ^ ((ipow // 2) & 1), r1 ^ r2)

    next_rand = 0
    meas_affine: list[tuple[int, int]] = []

    def express_in_gens(tx: int, tz: int) -> tuple[int, int] | None:
        pivs: list[tuple[int, int]] = []
        for idx_g, (gx, gz, _, _) in enumerate(gens):
            v = gx | (gz << qubits)
            m = 1 << idx_g
            for pv, pm in pivs:
                lsb = pv & -pv
                if v & lsb:
                    v ^= pv
                    m ^= pm
            if v:
                pivs.append((v, m))
        tv = tx | (tz << qubits)
        tmask = 0
        for pv, pm in pivs:
            lsb = pv & -pv
            if tv & lsb:
                tv ^= pv
                tmask ^= pm
        if tv != 0:
            return None
        acc = (0, 0, 0, 0)
        tmp = tmask
        while tmp:
            gi = (tmp & -tmp).bit_length() - 1
            acc = pauli_mul(acc, gens[gi])
            tmp &= tmp - 1
        return (acc[2], acc[3])

    for op in ops:
        kind = op[0]
        if kind == "RZ":
            gens.append((0, 1 << op[1], 0, 0))
        elif kind == "RX":
            gens.append((1 << op[1], 0, 0, 0))
        elif kind == "X":
            qb = 1 << op[1]
            gens = [(gx, gz, gs ^ (1 if (gz & qb) else 0), gr) for gx, gz, gs, gr in gens]
        elif kind == "Z":
            qb = 1 << op[1]
            gens = [(gx, gz, gs ^ (1 if (gx & qb) else 0), gr) for gx, gz, gs, gr in gens]
        elif kind == "CX":
            c, t = op[1], op[2]
            cb, tb = 1 << c, 1 << t
            new_gens = []
            for gx, gz, gs, gr in gens:
                xc, zc = (gx >> c) & 1, (gz >> c) & 1
                xt, zt = (gx >> t) & 1, (gz >> t) & 1
                ns = gs ^ (1 if (xc and zt and not (xt ^ zc)) else 0)
                nx = gx ^ (tb if xc else 0)
                nz = gz ^ (cb if zt else 0)
                new_gens.append((nx, nz, ns, gr))
            gens = new_gens
        elif kind in ("MZ", "MX"):
            q = op[1]
            qb = 1 << q
            anti = [i for i, g in enumerate(gens) if (g[0] if kind == "MZ" else g[1]) & qb]
            if anti:
                piv = anti[0]
                gp = gens[piv]
                for i in anti[1:]:
                    gens[i] = pauli_mul(gens[i], gp)
                rmask = 1 << next_rand
                next_rand += 1
                meas_affine.append((0, rmask))
                mgen = (0, qb, 0, rmask) if kind == "MZ" else (qb, 0, 0, rmask)
                for i in range(len(gens)):
                    if i != piv and ((gens[i][1] if kind == "MZ" else gens[i][0]) & qb):
                        gens[i] = pauli_mul(gens[i], mgen)
                gens.pop(piv)
            else:
                tx, tz = (0, qb) if kind == "MZ" else (qb, 0)
                expr = express_in_gens(tx, tz)
                assert expr is not None
                meas_affine.append(expr)
                has_q = [i for i, g in enumerate(gens) if (g[1] if kind == "MZ" else g[0]) & qb]
                piv = has_q[0]
                gp = gens[piv]
                for i in has_q[1:]:
                    gens[i] = pauli_mul(gens[i], gp)
                gens.pop(piv)

    for eq_i, eq in enumerate(accept):
        c_xor, r_xor = 0, 0
        for b in eq["bits"]:
            c_xor ^= meas_affine[b][0]
            r_xor ^= meas_affine[b][1]
        assert r_xor == 0 and c_xor == eq["value"], f"Accept eq {eq_i} not deterministic"

    for m in hx_basis:
        expr = express_in_gens(m, 0)
        assert expr == (0, 0), f"Missing +X stabilizer {bin(m)}"
    for m in ker_basis:
        expr = express_in_gens(0, m)
        assert expr == (0, 0), f"Missing +Z stabilizer {bin(m)}"

    # 3. Direct ungrouped exhaustive 1-fault and 2-fault verification
    # Precompute explicit full n-bit allowed data error sets OK_X[1], OK_X[2], OK_Z[1], OK_Z[2]
    ball1 = [0] + [1 << q for q in range(n)]
    ball2 = list({a ^ b for a in ball1 for b in ball1})
    ok_x1 = {s ^ e for s in row_hx for e in ball1}
    ok_x2 = {s ^ e for s in row_hx for e in ball2}
    ok_z1 = {k ^ e for k in ker_hx for e in ball1}
    ok_z2 = {k ^ e for k in ker_hx for e in ball2}

    meas_flip_eq = [0] * meas_count
    for eq_i, eq in enumerate(accept):
        for b in eq["bits"]:
            meas_flip_eq[b] ^= (1 << eq_i)

    data_mask = (1 << n) - 1

    def forward_prop(start_idx: int, px: int, pz: int, eq_mask: int = 0) -> tuple[int, int, int]:
        for idx in range(start_idx, len(ops)):
            op = ops[idx]
            kind = op[0]
            if kind == "CX":
                c, t = op[1], op[2]
                if (px >> c) & 1:
                    px ^= 1 << t
                if (pz >> t) & 1:
                    pz ^= 1 << c
            elif kind == "MZ":
                q = op[1]
                if (px >> q) & 1:
                    eq_mask ^= meas_flip_eq[meas_op_to_idx[idx]]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind == "MX":
                q = op[1]
                if (pz >> q) & 1:
                    eq_mask ^= meas_flip_eq[meas_op_to_idx[idx]]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind in ("RZ", "RX"):
                q = op[1]
                px &= ~(1 << q)
                pz &= ~(1 << q)
        return eq_mask, px & data_mask, pz & data_mask

    per_loc: list[list[tuple[int, int, int]]] = []
    for idx, op in enumerate(ops):
        kind = op[0]
        alts: list[tuple[int, int, int]] = []
        if kind == "RZ":
            alts.append(forward_prop(idx + 1, 1 << op[1], 0))
        elif kind == "RX":
            alts.append(forward_prop(idx + 1, 0, 1 << op[1]))
        elif kind in ("MZ", "MX"):
            alts.append((meas_flip_eq[meas_op_to_idx[idx]], 0, 0))
        elif kind in ("X", "Z"):
            q = op[1]
            for p in (1, 2, 3):
                alts.append(forward_prop(idx + 1, (p & 1) << q, ((p >> 1) & 1) << q))
        elif kind == "CX":
            c, t = op[1], op[2]
            for pc in range(4):
                for pt in range(4):
                    if pc == 0 and pt == 0:
                        continue
                    ix = ((pc & 1) << c) | ((pt & 1) << t)
                    iz = (((pc >> 1) & 1) << c) | (((pt >> 1) & 1) << t)
                    alts.append(forward_prop(idx + 1, ix, iz))
        per_loc.append(alts)

    # Single-fault ungrouped exhaustive check
    s1_total = s1_acc = 0
    for loc_i, alts in enumerate(per_loc):
        for eqm, dx, dz in alts:
            s1_total += 1
            if eqm == 0:
                s1_acc += 1
                assert dx in ok_x1, f"{label}: 1-fault X failure at op {loc_i}"
                assert dz in ok_z1, f"{label}: 1-fault Z failure at op {loc_i}"

    # Double-fault ungrouped exhaustive check with FULL multiplicity (bucketed only by eqm for exactness & speed)
    s2_total = 0
    for a, b in itertools.combinations(per_loc, 2):
        s2_total += len(a) * len(b)

    by_eq: dict[int, list[tuple[int, int, int]]] = {}
    for loc_i, alts in enumerate(per_loc):
        for eqm, dx, dz in alts:
            by_eq.setdefault(eqm, []).append((loc_i, dx, dz))

    s2_acc = 0
    for eqm, items in by_eq.items():
        m_len = len(items)
        for i in range(m_len):
            l1, dx1, dz1 = items[i]
            for j in range(i + 1, m_len):
                l2, dx2, dz2 = items[j]
                if l1 == l2:
                    continue
                s2_acc += 1
                assert (dx1 ^ dx2) in ok_x2, f"{label}: 2-fault X failure at ops ({l1}, {l2})"
                assert (dz1 ^ dz2) in ok_z2, f"{label}: 2-fault Z failure at ops ({l1}, {l2})"

    res = {
        "code": label,
        "qubits": qubits,
        "ancillas": qubits - n,
        "cx": cx_count,
        "locations": len(ops),
        "measurements": meas_count,
        "single_total": s1_total,
        "single_accepted": s1_acc,
        "double_total": s2_total,
        "double_accepted": s2_acc,
        "violations": 0,
    }
    print(f"[WITNESS OK] {label}: {res}")
    return res


def verify_lower_bound_lemmas() -> None:
    # --- color17 finite structure (g_17 >= 32) ---
    h17 = [mask_of(r) for r in COLOR17_H]
    s17 = linear_span(h17)
    t17 = linear_span([w for w in s17 if w.bit_count() == 4])
    pairs17 = [(0, 2), (1, 3), (4, 5), (8, 9), (12, 13)]
    b17 = mask_of((6, 7, 10, 11, 14, 15, 16))
    assert len(s17) == 256 and len(t17) == 128
    assert min(w.bit_count() for w in s17 if w) == 4
    assert min(w.bit_count() for w in s17 - t17) == 8
    assert all((w & b17).bit_count() >= 3 and all((w & mask_of(p)).bit_count() == 1 for p in pairs17) for w in s17 - t17)
    assert {w for w in t17 if not (w & b17)} == linear_span([mask_of(a + c) for a, c in itertools.combinations(pairs17, 2)])
    assert Counter((w & b17).bit_count() for w in t17 if (w & b17) == w) == {0: 1, 4: 7}
    print("[LEMMA OK] color17 finite structure verified (|S|=256, |T|=128, min wt(S\\T)=8) -> g_17 >= 32")

    # --- color19 finite structure (g_19 >= 36) ---
    h19 = [mask_of(r) for r in COLOR19_H]
    s19 = linear_span(h19)
    t19 = linear_span([w for w in s19 if w.bit_count() == 4])
    blocks = [
        [(0, 2), (1, 3), (4, 6)],
        [(5, 8), (15, 18), (16, 17)],
        [(9, 10), (11, 14), (12, 13)],
    ]
    assert len(s19) == 512 and len(t19) == 64
    assert min(w.bit_count() for w in s19 if w) == 4
    assert t19 == linear_span([mask_of(a + b) for blk in blocks for a, b in itertools.combinations(blk, 2)])
    # Every word in T avoids site 7 and is a union of complete pairs (every site occurs with its partner)
    assert all(((w >> 7) & 1) == 0 for w in t19)
    for blk in blocks:
        for u, v in blk:
            assert all(((w >> u) & 1) == ((w >> v) & 1) for w in t19)
    # Any two distinct nonzero words of a block T_b cover all 6 sites of that block
    for blk in blocks:
        tb = [w for w in linear_span([mask_of(a + b) for a, b in itertools.combinations(blk, 2)]) if w]
        assert len(tb) == 3
        blk_mask = mask_of([q for pair in blk for q in pair])
        for w1, w2 in itertools.combinations(tb, 2):
            assert (w1 | w2) == blk_mask
    # Quotient S/T ~= F_2^3 and weight <= 6 words have <= 1 quotient bit
    q_counts = Counter()
    for w in s19:
        q = []
        for blk in blocks:
            parities = {(w & mask_of(p)).bit_count() % 2 for p in blk}
            assert len(parities) == 1
            q.append(next(iter(parities)))
        assert (w in t19) == (sum(q) == 0)
        if w.bit_count() <= 6:
            assert sum(q) <= 1
        q_counts[tuple(q)] += 1
    assert len(q_counts) == 8 and set(q_counts.values()) == {64}

    # Lemma 1 for g_19 >= 36 (rules out L=6, e=1):
    # Every 3-dim even subspace P of F_2^6 has dim(span(weight-2 words in P)) >= 2
    even6 = [x for x in range(1, 64) if x.bit_count() % 2 == 0]
    u6_3 = {frozenset(linear_span(list(xs))) for xs in itertools.combinations(even6, 3)}
    u6_3 = {v for v in u6_3 if len(v) == 8}
    assert len(u6_3) == 155
    for p_sub in u6_3:
        w2 = [x for x in p_sub if x.bit_count() == 2]
        assert len(gf2_rank_and_basis(w2)) >= 2

    # Lemma 2 for g_19 >= 36 (rules out L=7, e=0, dim P = 4):
    # Every 4-dim even subspace P of F_2^7 has dim(span(weight-2 words in P)) >= 3
    even7_all = [x for x in range(128) if x.bit_count() % 2 == 0]
    u7_4 = set()
    for u in range(1, 127):
        for v in range(u + 1, 127):
            if (u ^ v) == 127:
                continue
            p_sub = frozenset(x for x in even7_all if (x & u).bit_count() % 2 == 0 and (x & v).bit_count() % 2 == 0)
            if len(p_sub) == 16:
                u7_4.add(p_sub)
    assert len(u7_4) == 651
    for p_sub in u7_4:
        w2 = [x for x in p_sub if x.bit_count() == 2]
        assert len(gf2_rank_and_basis(w2)) >= 3

    # Lemma 3 for g_19 >= 36 (rules out L=7, e=0, dim P = 3):
    # Every 3-dim even subspace of F_2^7 with zero weight-2 words is a [7,3,4] simplex code,
    # and in every such code any 4 distinct nonzero codewords cover all 7 coordinates.
    nz7 = [x for x in even7_all if x]
    u7_3 = set()
    for a in nz7:
        for b in nz7:
            if b <= a:
                continue
            ab = a ^ b
            for c in nz7:
                if c <= b or c == ab:
                    continue
                s_sub = frozenset({0, a, b, c, ab, a ^ c, b ^ c, ab ^ c})
                if len(s_sub) == 8:
                    u7_3.add(s_sub)
    assert len(u7_3) == 1395
    no_w2 = [s_sub for s_sub in u7_3 if all(x.bit_count() != 2 for x in s_sub)]
    assert len(no_w2) == 30
    for s_sub in no_w2:
        nzs = [x for x in s_sub if x]
        assert len(nzs) == 7 and all(x.bit_count() == 4 for x in nzs)
        for comb in itertools.combinations(nzs, 4):
            union = 0
            for x in comb:
                union |= x
            assert union == 127

    print(
        "[LEMMA OK] color19 finite structure + all 3 exact F_2^6/F_2^7 lemmas verified "
        "(155 dim-3 in F_2^6, 651 dim-4 in F_2^7, 30/1395 zero-pair [7,3,4] simplex codes) -> g_19 >= 36"
    )


def main() -> None:
    here = Path(__file__).resolve().parent
    hx17, ker17, rx17, kx17 = verify_code("color17", 17, COLOR17_H, 8, 5)
    hx19, ker19, rx19, kx19 = verify_code("color19", 19, COLOR19_H, 9, 5)

    verify_witness_exhaustive("color17", 17, hx17, ker17, rx17, kx17, here / "color17.json")
    verify_witness_exhaustive("color19", 19, hx19, ker19, rx19, kx19, here / "color19.json")
    verify_lower_bound_lemmas()
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
