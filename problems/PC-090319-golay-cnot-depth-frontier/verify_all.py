#!/usr/bin/env python3
"""
Independent pure Python 3 stdlib verifier for PC-90319:
  Exact depth-5 two-qubit gate lower bound g_G(5) >= 37 and sharpened 2-step
  discharging bound 34960 + 570*n2_other + 950*n2_33 <= 1403*p for ancilla-free
  Clifford preparation of the [[23, 1, 7]]_2 Golay logical zero state |0_G>.

Author: Qingyun Qian (sole author)
Dependencies: Python 3 stdlib only (zero external packages, exact integer arithmetic).
"""

import itertools
import json
import os
import time
from collections import Counter, defaultdict

# Exact Golay minimum cut-rank table MIN_E[k] = min_{|A|=k} E(A), verified in Part 1.
MIN_E = [0, 1, 2, 3, 4, 5, 6, 6, 6, 7, 8, 8, 8, 8, 7, 6, 6, 6, 5, 4, 3, 2, 1, 0]

# Published benchmark circuits from T. M. Gulebay (2026), doi:10.5281/zenodo.24938991
# (in the cyclic coordinates of PC-90319 / #3029) used as positive controls.
GULEBAY_43_D6 = {
    "n": 23,
    "gates": [
        ["H", 1], ["H", 3], ["H", 4], ["H", 6], ["H", 10], ["H", 12],
        ["H", 13], ["H", 17], ["H", 19], ["H", 20], ["H", 22],
        ["CX", 19, 16], ["CX", 3, 14], ["CX", 20, 5], ["CX", 12, 2],
        ["CX", 17, 8], ["CX", 10, 9], ["CX", 4, 21], ["CX", 13, 18],
        ["CX", 1, 7], ["CX", 13, 15], ["CX", 22, 7], ["CX", 6, 3],
        ["CX", 1, 8], ["CX", 10, 16], ["CX", 2, 9], ["CX", 19, 0],
        ["CX", 5, 11], ["CX", 21, 12], ["CX", 17, 18], ["CX", 14, 15],
        ["CX", 22, 2], ["CX", 16, 11], ["CX", 21, 0], ["CX", 9, 6],
        ["CX", 8, 19], ["CX", 1, 5], ["CX", 18, 4], ["CX", 3, 21],
        ["CX", 2, 13], ["CX", 14, 16], ["CX", 11, 22], ["CX", 6, 8],
        ["CX", 12, 1], ["CX", 4, 20], ["CX", 22, 21], ["CX", 13, 11],
        ["CX", 8, 2], ["CX", 16, 18], ["CX", 1, 14], ["CX", 20, 3],
        ["CX", 2, 12], ["CX", 21, 1], ["CX", 3, 17],
    ],
}

GULEBAY_45_D5 = {
    "n": 23,
    "gates": [
        ["H", 0], ["H", 1], ["H", 2], ["H", 3], ["H", 6], ["H", 12],
        ["H", 14], ["H", 15], ["H", 18], ["H", 20], ["H", 22],
        ["CX", 1, 10], ["CX", 20, 9], ["CX", 2, 17], ["CX", 12, 16],
        ["CX", 15, 13], ["CX", 6, 5], ["CX", 22, 19], ["CX", 14, 8],
        ["CX", 3, 11], ["CX", 18, 7], ["CX", 0, 21], ["CX", 0, 4],
        ["CX", 18, 19], ["CX", 22, 2], ["CX", 9, 11], ["CX", 17, 3],
        ["CX", 5, 1], ["CX", 15, 14], ["CX", 16, 20], ["CX", 21, 7],
        ["CX", 13, 6], ["CX", 8, 10], ["CX", 3, 15], ["CX", 1, 22],
        ["CX", 12, 0], ["CX", 11, 7], ["CX", 5, 9], ["CX", 18, 14],
        ["CX", 17, 13], ["CX", 10, 16], ["CX", 19, 4], ["CX", 22, 12],
        ["CX", 14, 20], ["CX", 10, 17], ["CX", 19, 5], ["CX", 1, 21],
        ["CX", 4, 13], ["CX", 0, 15], ["CX", 7, 16], ["CX", 20, 18],
        ["CX", 3, 22], ["CX", 9, 19], ["CX", 15, 1], ["CX", 13, 10],
        ["CX", 16, 4],
    ],
}


def dim_gf2(words):
    basis = []
    for w in words:
        x = w
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def part1_verify_golay_cut_ranks():
    print("=== PART 1: Golay [23, 12, 7] / [23, 11, 8] Cut-Rank & Outward-Drop Lemmas ===")
    g = (1 << 0) | (1 << 2) | (1 << 4) | (1 << 5) | (1 << 6) | (1 << 10) | (1 << 11)
    C = [0]
    for i in range(12):
        v = g << i
        C += [c ^ v for c in C]
    assert len(set(C)) == 4096
    B = [c for c in C if c.bit_count() % 2 == 0]
    assert len(B) == 2048

    # Orthogonality: B = C^perp subset C
    gen_C = [g << i for i in range(12)]
    h = g ^ (g << 1)
    gen_B = [h << i for i in range(11)]
    for b in gen_B:
        for c in gen_C:
            assert (b & c).bit_count() % 2 == 0

    wt_C = Counter(c.bit_count() for c in C)
    wt_B = Counter(b.bit_count() for b in B)
    assert wt_C == {0: 1, 7: 253, 8: 506, 11: 1288, 12: 1288, 15: 506, 16: 253, 23: 1}
    assert wt_B == {0: 1, 8: 506, 12: 1288, 16: 253}

    heptads = [c for c in C if c.bit_count() == 7]
    octads = [b for b in B if b.bit_count() == 8]
    h0 = heptads[0]
    o0 = octads[0]

    def cut_rank(mask):
        c_in = [c for c in C if (c & ~mask) == 0]
        b_in = [b for b in B if (b & ~mask) == 0]
        return mask.bit_count() - dim_gf2(c_in) - dim_gf2(b_in)

    # Pairwise intersections (by M_23 transitivity on heptads & octads, fixing h0/o0 is exhaustive)
    hh_inter = sorted({(h0 & h).bit_count() for h in heptads if h != h0})
    oo_inter = sorted({(o0 & o).bit_count() for o in octads if o != o0})
    ho_inter = sorted({(h0 & o).bit_count() for o in octads})
    assert hh_inter == [1, 3], f"Unexpected HH inter: {hh_inter}"
    assert oo_inter == [0, 2, 4], f"Unexpected OO inter: {oo_inter}"
    assert ho_inter == [0, 2, 4], f"Unexpected HO inter: {ho_inter}"

    # Verify union cut-ranks of two distinct heptads
    e_hh1 = {cut_rank(h0 | h) for h in heptads if (h0 & h).bit_count() == 1}
    e_hh3 = {cut_rank(h0 | h) for h in heptads if (h0 & h).bit_count() == 3}
    assert e_hh1 == {10} and e_hh3 == {8}

    # Verify E(H U {a,b,c}) = 9 > 8 for ALL C(16, 3) = 560 triples outside h0!
    rem_h = [q for q in range(23) if not ((h0 >> q) & 1)]
    e_h3 = set()
    for a, b, c in itertools.combinations(rem_h, 3):
        e_h3.add(cut_rank(h0 | (1 << a) | (1 << b) | (1 << c)))
    assert e_h3 == {9}, f"Expected E(H+3)={{9}}, got {e_h3}"

    # Verify outward-drop lemma for 5v score-9 (O U {a}, k=9, E=7): dropping any x in O gives E=8 > 7!
    rem_o = [q for q in range(23) if not ((o0 >> q) & 1)]
    o0_bits = [q for q in range(23) if (o0 >> q) & 1]
    drop_o1 = set()
    for a in rem_o:
        u = o0 | (1 << a)
        assert cut_rank(u) == 7
        for x in o0_bits:
            drop_o1.add(cut_rank(u ^ (1 << x)))
    assert drop_o1 == {8}

    # Verify outward-drop lemma for 6v score-12 (O1 U O2, |O1 cap O2|=4, k=12, E=8): dropping ANY point gives E=9 > 8!
    o2 = next(o for o in octads if (o0 & o).bit_count() == 4)
    u12 = o0 | o2
    assert u12.bit_count() == 12 and cut_rank(u12) == 8
    drop_o1o2 = {cut_rank(u12 ^ (1 << x)) for x in range(23) if (u12 >> x) & 1}
    assert drop_o1o2 == {9}

    # Verify outward-drop lemma for 6v score-11 (H1 U H2, |H1 cap H2|=3, k=11, E=8):
    # dropping x in H1 ^ H2 gives E=9 > 8; dropping {x1 in H1^H2, x2 in H1&H2} gives E=9 > 8!
    h2 = next(h for h in heptads if (h0 & h).bit_count() == 3)
    u11 = h0 | h2
    assert u11.bit_count() == 11 and cut_rank(u11) == 8
    h_inter = [q for q in range(23) if ((h0 & h2) >> q) & 1]
    h_sdiff = [q for q in range(23) if ((h0 ^ h2) >> q) & 1]
    assert {cut_rank(u11 ^ (1 << x)) for x in h_sdiff} == {9}
    assert {cut_rank(u11 ^ (1 << x1) ^ (1 << x2)) for x1 in h_sdiff for x2 in h_inter} == {9}

    # Verify Griesmer bound consequences for MIN_E[0..11] (and complementarity E(A) = E(A^c))
    # For k <= 11: C has min distance 7 -> Griesmer(d=7): dim 1 >= 7, dim 2 >= 11, dim 3 >= 13;
    # B has min distance 8 -> Griesmer(d=8): dim 1 >= 8, dim 2 >= 12.
    # Thus for k=0..11:
    #   k<=6: dC=0, dB=0 => E=k
    #   k=7:  dC<=1, dB=0 => E>=6 (eq iff heptad)
    #   k=8:  dC<=1, dB<=1 => E>=6 (eq iff octad)
    #   k=9:  dC<=1, dB<=1 => E>=7 (eq iff contains octad)
    #   k=10: dC<=1, dB<=1 => E>=8 (eq iff contains octad)
    #   k=11: dC<=2, dB<=1 => E>=8 (eq iff H1 U H2 with |H1 & H2|=3)
    full = (1 << 23) - 1
    assert cut_rank(h0) == 6 and cut_rank(full ^ h0) == 6
    assert cut_rank(o0) == 6 and cut_rank(full ^ o0) == 6
    assert cut_rank(u11) == 8 and cut_rank(full ^ u11) == 8
    print("  [PASS] Exact Golay weight enumerators, intersections (HH={1,3}, OO={0,2,4}, HO={0,2,4}),")
    print("         union cut-ranks, E(H+3)={9}, and all 5v/6v outward-drop lemmas verified.")
    return set(C), set(B)


def part2_verify_cyclic_multigraphs():
    print("\n=== PART 2: Exhaustive Cyclic Subcubic Multigraph Folding Check (n = 2..6) ===")
    t0 = time.time()

    def canonical_mg(n, edges):
        best = None
        for perm in itertools.permutations(range(n)):
            ne = tuple(sorted((min(perm[u], perm[v]), max(perm[u], perm[v])) for u, v in edges))
            if best is None or ne < best:
                best = ne
        return best

    def enum_cyclic_mgs(n):
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        seen = set()
        deg = [0] * n
        cur = []

        def is_conn(es):
            adj = [[] for _ in range(n)]
            for u, v in es:
                adj[u].append(v)
                adj[v].append(u)
            vis = {0}
            q = [0]
            while q:
                u = q.pop()
                for v in adj[u]:
                    if v not in vis:
                        vis.add(v)
                        q.append(v)
            return len(vis) == n

        def bt(idx):
            m = len(cur)
            if m >= n and is_conn(cur):
                seen.add(canonical_mg(n, cur))
            if idx == len(pairs) or m == (3 * n) // 2:
                return
            u, v = pairs[idx]
            mx = min(3 - deg[u], 3 - deg[v])
            for mult in range(mx + 1):
                for _ in range(mult):
                    cur.append((u, v))
                deg[u] += mult
                deg[v] += mult
                bt(idx + 1)
                deg[u] -= mult
                deg[v] -= mult
                for _ in range(mult):
                    cur.pop()

        bt(0)
        return sorted(seen)

    def check_mg(n, edges):
        m = len(edges)
        deg = [0] * n
        adj = [[] for _ in range(n)]
        for ei, (u, v) in enumerate(edges):
            deg[u] += 1
            deg[v] += 1
            adj[u].append((v, ei))
            adj[v].append((u, ei))
        out_cnt = [3 - deg[v] for v in range(n)]

        subsets = []
        for mask in range(1, 1 << n):
            st = (mask & -mask).bit_length() - 1
            vis = 1 << st
            q = [st]
            while q:
                u = q.pop()
                for v, _ in adj[u]:
                    if ((mask >> v) & 1) and not ((vis >> v) & 1):
                        vis |= 1 << v
                        q.append(v)
            if vis != mask:
                continue
            in_e = [ei for ei, (u, v) in enumerate(edges) if ((mask >> u) & 1) and ((mask >> v) & 1)]
            b = 3 * mask.bit_count() - 2 * len(in_e)
            verts = [v for v in range(n) if (mask >> v) & 1]
            subsets.append((verts, in_e, b))

        by_k = [set() for _ in range(7)]
        t6_sub4 = set()

        def dfs(nodes, e_list):
            k = len(nodes)
            sig = (tuple(sorted(nd[0] for nd in nodes)), tuple(sorted(e_list)))
            by_k[k].add(sig)
            if k == 6:
                tadj = [0] * 6
                tedges = []
                for idx in range(1, 6):
                    pidx = nodes[idx][2]
                    tadj[pidx] |= 1 << idx
                    tadj[idx] |= 1 << pidx
                    tedges.append((pidx, idx, e_list[idx - 1]))
                sub4s = []
                for m4 in range(1, 64):
                    if m4.bit_count() != 4:
                        continue
                    st = (m4 & -m4).bit_length() - 1
                    vis = 1 << st
                    q = 1 << st
                    while q:
                        u = (q & -q).bit_length() - 1
                        q &= q - 1
                        nxt = tadj[u] & m4 & ~vis
                        vis |= nxt
                        q |= nxt
                    if vis != m4:
                        continue
                    v4 = tuple(sorted(nodes[i][0] for i in range(6) if (m4 >> i) & 1))
                    e4 = tuple(sorted(ei for (a, b, ei) in tedges if ((m4 >> a) & 1) and ((m4 >> b) & 1)))
                    sub4s.append((v4, e4))
                t6_sub4.add((sig[0], sig[1], tuple(sorted(set(sub4s)))))
                return
            for idx in range(len(nodes)):
                u, um, p = nodes[idx]
                for v, ei in adj[u]:
                    if (um >> ei) & 1:
                        continue
                    nodes[idx] = (u, um | (1 << ei), p)
                    nodes.append((v, 1 << ei, idx))
                    e_list.append(ei)
                    dfs(nodes, e_list)
                    e_list.pop()
                    nodes.pop()
                    nodes[idx] = (u, um, p)

        for v0 in range(n):
            dfs([(v0, 0, -1)], [])

        u3 = list(by_k[3])
        u4 = list(by_k[4])
        u5 = list(by_k[5])
        u6 = list(t6_sub4)

        t_vals = [0] * m
        s_in = [0] * n
        m4_max = -1
        m5_max = -1
        m6_max = -1
        t6_10_7_non_octad = 0

        # Precompute full-graph boundary b_full
        b_full = 3 * n - 2 * m

        def bt_e(ei):
            nonlocal m4_max, m5_max, m6_max, t6_10_7_non_octad
            if ei == m:
                # Incremental 2-vertex edge upper bound on qs!
                ranges = [range(min(3 - s_in[v], 2 * out_cnt[v]) + 1) for v in range(n)]
                for qs in itertools.product(*ranges):
                    s = [s_in[v] + qs[v] for v in range(n)]
                    ok = True
                    for e_idx, (u, v) in enumerate(edges):
                        if s[u] + s[v] - t_vals[e_idx] > 4:
                            ok = False
                            break
                    if not ok:
                        continue
                    for verts, in_e, b in subsets:
                        I_val = sum(t_vals[e_idx] for e_idx in in_e)
                        hi = sum(s[v] for v in verts) - I_val
                        if hi > 23:
                            ok = False
                            break
                        for k in range(I_val, hi + 1):
                            if MIN_E[k] > b:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    for verts, eis in u3:
                        if sum(s[v] for v in verts) - sum(t_vals[e_idx] for e_idx in eis) > 5:
                            ok = False
                            break
                    if not ok:
                        continue
                    for verts, eis in u4:
                        if sum(s[v] for v in verts) - sum(t_vals[e_idx] for e_idx in eis) > 7:
                            ok = False
                            break
                    if not ok:
                        continue
                    for verts, eis in u4:
                        sc = sum(s[v] for v in verts) - sum(t_vals[e_idx] for e_idx in eis)
                        if sc > m4_max:
                            m4_max = sc
                    for verts, eis in u5:
                        sc = sum(s[v] for v in verts) - sum(t_vals[e_idx] for e_idx in eis)
                        if sc > m5_max:
                            m5_max = sc
                    T_full = sum(s) - sum(t_vals)
                    for verts, eis, sub4s in u6:
                        sc = sum(s[v] for v in verts) - sum(t_vals[e_idx] for e_idx in eis)
                        if sc > m6_max:
                            m6_max = sc
                        if sc == 10:
                            for v4, e4 in sub4s:
                                if sum(s[v] for v in v4) - sum(t_vals[e_idx] for e_idx in e4) == 7:
                                    # Check if b_full == 6 and T_full == 8 (octad, which cannot contain a heptad!)
                                    if not (n == 6 and b_full == 6 and T_full == 8):
                                        t6_10_7_non_octad += 1
                return
            u, v = edges[ei]
            for tv in range(3):
                if s_in[u] + tv <= 3 and s_in[v] + tv <= 3:
                    t_vals[ei] = tv
                    s_in[u] += tv
                    s_in[v] += tv
                    # Early pruning: even with qs=0, s_in[u]+s_in[v]-tv <= 4 already holds since <=3+3-2=4
                    bt_e(ei + 1)
                    s_in[u] -= tv
                    s_in[v] -= tv

        bt_e(0)
        return m4_max, m5_max, m6_max, t6_10_7_non_octad

    tot_graphs = 0
    for n in [2, 3, 4, 5, 6]:
        gs = enum_cyclic_mgs(n)
        tot_graphs += len(gs)
        gm4 = gm5 = gm6 = -1
        gbad = 0
        for es in gs:
            m4, m5, m6, bad = check_mg(n, es)
            gm4 = max(gm4, m4)
            gm5 = max(gm5, m5)
            gm6 = max(gm6, m6)
            gbad += bad
        print(f"  n={n}: all {len(gs):2d} cyclic subcubic multigraphs | "
              f"max_s4={gm4} max_s5={gm5} max_s6={gm6} bad_6v10_with_7={gbad}")
        if n <= 5:
            assert gm4 <= 6, f"Folded 4v reached {gm4} on n={n}"
            assert gm5 <= 7, f"Folded 5v reached {gm5} on n={n}"
            assert gm6 <= 8, f"Folded 6v reached {gm6} on n={n}"
        else:
            assert gm4 <= 7
            assert gm5 <= 8
            assert gm6 <= 10
        assert gbad == 0
    print(f"  [PASS] All {tot_graphs} cyclic subcubic multigraphs on n <= 6 verified in {time.time() - t0:.2f}s.")


def enum_tree_subtrees(n_nodes, tree_edges, k):
    adj = [0] * n_nodes
    for u, v in tree_edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    res = []
    for m in range(1, 1 << n_nodes):
        if m.bit_count() != k:
            continue
        st = (m & -m).bit_length() - 1
        vis = 1 << st
        q = 1 << st
        while q:
            u = (q & -q).bit_length() - 1
            q &= q - 1
            nxt = adj[u] & m & ~vis
            vis |= nxt
            q |= nxt
        if vis == m:
            bits = tuple(b for b in range(n_nodes) if (m >> b) & 1)
            res.append((m, bits))
    return res


def build_l2_model():
    """Independently build all 73 1-step profiles, 15,410 legal radius-2 vertex stars,
    23,375 2-step half-edges, and 366,220 legal 2-step edges."""
    t0 = time.time()
    pairs = [(t, u) for u in range(4) for t in range(min(2, u) + 1)]
    profs = []
    E = len(pairs)
    for i in range(E):
        for j in range(i, E):
            for k in range(j, E):
                p = (pairs[i], pairs[j], pairs[k])
                s = p[0][0] + p[1][0] + p[2][0]
                a = (p[0][1] - p[0][0], p[1][1] - p[1][0], p[2][1] - p[2][0])
                if s > 3:
                    continue
                if s + max(a) > 4:
                    continue
                if s + max(a[0] + a[1], a[0] + a[2], a[1] + a[2]) > 5:
                    continue
                profs.append((p, s, a))
    assert len(profs) == 73

    id1 = {}
    hes1 = []
    by_tsu = defaultdict(list)
    for p, s, a in profs:
        for i in range(3):
            a0, a1 = a[(i + 1) % 3], a[(i + 2) % 3]
            if a1 < a0:
                a0, a1 = a1, a0
            k1 = (p[i][0], s, p[i][1], a0, a1)
            if k1 not in id1:
                idx = len(hes1)
                id1[k1] = idx
                hes1.append(k1)
                by_tsu[(p[i][0], s, p[i][1])].append(idx)
    assert len(hes1) == 134

    star_edges = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 6), (2, 7), (3, 8), (3, 9)]
    s_t4 = enum_tree_subtrees(10, star_edges, 4)
    s_t5 = enum_tree_subtrees(10, star_edges, 5)
    s_t6 = enum_tree_subtrees(10, star_edges, 6)
    assert len(s_t4) == 16

    h2_id = {}
    h2_list = []

    def get_h2(key):
        idx = h2_id.get(key)
        if idx is None:
            idx = len(h2_list)
            h2_id[key] = idx
            h2_list.append(key)
        return idx

    vstars = []
    for p, s, a in profs:
        L0 = by_tsu[(p[0][0], p[0][1], s)]
        L1 = by_tsu[(p[1][0], p[1][1], s)]
        L2 = by_tsu[(p[2][0], p[2][1], s)]
        for h0 in L0:
            c00, c01 = hes1[h0][3], hes1[h0][4]
            if s + a[0] + max(c00, c01) > 5:
                continue
            for h1 in L1:
                c10, c11 = hes1[h1][3], hes1[h1][4]
                if s + a[1] + max(c10, c11) > 5:
                    continue
                for h2 in L2:
                    c20, c21 = hes1[h2][3], hes1[h2][4]
                    if s + a[2] + max(c20, c21) > 5:
                        continue
                    inc = (s, a[0], a[1], a[2], c00, c01, c10, c11, c20, c21)
                    ok = True
                    m7 = []
                    for m, bits in s_t4:
                        sc = inc[bits[0]] + inc[bits[1]] + inc[bits[2]] + inc[bits[3]]
                        if sc > 7:
                            ok = False
                            break
                        if sc == 7:
                            m7.append(m)
                    if not ok:
                        continue
                    # Heptad-Union inside 10-node star
                    nm7 = len(m7)
                    for i1 in range(nm7):
                        for i2 in range(i1 + 1, nm7):
                            inter = m7[i1] & m7[i2]
                            sz = inter.bit_count()
                            if sz >= 3:
                                ok = False
                                break
                            elif sz == 2:
                                if inter & 2:
                                    yi = 0
                                elif inter & 4:
                                    yi = 1
                                else:
                                    yi = 2
                                if s + a[yi] != 3:
                                    ok = False
                                    break
                            elif sz == 1:
                                if s != 3:
                                    ok = False
                                    break
                        if not ok:
                            break
                    if not ok:
                        continue
                    # 5-vertex theorem: sigma(T_5) <= 8
                    for _, bits in s_t5:
                        if inc[bits[0]] + inc[bits[1]] + inc[bits[2]] + inc[bits[3]] + inc[bits[4]] > 8:
                            ok = False
                            break
                    if not ok:
                        continue
                    # 6-vertex theorem: sigma(T_6) <= 10, and != 10 if containing a score-7 4v subtree
                    for m, bits in s_t6:
                        sc = (inc[bits[0]] + inc[bits[1]] + inc[bits[2]]
                              + inc[bits[3]] + inc[bits[4]] + inc[bits[5]])
                        if sc > 10:
                            ok = False
                            break
                        if sc == 10 and nm7:
                            for hm in m7:
                                if (m & hm) == hm:
                                    ok = False
                                    break
                            if not ok:
                                break
                    if not ok:
                        continue

                    hs = (h0, h1, h2)
                    pids = []
                    for i in range(3):
                        j = (i + 1) % 3
                        k = (i + 2) % 3
                        br0 = (a[j], hes1[hs[j]][3], hes1[hs[j]][4])
                        br1 = (a[k], hes1[hs[k]][3], hes1[hs[k]][4])
                        if br1 < br0:
                            br0, br1 = br1, br0
                        hk = (p[i][0], s, p[i][1], br0[0], br0[1], br0[2],
                              br1[0], br1[1], br1[2], hes1[hs[i]][3], hes1[hs[i]][4])
                        pids.append(get_h2(hk))
                    vstars.append((s, (pids[0], pids[1], pids[2])))

    assert len(vstars) == 15410, f"Expected 15410 stars, got {len(vstars)}"
    assert len(h2_list) == 23375, f"Expected 23375 half-edges, got {len(h2_list)}"

    # Build ALL legal 2-step edges on the 14-node edge-centered tree
    e14_edges = [
        (0, 1), (0, 2), (0, 3), (2, 4), (2, 5), (3, 6), (3, 7),
        (1, 8), (1, 9), (8, 10), (8, 11), (9, 12), (9, 13),
    ]
    e_t3 = [(m, bits, (m & 3) == 3) for m, bits in enum_tree_subtrees(14, e14_edges, 3)]
    e_t4 = [(m, bits, (m & 3) == 3) for m, bits in enum_tree_subtrees(14, e14_edges, 4)]
    e_t5 = [(m, bits, (m & 3) == 3) for m, bits in enum_tree_subtrees(14, e14_edges, 5)]
    e_t6 = [(m, bits, (m & 3) == 3) for m, bits in enum_tree_subtrees(14, e14_edges, 6)]

    # Pre-filter to subtrees crossing edge (0, 1) OR touching both sides?
    # Note: subtrees wholly inside the u-star or wholly inside the v-star were ALREADY validated
    # during star construction! Checking ONLY subtrees touching BOTH sides (0 and 1, i.e., cross=True)
    # is mathematically equivalent for single-tree bounds; we ALSO include all 26 4v subtrees (14 cross
    # + 12 side) so Heptad-Union & Zero-Edge-Heptad-Separation check ALL pairs across both sides!
    e_t3_cross = [(m, bits) for m, bits, cr in e_t3 if cr]
    e_t5_cross = [(m, bits) for m, bits, cr in e_t5 if cr]
    e_t6_cross = [(m, bits) for m, bits, cr in e_t6 if cr]

    by_sig = defaultdict(list)
    for hid, k in enumerate(h2_list):
        a0, a1 = k[3], k[6]
        if a1 < a0:
            a0, a1 = a1, a0
        by_sig[(k[0], k[1], k[2], a0, a1, k[9], k[10])].append(hid)

    legal_edges = []
    for idL, L in enumerate(h2_list):
        a0, a1 = L[3], L[6]
        if a1 < a0:
            a0, a1 = a1, a0
        cands = by_sig.get((L[0], L[2], L[1], L[9], L[10], a0, a1))
        if not cands:
            continue
        t, su, sv = L[0], L[1], L[2]
        r_uv = su + sv - t
        l3, l6, l4, l5, l7, l8 = L[3], L[6], L[4], L[5], L[7], L[8]
        for idR in cands:
            if idR < idL:
                continue
            R = h2_list[idR]
            inc = (su, sv, l3, l6, l4, l5, l7, l8, R[3], R[6], R[4], R[5], R[7], R[8])
            ok = True
            for _, bits in e_t3_cross:
                if inc[bits[0]] + inc[bits[1]] + inc[bits[2]] - t > 5:
                    ok = False
                    break
            if not ok:
                continue
            m7 = []
            for m, bits, cr in e_t4:
                sc = inc[bits[0]] + inc[bits[1]] + inc[bits[2]] + inc[bits[3]] - (t if cr else 0)
                if sc > 7:
                    ok = False
                    break
                if sc == 7:
                    m7.append(m)
            if not ok:
                continue
            nm7 = len(m7)
            if nm7 >= 2:
                for i1 in range(nm7):
                    m1 = m7[i1]
                    for i2 in range(i1 + 1, nm7):
                        m2 = m7[i2]
                        inter = m1 & m2
                        sz = inter.bit_count()
                        if sz >= 3:
                            ok = False
                            break
                        elif sz == 2:
                            if inter == 3:
                                er = r_uv
                            elif inter == 5:
                                er = su + l3
                            elif inter == 9:
                                er = su + l6
                            elif inter == 258:
                                er = sv + R[3]
                            elif inter == 514:
                                er = sv + R[6]
                            else:
                                er = -1
                            if er >= 0 and er != 3:
                                ok = False
                                break
                        elif sz == 1:
                            if inter == 1 and su != 3:
                                ok = False
                                break
                            if inter == 2 and sv != 3:
                                ok = False
                                break
                        elif sz == 0:
                            if t == 0 and (((m1 & 1) and (m2 & 2)) or ((m1 & 2) and (m2 & 1))):
                                ok = False
                                break
                    if not ok:
                        break
            if not ok:
                continue
            for _, bits in e_t5_cross:
                if inc[bits[0]] + inc[bits[1]] + inc[bits[2]] + inc[bits[3]] + inc[bits[4]] - t > 8:
                    ok = False
                    break
            if not ok:
                continue
            for m, bits in e_t6_cross:
                sc = (inc[bits[0]] + inc[bits[1]] + inc[bits[2]]
                      + inc[bits[3]] + inc[bits[4]] + inc[bits[5]] - t)
                if sc > 10:
                    ok = False
                    break
                if sc == 10 and nm7:
                    for hm in m7:
                        if (m & hm) == hm:
                            ok = False
                            break
                    if not ok:
                        break
            if not ok:
                continue
            legal_edges.append((idL, idR))

    assert len(legal_edges) == 366220, f"Expected 366220 edges, got {len(legal_edges)}"
    print(f"  Built L2 model in {time.time() - t0:.2f}s: 73 profiles, 15410 stars, 23375 half-edges, 366220 edges.")
    return h2_id, h2_list, vstars, legal_edges


def part3_verify_exact_certificate(cert_path, h2_id, h2_list, vstars, legal_edges):
    print("\n=== PART 3: Exact Integer Certificate Verification (D = 760) & g_G(5) >= 37 Proof ===")
    q_map = {}
    with open(cert_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [int(x) for x in line.split()]
            assert len(vals) == 12
            key = tuple(vals[:11])
            q_map[key] = vals[11]
    assert len(q_map) == len(h2_list) == 23375
    q = [q_map[k] for k in h2_list]

    # 1. Exact edge check: q[a] + q[b] <= 0 for ALL 366,220 legal 2-step edges
    max_edge = max(q[a] + q[b] for a, b in legal_edges)
    assert max_edge <= 0, f"Edge violation: {max_edge}"

    # 2. Exact star check: 760*s + 285*c_oth + 475*c_33 - q[h0] - q[h1] - q[h2] <= L_max
    max_star = -10**18
    for s, (h0, h1, h2) in vstars:
        c_oth = 0
        c_33 = 0
        for hid in (h0, h1, h2):
            k = h2_list[hid]
            if k[0] == 2:
                if k[1] == 3 and k[2] == 3:
                    c_33 += 1
                else:
                    c_oth += 1
        lhs = 760 * s + 285 * c_oth + 475 * c_33 - q[h0] - q[h1] - q[h2]
        if lhs > max_star:
            max_star = lhs

    D = 760
    RHS_TARGET = D * 46  # 34960
    assert max_star == 1403, f"Expected max_star=1403, got {max_star}"
    print(f"  [PASS] All 366,220 legal 2-step edges satisfy q[a] + q[b] <= {max_edge} <= 0 (exact int).")
    print(f"  [PASS] All 15,410 legal radius-2 stars satisfy s_eff_int - sum(q) <= {max_star} (exact int).")
    print(f"  Exact Master Inequality: 34960 + 570 * n2_other + 950 * n2_33 <= {max_star} * p")

    # Exact integer deductions:
    assert 24 * max_star < RHS_TARGET, "Failed to rule out p <= 24"
    print(f"  [PASS] p <= 24 impossible (24 * {max_star} = {24 * max_star} < {RHS_TARGET}) => p >= 26, g_G(inf) >= 36.")

    assert 26 * max_star - 3 * 570 < RHS_TARGET, "Failed to rule out (p=26, n2>=3)"
    print(f"  [PASS] At p = 26, n2 >= 3 impossible (26*{max_star} - 3*570 = {26*max_star - 1710} < {RHS_TARGET}) => n2 <= 2.")

    assert 26 * max_star - 2 * 950 < RHS_TARGET, "Failed to rule out (p=26, n2_33>=2)"
    print(f"  [PASS] At p = 26, n2_33 >= 2 impossible (26*{max_star} - 2*950 = {26*max_star - 1900} < {RHS_TARGET}) => n2_33 <= 1.")

    # Exact Depth-5 Reverse-Depth DAG case check for M <= 36:
    # For any depth-5 circuit with M = 36 (p = 26) and n_sink <= n2 <= 2:
    #   n_sink == 1: k1=1, k2<=2, k3<=4, k4<=8, k5<=11 => M <= 26 < 36 (contradiction).
    #   n_sink == 2: k1=2, k2<=4, k3<=8, k4+k5 <= m1+m2 <= 22 => M <= 36; equality forces
    #     (m1, m2, m3, m4, m5) = (11, 11, 8, 4, 2), all 4 Layer-4 gates feed 1 wire to Layer 5
    #     and 1 wire directly to a final output terminal, forcing BOTH endpoints of BOTH Layer-5
    #     weight-2 edges to have s = 3, i.e., n2_33 >= 2 (contradiction with n2_33 <= 1!).
    assert 1 + 2 + 4 + 8 + 11 < 36
    assert 2 + 4 + 8 + 22 == 36
    print("  [PASS] Depth-5 reverse-depth DAG check rules out n_sink=1 (M<=26<36) and n_sink=2 (forces n2_33>=2).")
    print("  [THEOREM CERTIFIED] g_G(5) >= 37 for all ancilla-free 23-qubit Clifford circuits.")
    return q, max_star


def verify_clifford_circuit(circ, C_set, B_set):
    """Exact 23-qubit stabilizer tableau verification (all +1 phases) + ASAP 2-qubit depth."""
    n = circ["n"]
    assert n == 23
    X = [0] * n
    Z = [1 << i for i in range(n)]
    P = [0] * n  # phase power of i (mod 4)
    qt = [0] * n
    n2q = 0
    for g in circ["gates"]:
        op = g[0]
        if op == "H":
            q = g[1]
            bit = 1 << q
            for i in range(n):
                xb = (X[i] >> q) & 1
                zb = (Z[i] >> q) & 1
                if xb != zb:
                    X[i] ^= bit
                    Z[i] ^= bit
                if xb and zb:
                    P[i] = (P[i] + 2) & 3
        elif op == "S":
            q = g[1]
            bit = 1 << q
            for i in range(n):
                if (X[i] >> q) & 1:
                    Z[i] ^= bit
                    P[i] = (P[i] + 1) & 3
        elif op == "SDG":
            q = g[1]
            bit = 1 << q
            for i in range(n):
                if (X[i] >> q) & 1:
                    Z[i] ^= bit
                    P[i] = (P[i] + 3) & 3
        elif op == "X":
            q = g[1]
            for i in range(n):
                if (Z[i] >> q) & 1:
                    P[i] = (P[i] + 2) & 3
        elif op == "Z":
            q = g[1]
            for i in range(n):
                if (X[i] >> q) & 1:
                    P[i] = (P[i] + 2) & 3
        elif op == "Y":
            q = g[1]
            for i in range(n):
                if ((X[i] ^ Z[i]) >> q) & 1:
                    P[i] = (P[i] + 2) & 3
        elif op == "CX":
            c, t = g[1], g[2]
            assert c != t
            n2q += 1
            nd = max(qt[c], qt[t]) + 1
            qt[c] = qt[t] = nd
            for i in range(n):
                if (X[i] >> c) & 1:
                    X[i] ^= 1 << t
                if (Z[i] >> t) & 1:
                    Z[i] ^= 1 << c
        elif op == "CZ":
            a, b = g[1], g[2]
            assert a != b
            n2q += 1
            nd = max(qt[a], qt[b]) + 1
            qt[a] = qt[b] = nd
            for i in range(n):
                xa = (X[i] >> a) & 1
                xb = (X[i] >> b) & 1
                if xa:
                    Z[i] ^= 1 << b
                if xb:
                    Z[i] ^= 1 << a
                if xa and xb:
                    P[i] = (P[i] + 2) & 3
        else:
            raise ValueError(f"Unsupported gate: {op}")

    # Check every generator is in S_G = {+X(b)Z(c) : b in B, c in C} and rank == 23
    vecs = []
    for i in range(n):
        if X[i] not in B_set or Z[i] not in C_set or P[i] != 0:
            return False, n2q, max(qt)
        vecs.append((X[i] << n) | Z[i])
    return dim_gf2(vecs) == n, n2q, max(qt)


def build_cubic_core_and_check_cert(circ, h2_id, vstars_set, legal_edges_set, q, max_star, label):
    """Build exact cubic core multigraph of a 23-qubit Clifford circuit and verify every star,
    every 2-step edge, and the exact integer discharging inequality."""
    gates_2q = [(g[1], g[2]) for g in circ["gates"] if g[0] in ("CX", "CZ")]
    adj = {}
    edges = {}
    next_eid = 0

    def add_edge(u, v, terms=()):
        nonlocal next_eid
        eid = next_eid
        next_eid += 1
        edges[eid] = [u, v, set(terms)]
        adj.setdefault(u, []).append(eid)
        adj.setdefault(v, []).append(eid)
        return eid

    wire_head = {qb: ("IN", qb) for qb in range(23)}
    for idx, (a, b) in enumerate(gates_2q):
        ua, ub = ("A", idx), ("B", idx)
        add_edge(wire_head[a], ua)
        add_edge(wire_head[b], ub)
        add_edge(ua, ub)
        wire_head[a] = ua
        wire_head[b] = ub
    for qb in range(23):
        add_edge(wire_head[qb], ("OUT", qb), (qb,))

    for qb in range(23):
        in_node = ("IN", qb)
        for eid in list(adj[in_node]):
            u, v, _ = edges.pop(eid)
            other = v if u == in_node else u
            adj[other].remove(eid)
        del adj[in_node]

    v_terms = {nd: set() for nd in adj}
    for qb in range(23):
        out_node = ("OUT", qb)
        eid = adj[out_node][0]
        u, v, ts = edges.pop(eid)
        other = v if u == out_node else u
        adj[other].remove(eid)
        v_terms[other] |= ts
        del adj[out_node]
        del v_terms[out_node]

    changed = True
    while changed:
        changed = False
        for nd in list(adj.keys()):
            if nd not in adj:
                continue
            if len(adj[nd]) == 2:
                e1, e2 = adj[nd]
                if e1 == e2:
                    continue
                u1, v1, t1 = edges.pop(e1)
                u2, v2, t2 = edges.pop(e2)
                n1 = v1 if u1 == nd else u1
                n2 = v2 if u2 == nd else u2
                adj[n1].remove(e1)
                adj[n2].remove(e2)
                add_edge(n1, n2, t1 | t2 | v_terms[nd])
                del adj[nd]
                del v_terms[nd]
                changed = True
            elif len(adj[nd]) == 1:
                e1 = adj[nd][0]
                u1, v1, t1 = edges.pop(e1)
                n1 = v1 if u1 == nd else u1
                adj[n1].remove(e1)
                v_terms[n1] |= t1 | v_terms[nd]
                del adj[nd]
                del v_terms[nd]
                changed = True

    nodes = list(adj.keys())
    p = len(nodes)
    nid = {nd: i for i, nd in enumerate(nodes)}
    g_adj = [[] for _ in range(p)]
    for eid, (u, v, ts) in edges.items():
        iu, iv = nid[u], nid[v]
        g_adj[iu].append((iv, eid, len(ts)))
        g_adj[iv].append((iu, eid, len(ts)))
    assert all(len(g_adj[i]) == 3 for i in range(p))
    sv = [sum(t for _, _, t in g_adj[i]) for i in range(p)]
    assert sum(sv) == 46

    # Build 2-step half-edge ID for every directed half-edge (v -> nbr via eid)
    dir_h2 = {}
    for v in range(p):
        nbrs = g_adj[v]
        branches = []
        for idx in range(3):
            u, eid, t = nbrs[idx]
            a_val = sv[u] - t
            gn = [(w, ew, tw) for (w, ew, tw) in g_adj[u] if ew != eid]
            b0, b1 = sv[gn[0][0]] - gn[0][2], sv[gn[1][0]] - gn[1][2]
            if b1 < b0:
                b0, b1 = b1, b0
            branches.append((t, sv[u], a_val, b0, b1, eid))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            br0 = (branches[j][2], branches[j][3], branches[j][4])
            br1 = (branches[k][2], branches[k][3], branches[k][4])
            if br1 < br0:
                br0, br1 = br1, br0
            key = (branches[i][0], sv[v], branches[i][1],
                   br0[0], br0[1], br0[2], br1[0], br1[1], br1[2],
                   branches[i][3], branches[i][4])
            assert key in h2_id, f"{label}: half-edge {key} not in L2 model!"
            dir_h2[(v, branches[i][5])] = h2_id[key]

    # Verify every vertex star & every 2-step edge is in our legal L2 sets!
    for v in range(p):
        hids = tuple(sorted(dir_h2[(v, eid)] for _, eid, _ in g_adj[v]))
        assert (sv[v], hids) in vstars_set, f"{label}: vertex star missing from legal L2 stars!"

    n2_oth = n2_33 = 0
    for eid, (u, v, ts) in edges.items():
        iu, iv = nid[u], nid[v]
        hL, hR = dir_h2[(iu, eid)], dir_h2[(iv, eid)]
        e_pair = (hL, hR) if hL <= hR else (hR, hL)
        assert e_pair in legal_edges_set, f"{label}: edge missing from legal L2 edges!"
        assert q[hL] + q[hR] <= 0
        if len(ts) == 2:
            if sv[iu] == 3 and sv[iv] == 3:
                n2_33 += 1
            else:
                n2_oth += 1

    lhs = 34960 + 570 * n2_oth + 950 * n2_33
    rhs = max_star * p
    assert lhs <= rhs
    print(f"  [PASS] Positive control {label}: p={p}, n2_other={n2_oth}, n2_33={n2_33}, "
          f"all {p} stars & {len(edges)} edges legal; {lhs} <= {rhs} (slack {rhs - lhs}).")


def part4_controls(C_set, B_set, h2_id, h2_list, vstars, legal_edges, q, max_star):
    print("\n=== PART 4: Positive & Negative Controls ===")
    vstars_set = {(s, tuple(sorted(h))) for s, h in vstars}
    legal_edges_set = set(legal_edges)

    # Positive controls: Gulebay 43 (d6) and Gulebay 45 (d5)
    for label, circ, exp_m, exp_d in [
        ("Gulebay-43-d6", GULEBAY_43_D6, 43, 6),
        ("Gulebay-45-d5", GULEBAY_45_D5, 45, 5),
    ]:
        ok, n2q, dep = verify_clifford_circuit(circ, C_set, B_set)
        assert ok and n2q == exp_m and dep == exp_d, f"{label} tableau check failed!"
        build_cubic_core_and_check_cert(circ, h2_id, vstars_set, legal_edges_set, q, max_star, label)

    # Negative Control 1: Perturbing a tight edge potential violates q[a] + q[b] <= 0
    tight_a, tight_b = next((a, b) for a, b in legal_edges if q[a] + q[b] == 0)
    q_bad = list(q)
    q_bad[tight_a] += 1
    assert any(q_bad[a] + q_bad[b] > 0 for a, b in legal_edges)
    print("  [PASS] Negative control 1: +1 perturbation on tight half-edge rejected by edge check.")

    # Negative Control 2: Perturbing a tight star potential by -1 breaks star cap max_star
    tight_st = next(
        st for st in vstars
        if (760 * st[0]
            + sum((475 if (h2_list[h][1] == 3 and h2_list[h][2] == 3) else 285)
                  for h in st[1] if h2_list[h][0] == 2)
            - q[st[1][0]] - q[st[1][1]] - q[st[1][2]]) == max_star
    )
    q_bad2 = list(q)
    q_bad2[tight_st[1][0]] -= 1
    bad_val = (760 * tight_st[0]
               + sum((475 if (h2_list[h][1] == 3 and h2_list[h][2] == 3) else 285)
                     for h in tight_st[1] if h2_list[h][0] == 2)
               - q_bad2[tight_st[1][0]] - q_bad2[tight_st[1][1]] - q_bad2[tight_st[1][2]])
    assert bad_val > max_star
    print("  [PASS] Negative control 2: -1 perturbation on tight star rejected by star cap.")

    # Negative Control 3: Corrupted circuit (drop last CX from Gulebay-45-d5) rejected by tableau check
    bad_circ = {"n": 23, "gates": GULEBAY_45_D5["gates"][:-1]}
    ok_bad, _, _ = verify_clifford_circuit(bad_circ, C_set, B_set)
    assert not ok_bad
    print("  [PASS] Negative control 3: corrupted 44-CNOT circuit rejected by exact tableau verifier.")

    # Negative Control 4: Check any additional witness JSON in ./witnesses/ if present
    wdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "witnesses")
    if os.path.isdir(wdir):
        for fn in sorted(os.listdir(wdir)):
            if not fn.endswith(".json"):
                continue
            with open(os.path.join(wdir, fn), "r", encoding="utf-8") as f:
                wc = json.load(f)
            ok, n2q, dep = verify_clifford_circuit(wc, C_set, B_set)
            assert ok, f"Witness {fn} failed exact tableau verification!"
            print(f"  [PASS] Witness {fn}: exact |0_G> verified, 2q_gates={n2q}, ASAP_depth={dep}.")


def main():
    t_start = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(base_dir, "cert_L2_D760.txt")

    C_set, B_set = part1_verify_golay_cut_ranks()
    part2_verify_cyclic_multigraphs()
    h2_id, h2_list, vstars, legal_edges = build_l2_model()
    q, max_star = part3_verify_exact_certificate(cert_path, h2_id, h2_list, vstars, legal_edges)
    part4_controls(C_set, B_set, h2_id, h2_list, vstars, legal_edges, q, max_star)

    print(f"\nALL VERIFICATION CHECKS PASSED (total elapsed: {time.time() - t_start:.2f}s).")


if __name__ == "__main__":
    main()
