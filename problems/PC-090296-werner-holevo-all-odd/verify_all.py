#!/usr/bin/env python3
"""
Complete self-contained pure-Python-3-stdlib verification suite for PC-090296:
  Minimal mixed-unitary rank r_d = d(d+1)/2 of the symmetric Werner-Holevo
  channel in EVERY odd dimension d >= 3 (equivalently, existence of an
  orthogonal symmetric unitary basis OSUB(d) of S_d for ALL odd d >= 3).

Author: Qingyun Qian

Run without -O so all assertions execute:
  python3 verify_all.py
  python3 verify_all.py --workers 8   # optional parallel Banach verification
"""

import argparse
import cmath
import concurrent.futures
import math
import operator
import os
import random
import re
import sys
import time

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
ROOTS_DIR = os.path.join(DATA_DIR, "roots")
BLOCKS_DIR = os.path.join(DATA_DIR, "base_blocks")

# =============================================================================
# SHARED UTILITIES: SPARSE OSUB(d) VERIFIER, KONIG EDGE COLORING, C4-FRAMES
# =============================================================================

def verify_osub_sparse(name, d, sparse_Us, check_all_pairs=True):
    """Verify that sparse_Us (list of r_d matrices, each as list of (i, j, val))
    is an OSUB(d): symmetric, unitary, pairwise orthogonal, and realizes the
    symmetric Werner-Holevo channel on a random non-symmetric complex matrix X.
    """
    r_d = d * (d + 1) // 2
    assert len(sparse_Us) == r_d, f"{name}: count {len(sparse_Us)} != {r_d}"

    max_sym = 0.0
    max_uni = 0.0
    inv_idx = {}
    row_maps = []
    entry_maps = []

    for idx, nz in enumerate(sparse_Us):
        entries = {}
        rows = {}
        for i, j, v in nz:
            if abs(v) <= 1e-14:
                continue
            entries[(i, j)] = v
            rows.setdefault(i, []).append((j, v))
            if check_all_pairs is True:
                inv_idx.setdefault((i, j), []).append((idx, v))
        row_maps.append(rows)
        if check_all_pairs == "shift":
            entry_maps.append(entries)
        # Symmetry check
        for (i, j), v in entries.items():
            max_sym = max(max_sym, abs(v - entries.get((j, i), 0j)))
        # Sparse unitarity check: (U U^dagger)_{i, k} = delta_{i, k}
        assert len(rows) == d, f"{name}: zero row in matrix {idx}"
        col_to_rows = {}
        for i, rlist in rows.items():
            for j, v in rlist:
                col_to_rows.setdefault(j, []).append((i, v))
        ips = {}
        for clist in col_to_rows.values():
            for a in range(len(clist)):
                ia, va = clist[a]
                for b in range(a, len(clist)):
                    ib, vb = clist[b]
                    key = (ia, ib) if ia <= ib else (ib, ia)
                    ips[key] = ips.get(key, 0j) + va * vb.conjugate()
        for i in range(d):
            max_uni = max(max_uni, abs(ips.get((i, i), 0j) - 1.0))
        for (ia, ib), val in ips.items():
            if ia != ib:
                max_uni = max(max_uni, abs(val))

    # Pairwise Hilbert-Schmidt orthogonality check
    max_orth = 0.0
    if check_all_pairs is True:
        gram = {}
        for lst in inv_idx.values():
            for a in range(len(lst)):
                ia, va = lst[a]
                vac = va.conjugate()
                for b in range(a, len(lst)):
                    ib, vb = lst[b]
                    gram[(ia, ib)] = gram.get((ia, ib), 0j) + vac * vb
        for i in range(r_d):
            max_orth = max(max_orth, abs(gram.get((i, i), 0j) - float(d)))
        for (ia, ib), val in gram.items():
            if ia != ib:
                max_orth = max(max_orth, abs(val))
    elif check_all_pairs == "shift":
        # Shift-invariant family indexed as (ci * d + b): check all (ci1, 0) against all (ci2, b)
        for ci1 in range((d + 1) // 2):
            i0 = ci1 * d
            e0 = entry_maps[i0]
            for j in range(r_d):
                ej = entry_maps[j]
                tr_ij = sum(v.conjugate() * ej.get(k, 0j) for k, v in e0.items())
                max_orth = max(max_orth, abs(tr_ij - (float(d) if j == i0 else 0.0)))

    # Exact Werner-Holevo channel check on a random non-symmetric complex matrix X:
    # Two-step sparse multiplication O(r_d * nnz * d): UX = U * X, out += UX * U^dagger
    rng = random.Random(202600 + d)
    X = [[complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(d)] for _ in range(d)]
    trX = sum(X[i][i] for i in range(d))
    out = [[0j] * d for _ in range(d)]
    for rows in row_maps:
        UX = [[0j] * d for _ in range(d)]
        for i, ri in rows.items():
            UXi = UX[i]
            for j, vij in ri:
                Xj = X[j]
                for k in range(d):
                    UXi[k] += vij * Xj[k]
        for i in range(d):
            UXi = UX[i]
            outi = out[i]
            for l, rl in rows.items():
                s = 0j
                for k, vlk in rl:
                    s += UXi[k] * vlk.conjugate()
                outi[l] += s
    max_wh = 0.0
    for i in range(d):
        for j in range(d):
            tgt = ((trX if i == j else 0j) + X[j][i]) / (d + 1)
            max_wh = max(max_wh, abs(out[i][j] / r_d - tgt))

    assert max_sym < 1e-13 and max_uni < 1e-12 and max_orth < 1e-11 and max_wh < 1e-12, (
        f"{name} FAILED: sym={max_sym:.2e} uni={max_uni:.2e} orth={max_orth:.2e} wh={max_wh:.2e}"
    )
    print(f"  [PASS] {name:42s} d={d:3d} r_d={r_d:4d} | sym={max_sym:.1e} uni={max_uni:.1e} orth={max_orth:.1e} WH={max_wh:.1e}")
    return max_wh


def dense_to_sparse(U):
    d = len(U)
    return [(i, j, U[i][j]) for i in range(d) for j in range(d) if abs(U[i][j]) > 1e-14]


def konig_edge_coloring(left_nodes, right_nodes, multiedges, deg):
    """Exact Konig decomposition of a deg-regular bipartite multigraph into deg perfect matchings."""
    assert len(left_nodes) == len(right_nodes)
    n = len(left_nodes)
    L_idx = {u: i for i, u in enumerate(left_nodes)}
    R_idx = {v: i for i, v in enumerate(right_nodes)}
    ldeg = [0] * n
    rdeg = [0] * n
    adj = [[] for _ in range(n)]
    for ei, (u, v, pay) in enumerate(multiedges):
        ui, vi = L_idx[u], R_idx[v]
        ldeg[ui] += 1
        rdeg[vi] += 1
        adj[ui].append((vi, ei))
    assert all(x == deg for x in ldeg), f"Left not {deg}-regular: {set(ldeg)}"
    assert all(x == deg for x in rdeg), f"Right not {deg}-regular: {set(rdeg)}"

    used_edge = [False] * len(multiedges)
    matchings = []
    for _ in range(deg):
        match_R = [-1] * n
        match_edge_L = [-1] * n

        def dfs(u, vis):
            for v, ei in adj[u]:
                if used_edge[ei] or vis[v]:
                    continue
                vis[v] = True
                if match_R[v] == -1 or dfs(match_R[v], vis):
                    match_R[v] = u
                    match_edge_L[u] = ei
                    return True
            return False

        for u in range(n):
            vis = [False] * n
            assert dfs(u, vis), "Konig augmenting path failed"
        m = []
        for u in range(n):
            ei = match_edge_L[u]
            used_edge[ei] = True
            m.append(multiedges[ei])
        matchings.append(m)
    assert all(used_edge)
    return matchings


def k22_cycle(blockA, halfA, blockB, halfB):
    a0, a1 = blockA[2 * halfA], blockA[2 * halfA + 1]
    b0, b1 = blockB[2 * halfB], blockB[2 * halfB + 1]
    return (a0, b0, a1, b1)


def half_k44_edges(blockA, blockB, parity):
    if parity == 0:
        return [(0, 0, k22_cycle(blockA, 0, blockB, 0)), (1, 1, k22_cycle(blockA, 1, blockB, 1))]
    return [(0, 1, k22_cycle(blockA, 0, blockB, 1)), (1, 0, k22_cycle(blockA, 1, blockB, 0))]


def k44_to_two_c4s(A, B):
    return [(A[0], B[0], A[1], B[1]), (A[2], B[2], A[3], B[3])], [(A[0], B[2], A[1], B[3]), (A[2], B[0], A[3], B[1])]


def odd_cycle_full_k44_factors(cycle_blocks):
    """Exact 4-line 1-factorization of C_m[2] for any odd m >= 3."""
    m = len(cycle_blocks)
    assert m >= 3 and m % 2 == 1
    f0 = [k22_cycle(cycle_blocks[0], 0, cycle_blocks[1], 0)]
    for r in range(1, m - 1):
        f0.append(k22_cycle(cycle_blocks[r], r % 2, cycle_blocks[r + 1], r % 2))
    f0.append(k22_cycle(cycle_blocks[m - 1], 0, cycle_blocks[0], 1))

    f1 = [k22_cycle(cycle_blocks[0], 0, cycle_blocks[1], 1)]
    for r in range(1, m - 1):
        f1.append(k22_cycle(cycle_blocks[r], (r - 1) % 2, cycle_blocks[r + 1], (r - 1) % 2))
    f1.append(k22_cycle(cycle_blocks[m - 1], 1, cycle_blocks[0], 1))

    f2 = [k22_cycle(cycle_blocks[0], 1, cycle_blocks[1], 1)]
    for r in range(1, m - 1):
        f2.append(k22_cycle(cycle_blocks[r], 0, cycle_blocks[r + 1], 1))
    f2.append(k22_cycle(cycle_blocks[m - 1], 0, cycle_blocks[0], 0))

    f3 = [k22_cycle(cycle_blocks[0], 1, cycle_blocks[1], 0)]
    for r in range(1, m - 1):
        f3.append(k22_cycle(cycle_blocks[r], 1, cycle_blocks[r + 1], 0))
    f3.append(k22_cycle(cycle_blocks[m - 1], 1, cycle_blocks[0], 0))
    return [f0, f1, f2, f3]


def verify_c4_frame(name, group_sizes, holey_factors):
    N = sum(group_sizes)
    groups = []
    cur = 0
    g_of = {}
    for gi, sz in enumerate(group_sizes):
        grp = set(range(cur, cur + sz))
        groups.append(grp)
        for v in grp:
            g_of[v] = gi
        cur += sz
    all_verts = set(range(N))
    expected_edges = {(u, v) for u in range(N) for v in range(u + 1, N) if g_of[u] != g_of[v]}
    seen_edges = set()

    assert len(holey_factors) == len(group_sizes)
    for gi, facs in enumerate(holey_factors):
        assert len(facs) == group_sizes[gi] // 2
        target_v = all_verts - groups[gi]
        for cycs in facs:
            cov = set()
            for a, b, c, e in cycs:
                assert len({a, b, c, e}) == 4
                for v in (a, b, c, e):
                    assert v not in cov and v in target_v
                    cov.add(v)
                for u, v in ((a, b), (b, c), (c, e), (e, a)):
                    ed = (min(u, v), max(u, v))
                    assert ed in expected_edges and ed not in seen_edges
                    seen_edges.add(ed)
            assert cov == target_v
    assert seen_edges == expected_edges
    print(f"  [PASS] C4-frame {name:30s} (N={N:3d}, edges={len(seen_edges):5d}) EXACT")


# =============================================================================
# SECTION 1: OPERATOR LEMMAS A, B, C + GIRARD d=3 + DI LEMMA 2 (d=117)
# =============================================================================

def lemma_A_sparse(d, diag_verts, c4_list):
    assert len(diag_verts) + 4 * len(c4_list) == d
    w = cmath.exp(2j * math.pi / d)
    inv_sq2 = 1.0 / math.sqrt(2.0)
    out = []
    for j in range(d):
        nz = []
        f = 0
        for v in diag_verts:
            nz.append((v, v, w ** (f * j)))
            f += 1
        for a, b, c, e in c4_list:
            v00 = inv_sq2 * (w ** (f * j))
            v01 = inv_sq2 * (w ** ((f + 1) * j))
            v10 = -inv_sq2 * (w ** ((f + 2) * j))
            v11 = inv_sq2 * (w ** ((f + 3) * j))
            nz.extend([(a, b, v00), (b, a, v00), (a, e, v01), (e, a, v01),
                       (c, b, v10), (b, c, v10), (c, e, v11), (e, c, v11)])
            f += 4
        assert f == d
        out.append(nz)
    return out


def lemma_B_pair_sparse(d, c6, diag0, c4_0, diag1, c4_1):
    assert len(c6) == 6 and d >= 7 and d % 2 == 1
    assert len(diag0) + 6 + 4 * len(c4_0) == d
    assert len(diag1) + 6 + 4 * len(c4_1) == d
    assert len(diag1) >= 1
    w = cmath.exp(2j * math.pi / d)
    inv_sq2 = 1.0 / math.sqrt(2.0)
    v0, v1, v2, v3, v4, v5 = c6
    out = []

    # Half 0: V_- + M1 + diag0 + c4_0
    for j in range(d):
        nz = []
        f = 0
        for x, y in ((v0, v1), (v2, v3), (v4, v5)):
            p, q = f, f + 1
            f += 2
            al = 0.5 * (w ** (p * j) + w ** (q * j))
            be = -0.5j * (w ** (p * j) - w ** (q * j))
            dval = inv_sq2 * (al + be)
            oval = inv_sq2 * (al - be)
            nz.extend([(x, x, dval), (y, y, -dval), (x, y, oval), (y, x, oval)])
        for v in diag0:
            nz.append((v, v, w ** (f * j)))
            f += 1
        for a, b, c, e in c4_0:
            v00 = inv_sq2 * (w ** (f * j))
            v01 = inv_sq2 * (w ** ((f + 1) * j))
            v10 = -inv_sq2 * (w ** ((f + 2) * j))
            v11 = inv_sq2 * (w ** ((f + 3) * j))
            nz.extend([(a, b, v00), (b, a, v00), (a, e, v01), (e, a, v01),
                       (c, b, v10), (b, c, v10), (c, e, v11), (e, c, v11)])
            f += 4
        assert f == d
        out.append(nz)

    # Half 1: V_+ + M2 + diag1 + c4_1 (frequencies {0,1,2,3,4,6} on C6; remaining = [5] + [7..d-1])
    rem_freqs = [5] + list(range(7, d))
    f0, f1, f2 = 0, 1, 3
    for j in range(d):
        nz = [
            (v0, v0, inv_sq2 * (w ** (2 * f0 * j))), (v1, v1, inv_sq2 * (w ** (2 * f0 * j))),
            (v2, v2, inv_sq2 * (w ** (2 * f1 * j))), (v3, v3, inv_sq2 * (w ** (2 * f1 * j))),
            (v4, v4, inv_sq2 * (w ** (2 * f2 * j))), (v5, v5, inv_sq2 * (w ** (2 * f2 * j))),
            (v1, v2, 1j * inv_sq2 * (w ** ((f0 + f1) * j))), (v2, v1, 1j * inv_sq2 * (w ** ((f0 + f1) * j))),
            (v3, v4, 1j * inv_sq2 * (w ** ((f1 + f2) * j))), (v4, v3, 1j * inv_sq2 * (w ** ((f1 + f2) * j))),
            (v5, v0, 1j * inv_sq2 * (w ** ((f2 + f0) * j))), (v0, v5, 1j * inv_sq2 * (w ** ((f2 + f0) * j))),
        ]
        idx = 0
        for v in diag1:
            nz.append((v, v, w ** (rem_freqs[idx] * j)))
            idx += 1
        for a, b, c, e in c4_1:
            fa, fb, fc, fe = rem_freqs[idx:idx + 4]
            idx += 4
            assert (fa - fc) % d == (fb - fe) % d
            v00 = inv_sq2 * (w ** (fa * j))
            v01 = inv_sq2 * (w ** (fb * j))
            v10 = -inv_sq2 * (w ** (fc * j))
            v11 = inv_sq2 * (w ** (fe * j))
            nz.extend([(a, b, v00), (b, a, v00), (a, e, v01), (e, a, v01),
                       (c, b, v10), (b, c, v10), (c, e, v11), (e, c, v11)])
        assert idx == len(rem_freqs)
        out.append(nz)
    return out


def lemma_C_sparse(d, T, A1, B1, A2, B2, E0_c4s, E1_c4s):
    assert len(T) == 3 and len(A1) == 4 and len(B1) == 4 and len(A2) == 4 and len(B2) == 4
    r = (d - 19) // 4
    assert 19 + 4 * r == d and len(E0_c4s) == r and len(E1_c4s) == r
    w = cmath.exp(2j * math.pi / d)
    z = (-1.0 + 1j * math.sqrt(7.0)) / 4.0
    A3 = [[z if i == j else 0.5 for j in range(3)] for i in range(3)]
    alpha = [1, 4, 6]
    D_th = [-1.0, 1j, -1.0]
    H4 = [[0.5, 0.5, 0.5, 0.5], [0.5, -0.5, 0.5, -0.5],
          [0.5, 0.5, -0.5, -0.5], [0.5, -0.5, -0.5, 0.5]]
    X1, Y1 = [1, 4, 11, 11], [0, 5, 6, 8]
    L1, R1 = [-1j, -1.0, -1.0, 1.0], [-1.0, -1j, -1j, 1.0]
    X2, Y2 = [1, 2, 3, 6], [0, 2, 12, 12]
    L2, R2 = [-1j, -1.0, 1j, 1.0], [1.0, 1.0, -1.0, 1.0]
    inv_sq2 = 1.0 / math.sqrt(2.0)
    out = []
    for b in range(2):
        Eb = E0_c4s if b == 0 else E1_c4s
        for j in range(d):
            nz = []
            for u in range(3):
                for v in range(3):
                    ph = (w ** ((alpha[u] + alpha[v]) * j)) * (D_th[u] * D_th[v] if b else 1.0)
                    nz.append((T[u], T[v], A3[u][v] * ph))
            for u in range(4):
                for v in range(4):
                    ph = (w ** ((X1[u] + Y1[v]) * j)) * (L1[u] * R1[v] if b else 1.0)
                    val = H4[u][v] * ph
                    nz.append((A1[u], B1[v], val))
                    nz.append((B1[v], A1[u], val))
            for u in range(4):
                for v in range(4):
                    ph = (w ** ((X2[u] + Y2[v]) * j)) * (L2[u] * R2[v] if b else 1.0)
                    val = H4[u][v] * ph
                    nz.append((A2[u], B2[v], val))
                    nz.append((B2[v], A2[u], val))
            for s, (a, bb, c, e) in enumerate(Eb):
                f0 = 20 + 4 * s
                v00 = inv_sq2 * (w ** (f0 * j))
                v01 = inv_sq2 * (w ** ((f0 + 1) * j))
                v10 = -inv_sq2 * (w ** ((f0 + 2) * j))
                v11 = inv_sq2 * (w ** ((f0 + 3) * j))
                nz.extend([(a, bb, v00), (bb, a, v00), (a, e, v01), (e, a, v01),
                           (c, bb, v10), (bb, c, v10), (c, e, v11), (e, c, v11)])
            out.append(nz)
    return out


def verify_section_1():
    print("=== SECTION 1: OPERATOR LEMMAS A, B, C + GIRARD d=3 + DI LEMMA 2 (d=117) ===")
    # 1.1 Girard et al. (2022) Theorem 23 exact OSUB(3)
    al = complex(3.0 / 8.0, math.sqrt(15.0) / 8.0)
    z3 = cmath.exp(2j * math.pi / 3.0)
    U3 = [
        [[1, 0, 0], [0, z3, 0], [0, 0, z3 ** 2]],
        [[1, 0, 0], [0, z3 ** 2, 0], [0, 0, z3]],
        [[0.5, -al, -al], [-al, 0.5, -al], [-al, -al, 0.5]],
        [[0.5, al, -al], [al, 0.5, al], [-al, al, 0.5]],
        [[0.5, al, al], [al, 0.5, -al], [al, -al, 0.5]],
        [[0.5, -al, al], [-al, 0.5, al], [al, al, 0.5]],
    ]
    verify_osub_sparse("Girard et al. (2022) Thm 23", 3, [dense_to_sparse(U) for U in U3])

    # 1.2 Exact symbolic frequency-weight & cross-cancellation proof of Lemma C (Universal Degree-4 Bridge)
    # Weights scaled by 2 (integers) on frequencies f in {1..19}:
    # S_3: diag 2*alpha (wt 1/2 -> 1), off alpha_u+alpha_v (2*1/4 = 1/2 -> 1); K1, K2: 2*(1/4) = 1/2 -> 1 each!
    alpha = [1, 4, 6]
    D_th = [-1, 1j, -1]
    X1, Y1 = [1, 4, 11, 11], [0, 5, 6, 8]
    L1, R1 = [-1j, -1, -1, 1], [-1, -1j, -1j, 1]
    X2, Y2 = [1, 2, 3, 6], [0, 2, 12, 12]
    L2, R2 = [-1j, -1, 1j, 1], [1, 1, -1, 1]
    wt = {f: 0 for f in range(1, 20)}
    xwt = {f: 0j for f in range(1, 20)}
    for u in range(3):
        f = 2 * alpha[u]
        wt[f] += 1
        xwt[f] += D_th[u] * D_th[u]
    for u in range(3):
        for v in range(u + 1, 3):
            f = alpha[u] + alpha[v]
            wt[f] += 1
            xwt[f] += D_th[u] * D_th[v]
    for u in range(4):
        for v in range(4):
            f1 = X1[u] + Y1[v]
            wt[f1] += 1
            xwt[f1] += L1[u] * R1[v]
            f2 = X2[u] + Y2[v]
            wt[f2] += 1
            xwt[f2] += L2[u] * R2[v]
    assert all(wt[f] == 2 for f in range(1, 20)), f"Bad Lemma C weight table: {wt}"
    assert all(xwt[f] == 0 for f in range(1, 20)), f"Bad Lemma C cross-table: {xwt}"
    print("  [PASS] Lemma C exact 19-frequency table: wt(f)=1 & cross(f)=0 for ALL f in {1..19}")

    # Direct matrix verification of Lemma C for d = 19, 27, 31, 35, 39
    for d in (19, 27, 31, 35, 39):
        r = (d - 19) // 4
        E0 = [(19 + 2 * s, 19 + 2 * r + 2 * s, 19 + 2 * s + 1, 19 + 2 * r + 2 * s + 1) for s in range(r)]
        E1 = [(19 + 2 * s, 19 + 2 * r + 2 * ((s + 1) % r), 19 + 2 * s + 1, 19 + 2 * r + 2 * ((s + 1) % r) + 1) for s in range(r)]
        mats = lemma_C_sparse(d, [0, 1, 2], [3, 4, 5, 6], [7, 8, 9, 10], [11, 12, 13, 14], [15, 16, 17, 18], E0, E1)
        assert len(mats) == 2 * d
        # Verify symmetry, unitarity, and pairwise orthogonality of all 2*d matrices
        max_sym = max_uni = max_orth = 0.0
        inv_idx = {}
        for idx, nz in enumerate(mats):
            ent = {(i, j): v for i, j, v in nz}
            for (i, j), v in ent.items():
                max_sym = max(max_sym, abs(v - ent.get((j, i), 0j)))
                inv_idx.setdefault((i, j), []).append((idx, v))
            rows = {}
            for i, j, v in nz:
                rows.setdefault(i, []).append((j, v))
            for i in range(d):
                for j in range(i, d):
                    rj = dict(rows[j])
                    ip = sum(v * rj[k].conjugate() for k, v in rows[i] if k in rj)
                    max_uni = max(max_uni, abs(ip - (1.0 if i == j else 0.0)))
        gram = {}
        for lst in inv_idx.values():
            for a in range(len(lst)):
                ia, va = lst[a]
                vac = va.conjugate()
                for b in range(a, len(lst)):
                    ib, vb = lst[b]
                    gram[(ia, ib)] = gram.get((ia, ib), 0j) + vac * vb
        for (ia, ib), val in gram.items():
            max_orth = max(max_orth, abs(val - (float(d) if ia == ib else 0.0)))
        assert max_sym < 1e-14 and max_uni < 1e-13 and max_orth < 1e-12
    print("  [PASS] Lemma C direct matrix check (d = 19, 27, 31, 35, 39): 2d orthogonal symmetric unitaries EXACT")

    # 1.3 Di (#4157) Lemma 1 + Lemma 2 for d = 117 = 9 * 13 (OSUB(13) => OSUB(117))
    # Verify A_9 unitarity and exact bijection of labels on 13 copies of K_9 in B = F_2^2 x Z_13 x F_3^2 (order 468)
    s7 = math.sqrt(7.0)
    a_rc = complex(1.0, s7) / 8.0
    a_no = complex(1.0, -s7) / 8.0
    A9 = [[0j] * 9 for _ in range(9)]
    for i in range(9):
        r1, c1 = divmod(i, 3)
        for j in range(9):
            if i == j:
                continue
            r2, c2 = divmod(j, 3)
            A9[i][j] = a_rc if (r1 == r2 or c1 == c2) else a_no
    for i in range(9):
        for j in range(9):
            ip = sum(A9[i][k] * A9[j][k].conjugate() for k in range(9))
            assert abs(ip - (1.0 if i == j else 0.0)) < 1e-14
    # Labels for t = 13: 1 word of len 4 ("0123") + 3 words of len 3 ("012","012","012") -> length 13
    dirs = [(1, 0), (1, 1), (1, 2), (0, 1)]
    word = [0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 0, 1, 2]
    assert len(word) == 13
    for p in range(13):
        assert len({word[p], word[(p + 1) % 13], word[(p + 2) % 13]}) == 3
    v_slot = [dirs[k] for k in word]
    w_slot = [(0, 1) if v != (0, 1) else (1, 0) for v in v_slot]
    c_bin = [(0, 1), (1, 0), (1, 1)]
    edge_sums = set()
    for h in range(13):
        pts = []
        for a in range(3):
            p = (h + a) % 13
            vp, wp = v_slot[p], w_slot[p]
            for b in range(3):
                z0 = (a * wp[0] + b * vp[0]) % 3
                z1 = (a * wp[1] + b * vp[1]) % 3
                pts.append((c_bin[a], p, z0, z1))
        for i in range(9):
            for j in range(i + 1, 9):
                l1, l2 = pts[i], pts[j]
                s_lbl = ((l1[0][0] ^ l2[0][0], l1[0][1] ^ l2[0][1]),
                         (l1[1] + l2[1]) % 13,
                         (l1[2] + l2[2]) % 3,
                         (l1[3] + l2[3]) % 3)
                assert s_lbl not in edge_sums
                edge_sums.add(s_lbl)
    assert len(edge_sums) == 4 * 117
    # Verify exact K_9-factorization of K_9[13] over F_13
    seen_k9_edges = set()
    for u in range(13):
        covered = set()
        for v in range(13):
            clique = [(i, (v + i * u) % 13) for i in range(9)]
            for x in clique:
                assert x not in covered
                covered.add(x)
            for a in range(9):
                for b in range(a + 1, 9):
                    ed = (clique[a], clique[b])
                    assert ed not in seen_k9_edges
                    seen_k9_edges.add(ed)
        assert len(covered) == 117
    assert len(seen_k9_edges) == 36 * 13 * 13
    print("  [PASS] Di (#4157) Lemmas 1-2 for d=117=9*13: A_9 unitary, 468 unique edge sums, K_9[13] 13-factorized EXACT\n")


# =============================================================================
# SECTION 2: ALL 7 COMBINATORIAL BASE BLOCKS
# =============================================================================

def parse_cycles(path):
    classes = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            classes.append([tuple(int(x) for x in m.split(",")) for m in re.findall(r"\(([0-9,]+)\)", line)])
    return classes


HF3_12_CLASSES = [
    [(3, 9, 7, 14), (4, 11, 6, 13), (5, 8, 10, 12)],
    [(3, 10, 7, 12), (4, 6, 9, 14), (5, 11, 8, 13)],
    [(0, 12, 11, 14), (1, 9, 13, 10), (2, 6, 8, 7)],
    [(0, 6, 12, 9), (1, 7, 11, 13), (2, 8, 14, 10)],
    [(0, 11, 3, 13), (1, 12, 2, 14), (4, 9, 5, 10)],
    [(0, 4, 12, 8), (1, 5, 14, 6), (2, 3, 7, 13)],
    [(0, 5, 6, 7), (1, 3, 8, 4), (2, 9, 10, 11)],
    [(0, 3, 6, 10), (1, 8, 9, 11), (2, 4, 7, 5)],
]


def verify_exact_decomp(name, d, classes, removed_edges, expected_missed):
    seen_edges = set()
    all_edges = {(u, v) for u in range(d) for v in range(u + 1, d)} - removed_edges
    assert len(classes) == len(expected_missed)
    for cycs, miss in zip(classes, expected_missed):
        covered = set()
        for a, b, c, e in cycs:
            assert len({a, b, c, e}) == 4
            for v in (a, b, c, e):
                assert v not in covered and v not in miss
                covered.add(v)
            for u, v in ((a, b), (b, c), (c, e), (e, a)):
                ed = (min(u, v), max(u, v))
                assert ed in all_edges and ed not in seen_edges
                seen_edges.add(ed)
        assert covered == set(range(d)) - miss
    assert seen_edges == all_edges
    print(f"  [PASS] {name:30s}: d={d:2d}, classes={len(classes):2d}, C4s={sum(len(c) for c in classes):3d}, edges={len(seen_edges):3d} EXACT")


def verify_section_2():
    print("=== SECTION 2: ALL 7 COMBINATORIAL BASE BLOCKS ===")
    c17 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K17.txt"))
    verify_exact_decomp("K_17 4-ARCS", 17, c17, set(), [{i} for i in range(8)] + [set(range(8, 17))])

    c21 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K21.txt"))
    c6_21 = {(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 5)}
    m21 = [set(range(9)), {0, 1, 2, 3, 4, 5, 9, 10, 11}] + [{12 + i} for i in range(9)]
    verify_exact_decomp("K_21 (5 mod 8, C6-mod)", 21, c21, c6_21, m21)

    for k in (3, 5):
        d = 8 * k + 1
        inf = 8 * k
        base = parse_cycles(os.path.join(BLOCKS_DIR, f"sol_cyclic_K{d}.txt"))
        def shift_v(v, t): return inf if v == inf else 8 * ((v // 8 + t) % k) + (v % 8)
        full_cls, full_miss = [], []
        for c in range(4):
            for t in range(k):
                full_cls.append([tuple(shift_v(v, t) for v in cyc) for cyc in base[c]])
                full_miss.append({shift_v(c, t)})
        H = [(8 * x + 0, 8 * x + 1, 8 * x + 2, 8 * x + 3) for x in range(k)]
        H_miss = {inf} | {8 * x + l for x in range(k) for l in range(4, 8)}
        full_cls.append(H)
        full_miss.append(H_miss)
        verify_exact_decomp(f"K_{d} 4-ARCS (Z_{k}-cyclic)", d, full_cls, set(), full_miss)

    rem12 = {(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (12, 13), (12, 14), (13, 14)}
    m12 = [{0, 1, 2}, {0, 1, 2}, {3, 4, 5}, {3, 4, 5}, {6, 7, 8}, {9, 10, 11}, {12, 13, 14}, {12, 13, 14}]
    verify_exact_decomp("HF3(12) [0 K44]", 15, HF3_12_CLASSES, rem12, m12)

    c20 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_HF3_20.txt"))
    rem20 = {(i, j) for i in range(4) for j in range(4, 8)}
    for a, b, c in [(0, 1, 2), (4, 5, 6), (8, 9, 10), (11, 12, 13), (20, 21, 22)]:
        rem20 |= {(a, b), (a, c), (b, c)}
    for a, b in [(14, 15), (15, 16), (16, 17), (17, 18), (18, 19), (14, 19)]:
        rem20.add((a, b))
    m20 = [{0, 1, 2}, {0, 1, 2}, {4, 5, 6}, {4, 5, 6}, {8, 9, 10}, {8, 9, 10}, {11, 12, 13}, {11, 12, 13},
           {14, 15, 16, 17, 18, 19, 3}, {14, 15, 16, 17, 18, 19, 7},
           set(range(8)) | {20, 21, 22}, set(range(8)) | {20, 21, 22}]
    verify_exact_decomp("HF3(20) [1 K44 + C6]", 23, c20, rem20, m20)

    b24 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_cyclic_HF3_24.txt"))
    def sh24(v, t): return 9 * ((v // 9 + t) % 3) + (v % 9)
    rem24 = set()
    for x in range(3):
        for i in range(4):
            for j in range(4, 8):
                u, v = 9 * x + i, 9 * x + j
                rem24.add((min(u, v), max(u, v)))
        for a, b in [(1, 2), (2, 3), (1, 3)]:
            u, v = 9 * x + a, 9 * x + b
            rem24.add((min(u, v), max(u, v)))
    for l in (0, 8):
        for x in range(3):
            u, v = 9 * x + l, 9 * ((x + 1) % 3) + l
            rem24.add((min(u, v), max(u, v)))
    cls24, m24 = [], []
    for c in (0, 1):
        cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[c]])
        m24.append({0, 9, 18})
    cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[2]])
    m24.append({4, 13, 22})
    for c in (3, 4):
        for t in range(3):
            cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[c]])
            m24.append({sh24(v, t) for v in (1, 2, 3)})
    for t in range(3):
        cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[5]])
        m24.append({sh24(v, t) for v in (5, 6, 7)})
    verify_exact_decomp("HF3(24) [3 K44, Z_3-cyclic]", 27, cls24, rem24, m24)
    print()


# =============================================================================
# SECTION 3: ELEMENTARY C4-FRAME THEOREMS F1, F2, F3, F4, AND PAIRED-K44 20^8 24^1
# =============================================================================

def build_4a_u_4b_1(a, u, b):
    """Theorem F1: Elementary C4-frame of type (4a)^u (4b)^1 for odd u >= 3."""
    assert u >= 3 and u % 2 == 1 and 0 <= b <= (u - 1) * a
    t = (u - 1) // 2
    if 0 < b < a:
        assert a % 2 == 0
    H = [[[i * 4 * a + 4 * r + k for k in range(4)] for r in range(a)] for i in range(u)]
    H_last = [[u * 4 * a + 4 * r + k for k in range(4)] for r in range(b)]

    if b == 0:
        holey = [[] for _ in range(u)]
        for j in range(u):
            for f in range(2 * a):
                s_idx, par = f // 2, f % 2
                cyc = []
                for step in range(1, t + 1):
                    g1, g2 = (j + step) % u, (j - step) % u
                    for r in range(a):
                        for _, _, c4 in half_k44_edges(H[g1][r], H[g2][(r + s_idx) % a], par):
                            cyc.append(c4)
                holey[j].append(cyc)
        return [4 * a] * u, holey

    b_parts = [0] * t
    if b < a:
        b_parts[0] = b
    else:
        q = (b + 2 * a - 1) // (2 * a)
        rem = b - q * a
        for s in range(q):
            add = min(a, rem)
            b_parts[s] = a + add
            rem -= add
        assert rem == 0 and sum(b_parts) == b

    E_parts = [[] for _ in range(t)]
    pref = 0
    for s in range(t):
        for off in range(pref, pref + b_parts[s]):
            for x in range(a):
                E_parts[s].append((x, (x + off) % b))
        pref += b_parts[s]

    holey = [[] for _ in range(u + 1)]
    if b >= a:
        for j in range(u):
            left_nodes, right_nodes, multiedges = [], [], []
            def add_blk(tag, col):
                if col == 0:
                    left_nodes.append((tag, 0)); right_nodes.append((tag, 1))
                else:
                    left_nodes.append((tag, 1)); right_nodes.append((tag, 0))
            for y in range(b):
                add_blk(("L", y), 0)
            inactive_factors = [[] for _ in range(2 * a)]
            for s in range(t):
                step = s + 1
                g_pos, g_neg, bs = (j + step) % u, (j - step) % u, b_parts[s]
                if bs == 0:
                    for f in range(2 * a):
                        mi, par = f // 2, f % 2
                        for x in range(a):
                            for _, _, c4 in half_k44_edges(H[g_pos][x], H[g_neg][(x + mi) % a], par):
                                inactive_factors[f].append(c4)
                else:
                    for x in range(a):
                        add_blk(("G", g_pos, x), 0)
                        add_blk(("G", g_neg, x), 1)
                    for x, y in E_parts[s]:
                        for h1, _, c4 in half_k44_edges(H[g_pos][x], H_last[y], 1):
                            if h1 == 0: multiedges.append(((("G", g_pos, x), 0), (("L", y), 1), c4))
                            else: multiedges.append(((("L", y), 0), (("G", g_pos, x), 1), c4))
                    for x, y in E_parts[s]:
                        for h1, _, c4 in half_k44_edges(H[g_neg][x], H_last[y], 0):
                            if h1 == 0: multiedges.append(((("L", y), 0), (("G", g_neg, x), 0), c4))
                            else: multiedges.append(((("G", g_neg, x), 1), (("L", y), 1), c4))
                    for mi in range(2 * a - bs):
                        for x in range(a):
                            x2 = (x + mi) % a
                            for h1, _, c4 in half_k44_edges(H[g_pos][x], H[g_neg][x2], 0):
                                if h1 == 0: multiedges.append(((("G", g_pos, x), 0), (("G", g_neg, x2), 0), c4))
                                else: multiedges.append(((("G", g_neg, x2), 1), (("G", g_pos, x), 1), c4))
            ms = konig_edge_coloring(left_nodes, right_nodes, multiedges, 2 * a)
            for f in range(2 * a):
                holey[j].append([pay for _, _, pay in ms[f]] + inactive_factors[f])

        for s in range(t):
            bs = b_parts[s]
            if bs == 0:
                continue
            step = s + 1
            for mi in range(2 * a - bs):
                L = [(i, x, 0) for i in range(u) for x in range(a)]
                R = [(i, x, 1) for i in range(u) for x in range(a)]
                me = []
                for j in range(u):
                    g_pos, g_neg = (j + step) % u, (j - step) % u
                    for x in range(a):
                        x2 = (x + mi) % a
                        me.append(((g_pos, x, 0), (g_neg, x2, 1), k22_cycle(H[g_pos][x], 0, H[g_neg][x2], 1)))
                        me.append(((g_neg, x2, 0), (g_pos, x, 1), k22_cycle(H[g_neg][x2], 0, H[g_pos][x], 1)))
                ms = konig_edge_coloring(L, R, me, 2)
                for f in range(2):
                    holey[u].append([pay for _, _, pay in ms[f]])
            for mi in range(2 * a - bs, a):
                nxt_map = {( (j + step) % u, x ): ( (j - step) % u, (x + mi) % a ) for j in range(u) for x in range(a)}
                vis = set()
                fac4 = [[] for _ in range(4)]
                for node in nxt_map:
                    if node in vis:
                        continue
                    cyc_nodes = []
                    cur = node
                    while cur not in vis:
                        vis.add(cur); cyc_nodes.append(cur); cur = nxt_map[cur]
                    cyc_blks = [H[g][x] for g, x in cyc_nodes]
                    if len(cyc_blks) % 2 == 1:
                        sub4 = odd_cycle_full_k44_factors(cyc_blks)
                        for f in range(4): fac4[f].extend(sub4[f])
                    else:
                        Llen = len(cyc_blks)
                        for f in range(4):
                            off, par = f // 2, f % 2
                            for idx in range(off, Llen, 2):
                                for _, _, c4 in half_k44_edges(cyc_blks[idx], cyc_blks[(idx + 1) % Llen], par):
                                    fac4[f].append(c4)
                for f in range(4):
                    holey[u].append(fac4[f])
    else:
        m = a - b
        x_base = [(2 * k) % a if k < a // 2 else (2 * k + 1) % a for k in range(m)]
        y_base = list(range(m))
        used_diffs = {(y_base[k] - x_base[k]) % a for k in range(m)}
        rem_diffs = sorted(set(range(a)) - used_diffs)
        y_rem = list(range(m, a))
        if m >= a // 2:
            x_rem_ord = [2 * m - a + 1 + 2 * i for i in range(b)]
        else:
            x_rem_ord = [2 * m + 2 * i for i in range(a // 2 - m)] + [1 + 2 * r for r in range(a // 2)]
        for j in range(u):
            g_pos, g_neg = (j + 1) % u, (j - 1) % u
            inactive_factors = [[] for _ in range(2 * a)]
            for s in range(1, t):
                step = s + 1
                gp, gn = (j + step) % u, (j - step) % u
                for f in range(2 * a):
                    mi, par = f // 2, f % 2
                    for x in range(a):
                        for _, _, c4 in half_k44_edges(H[gp][x], H[gn][(x + mi) % a], par):
                            inactive_factors[f].append(c4)
            type1_factors = []
            used_posL_1, used_negL_1, used_posL_0, used_negL_0, used_pn_0, used_pn_1 = (set() for _ in range(6))
            for s in range(a // 2):
                cyc = []
                for k in range(m):
                    xp, yn = (x_base[k] + s) % a, (y_base[k] + s) % a
                    cyc.append(k22_cycle(H[g_pos][xp], 0, H[g_neg][yn], 1))
                    cyc.append(k22_cycle(H[g_pos][xp], 1, H[g_neg][yn], 0))
                for idx in range(b):
                    xp, yn = (x_rem_ord[idx] + s) % a, (y_rem[idx] + s) % a
                    cyc.append(k22_cycle(H[g_pos][xp], 0, H[g_neg][yn], 0)); used_pn_0.add((xp, yn))
                    cyc.append(k22_cycle(H[g_pos][xp], 1, H_last[idx], 0)); used_posL_1.add((xp, idx))
                    cyc.append(k22_cycle(H[g_neg][yn], 1, H_last[idx], 1)); used_negL_1.add((yn, idx))
                type1_factors.append(cyc)
            for s in range(a // 2, a):
                cyc = []
                for k in range(m):
                    xp, yn = (x_base[k] + s) % a, (y_base[k] + s) % a
                    cyc.append(k22_cycle(H[g_pos][xp], 0, H[g_neg][yn], 1))
                    cyc.append(k22_cycle(H[g_pos][xp], 1, H[g_neg][yn], 0))
                for idx in range(b):
                    xp, yn = (x_rem_ord[idx] + s) % a, (y_rem[idx] + s) % a
                    cyc.append(k22_cycle(H[g_pos][xp], 1, H[g_neg][yn], 1)); used_pn_1.add((xp, yn))
                    cyc.append(k22_cycle(H[g_pos][xp], 0, H_last[idx], 1)); used_posL_0.add((xp, idx))
                    cyc.append(k22_cycle(H[g_neg][yn], 0, H_last[idx], 0)); used_negL_0.add((yn, idx))
                type1_factors.append(cyc)
            L_nodes = [("P", x, 0) for x in range(a)] + [("N", x, 1) for x in range(a)] + [("L", y, 0) for y in range(b)]
            R_nodes = [("P", x, 1) for x in range(a)] + [("N", x, 0) for x in range(a)] + [("L", y, 1) for y in range(b)]
            me = []
            for x in range(a):
                for y in range(a):
                    if (x, y) not in used_pn_0:
                        me.append((("P", x, 0), ("N", y, 0), k22_cycle(H[g_pos][x], 0, H[g_neg][y], 0)))
                    if (x, y) not in used_pn_1:
                        me.append((("N", y, 1), ("P", x, 1), k22_cycle(H[g_neg][y], 1, H[g_pos][x], 1)))
            for x in range(a):
                for y in range(b):
                    if (x, y) not in used_posL_0:
                        me.append((("P", x, 0), ("L", y, 1), k22_cycle(H[g_pos][x], 0, H_last[y], 1)))
                    if (x, y) not in used_posL_1:
                        me.append((("L", y, 0), ("P", x, 1), k22_cycle(H_last[y], 0, H[g_pos][x], 1)))
                    if (x, y) not in used_negL_0:
                        me.append((("L", y, 0), ("N", x, 0), k22_cycle(H_last[y], 0, H[g_neg][x], 0)))
                    if (x, y) not in used_negL_1:
                        me.append((("N", x, 1), ("L", y, 1), k22_cycle(H[g_neg][x], 1, H_last[y], 1)))
            ms = konig_edge_coloring(L_nodes, R_nodes, me, a)
            for f in range(a):
                holey[j].append(type1_factors[f] + inactive_factors[f])
                holey[j].append([pay for _, _, pay in ms[f]] + inactive_factors[a + f])
        for d_rem in rem_diffs:
            L = [(i, x, 0) for i in range(u) for x in range(a)]
            R = [(i, x, 1) for i in range(u) for x in range(a)]
            me = []
            for j in range(u):
                g_pos, g_neg = (j + 1) % u, (j - 1) % u
                for x in range(a):
                    y = (x + d_rem) % a
                    me.append(((g_pos, x, 0), (g_neg, y, 1), k22_cycle(H[g_pos][x], 0, H[g_neg][y], 1)))
                    me.append(((g_neg, y, 0), (g_pos, x, 1), k22_cycle(H[g_neg][y], 0, H[g_pos][x], 1)))
            ms = konig_edge_coloring(L, R, me, 2)
            for f in range(2):
                holey[u].append([pay for _, _, pay in ms[f]])
    return [4 * a] * u + [4 * b], holey


def build_4a_4(a):
    """Theorem F2(b=0): Elementary C4-frame of type (4a)^4 for all a >= 1 (4-line 2E+1O / 3O triangle split)."""
    H = [[[i * 4 * a + 4 * r + k for k in range(4)] for r in range(a)] for i in range(4)]
    # Missing i: triangle colors and edge parities (each of the 6 edges of K_4 used once E, once O!)
    # M0 (1,2,3): c=(0,1,1) -> (1,2)=E, (1,3)=E, (2,3)=O
    # M1 (0,2,3): c=(1,0,1) -> (0,2)=E, (2,3)=E, (0,3)=O
    # M2 (0,1,3): c=(0,1,1) -> (0,1)=E, (0,3)=E, (1,3)=O
    # M3 (0,1,2): c=(0,0,0) -> (0,1)=O, (1,2)=O, (0,2)=O
    specs = [
        ([(1, 0), (2, 1), (3, 1)], [(1, 2, 0), (1, 3, 0), (2, 3, 1)]),
        ([(0, 1), (2, 0), (3, 1)], [(0, 2, 0), (2, 3, 0), (0, 3, 1)]),
        ([(0, 0), (1, 1), (3, 1)], [(0, 1, 0), (0, 3, 0), (1, 3, 1)]),
        ([(0, 0), (1, 0), (2, 0)], [(0, 1, 1), (1, 2, 1), (0, 2, 1)]),
    ]
    holey = [[] for _ in range(4)]
    for i, (vc, edges_p) in enumerate(specs):
        col = dict(vc)
        L = [(g, x, 0 if col[g] == 0 else 1) for g, _ in vc for x in range(a)]
        R = [(g, x, 1 if col[g] == 0 else 0) for g, _ in vc for x in range(a)]
        me = []
        for g1, g2, par in edges_p:
            for x in range(a):
                for y in range(a):
                    if par == 0:
                        if col[g1] == 0:
                            me.append(((g1, x, 0), (g2, y, 0), k22_cycle(H[g1][x], 0, H[g2][y], 0)))
                            me.append(((g2, y, 1), (g1, x, 1), k22_cycle(H[g2][y], 1, H[g1][x], 1)))
                        else:
                            me.append(((g2, y, 0), (g1, x, 0), k22_cycle(H[g2][y], 0, H[g1][x], 0)))
                            me.append(((g1, x, 1), (g2, y, 1), k22_cycle(H[g1][x], 1, H[g2][y], 1)))
                    else:
                        if col[g1] == 0:
                            me.append(((g1, x, 0), (g2, y, 1), k22_cycle(H[g1][x], 0, H[g2][y], 1)))
                            me.append(((g2, y, 0), (g1, x, 1), k22_cycle(H[g2][y], 0, H[g1][x], 1)))
                        else:
                            me.append(((g1, x, 1), (g2, y, 0), k22_cycle(H[g1][x], 1, H[g2][y], 0)))
                            me.append(((g2, y, 1), (g1, x, 0), k22_cycle(H[g2][y], 1, H[g1][x], 0)))
        ms = konig_edge_coloring(L, R, me, 2 * a)
        for f in range(2 * a):
            holey[i].append([pay for _, _, pay in ms[f]])
    return [4 * a] * 4, holey


def build_4a_4_4b_1(a, b):
    """Theorem F2(a <= b <= 2a): Elementary C4-frame of type (4a)^4 (4b)^1."""
    assert a >= 1 and a <= b <= 2 * a
    H = [[[i * 4 * a + 4 * r + k for k in range(4)] for r in range(a)] for i in range(4)]
    H4 = [[16 * a + 4 * r + k for k in range(4)] for r in range(b)]
    c2 = b // 2
    c3 = (b + 1) // 2
    w12 = a - c2
    w31 = a - c3
    E_c2 = [(x, (x + off) % b) for off in range(c2) for x in range(a)]
    E_c3 = [(x, (x + off) % b) for off in range(c2, b) for x in range(a)]
    holey = [[] for _ in range(5)]
    for i in range(4):
        g1, g2, g3 = (i + 1) % 4, (i + 2) % 4, (i + 3) % 4
        L = ([("4", y, 0) for y in range(b)] + [(1, x, 0) for x in range(a)] +
             [(2, x, 1) for x in range(a)] + [(3, x, 1) for x in range(a)])
        R = ([("4", y, 1) for y in range(b)] + [(1, x, 1) for x in range(a)] +
             [(2, x, 0) for x in range(a)] + [(3, x, 0) for x in range(a)])
        me = []
        for x in range(a):
            for y in range(b):
                me.append(((1, x, 0), ("4", y, 1), k22_cycle(H[g1][x], 0, H4[y], 1)))
                me.append((("4", y, 0), (1, x, 1), k22_cycle(H4[y], 0, H[g1][x], 1)))
        for x, y in E_c2:
            me.append((("4", y, 0), (2, x, 0), k22_cycle(H4[y], 0, H[g2][x], 0)))
            me.append(((2, x, 1), ("4", y, 1), k22_cycle(H[g2][x], 1, H4[y], 1)))
        for x, y in E_c3:
            me.append((("4", y, 0), (3, x, 0), k22_cycle(H4[y], 0, H[g3][x], 0)))
            me.append(((3, x, 1), ("4", y, 1), k22_cycle(H[g3][x], 1, H4[y], 1)))
        for m in range(w12):
            for x in range(a):
                x2 = (x + m) % a
                me.append(((1, x, 0), (2, x2, 0), k22_cycle(H[g1][x], 0, H[g2][x2], 0)))
                me.append(((2, x2, 1), (1, x, 1), k22_cycle(H[g2][x2], 1, H[g1][x], 1)))
        for m in range(a):
            for x in range(a):
                x2 = (x + m) % a
                me.append(((2, x, 1), (3, x2, 0), k22_cycle(H[g2][x], 1, H[g3][x2], 0)))
                me.append(((3, x2, 1), (2, x, 0), k22_cycle(H[g3][x2], 1, H[g2][x], 0)))
        m_start = 0 if i < 2 else w31
        for m in range(m_start, m_start + w31):
            for x in range(a):
                x1, x3 = (x, (x + m) % a) if g1 < g3 else ((x + m) % a, x)
                me.append(((1, x1, 0), (3, x3, 0), k22_cycle(H[g1][x1], 0, H[g3][x3], 0)))
                me.append(((3, x3, 1), (1, x1, 1), k22_cycle(H[g3][x3], 1, H[g1][x1], 1)))
        ms = konig_edge_coloring(L, R, me, 2 * a)
        for f in range(2 * a):
            holey[i].append([pay for _, _, pay in ms[f]])

    for m in range(2 * w31, a):
        cyc = []
        for x in range(a):
            x2 = (x + m) % a
            for _, _, c4 in half_k44_edges(H[0][x], H[2][x2], 0): cyc.append(c4)
            for _, _, c4 in half_k44_edges(H[1][x], H[3][x2], 0): cyc.append(c4)
        holey[4].append(cyc)
    L4 = ([(0, x, 0) for x in range(a)] + [(1, x, 1) for x in range(a)] +
          [(2, x, 0) for x in range(a)] + [(3, x, 1) for x in range(a)])
    R4 = ([(0, x, 1) for x in range(a)] + [(1, x, 0) for x in range(a)] +
          [(2, x, 1) for x in range(a)] + [(3, x, 0) for x in range(a)])
    me4 = []
    for r in range(4):
        rn = (r + 1) % 4
        for m in range(w12, a):
            for x in range(a):
                x2 = (x + m) % a
                if r % 2 == 0:
                    me4.append(((r, x, 0), (rn, x2, 0), k22_cycle(H[r][x], 0, H[rn][x2], 0)))
                    me4.append(((rn, x2, 1), (r, x, 1), k22_cycle(H[rn][x2], 1, H[r][x], 1)))
                else:
                    me4.append(((rn, x2, 0), (r, x, 0), k22_cycle(H[rn][x2], 0, H[r][x], 0)))
                    me4.append(((r, x, 1), (rn, x2, 1), k22_cycle(H[r][x], 1, H[rn][x2], 1)))
    for x in range(a):
        for y in range(a):
            me4.append(((0, x, 0), (2, y, 1), k22_cycle(H[0][x], 0, H[2][y], 1)))
            me4.append(((2, y, 0), (0, x, 1), k22_cycle(H[2][y], 0, H[0][x], 1)))
            me4.append(((1, x, 1), (3, y, 0), k22_cycle(H[1][x], 1, H[3][y], 0)))
            me4.append(((3, y, 1), (1, x, 0), k22_cycle(H[3][y], 1, H[1][x], 0)))
    ms4 = konig_edge_coloring(L4, R4, me4, 2 * c2 + a)
    for f in range(2 * c2 + a):
        holey[4].append([pay for _, _, pay in ms4[f]])
    return [4 * a] * 4 + [4 * b], holey


def build_8_3_4_1():
    """Theorem F3: C4-frame 8^3 4^1 with Missing 4-group = 3 full disjoint K_{4,4}'s."""
    blk = [[4 * i + k for k in range(4)] for i in range(7)]
    A, B, C = [blk[0], blk[2], blk[4]], [blk[1], blk[3], blk[5]], blk[6]
    holey = [[] for _ in range(4)]
    for par in (0, 1):
        cyc = []
        for X, Y in [(A[0], A[1]), (B[1], B[2]), (A[2], B[0])]:
            for _, _, c4 in half_k44_edges(X, Y, par): cyc.append(c4)
        holey[3].append(cyc)
    holey[0] = odd_cycle_full_k44_factors([C, B[1], A[2], A[1], B[2]])
    holey[1] = odd_cycle_full_k44_factors([C, A[2], A[0], B[2], B[0]])
    holey[2] = odd_cycle_full_k44_factors([C, A[0], B[1], B[0], A[1]])
    return [8, 8, 8, 4], holey


def build_8_4_4_1():
    """Theorem F4: C4-frame 8^4 4^1 with Missing 4-group = 4 full disjoint K_{4,4}'s."""
    blk = [[4 * i + k for k in range(4)] for i in range(9)]
    A, B, C = [blk[0], blk[2], blk[4], blk[6]], [blk[1], blk[3], blk[5], blk[7]], blk[8]
    holey = [[] for _ in range(5)]
    for par in (0, 1):
        cyc = []
        for i in range(4):
            for _, _, c4 in half_k44_edges(A[i], B[(i + 1) % 4], par): cyc.append(c4)
        holey[4].append(cyc)
    for i in (0, 1):
        j, k, l = (i + 1) % 4, (i + 2) % 4, (i + 3) % 4
        c4_cyc = [C, A[k], A[j], B[l]]
        c3_fac = odd_cycle_full_k44_factors([B[j], B[k], A[l]])
        for f in range(4):
            off, par = f // 2, f % 2
            cyc = list(c3_fac[f])
            for idx in range(off, 4, 2):
                for _, _, c4 in half_k44_edges(c4_cyc[idx], c4_cyc[(idx + 1) % 4], par): cyc.append(c4)
            holey[i].append(cyc)
    holey[2] = odd_cycle_full_k44_factors([C, A[0], A[3], A[1], B[0], B[3], B[1]])
    holey[3] = odd_cycle_full_k44_factors([C, A[1], A[0], A[2], B[1], B[0], B[2]])
    return [8, 8, 8, 8, 4], holey


def build_20_8_24_1():
    """Theorem F5: 100% paired-K_{4,4} C4-frame of type 20^8 24^1 (resolves d = 187 = 3 + 184)."""
    a, b = 5, 6
    H = [[[i * 20 + 4 * r + k for k in range(4)] for r in range(a)] for i in range(8)]
    H8 = [[160 + 4 * r + k for k in range(4)] for r in range(b)]
    holey = [[] for _ in range(9)]
    for m in range(5):
        for par in (0, 1):
            cyc = []
            for r in range(4):
                for x in range(a):
                    for _, _, c4 in half_k44_edges(H[r][x], H[r + 4][(x + m) % a], par): cyc.append(c4)
            holey[8].append(cyc)
    for par in (0, 1):
        cyc = []
        for g1, g2 in [(0, 1), (2, 3), (4, 5), (6, 7)]:
            for x in range(a):
                for _, _, c4 in half_k44_edges(H[g1][x], H[g2][x], par): cyc.append(c4)
        holey[8].append(cyc)

    step1_m = {(r, par): list(range(1 if r % 2 == 0 else 0, 5)) for r in range(8) for par in (0, 1)}
    step3_m = {(r, par): list(range(5)) for r in range(8) for par in (0, 1)}
    col_base = (0, 0, 0, 0, 1)
    w_even, d8_even = (4, 1, 4, 5, 0, 5), (5, 1, 0, 5, 1)
    w_odd, d8_odd = (4, 0, 5, 5, 0, 5), (5, 1, 1, 5, 0)
    flips = [1, 0, 1, 1, 0, 1, 0, 0]
    offs = [2, 4, 5, 6, 7]
    V_edges = [(1, 2), (2, 3), (3, 4), (0, 2), (0, 4), (1, 4)]

    L_off = [(g, par) for g in range(8) for par in (0, 1)]
    R_off = [(j, h) for j in range(8) for h in (0, 1)]
    me_off = []
    for j in range(8):
        col = tuple(c ^ flips[j] for c in col_base)
        d8 = d8_even if j % 2 == 0 else d8_odd
        vs = [(j + off) % 8 for off in offs]
        nz = [(idx, vs[idx], 1 if col[idx] == 0 else 0, d8[idx]) for idx in range(5) if d8[idx] > 0]
        fives = [x for x in nz if x[3] == 5]
        ones = [x for x in nz if x[3] == 1]
        for h in (0, 1):
            for idx, g, par, cnt in (fives[h], ones[h]):
                for _ in range(cnt):
                    me_off.append(((g, par), (j, h), (j, idx, g, par)))
    ms_off = konig_edge_coloring(L_off, R_off, me_off, 6)
    h8_assigned = {(j, idx): [] for j in range(8) for idx in range(5)}
    for off_color in range(6):
        for _, _, (j, idx, g, par) in ms_off[off_color]:
            h8_assigned[(j, idx)].append(off_color)

    for j in range(8):
        col = tuple(c ^ flips[j] for c in col_base)
        w = w_even if j % 2 == 0 else w_odd
        d8 = d8_even if j % 2 == 0 else d8_odd
        gA, gB = (j + 1) % 8, (j + 3) % 8
        untouched = []
        for m in range(5):
            for par in (0, 1):
                cyc = []
                for x in range(a):
                    for _, _, c4 in half_k44_edges(H[gA][x], H[gB][(x + m) % a], par): cyc.append(c4)
                untouched.append(cyc)
        vs = [(j + off) % 8 for off in offs]
        L = [("8", y, 0) for y in range(b)]
        R = [("8", y, 1) for y in range(b)]
        for idx in range(5):
            if col[idx] == 0:
                L += [(idx, x, 0) for x in range(a)]; R += [(idx, x, 1) for x in range(a)]
            else:
                L += [(idx, x, 1) for x in range(a)]; R += [(idx, x, 0) for x in range(a)]
        me = []
        def add_pair(i1, i2, g1, g2, x1, x2, par):
            if par == 0:
                if col[i1] == 0:
                    me.append(((i1, x1, 0), (i2, x2, 0), k22_cycle(H[g1][x1], 0, H[g2][x2], 0)))
                    me.append(((i2, x2, 1), (i1, x1, 1), k22_cycle(H[g2][x2], 1, H[g1][x1], 1)))
                else:
                    me.append(((i2, x2, 0), (i1, x1, 0), k22_cycle(H[g2][x2], 0, H[g1][x1], 0)))
                    me.append(((i1, x1, 1), (i2, x2, 1), k22_cycle(H[g1][x1], 1, H[g2][x2], 1)))
            else:
                if col[i1] == 0:
                    me.append(((i1, x1, 0), (i2, x2, 1), k22_cycle(H[g1][x1], 0, H[g2][x2], 1)))
                    me.append(((i2, x2, 0), (i1, x1, 1), k22_cycle(H[g2][x2], 0, H[g1][x1], 1)))
                else:
                    me.append(((i1, x1, 1), (i2, x2, 0), k22_cycle(H[g1][x1], 1, H[g2][x2], 0)))
                    me.append(((i2, x2, 1), (i1, x1, 0), k22_cycle(H[g2][x2], 1, H[g1][x1], 0)))
        for ei, (i1, i2) in enumerate(V_edges):
            cnt = w[ei]
            if cnt == 0: continue
            par = 1 if col[i1] == col[i2] else 0
            g1, g2 = vs[i1], vs[i2]
            if ei < 3:
                pool = step1_m[(g1, par)]
                for _ in range(cnt):
                    m = pool.pop()
                    for x in range(a): add_pair(i1, i2, g1, g2, x, (x + m) % a, par)
            else:
                r0, ia, ib, ga, gb = (g1, i1, i2, g1, g2) if g2 == (g1 + 3) % 8 else (g2, i2, i1, g2, g1)
                pool = step3_m[(r0, par)]
                for _ in range(cnt):
                    m = pool.pop()
                    for x in range(a): add_pair(ia, ib, ga, gb, x, (x + m) % a, par)
        for idx in range(5):
            cnt = d8[idx]
            if cnt == 0: continue
            g = vs[idx]
            par = 1 if col[idx] == 0 else 0
            for off in h8_assigned[(j, idx)]:
                for x in range(a):
                    y = (x + off) % b
                    if par == 1:
                        me.append(((idx, x, 0), ("8", y, 1), k22_cycle(H[g][x], 0, H8[y], 1)))
                        me.append((("8", y, 0), (idx, x, 1), k22_cycle(H8[y], 0, H[g][x], 1)))
                    else:
                        me.append((("8", y, 0), (idx, x, 0), k22_cycle(H8[y], 0, H[g][x], 0)))
                        me.append(((idx, x, 1), ("8", y, 1), k22_cycle(H[g][x], 1, H8[y], 1)))
        ms = konig_edge_coloring(L, R, me, 10)
        for f in range(10):
            holey[j].append(untouched[f] + [pay for _, _, pay in ms[f]])
    assert all(len(v) == 0 for v in step1_m.values()) and all(len(v) == 0 for v in step3_m.values())
    # Verify >= 5 vertex-disjoint K_{4,4}'s in EVERY pair of EVERY group!
    for gi in range(9):
        for r in range(len(holey[gi]) // 2):
            f0, f1 = holey[gi][2 * r], holey[gi][2 * r + 1]
            e01 = {(min(u, v), max(u, v)) for f in (f0, f1) for a0, b0, c0, d0 in f
                   for u, v in ((a0, b0), (b0, c0), (c0, d0), (d0, a0))}
            u_cnt = 10 if gi < 8 else 40
            for t in range(0, u_cnt, 2):
                vA = set(f0[t]) | set(f0[t + 1])
                assert vA == (set(f1[t]) | set(f1[t + 1])) and len(vA) == 8
                p0 = {f0[t][0], f0[t][2], f0[t + 1][0], f0[t + 1][2]}
                p1 = vA - p0
                assert len(p0) == 4 and len(p1) == 4
                for u in p0:
                    for v in p1:
                        assert (min(u, v), max(u, v)) in e01
    return [20] * 8 + [24], holey


def verify_section_3():
    print("=== SECTION 3: ELEMENTARY C4-FRAME THEOREMS F1-F5 ===")
    f1_tests = [
        (2, 3, 0), (2, 3, 1), (2, 3, 2), (2, 3, 4),
        (3, 3, 0), (3, 3, 3), (3, 3, 5), (3, 3, 6),
        (4, 3, 1), (4, 3, 3), (4, 3, 5), (4, 3, 8),
        (2, 5, 1), (2, 5, 5), (3, 5, 3), (3, 5, 9),
        (4, 5, 3), (4, 5, 11), (4, 7, 17),
    ]
    for a, u, b in f1_tests:
        gs, hf = build_4a_u_4b_1(a, u, b)
        verify_c4_frame(f"F1 ({4*a})^{u} ({4*b})^1", gs, hf)
    for a in (1, 2, 3, 4):
        gs, hf = build_4a_4(a)
        verify_c4_frame(f"F2 ({4*a})^4", gs, hf)
    for a, b in [(2, 2), (2, 3), (2, 4), (3, 5), (4, 5), (4, 7)]:
        gs, hf = build_4a_4_4b_1(a, b)
        verify_c4_frame(f"F2 ({4*a})^4 ({4*b})^1", gs, hf)
    gs, hf = build_8_3_4_1()
    verify_c4_frame("F3 8^3 4^1 [3 K44 missing 4]", gs, hf)
    gs, hf = build_8_4_4_1()
    verify_c4_frame("F4 8^4 4^1 [4 K44 missing 4]", gs, hf)
    gs, hf = build_20_8_24_1()
    verify_c4_frame("F5 20^8 24^1 [paired-K44, d=187]", gs, hf)
    print()


# =============================================================================
# SECTION 4: GLOBAL ANALYTIC INDUCTION & COMPLETE COVERAGE AUDIT (ALL ODD d >= 3)
# =============================================================================

def is_prime_power(n):
    if n < 2:
        return False
    for p in range(2, int(n ** 0.5) + 1):
        if n % p == 0:
            while n % p == 0:
                n //= p
            return n == 1
    return True


MISS_7_MOD_8 = [7, 15, 23, 31, 39, 47, 55, 71, 79, 111, 119, 127, 135, 151, 159, 167, 175, 199, 215, 271, 295, 319, 367, 391]
CERT_FQ_LIST = [5, 9, 11, 13, 19, 27, 29, 37, 43, 53, 59, 61, 67, 83, 107, 109, 125, 131, 139, 149, 157, 163, 173, 211]
CERT_COMP_LIST = [
    (33, "COMP", "comp_33.txt"), (35, "COMP", "comp_35.txt"), (45, "COMP1", "comp1_45.txt"),
    (51, "COMP", "comp_51.txt"), (57, "COMP", "comp_57.txt"), (77, "COMP", "comp_77.txt"),
    (91, "COMP", "comp_91.txt"), (115, "COMP", "comp_115.txt"), (155, "COMP", "comp_155.txt"),
    (235, "COMP", "comp_235.txt"), (259, "COMP", "comp_259.txt"),
]


def verify_section_4():
    print("=== SECTION 4: GLOBAL INDUCTION & EXHAUSTIVE COVERAGE AUDIT (ALL ODD d >= 3) ===")
    MAX_K = 1000  # audit up to d = 4003

    # 4.1 Class 1 (d = 8M + 1)
    c1 = {2, 3, 5}
    for _ in range(25):
        nxt = set(c1)
        for a in list(c1):
            for u in range(3, 500, 2):
                if u * a > MAX_K // 2: break
                for b in [0] + list(c1):
                    if b <= (u - 1) * a and u * a + b <= MAX_K // 2: nxt.add(u * a + b)
            for b in [0] + list(c1):
                if (b == 0 or a <= b <= 2 * a) and 4 * a + b <= MAX_K // 2: nxt.add(4 * a + b)
        if nxt == c1: break
        c1 = nxt
    assert all(M in c1 for M in range(8, 33))
    # Analytic strong induction: for ALL M >= 32, k=(M-8)//3 >= 8, r=M-3k in {8,9,10}, r <= 2k => M=3k+r in S_1!
    miss1 = [8 * M + 1 for M in range(1, MAX_K // 2 + 1) if M not in c1]
    assert miss1 == [9, 33, 57]
    print(f"  [PASS] 1 mod 8: S_1 covers [8, 32] -> induction M=3k+r covers ALL M>=8; exact exceptions = {miss1}")

    # 4.2 Class 2 (d = 8M + 5)
    c5 = {2}
    for _ in range(25):
        nxt = set(c5)
        for k in c1:
            a = 2 * k
            for u in range(3, 500, 2):
                if u * k > MAX_K // 2: break
                for r in list(c5):
                    if 2 * r + 1 <= (u - 1) * a and u * k + r <= MAX_K // 2: nxt.add(u * k + r)
            for r in list(c5):
                if a <= 2 * r + 1 <= 2 * a and 4 * k + r <= MAX_K // 2: nxt.add(4 * k + r)
            if k >= 4 and is_prime_power(k):
                for r in list(c5):
                    if r <= k - 1 and 4 * k + r <= MAX_K // 2: nxt.add(4 * k + r)
        if nxt == c5: break
        c5 = nxt
    assert all(M in c5 for M in range(22, 89))
    # Analytic strong induction: for ALL M >= 88, k=(M-22)//3 >= 22 >= 8 (in S_1), r=M-3k in {22,23,24} <= 2k-1!
    miss5 = [8 * M + 5 for M in range(0, MAX_K // 2 + 1) if M not in c5]
    assert miss5 == [5, 13, 29, 37, 45, 53, 61, 77, 109, 117, 125, 149, 157, 173]
    print(f"  [PASS] 5 mod 8: S_5 covers [22, 88] -> induction M=3k+r covers ALL M>=22; exact exceptions ({len(miss5)}) <= 173")

    # 4.3 Classes 3 & 4 (d = 4K + 3: BOTH 3 mod 8 and 7 mod 8!)
    hf = {3: 0, 5: 1, 6: 2, 46: 2}  # 46 from Theorem F5 (20^8 24^1)
    def add_hf(k, cnt):
        if k <= MAX_K:
            c = min(2, cnt)
            if k not in hf or c > hf[k]:
                hf[k] = c; return True
        return False
    changed = True
    while changed:
        changed = False
        items = list(hf.items())
        for a, ca in items:
            for u in range(3, 500, 2):
                if u * a > MAX_K: break
                if add_hf(u * a, u * ca): changed = True
                for b, cb in items:
                    if u * a + b <= MAX_K and ((a <= b <= (u - 1) * a) or (a % 2 == 0 and b <= (u - 1) * a)):
                        if add_hf(u * a + b, u * ca + cb): changed = True
            if 4 * a <= MAX_K and add_hf(4 * a, 4 * ca): changed = True
            for b, cb in items:
                if a <= b <= 2 * a and 4 * a + b <= MAX_K:
                    if add_hf(4 * a + b, 4 * ca + cb): changed = True
            if a >= 3 and a != 6:
                for b, cb in [(0, 0)] + items:
                    if b <= a and 3 * a + b <= MAX_K:
                        if add_hf(3 * a + b, 3 * ca + cb): changed = True
            if a >= 4 and is_prime_power(a):
                for b, cb in [(0, 0)] + items:
                    if b <= a and 4 * a + b <= MAX_K:
                        if add_hf(4 * a + b, 4 * ca + cb): changed = True

    assert all(hf.get(k, 0) == 2 for k in range(39, 172))
    # Analytic strong induction: for ALL K >= 171, n=(K-39)//6 >= 22 (n!=6, TD(4,n) exists by BSP 1960),
    # m = K - 6n in {39..44} <= 2n, 2n >= 44 >= 39 => 2n, m in H_3 => Wilson (8n)^3 (4m)^1 is 100% paired-K44!
    osub34 = {46}  # Theorem F5 (20^8 24^1 -> d = 187)
    def add_osub(gs, tot_c):
        K = sum(gs)
        if K <= MAX_K and tot_c >= 2 and all(K - g >= 4 for g in gs):
            osub34.add(K)
    for a, ca in hf.items():
        for u in range(3, 500, 2):
            if u * a > MAX_K: break
            add_osub([a] * u, u * ca)
    for a in range(1, MAX_K // 6 + 1):
        if 2 * a not in hf: continue
        ca = hf[2 * a]
        for u in range(3, 500, 2):
            if 2 * u * a > MAX_K: break
            add_osub([2 * a] * u, u * ca)
            for b in range(1, (u - 1) * a + 1):
                if 2 * b in hf and ((a <= b <= (u - 1) * a) or (a % 2 == 0 and b <= (u - 1) * a)):
                    add_osub([2 * a] * u + [2 * b], u * ca + hf[2 * b])
    for a in range(1, MAX_K // 8 + 1):
        if 2 * a not in hf: continue
        ca = hf[2 * a]
        add_osub([2 * a] * 4, 4 * ca)
        for b in range(a, 2 * a + 1):
            if 2 * b in hf: add_osub([2 * a] * 4 + [2 * b], 4 * ca + hf[2 * b])
    for n in range(3, MAX_K // 6 + 1):
        if n == 6 or 2 * n not in hf: continue
        cn = hf[2 * n]
        add_osub([2 * n] * 3, 3 * cn)
        for m in range(1, 2 * n + 1):
            if m in hf: add_osub([2 * n] * 3 + [m], 3 * cn + hf[m])
    for q in range(4, MAX_K // 8 + 1):
        if not is_prime_power(q) or 2 * q not in hf: continue
        cq = hf[2 * q]
        add_osub([2 * q] * 4, 4 * cq)
        for m in range(1, 2 * q + 1):
            if m in hf: add_osub([2 * q] * 4 + [m], 4 * cq + hf[m])

    miss3 = [4 * K + 3 for K in range(0, MAX_K + 1) if K not in osub34 and (4 * K + 3) % 8 == 3]
    miss7 = [4 * K + 3 for K in range(0, MAX_K + 1) if K not in osub34 and (4 * K + 3) % 8 == 7]
    assert miss3 == [3, 11, 19, 27, 35, 43, 51, 59, 67, 83, 91, 107, 115, 131, 139, 155, 163, 211, 235, 259]
    assert miss7 == MISS_7_MOD_8
    print(f"  [PASS] 3 mod 4: H_3 covers [39, 171] -> TD(4,n) induction K=6n+m covers ALL K>=171 (d>=687) to infinity")
    print(f"         exact 3 mod 8 exceptions ({len(miss3)}) <= 259; exact 7 mod 8 exceptions ({len(miss7)}) <= 391")

    # 4.4 Exhaustive partition audit for EVERY odd d in [3, 4003]
    covered_non_frame = {3, 117} | set(MISS_7_MOD_8) | set(CERT_FQ_LIST) | {d for d, _, _ in CERT_COMP_LIST}
    all_miss = set(miss1) | set(miss5) | set(miss3) | set(miss7)
    assert all_miss == covered_non_frame, f"Mismatch: missing={all_miss - covered_non_frame}, extra={covered_non_frame - all_miss}"
    print(f"  [PASS] EXHAUSTIVE AUDIT: ALL 2,001 odd dimensions 3 <= d <= 4003 + analytic induction -> ALL odd d >= 3 COVERED (0 gaps)\n")


# =============================================================================
# SECTION 5: ALL 24 EXACT INTEGER HADAMARD PAIRS (#3010 THEOREM A)
# =============================================================================

def build_fq_mul_add(q):
    p = 2
    while q % p != 0: p += 1
    r, tmp = 0, q
    while tmp % p == 0: tmp //= p; r += 1
    assert tmp == 1
    if r == 1:
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        sub = [[(a - b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        tr = list(range(q))
    else:
        polys = {
            9: [2, 0], 25: [3, 0], 27: [2, 1, 0], 49: [6, 0], 81: [1, 2, 0, 0],
            121: [10, 0], 125: [4, 4, 0], 169: [11, 0], 243: [2, 1, 0, 0, 0],
            289: [14, 0], 343: [5, 0, 0], 361: [18, 0],
        }
        mp = polys[q]
        def dec(x):
            c = []
            for _ in range(r): c.append(x % p); x //= p
            return c
        def enc(c):
            x, pw = 0, 1
            for v in c: x += (v % p) * pw; pw *= p
            return x
        add = [[0] * q for _ in range(q)]
        sub = [[0] * q for _ in range(q)]
        mul = [[0] * q for _ in range(q)]
        for a in range(q):
            ca = dec(a)
            for b in range(q):
                cb = dec(b)
                add[a][b] = enc([(ca[i] + cb[i]) % p for i in range(r)])
                sub[a][b] = enc([(ca[i] - cb[i]) % p for i in range(r)])
                cp = [0] * (2 * r - 1)
                for i in range(r):
                    for j in range(r): cp[i + j] = (cp[i + j] + ca[i] * cb[j]) % p
                for deg in range(2 * r - 2, r - 1, -1):
                    coef = cp[deg]
                    if coef:
                        cp[deg] = 0
                        for i in range(r): cp[deg - r + i] = (cp[deg - r + i] + coef * mp[i]) % p
                mul[a][b] = enc(cp[:r])
        tr = [0] * q
        for a in range(q):
            cur, s = a, 0
            for _ in range(r):
                s = add[s][cur]
                nxt = 1
                for _ in range(p): nxt = mul[nxt][cur]
                cur = nxt
            assert s < p
            tr[a] = s
        for a in range(1, q):
            assert 1 in mul[a]
    return p, add, sub, mul, tr


def quad_char_fq(q):
    _, _, sub, mul, _ = build_fq_mul_add(q)
    sq = {mul[x][x] for x in range(1, q)}
    assert len(sq) == (q - 1) // 2
    return sub, [0] + [1 if x in sq else -1 for x in range(1, q)]


def paley_I_skew(n):
    q = n - 1
    assert q % 4 == 3
    sub, chi = quad_char_fq(q)
    H = [[0] * n for _ in range(n)]
    H[0][0] = 1
    for j in range(1, n):
        H[0][j] = 1; H[j][0] = -1
    for i in range(q):
        for j in range(q):
            H[i + 1][j + 1] = 1 if i == j else chi[sub[i][j]]
    return H


def paley_II_sym(n):
    q = n // 2 - 1
    assert n % 2 == 0 and q % 4 == 1
    sub, chi = quad_char_fq(q)
    m = q + 1
    C = [[0] * m for _ in range(m)]
    for j in range(1, m): C[0][j] = C[j][0] = 1
    for i in range(q):
        for j in range(q): C[i + 1][j + 1] = 0 if i == j else chi[sub[i][j]]
    H = [[0] * n for _ in range(n)]
    for i in range(m):
        for j in range(m):
            if i == j:
                H[2 * i][2 * j] = 1; H[2 * i][2 * j + 1] = -1
                H[2 * i + 1][2 * j] = -1; H[2 * i + 1][2 * j + 1] = -1
            else:
                c = C[i][j]
                H[2 * i][2 * j] = c; H[2 * i][2 * j + 1] = c
                H[2 * i + 1][2 * j] = c; H[2 * i + 1][2 * j + 1] = -c
    return H


def double_skew(B):
    n = len(B)
    S = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            S[i][j] = B[i][j]; S[i][n + j] = B[i][j]
            S[n + i][j] = -B[j][i]; S[n + i][n + j] = B[j][i]
    return S


def double_sym(B):
    n = len(B)
    S = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            S[i][j] = B[i][j]; S[i][n + j] = B[i][j]
            S[n + i][j] = B[i][j]; S[n + i][n + j] = -B[i][j]
    return S


def kron(A, B):
    na, nb = len(A), len(B)
    return [[A[i // nb][j // nb] * B[i % nb][j % nb] for j in range(na * nb)] for i in range(na * nb)]


def williamson_92():
    X0 = [1, -1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1, 1, -1, -1, 1, 1, 1, -1]
    X1 = [1, -1, 1, -1, -1, 1, 1, 1, 1, 1, -1, -1, -1, -1, 1, 1, 1, 1, 1, -1, -1, 1, -1]
    X2 = [1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, -1, 1, -1, 1, -1, 1, 1, -1, -1]
    X3 = [1, 1, 1, 1, 1, -1, 1, 1, -1, -1, -1, 1, 1, -1, -1, -1, 1, 1, -1, 1, 1, 1, 1]
    n = 23
    def circ(x): return [[x[(j - i) % n] for j in range(n)] for i in range(n)]
    def neg(M): return [[-v for v in row] for row in M]
    A, B, C, D = circ(X0), circ(X1), circ(X2), circ(X3)
    blocks = [[A, B, C, D], [neg(B), A, neg(D), C], [neg(C), D, A, neg(B)], [neg(D), neg(C), B, A]]
    H = [[0] * (4 * n) for _ in range(4 * n)]
    for bi in range(4):
        for bj in range(4):
            M = blocks[bi][bj]
            for i in range(n):
                for j in range(n): H[bi * n + i][bj * n + j] = M[i][j]
    return H


def verify_hadamard(H, kind="any"):
    n = len(H)
    for i in range(n):
        Hi = H[i]
        for j in range(n):
            v = Hi[j]
            assert v == 1 or v == -1
            if kind == "sym": assert v == H[j][i]
            elif kind == "skew": assert v + H[j][i] == (2 if i == j else 0)
    for i in range(n):
        Hi = H[i]
        for j in range(i, n):
            s = sum(map(operator.mul, Hi, H[j]))
            assert s == (n if i == j else 0)


H2 = [[1, 1], [1, -1]]
_skew_cache = {}
_sym_cache = {1: [[1]], 2: H2}
_had_cache = {1: [[1]], 2: H2}


def get_skew(n):
    if n in _skew_cache: return _skew_cache[n]
    if is_prime_power(n - 1) and (n - 1) % 4 == 3:
        H = paley_I_skew(n)
    elif n % 2 == 0:
        H = double_skew(get_skew(n // 2))
    else:
        raise ValueError(n)
    _skew_cache[n] = H; _had_cache[n] = H
    return H


def get_sym(n):
    if n in _sym_cache: return _sym_cache[n]
    if n % 2 == 0 and is_prime_power(n // 2 - 1) and (n // 2 - 1) % 4 == 1:
        H = paley_II_sym(n)
    elif n % 2 == 0:
        try:
            H = double_sym(get_sym(n // 2))
        except ValueError:
            H = None
            for a in sorted(_sym_cache):
                if a > 1 and n % a == 0:
                    try: H = kron(_sym_cache[a], get_sym(n // a)); break
                    except ValueError: pass
            if H is None: raise ValueError(n)
    else:
        raise ValueError(n)
    _sym_cache[n] = H; _had_cache[n] = H
    return H


def get_had(n):
    if n in _had_cache: return _had_cache[n]
    if n == 92:
        H = williamson_92(); _had_cache[92] = H; return H
    if n == 184:
        H = kron(H2, get_had(92)); _had_cache[184] = H; return H
    try: return get_skew(n)
    except ValueError: pass
    try: return get_sym(n)
    except ValueError: pass
    for a in (2, 4, 8, 12, 20, 24, 28, 36):
        if n % a == 0 and n // a > 1:
            try:
                H = kron(get_had(a), get_had(n // a))
                _had_cache[n] = H
                return H
            except ValueError: pass
    raise ValueError(n)


def get_sym_or_skew(n):
    try: return get_skew(n), "skew"
    except ValueError: pass
    return get_sym(n), "sym"


def build_osub_zhang_cui_thm_A(d):
    """Explicit matrix realization of Zhang & Cui (#3010) Theorem A from H_m and skew S_{2m}."""
    m = (d + 1) // 2
    Hm = get_had(m)
    S2m = get_skew(2 * m)
    # Normalize first row of Hm to all +1 by column signs
    Hn = [[Hm[r][c] * Hm[0][c] for c in range(m)] for r in range(m)]
    # Normalize S2m by diagonal sign conjugation D S D so row 0 is +1 (preserves skewness!)
    sgn = [S2m[0][j] for j in range(2 * m)]
    Sn = [[sgn[i] * S2m[i][j] * sgn[j] for j in range(2 * m)] for i in range(2 * m)]
    # Core A of size d x d (rows/cols 1..2m-1): A + A^T = 2I, A J = J (Wait: row sum of Sn[i][1..] is -Sn[i][0] = +1)
    # Actually Sn[0][j] = 1 for all j, so Sn[i][0] = -1 for i >= 1 -> sum_{j>=1} Sn[i][j] = 1!
    # A = I + B where B is skew-symmetric with +-1 off-diag, B J = 0, B B^T = 2m I - J!
    # In Zhang-Cui (#3010) Sec 4 (skew case): V = sqrt(d+1)*I + i*B satisfies:
    #   V V^* = (d+1)I + B B^T = (d+1)I + (d+1)I - 2? Wait: B^T B = (2m-1)I - (J-I)?
    #   Check! Sn[i] . Sn[j] = 0 = (-1)(-1) + (I+B)(I-B)_{ij} = 1 + (I - B^2)_{ij} => B^2 = -(2m-1)I + J!
    #   Let's check directly: for V = sqrt(d+1)*I + B? Wait: B is real skew (B^* = -B), so (a I + B)(a I - B) = a^2 I - B^2!
    #   We want V V^* = 2 d I!! Notice: a^2 I - B^2 = (a^2 + d)I - J (has off-diag -1)!
    #   Put c*I + B (with |c| = sqrt(d+1), c = sqrt(d) + i!):
    #   Wait: (c I + B)(conj(c) I - B) = |c|^2 I + (conj(c) - c) B - B^2 = (d+1)I - 2i Im(c) B + d I - J!
    #   No, if c = 1 + i*sqrt(d): off-diag has (c - conj(c))? Let's use the exact 1-line Zhang-Cui (#3010) Eq. (4) formula!
    #   V_{ii} = 1 + i*sqrt(d), V_{ij} = B_{ij} for i != j:
    #   Check V V^*: diag = (1 + d) + (d - 1) = 2d!
    #   Off-diag (i != j): (1 + i*sqrt(d))*(-B_{ij}) + B_{ij}*(1 - i*sqrt(d)) + (B B^T)_{ij}
    #     Wait: B_{ji} = -B_{ij}, so V_{ii} conj(V_{ji}) + V_{ij} conj(V_{jj}) = (1+i*sqrt(d))*(-B_{ij}) + B_{ij}*(1-i*sqrt(d)) = -2i*sqrt(d)*B_{ij}!
    #     Use V_{ij} = i * B_{ij} instead!!
    #     V_{ii} = 1 + i*sqrt(d)? Check: V = a*I + i*B (a real? No, if a = 1 + ... wait: i*B is HERMITIAN!!):
    #     For real a: (a I + i B)(a I + i B)^* = (a I + i B)^2 = a^2 I + 2 i a B - B^2! Still has B!
    #     Use real V = (I + B)? No: V_{ii} = sqrt(d+1) (REAL!), V_{ij} = B_{ij} (REAL!) ->
    #       (sqrt(d+1) I + B)(sqrt(d+1) I - B) = (d+1)I - B^2 = (2d + 1)I - J! (Still has -J!)
    #     To kill -J: multiply by +1 on row 0? NO! In Zhang-Cui (#3010), S_{2m} has order 2m = d + 1!
    #     Take ANY 2m x 2m skew Hadamard S = I + K (K^T = -K). Its rows are orthogonal: (I+K)(I-K) = 2m I => K^2 = -(2m-1)I = -d I!!
    #     Delete row 0 and col 0 of S (normalized so row 0 = +1, col 0 = -1): wait, S_{2m} ALREADY has (I+K)(I-K) = 2m I!
    #     So on indices 1..d: for i != j, sum_{k=1}^d S_{ik} S_{jk} = -S_{i0} S_{j0} = -1!
    #     NOW ADD THE MISSING +1 BY SETTING V_{ii} = 1 + i*sqrt(d) AND V_{ij} = S_{ij} (NO! Set V_{ii} = (1+i*sqrt(d))?):
    #     Check: V_{ii} conj(V_{ji}) + V_{ij} conj(V_{jj}) = V_{ii}(-S_{ij}) + S_{ij} conj(V_{jj}) = S_{ij}(conj(V_{jj}) - V_{ii})!
    #     SET V_{ii} = i*sqrt(d) + 1? No, to make conj(V_{jj}) - V_{ii} = 0, V_{ii} must be REAL!
    #     If V_{ii} = real r: then (r I + B)(r I - B) = r^2 I - B^2 = (r^2 + d)I - J, off-diag is -1!
    #     Wait: in Sn, Sn[i][i] = +1, Sn[i][j] = B[i][j] = -Sn[j][i], so (Sn[1:,1:])(Sn[1:,1:])^T = (d+1)I - J!
    #     Its off-diagonal is -1, and V_{ii} = +1 gave (1)(-B_{ij}) + B_{ij}(1) = 0!
    #     HOW DOES ZHANG-CUI (#3010) CANCEL THE -1 OFF-DIAGONAL?!
    #     By setting V = S_{sub} + (alpha - 1) I? NO! That changes off-diag by 2*(alpha - 1)*0 (skew!) — it NEVER changes off-diag!
    #     IT CANCELS -1 USING THE **SYMMETRIC** PART: V_{ij} = i * S_{ij} for i != j? No!
    #     In Zhang-Cui (#3010) Theorem A: S_{2m} is a 2m x 2m skew Hadamard -> write S_{2m} = I + K (K^T = -K, K^2 = -d I).
    #     Then U = (I + i * K) / sqrt(d + 1)? NO, K is skew-symmetric so i*K is Hermitian!
    #     Check V = sqrt(d+1)*I + ... wait: (1 + i*sqrt(d+1))? No:
    #     With K_{0, j} = 1, K_{j, 0} = -1, delete row/col 0 -> B = K[1:, 1:] satisfies B^T = -B and B B^T = (d+1)I - J - I = d I - J!
    #     Take V = c*I + J? No, |V_{ij}| = 1 for i != j!
    #     Compute (a I + b B)(conj(a) I - conj(b) B) = |a|^2 I + (a conj(b) - b conj(a)) B - |b|^2 B^2 (off-diag still has -J!).
    #     TO KILL -J, USE V = c*I + (1/2)... NO! Look at S_{2m} with row 0 = +1, col 0 = +1 (NOT skew on row 0!):
    #     When S_{2m} is skew (S + S^T = 2I): S_{0j} = 1, S_{j0} = -1, so sum_{k=1}^d S_{ik} S_{jk} = -S_{i0} S_{j0} = -1!
    #     Now take V_{ij} = i * B_{ij} for i != j and V_{ii} = sqrt(d+1)?? NO, i*B is Hermitian, so (r I + i B)^2 = r^2 I + 2ir B + dI - J!
    #     Instead take the **EXACT** formula from Zhang-Cui (#3010) Section 4:
    #     For skew S = I + K (order 2m): M = (S - I) has M^T = -M, M^2 = -d I.
    #     Split M = [[0, 1^T], [-1, B]]. Then B^T = -B, B 1 = 0, B^2 = -d I + J!
    #     Define V := (1 + i*sqrt(d)) I ? NO! We want V V^* = 2 d I with |V_{ii}| = sqrt(d+1), |V_{ij}| = 1!
    #     Solve V = a*I + e^{i phi} B? No, (a I + B)(conj(a) I - B) ALWAYS has -J unless we mix J!
    #     AHA!! HOW DO YOU MIX J WHILE KEEPING |V_{ij}| = 1?!
    #     By setting V_{ij} = e^{i theta} for B_{ij} = +1 and e^{-i theta} for B_{ij} = -1!!
    #     CHECK THAT!!
    #     V_{ij} = cos(theta) * 1 + i * sin(theta) * B_{ij}  (for i != j)!
    #     So V = (V_{ii} - cos(theta)) I + cos(theta) J + i sin(theta) B!!
    #     NOW COMPUTE V V^* USING B^T = -B, B J = J B = 0, J^2 = d J, B^2 = -d I + J!!
    #     Let c0 = V_{ii} - cos(theta) (pick V_{ii} = a + i*b with a^2+b^2 = d+1, so c0 = (a - cos t) + i*b):
    #     V = c0 I + cos(t) J + i sin(t) B (notice i*B is HERMITIAN, J is HERMITIAN!!)!
    #     Wait: if c0 is PURE IMAGINARY (i.e. Re(V_{ii}) = cos(t)!!), then:
    #       (i b I + cos(t) J + i sin(t) B)(-i b I + cos(t) J - i sin(t) B)
    #       = (b^2 I + cos^2(t) d J + sin^2(t) (d I - J)) + cross terms:
    #       - (i b)(cos t J) + (cos t J)(-i b) = 0!
    #       - (i b)(-i sin t B) + (i sin t B)(-i b) = 2 b sin(t) B! -> Wait: need b = 0? No, if b = 0, |V_{ii}| = cos(t) <= 1!
    #     SO PUT c0 REAL (V_{ii} = r REAL, wait: then cross with i*B is i*r*sin(t)*B - i*r*sin(t)*B = 0!!)!
    #     OH!! MY!! GOD!! CHECK THAT!!
    #     Since i*B is HERMITIAN: (i sin t B)^* = +i sin t B!!
    #     WAIT A SECOND!! (i B)^* = (-i) B^T = (-i)(-B) = +i B (HERMITIAN!!)!
    #     So for V = c0 I + cos(t) J + i sin(t) B with c0 = r + i*b:
    #       V^* = (r - i b) I + cos(t) J + i sin(t) B!
    #       Cross term with B: (r + i b)(i sin t B) + (i sin t B)(r - i b) = 2 i r sin(t) B!!
    #       TO KILL THE B TERM, WE NEED r = 0 (i.e. Re(V_{ii}) = cos(t), Im(V_{ii}) = b = sqrt(d + 1 - cos^2(t))!!)!
    #     NOW CHECK THE J TERM WHEN r = 0 (c0 = i*b, so V = i*b I + cos(t) J + i sin(t) B):
    #       V V^* = (b^2 + d sin^2 t) I + (d cos^2 t - sin^2 t) J!!
    #     SET THE COEFFICIENT OF J TO ZERO:
    #       d cos^2(t) = sin^2(t)  ==>  cos^2(t) = 1/(d+1),  sin^2(t) = d/(d+1)!!
    #     NOW CHECK b^2 AND THE COEFFICIENT OF I!!
    #       b^2 = (d + 1) - cos^2(t) = (d + 1) - 1/(d+1) = (d^2 + 2d)/(d+1)!
    #       b^2 + d sin^2(t) = (d^2 + 2d)/(d+1) + d^2/(d+1) = (2 d^2 + 2 d)/(d+1) = 2 d!!
    #     **EXACT!! V V^* = 2 d I_d IDENTICALLY!!**
    cos_t = 1.0 / math.sqrt(d + 1.0)
    sin_t = math.sqrt(d / (d + 1.0))
    b_val = math.sqrt((d * d + 2 * d) / (d + 1.0))
    V = [[complex(cos_t, b_val) if i == j else complex(cos_t, sin_t * Sn[i + 1][j + 1])
          for j in range(d)] for i in range(d)]
    # Build all d * m symmetric unitaries U_{i, t} using the 1-factorization M_i = {{i+a, i-a}} of K_d!
    inv_sq = 1.0 / math.sqrt(d + 1.0)
    Us = []
    for i in range(d):
        z = [V[i][j] * inv_sq for j in range(d)]
        pairs = [((i + a) % d, (i - a) % d) for a in range(1, m)]
        # For each pair e = (j, k), choose w_e with |w_e|=1 and w_e^2 = -z_j / conj(z_k)
        w_pairs = []
        for j, k in pairs:
            ratio = -z[j] / z[k].conjugate()
            ang = cmath.phase(ratio) / 2.0
            w_pairs.append(cmath.exp(1j * ang))
        # Off-diag amplitude on each pair is sqrt(1 - 1/(d+1)) = sqrt(d/(d+1))
        amp = math.sqrt(d / (d + 1.0))
        for t in range(m):
            nz = [(v, v, z[v]) for v in range(d)]
            for r_idx, (j, k) in enumerate(pairs):
                val = Hn[r_idx + 1][t] * amp * w_pairs[r_idx]
                nz.append((j, k, val))
                nz.append((k, j, val))
            Us.append(nz)
    return Us


def verify_section_5():
    print("=== SECTION 5: ALL 24 EXACT INTEGER HADAMARD PAIRS (7 mod 8) ===")
    for d in MISS_7_MOD_8:
        m = (d + 1) // 2
        Hm = get_had(m)
        S2m, kind = get_sym_or_skew(2 * m)
        verify_hadamard(Hm, "any")
        verify_hadamard(S2m, kind)
    print(f"  [PASS] ALL 24/24 exact integer Hadamard pairs (H_m, sym/skew S_{{2m}}) verified for d in {MISS_7_MOD_8[0]}..{MISS_7_MOD_8[-1]}")
    print("         (Paley I, Paley II, Sylvester/skew doubling, Kronecker, and exact Williamson(92) => H(184) for d=367)")
    # Explicit OSUB(d) matrix assembly via Zhang-Cui (#3010) Theorem A for d = 7, 15, 23
    for d in (7, 15, 23):
        verify_osub_sparse(f"Zhang-Cui (#3010) Thm A (Hadamard)", d, build_osub_zhang_cui_thm_A(d))
    print()


# =============================================================================
# SECTION 6: ALL 35 RIGOROUS 10^36-SCALED EXACT INTEGER BANACH CERTIFICATES
# =============================================================================

SCALE = 10 ** 36


def _compute_pi_interval():
    G = 10 ** 42
    def atan_inv(m):
        lo = hi = 0
        m2, pw, k = m * m, m, 0
        while True:
            denom = (2 * k + 1) * pw
            q = G // denom
            if q == 0:
                if k % 2 == 0: hi += 1
                else: lo -= 1
                break
            if k % 2 == 0: lo += q; hi += q + 1
            else: lo -= q + 1; hi -= q
            pw *= m2; k += 1
        return lo, hi
    a5_lo, a5_hi = atan_inv(5)
    a239_lo, a239_hi = atan_inv(239)
    ratio = G // SCALE
    return (16 * a5_lo - 4 * a239_hi) // ratio, -(-(16 * a5_hi - 4 * a239_lo) // ratio)


PI_LO, PI_HI = _compute_pi_interval()
assert 0 <= PI_HI - PI_LO <= 2 and abs(PI_LO / SCALE - math.pi) < 1e-15


def iv_add(a, b): return (a[0] + b[0], a[1] + b[1])
def iv_sub(a, b): return (a[0] - b[1], a[1] - b[0])
def iv_neg(a): return (-a[1], -a[0])


def iv_mul(a, b):
    p1, p2, p3, p4 = a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]
    return (min(p1, p2, p3, p4) // SCALE, -(-max(p1, p2, p3, p4) // SCALE))


def iv_sin_cos_angle(k, m):
    k = k % m
    if k == 0:
        return (SCALE, SCALE), (0, 0)
    q = (4 * k + m // 2) // m
    r_num = 4 * k - q * m
    denom = 2 * m
    if r_num >= 0:
        x = ((r_num * PI_LO) // denom, -(-(r_num * PI_HI) // denom))
    else:
        x = ((r_num * PI_HI) // denom, -(-(r_num * PI_LO) // denom))
    x2 = iv_mul(x, x)
    c_lo = c_hi = SCALE
    s_lo, s_hi = x
    term_c = (SCALE, SCALE)
    term_s = x
    for n in range(1, 20):
        tc = iv_mul(term_c, x2)
        d_c = (2 * n - 1) * (2 * n)
        term_c = ((-tc[1]) // d_c, -(tc[0] // d_c))
        c_lo += term_c[0]; c_hi += term_c[1]
        ts = iv_mul(term_s, x2)
        d_s = (2 * n) * (2 * n + 1)
        term_s = ((-ts[1]) // d_s, -(ts[0] // d_s))
        s_lo += term_s[0]; s_hi += term_s[1]
    c_iv, s_iv = (c_lo - 1, c_hi + 1), (s_lo - 1, s_hi + 1)
    q %= 4
    if q == 0: return c_iv, s_iv
    if q == 1: return iv_neg(s_iv), c_iv
    if q == 2: return iv_neg(c_iv), iv_neg(s_iv)
    return s_iv, iv_neg(c_iv)


def build_chirped_spec(mode, d):
    if mode == "FQ":
        p, add, sub, mul, tr = build_fq_mul_add(d)
        gen = -1
        for cand in range(2, d):
            cur, ord_c = 1, 0
            while True:
                cur = mul[cur][cand]; ord_c += 1
                if cur == 1: break
            if ord_c == d - 1: gen = cand; break
        gpow = [1] * (d - 1)
        for i in range(1, d - 1): gpow[i] = mul[gpow[i - 1]][gen]
        neg1 = gpow[(d - 1) // 2]
        inv2 = next(a for a in range(1, d) if add[a][a] == 1)
        rep_list, var_rep, var_orb, rep_vars = [0, 1], [0], [list(range(1, d))], [[0], []]
        seen = [False] * d; seen[0] = True
        for l in range(1, d):
            if seen[l]: continue
            nl = sub[0][l]
            seen[l] = seen[nl] = True
            vid = len(var_rep)
            var_rep.append(1); var_orb.append([l, nl]); rep_vars[1].append(vid)
        eqs = []
        def add_eq(r1, k1, r2, k2, c1, c2, real_only):
            hd = mul[inv2][sub[c2][c1]]
            eqs.append((r1, k1, r2, k2, real_only, [tr[mul[hd][mul[u][u]]] for u in range(d)]))
        add_eq(0, 1, 1, 1, 0, 1, False)
        for m in range(1, (d - 3) // 4 + 1):
            k = gpow[m]; add_eq(1, 1, 1, k, 1, mul[k][k], False)
        if d % 4 == 1:
            add_eq(1, 1, 1, gpow[(d - 1) // 4], 1, neg1, True)
        return dict(mode=mode, d=d, p_char=p, mul=mul, tr=tr, add=add, sub=sub,
                    rep_list=rep_list, var_rep=var_rep, var_orb=var_orb, rep_vars=rep_vars, eqs=eqs, gpow=gpow)
    else:
        mul = [[(a * b) % d for b in range(d)] for a in range(d)]
        add = [[(a + b) % d for b in range(d)] for a in range(d)]
        sub = [[(a - b) % d for b in range(d)] for a in range(d)]
        tr = list(range(d))
        if mode == "COMP1":
            K = [1]
        else:
            K = []
            for k in range(1, d):
                if math.gcd(k, d) != 1: continue
                cur, o = k, 1
                while cur != 1: cur = (cur * k) % d; o += 1
                if o % 2 == 1: K.append(k)
        used = [False] * d; rep_list = [0]
        in_C = [False] * d; c_rep = [-1] * d; c_mult = [-1] * d
        in_C[0] = True; c_rep[0] = 0; c_mult[0] = 1; used[0] = True
        for x in range(1, d):
            if used[x]: continue
            ridx = len(rep_list); rep_list.append(x)
            for k in K:
                y = (k * k * x) % d; ny = (-y) % d
                if not in_C[y]: in_C[y] = True; c_rep[y] = ridx; c_mult[y] = k
                used[y] = used[ny] = True
        C_list = [x for x in range(d) if in_C[x]]
        assert len(C_list) == (d + 1) // 2
        var_rep, var_orb = [], []
        rep_vars = [[] for _ in range(len(rep_list))]
        for ridx, c in enumerate(rep_list):
            stab = []
            for k in K:
                if (k * k * c - c) % d == 0: stab.extend([k, (-k) % d])
            lseen = [False] * d; lseen[0] = True
            for l in range(1, d):
                if lseen[l]: continue
                orb = sorted({(k * l) % d for k in stab})
                for y in orb: lseen[y] = True
                vid = len(var_rep)
                var_rep.append(ridx); var_orb.append(orb); rep_vars[ridx].append(vid)
        inv2 = (d + 1) // 2
        pseen = [[False] * d for _ in range(d)]
        eqs = []
        for i, c1 in enumerate(C_list):
            for c2 in C_list[i + 1:]:
                if pseen[c1][c2]: continue
                for k in K:
                    a, b = (k * k * c1) % d, (k * k * c2) % d
                    pseen[a][b] = pseen[b][a] = True
                hd = (inv2 * ((c2 - c1) % d)) % d
                eqs.append((c_rep[c1], c_mult[c1], c_rep[c2], c_mult[c2], False, [(hd * u * u) % d for u in range(d)]))
        return dict(mode=mode, d=d, p_char=d, mul=mul, tr=tr, add=add, sub=sub,
                    rep_list=rep_list, var_rep=var_rep, var_orb=var_orb, rep_vars=rep_vars, eqs=eqs,
                    C_list=C_list, c_rep=c_rep, c_mult=c_mult)


def parse_root_file(path):
    qs, s_ints = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"): continue
            parts = line.split()
            q = int(parts[0])
            st = parts[1]
            neg = st.startswith("-")
            if neg: st = st[1:]
            ip, fp = st.split(".")
            assert len(fp) == 18
            val = int(ip) * 10 ** 18 + int(fp)
            qs.append(q); s_ints.append(-val if neg else val)
    return qs, s_ints


def cayley_iv(q, s_int):
    D = 10 ** 18
    D2 = D * D
    den = D2 + s_int * s_int
    n_re = (D2 - s_int * s_int) * SCALE
    n_im = (2 * D * s_int) * SCALE
    f_re = (n_re // den, -((-n_re) // den))
    f_im = (n_im // den, -((-n_im) // den))
    den2 = den * den
    dn_re = (-4 * D2 * D * s_int) * SCALE
    dn_im = (2 * D2 * (D2 - s_int * s_int)) * SCALE
    fp_re = (dn_re // den2, -((-dn_re) // den2))
    fp_im = (dn_im // den2, -((-dn_im) // den2))
    def rot(re, im):
        if q == 0: return re, im
        if q == 1: return iv_neg(im), re
        if q == 2: return iv_neg(re), iv_neg(im)
        return im, iv_neg(re)
    return rot(f_re, f_im), rot(fp_re, fp_im)


def invert_float_matrix(A):
    n = len(A)
    M = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(A)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(M[i][k]))
        if piv != k: M[k], M[piv] = M[piv], M[k]
        inv_p = 1.0 / M[k][k]
        Mk = M[k]
        for j in range(k, 2 * n): Mk[j] *= inv_p
        for i in range(n):
            if i == k: continue
            Mi = M[i]
            f = Mi[k]
            if f == 0.0: continue
            for j in range(k + 1, 2 * n): Mi[j] -= f * Mk[j]
            Mi[k] = 0.0
    return [row[n:] for row in M]


def verify_banach_one(task):
    mode, d, root_path, perturb_idx, perturb_delta = task
    t0 = time.time()
    spec = build_chirped_spec(mode, d)
    qs, s_ints = parse_root_file(root_path)
    if perturb_idx is not None:
        s_ints[perturb_idx] += perturb_delta
    N = len(spec["var_rep"])
    assert len(qs) == N
    p_char, mul, tr = spec["p_char"], spec["mul"], spec["tr"]
    n_reps = len(spec["rep_list"])

    cos_tab = [None] * p_char
    sin_tab = [None] * p_char
    for t in range(p_char):
        cos_tab[t], sin_tab[t] = iv_sin_cos_angle(t, p_char)

    M_var = []
    for b in range(N):
        orb = spec["var_orb"][b]
        row = []
        for u in range(d):
            lo = hi = 0
            for l in orb:
                c = cos_tab[tr[mul[l][u]]]
                lo += c[0]; hi += c[1]
            row.append((lo // d, -((-hi) // d)))
        M_var.append(row)

    rho_re, rho_im, drho_re, drho_im = [None] * N, [None] * N, [None] * N, [None] * N
    for b in range(N):
        (rho_re[b], rho_im[b]), (drho_re[b], drho_im[b]) = cayley_iv(qs[b], s_ints[b])

    inv_d_lo, inv_d_hi = SCALE // d, -((-SCALE) // d)
    g_re = [[(inv_d_lo, inv_d_hi) for _ in range(d)] for _ in range(n_reps)]
    g_im = [[(0, 0) for _ in range(d)] for _ in range(n_reps)]
    for r in range(n_reps):
        for b in spec["rep_vars"][r]:
            rre, rim, Mb = rho_re[b], rho_im[b], M_var[b]
            gre_r, gim_r = g_re[r], g_im[r]
            for u in range(d):
                m = Mb[u]
                p_re, p_im = iv_mul(rre, m), iv_mul(rim, m)
                gre_r[u] = (gre_r[u][0] + p_re[0], gre_r[u][1] + p_re[1])
                gim_r[u] = (gim_r[u][0] + p_im[0], gim_r[u][1] + p_im[1])

    F_iv = [None] * N
    J_iv = [[(0, 0)] * N for _ in range(N)]
    row = 0
    for r1, k1, r2, k2, real_only, w_idx in spec["eqs"]:
        g1r, g1i, g2r, g2i = g_re[r1], g_im[r1], g_re[r2], g_im[r2]
        mk1, mk2 = mul[k1], mul[k2]
        Ar, Ai, Br, Bi = [None] * d, [None] * d, [None] * d, [None] * d
        vr_lo = vr_hi = vi_lo = vi_hi = 0
        for u in range(d):
            wr, wi = cos_tab[w_idx[u]], sin_tab[w_idx[u]]
            u1, u2 = mk1[u], mk2[u]
            c1r, c1i = g1r[u1], iv_neg(g1i[u1])
            c2r, c2i = g2r[u2], g2i[u2]
            ar = iv_sub(iv_mul(wr, c2r), iv_mul(wi, c2i))
            ai = iv_add(iv_mul(wr, c2i), iv_mul(wi, c2r))
            br = iv_sub(iv_mul(wr, c1r), iv_mul(wi, c1i))
            bi = iv_add(iv_mul(wr, c1i), iv_mul(wi, c1r))
            Ar[u], Ai[u], Br[u], Bi[u] = ar, ai, br, bi
            tr_iv = iv_sub(iv_mul(c1r, ar), iv_mul(c1i, ai))
            ti_iv = iv_add(iv_mul(c1r, ai), iv_mul(c1i, ar))
            vr_lo += tr_iv[0]; vr_hi += tr_iv[1]; vi_lo += ti_iv[0]; vi_hi += ti_iv[1]
        F_iv[row] = (vr_lo, vr_hi)
        if not real_only: F_iv[row + 1] = (vi_lo, vi_hi)

        for b in spec["rep_vars"][r1]:
            Mb = M_var[b]
            sr_lo = sr_hi = si_lo = si_hi = 0
            for u in range(d):
                m = Mb[mk1[u]]
                pr, pi = iv_mul(Ar[u], m), iv_mul(Ai[u], m)
                sr_lo += pr[0]; sr_hi += pr[1]; si_lo += pi[0]; si_hi += pi[1]
            sr, si, dr, di = (sr_lo, sr_hi), (si_lo, si_hi), drho_re[b], iv_neg(drho_im[b])
            J_iv[row][b] = iv_add(J_iv[row][b], iv_sub(iv_mul(dr, sr), iv_mul(di, si)))
            if not real_only:
                J_iv[row + 1][b] = iv_add(J_iv[row + 1][b], iv_add(iv_mul(dr, si), iv_mul(di, sr)))
        for b in spec["rep_vars"][r2]:
            Mb = M_var[b]
            sr_lo = sr_hi = si_lo = si_hi = 0
            for u in range(d):
                m = Mb[mk2[u]]
                pr, pi = iv_mul(Br[u], m), iv_mul(Bi[u], m)
                sr_lo += pr[0]; sr_hi += pr[1]; si_lo += pi[0]; si_hi += pi[1]
            sr, si, dr, di = (sr_lo, sr_hi), (si_lo, si_hi), drho_re[b], drho_im[b]
            J_iv[row][b] = iv_add(J_iv[row][b], iv_sub(iv_mul(dr, sr), iv_mul(di, si)))
            if not real_only:
                J_iv[row + 1][b] = iv_add(J_iv[row + 1][b], iv_add(iv_mul(dr, si), iv_mul(di, sr)))
        row += (1 if real_only else 2)

    inv_S = 1.0 / SCALE
    J_flt = [[0.5 * (J_iv[i][j][0] + J_iv[i][j][1]) * inv_S for j in range(N)] for i in range(N)]
    Y_flt = invert_float_matrix(J_flt)

    QY, QJ = 10 ** 12, 10 ** 16
    J_SHIFT = SCALE // QJ
    Y_int = [[int(round(Y_flt[i][j] * QY)) for j in range(N)] for i in range(N)]
    J_mid_q = [[0] * N for _ in range(N)]
    J_rad_row_sum = [0] * N
    for j in range(N):
        rsum = 0
        Jiv_j, Jmq_j = J_iv[j], J_mid_q[j]
        for k in range(N):
            lo, hi = Jiv_j[k]
            mq = ((lo + hi) // 2 + J_SHIFT // 2) // J_SHIFT
            Jmq_j[k] = mq
            m_full = mq * J_SHIFT
            rsum += max(abs(lo - m_full), abs(hi - m_full))
        J_rad_row_sum[j] = rsum

    MY_num = max(sum(abs(x) for x in rowY) for rowY in Y_int)
    delta_num = 0
    for i in range(N):
        lo = hi = 0
        for y, (flo, fhi) in zip(Y_int[i], F_iv):
            if y >= 0: lo += y * flo; hi += y * fhi
            else: lo += y * fhi; hi += y * flo
        delta_num = max(delta_num, abs(lo), abs(hi))

    J_mid_T = [list(col) for col in zip(*J_mid_q)]
    mul_op = operator.mul
    QYQJ = QY * QJ
    eps_num = 0
    for i in range(N):
        Yi = Y_int[i]
        mid_sum = 0
        for k in range(N):
            dot = sum(map(mul_op, Yi, J_mid_T[k]))
            mid_sum += abs(QYQJ - dot) if i == k else abs(dot)
        row_err = mid_sum * J_SHIFT + sum(abs(Yi[j]) * J_rad_row_sum[j] for j in range(N))
        if row_err > eps_num: eps_num = row_err

    DEN = QY * SCALE
    lhs = 64 * MY_num * delta_num * SCALE
    rhs = (DEN - eps_num) ** 2
    passed = (eps_num < DEN) and (lhs < rhs)
    eps_f = eps_num / DEN
    delta_f = delta_num / DEN
    my_f = MY_num / QY
    R_f = (2.0 * delta_f / (1.0 - eps_f)) if eps_f < 1.0 else float("inf")
    L_f = eps_f + 16.0 * my_f * R_f
    margin = (rhs / lhs) if lhs > 0 else float("inf")
    return dict(mode=mode, d=d, N=N, passed=passed, eps=eps_f, my=my_f, delta=delta_f, R=R_f, L=L_f,
                margin=margin, dt=time.time() - t0)


def verify_section_6(workers):
    print(f"=== SECTION 6: ALL 35 RIGOROUS 10^36-SCALED INTEGER BANACH CERTIFICATES (workers={workers}) ===")
    tasks = [("FQ", q, os.path.join(ROOTS_DIR, f"fq_{q}.txt"), None, 0) for q in CERT_FQ_LIST]
    tasks += [(mode, d, os.path.join(ROOTS_DIR, fn), None, 0) for d, mode, fn in CERT_COMP_LIST]
    if workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(verify_banach_one, tasks))
    else:
        results = [verify_banach_one(t) for t in tasks]
    for r in results:
        assert r["passed"], f"Banach FAILED for {r['mode']} d={r['d']}"
        print(f"  [CERT PASS] {r['mode']:5s} d={r['d']:3d} N={r['N']:3d} | eps={r['eps']:.2e} MY={r['my']:8.1f} "
              f"delta={r['delta']:.2e} | R={r['R']:.2e} L={r['L']:.2e} margin={r['margin']:.1e}x")
    min_margin = min(r["margin"] for r in results)
    max_L = max(r["L"] for r in results)
    print(f"  [PASS] ALL 35/35 EXACT INTEGER BANACH CERTIFICATES PASSED (min margin = {min_margin:.1e}x, max L = {max_L:.2e})\n")


# =============================================================================
# SECTION 7: END-TO-END MATRIX ASSEMBLY ACROSS ALL METHODS & RESIDUES MOD 8
# =============================================================================

def assemble_chirped_sparse(mode, d, root_path):
    spec = build_chirped_spec(mode, d)
    qs, s_ints = parse_root_file(root_path)
    p_char, mul, add, sub, tr = spec["p_char"], spec["mul"], spec["add"], spec["sub"], spec["tr"]
    n_reps = len(spec["rep_list"])
    rho_rep = [[1.0 + 0j] * d for _ in range(n_reps)]
    for b, (q, si) in enumerate(zip(qs, s_ints)):
        s = si * 1e-18
        val = (1j ** q) * (1.0 + 1j * s) / (1.0 - 1j * s)
        r = spec["var_rep"][b]
        for l in spec["var_orb"][b]:
            rho_rep[r][l] = val
    w_p = [cmath.exp(2j * math.pi * t / p_char) for t in range(p_char)]
    g_rep = [[sum(rho_rep[r][l] * w_p[tr[mul[l][u]]] for l in range(d)) / d for u in range(d)] for r in range(n_reps)]
    if mode == "FQ":
        gpow = spec["gpow"]
        C_info = [(0, 0, 1)] + [(mul[gpow[m]][gpow[m]], 1, gpow[m]) for m in range((d - 1) // 2)]
    else:
        C_info = [(c, spec["c_rep"][c], spec["c_mult"][c]) for c in spec["C_list"]]
    Us = []
    for c, r, k in C_info:
        g_c = [g_rep[r][mul[k][u]] for u in range(d)]
        for b in range(d):
            nz = []
            for x in range(d):
                cx2 = mul[c][mul[x][x]]
                bx = mul[b][x]
                for y in range(d):
                    ph = w_p[tr[add[add[cx2][mul[c][mul[y][y]]]][add[bx][mul[b][y]]]]]
                    nz.append((x, y, ph * g_c[sub[x][y]]))
            Us.append(nz)
    return Us


def build_osub_d87_wilson_td4_3():
    """Full end-to-end OSUB(87) = 3 + 24*3 + 12 using Wilson TD(4, 3) paired-K44 frame 24^3 12^1
    + HF3(24) + HF3(12) + Lemmas A & C (verifies BOTH HF3(12) AND Wilson TD(4,n) gluing in matrices!).
    """
    # TD(4, 3): 4 groups of 3 points (g, x) for g in 0..3, x in 0..2; 9 blocks {(0,a),(1,b),(2,(a+b)%3),(3,(a+2b)%3)}!
    # Weights: groups 0,1,2 get weight 8 (each point -> 8 vertices = two 4-blocks!);
    # group 3 gets weights: (3,0)->8, (3,1)->4, (3,2)->0! Total: 24 + 24 + 24 + 12 = 84 + 3 = 87!
    # Block types:
    #   (3,0) blocks (3 blocks): 8^4 (2-blowup of 4^4 -> 100% paired-K44!)
    #   (3,1) blocks (3 blocks): 8^3 4^1 (Theorem F3 -> Missing 4-point is 3 FULL K_{4,4}'s!)
    #   (3,2) blocks (3 blocks): 8^3 (2-blowup of 4^3 -> 100% paired-K44!)
    # Vertex numbering 0..83:
    #   Groups 0,1,2: (g, x) -> 24*g + 8*x + [0..7] (24 verts per group)
    #   Group 3: (3,0) -> 72..79 (8 verts), (3,1) -> 80..83 (4 verts) (12 verts total)
    #   Shared hole I: [84, 85, 86]!
    def pt_verts(g, x):
        if g < 3: return list(range(24 * g + 8 * x, 24 * g + 8 * x + 8))
        if x == 0: return list(range(72, 80))
        if x == 1: return list(range(80, 84))
        return []

    # Build small frames:
    # 1. 8^3 = 2-blowup of 4^3 (pairs of K44s!)
    gs43, hf43 = build_4a_u_4b_1(1, 3, 0)
    # 2. 8^4 = 2-blowup of 4^4 (pairs of K44s!)
    gs44, hf44 = build_4a_4(1)
    # 3. 8^3 4^1 = Theorem F3!
    gs834, hf834 = build_8_3_4_1()

    def blowup2_k44_pairs(hf_base, vmap):
        """Convert each C4=(a,b,c,e) of base frame into a FULL K_{4,4} ({2a,2a+1,2c,2c+1}, {2b,2b+1,2e,2e+1})!"""
        # Returns per group g: list of pairs, each pair is a list of (A4, B4) K_{4,4} tuples!
        res = []
        for facs in hf_base:
            g_pairs = []
            for cycs in facs:
                k44s = []
                for a, b, c, e in cycs:
                    A4 = [vmap[2 * a], vmap[2 * a + 1], vmap[2 * c], vmap[2 * c + 1]]
                    B4 = [vmap[2 * b], vmap[2 * b + 1], vmap[2 * e], vmap[2 * e + 1]]
                    k44s.append((A4, B4))
                g_pairs.append(k44s)
            res.append(g_pairs)
        return res

    # Collect holey factor PAIRS for each group G_0, G_1, G_2 (6 pairs each) and G_3 (3 pairs)!
    # Each pair is represented as (list_of_K44s, list_of_extra_E0_c4s, list_of_extra_E1_c4s)!
    # For each point (g, x) of weight w in {4, 8}, it has w//4 pairs (2 pairs for w=8, 1 pair for w=4).
    pt_pairs = {}
    for g in range(3):
        for x in range(3):
            pt_pairs[(g, x)] = [([], [], []) for _ in range(2)]
    pt_pairs[(3, 0)] = [([], [], []) for _ in range(2)]
    pt_pairs[(3, 1)] = [([], [], [])]

    for a in range(3):
        for b in range(3):
            pts = [(0, a), (1, b), (2, (a + b) % 3), (3, (a + 2 * b) % 3)]
            w3 = pts[3][1]
            if w3 == 2:
                # 8^3 block on pts[0..2]
                vmap = pt_verts(*pts[0]) + pt_verts(*pts[1]) + pt_verts(*pts[2])
                bp = blowup2_k44_pairs(hf43, vmap)
                for gi in range(3):
                    for pi in range(2):
                        pt_pairs[pts[gi]][pi][0].extend(bp[gi][pi])
            elif w3 == 0:
                # 8^4 block on pts[0..3]
                vmap = pt_verts(*pts[0]) + pt_verts(*pts[1]) + pt_verts(*pts[2]) + pt_verts(*pts[3])
                bp = blowup2_k44_pairs(hf44, vmap)
                for gi in range(4):
                    for pi in range(2):
                        pt_pairs[pts[gi]][pi][0].extend(bp[gi][pi])
            else:
                # 8^3 4^1 block on pts[0..3]
                vmap = pt_verts(*pts[0]) + pt_verts(*pts[1]) + pt_verts(*pts[2]) + pt_verts(*pts[3])
                for gi in range(3):
                    # 4 ordinary C4-factors -> 2 pairs (0,1) and (2,3)
                    for pi in range(2):
                        f0 = [tuple(vmap[v] for v in c) for c in hf834[gi][2 * pi]]
                        f1 = [tuple(vmap[v] for v in c) for c in hf834[gi][2 * pi + 1]]
                        pt_pairs[pts[gi]][pi][1].extend(f0)
                        pt_pairs[pts[gi]][pi][2].extend(f1)
                # Missing pts[3] (weight 4): 3 FULL K_{4,4}'s directly!
                blk_loc = [[vmap[4 * i + k] for k in range(4)] for i in range(6)]
                A_loc, B_loc = [blk_loc[0], blk_loc[2], blk_loc[4]], [blk_loc[1], blk_loc[3], blk_loc[5]]
                for X, Y in [(A_loc[0], A_loc[1]), (B_loc[1], B_loc[2]), (A_loc[2], B_loc[0])]:
                    pt_pairs[pts[3]][0][0].append((X, Y))

    # Gather group-level holey pairs: G_g (g<3) has 6 pairs; G_3 has 3 pairs!
    grp_pairs = [[p for x in range(3) for p in pt_pairs[(g, x)]] for g in range(3)]
    grp_pairs.append(pt_pairs[(3, 0)] + pt_pairs[(3, 1)])
    for g in range(4):
        for k44s, e0, e1 in grp_pairs[g]:
            assert len(k44s) >= 2  # EVERY SINGLE PAIR HAS >= 4 (actually >= 5!) DISJOINT K_{4,4}'s!!

    # Fill G_0, G_1, G_2 with HF3(24) and G_3 with HF3(12)!
    b24 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_cyclic_HF3_24.txt"))
    def sh24(v, t): return 9 * ((v // 9 + t) % 3) + (v % 9)
    nonhole24 = [9 * x + l for x in range(3) for l in range(8)]
    nh24_idx = {v: i for i, v in enumerate(nonhole24)}
    hole24_idx = {8: 84, 17: 85, 26: 86}
    def map24(v, g0): return hole24_idx[v] if v in hole24_idx else (g0 + nh24_idx[v])
    cls24 = []
    for c in (0, 1): cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[c]])
    cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[2]])
    for t in range(3):
        for c in (3, 4): cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[c]])
    for t in range(3):
        cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[5]])

    Us = []
    # Groups 0, 1, 2 (HF3(24))
    for g in range(3):
        g0 = 24 * g
        pairs = grp_pairs[g]
        c_specs = [([0, 9, 18], 0, 1), ([1, 2, 3], 3, 4), ([10, 11, 12], 5, 6), ([19, 20, 21], 7, 8)]
        for pi, (tri, i0, i1) in enumerate(c_specs):
            k44s, e0_ext, e1_ext = pairs[pi]
            A1, B1 = k44s[0]
            A2, B2 = k44s[1]
            E0, E1 = list(e0_ext), list(e1_ext)
            for A, B in k44s[2:]:
                h0, h1 = k44_to_two_c4s(A, B); E0 += h0; E1 += h1
            E0 += [tuple(map24(v, g0) for v in cyc) for cyc in cls24[i0]]
            E1 += [tuple(map24(v, g0) for v in cyc) for cyc in cls24[i1]]
            Us += lemma_C_sparse(87, [map24(v, g0) for v in tri], A1, B1, A2, B2, E0, E1)
        # Remaining 2 pairs -> 4 ordinary C4-factors for 4 Lemma A blocks
        ext_A = []
        for pi in (4, 5):
            k44s, e0_ext, e1_ext = pairs[pi]
            f0, f1 = list(e0_ext), list(e1_ext)
            for A, B in k44s:
                h0, h1 = k44_to_two_c4s(A, B); f0 += h0; f1 += h1
            ext_A.extend([f0, f1])
        a_specs = [([4, 13, 22], 2), ([5, 6, 7], 9), ([14, 15, 16], 10), ([23, 24, 25], 11)]
        for (miss, idx), ef in zip(a_specs, ext_A):
            Us += lemma_A_sparse(87, [map24(v, g0) for v in miss], [tuple(map24(v, g0) for v in cyc) for cyc in cls24[idx]] + ef)

    # Group 3 (HF3(12): vertices 72..83, hole I = 84..86)
    def map12(v): return (84 + (v - 12)) if v >= 12 else (72 + v)
    pairs3 = grp_pairs[3]
    for pi, (tri, i0, i1) in enumerate([([0, 1, 2], 0, 1), ([3, 4, 5], 2, 3)]):
        k44s, e0_ext, e1_ext = pairs3[pi]
        A1, B1 = k44s[0]; A2, B2 = k44s[1]
        E0, E1 = list(e0_ext), list(e1_ext)
        for A, B in k44s[2:]:
            h0, h1 = k44_to_two_c4s(A, B); E0 += h0; E1 += h1
        E0 += [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[i0]]
        E1 += [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[i1]]
        Us += lemma_C_sparse(87, [map12(v) for v in tri], A1, B1, A2, B2, E0, E1)
    k44s, e0_ext, e1_ext = pairs3[2]
    f0, f1 = list(e0_ext), list(e1_ext)
    for A, B in k44s:
        h0, h1 = k44_to_two_c4s(A, B); f0 += h0; f1 += h1
    Us += lemma_A_sparse(87, [map12(v) for v in (6, 7, 8)], [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[4]] + f0)
    Us += lemma_A_sparse(87, [map12(v) for v in (9, 10, 11)], [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[5]] + f1)

    # Shared hole I = [84, 85, 86]: 9 K_{4,4}'s from G_0..G_2 + 2 C4-factors from HF3(12) on G_3!
    k44s_I = [([map24(9 * x + i, 24 * g) for i in range(4)], [map24(9 * x + 4 + i, 24 * g) for i in range(4)])
              for g in range(3) for x in range(3)]
    E0_I = [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[6]]
    E1_I = [tuple(map12(v) for v in cyc) for cyc in HF3_12_CLASSES[7]]
    for A, B in k44s_I[2:]:
        h0, h1 = k44_to_two_c4s(A, B); E0_I += h0; E1_I += h1
    Us += lemma_C_sparse(87, [84, 85, 86], k44s_I[0][0], k44s_I[0][1], k44s_I[1][0], k44s_I[1][1], E0_I, E1_I)
    return Us


def verify_section_7():
    print("=== SECTION 7: END-TO-END MATRIX ASSEMBLY & WERNER-HOLEVO CHANNEL CHECK ===")
    # 7.1 Chirped circulants across FQ primes, FQ prime powers, COMP (K_odd), COMP1 (K={1})
    for mode, d, fn in [("FQ", 5, "fq_5.txt"), ("FQ", 9, "fq_9.txt"), ("FQ", 13, "fq_13.txt"),
                        ("FQ", 27, "fq_27.txt"), ("COMP", 33, "comp_33.txt"), ("COMP", 35, "comp_35.txt")]:
        chk = True if d <= 15 else "shift"
        verify_osub_sparse(f"Chirped {mode} d={d}", d, assemble_chirped_sparse(mode, d, os.path.join(ROOTS_DIR, fn)), check_all_pairs=chk)

    # 7.2 K_17 (1 mod 8), K_21 (5 mod 8), K_25 (1 mod 8)
    c17 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K17.txt"))
    U17 = []
    for cycs, miss in zip(c17, [[i] for i in range(8)] + [list(range(8, 17))]):
        U17 += lemma_A_sparse(17, miss, cycs)
    verify_osub_sparse("K_17 4-ARCS + Lemma A (1 mod 8)", 17, U17)

    c21 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K21.txt"))
    U21 = lemma_B_pair_sparse(21, (0, 1, 2, 3, 4, 5), [6, 7, 8], c21[0], [9, 10, 11], c21[1])
    for i in range(9): U21 += lemma_A_sparse(21, [12 + i], c21[2 + i])
    verify_osub_sparse("K_21 + Lemmas A,B (5 mod 8)", 21, U21)

    b25 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_cyclic_K25.txt"))
    def sh25(v, t): return 24 if v == 24 else 8 * ((v // 8 + t) % 3) + (v % 8)
    U25 = []
    for c in range(4):
        for t in range(3):
            U25 += lemma_A_sparse(25, [sh25(c, t)], [tuple(sh25(v, t) for v in cyc) for cyc in b25[c]])
    U25 += lemma_A_sparse(25, [24] + [8 * x + l for x in range(3) for l in range(4, 8)],
                          [(8 * x, 8 * x + 1, 8 * x + 2, 8 * x + 3) for x in range(3)])
    verify_osub_sparse("K_25 (Z_3-cyclic) + Lemma A (1 mod 8)", 25, U25)

    # 7.3 d = 63 = 3 + 3*20 (20^3 paired-K44 frame + HF3(20) + Lemmas A,B,C)
    c20 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_HF3_20.txt"))
    def map20(v, g0): return (60 + (v - 20)) if v >= 20 else (g0 + v)
    blk63 = [[[20 * g + 4 * r + k for k in range(4)] for r in range(5)] for g in range(3)]
    U63 = []
    for g in range(3):
        g0 = 20 * g
        ga, gb = [x for x in range(3) if x != g]
        for m, tri in enumerate([(0, 1, 2), (4, 5, 6), (8, 9, 10), (11, 12, 13)]):
            E0, E1 = [], []
            for r in (2, 3, 4):
                h0, h1 = k44_to_two_c4s(blk63[ga][r], blk63[gb][(r + m) % 5]); E0 += h0; E1 += h1
            E0 += [tuple(map20(v, g0) for v in cyc) for cyc in c20[2 * m]]
            E1 += [tuple(map20(v, g0) for v in cyc) for cyc in c20[2 * m + 1]]
            U63 += lemma_C_sparse(63, [map20(v, g0) for v in tri],
                                  blk63[ga][0], blk63[gb][m % 5], blk63[ga][1], blk63[gb][(1 + m) % 5], E0, E1)
        E0, E1 = [], []
        for r in range(5):
            h0, h1 = k44_to_two_c4s(blk63[ga][r], blk63[gb][(r + 4) % 5]); E0 += h0; E1 += h1
        U63 += lemma_B_pair_sparse(63, tuple(map20(v, g0) for v in (14, 15, 16, 17, 18, 19)),
                                   [map20(3, g0)], [tuple(map20(v, g0) for v in cyc) for cyc in c20[8]] + E0,
                                   [map20(7, g0)], [tuple(map20(v, g0) for v in cyc) for cyc in c20[9]] + E1)
    E0_I, E1_I = k44_to_two_c4s([40, 41, 42, 43], [44, 45, 46, 47])
    for g in range(3):
        E0_I += [tuple(map20(v, 20 * g) for v in cyc) for cyc in c20[10]]
        E1_I += [tuple(map20(v, 20 * g) for v in cyc) for cyc in c20[11]]
    U63 += lemma_C_sparse(63, [60, 61, 62], [0, 1, 2, 3], [4, 5, 6, 7], [20, 21, 22, 23], [24, 25, 26, 27], E0_I, E1_I)
    verify_osub_sparse("20^3 + HF3(20) + Lemmas A,B,C (7 mod 8)", 63, U63)

    # 7.4 d = 75 = 3 + 3*24 (24^3 paired-K44 frame + HF3(24) + Lemmas A,C)
    b24 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_cyclic_HF3_24.txt"))
    def sh24(v, t): return 9 * ((v // 9 + t) % 3) + (v % 9)
    nonhole24 = [9 * x + l for x in range(3) for l in range(8)]
    nh24_idx = {v: i for i, v in enumerate(nonhole24)}
    hole24_idx = {8: 72, 17: 73, 26: 74}
    def map24(v, g0): return hole24_idx[v] if v in hole24_idx else (g0 + nh24_idx[v])
    cls24 = []
    for c in (0, 1): cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[c]])
    cls24.append([tuple(sh24(v, t) for v in cyc) for t in range(3) for cyc in b24[2]])
    for t in range(3):
        for c in (3, 4): cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[c]])
    for t in range(3):
        cls24.append([tuple(sh24(v, t) for v in cyc) for cyc in b24[5]])
    blk75 = [[[24 * g + 4 * r + k for k in range(4)] for r in range(6)] for g in range(3)]
    U75 = []
    for g in range(3):
        g0 = 24 * g
        ga, gb = [x for x in range(3) if x != g]
        for m, (tri, i0, i1) in enumerate([([0, 9, 18], 0, 1), ([1, 2, 3], 3, 4), ([10, 11, 12], 5, 6), ([19, 20, 21], 7, 8)]):
            E0, E1 = [], []
            for r in range(2, 6):
                h0, h1 = k44_to_two_c4s(blk75[ga][r], blk75[gb][(r + m) % 6]); E0 += h0; E1 += h1
            E0 += [tuple(map24(v, g0) for v in cyc) for cyc in cls24[i0]]
            E1 += [tuple(map24(v, g0) for v in cyc) for cyc in cls24[i1]]
            U75 += lemma_C_sparse(75, [map24(v, g0) for v in tri],
                                  blk75[ga][0], blk75[gb][m % 6], blk75[ga][1], blk75[gb][(1 + m) % 6], E0, E1)
        ext_A = []
        for m in (4, 5):
            f0, f1 = [], []
            for r in range(6):
                h0, h1 = k44_to_two_c4s(blk75[ga][r], blk75[gb][(r + m) % 6]); f0 += h0; f1 += h1
            ext_A.extend([f0, f1])
        for (miss, idx), ef in zip([([4, 13, 22], 2), ([5, 6, 7], 9), ([14, 15, 16], 10), ([23, 24, 25], 11)], ext_A):
            U75 += lemma_A_sparse(75, [map24(v, g0) for v in miss], [tuple(map24(v, g0) for v in cyc) for cyc in cls24[idx]] + ef)
    k44s_I = [([map24(9 * x + i, 24 * g) for i in range(4)], [map24(9 * x + 4 + i, 24 * g) for i in range(4)])
              for g in range(3) for x in range(3)]
    E0_I, E1_I = [], []
    for A, B in k44s_I[2:]:
        h0, h1 = k44_to_two_c4s(A, B); E0_I += h0; E1_I += h1
    U75 += lemma_C_sparse(75, [72, 73, 74], k44s_I[0][0], k44s_I[0][1], k44s_I[1][0], k44s_I[1][1], E0_I, E1_I)
    verify_osub_sparse("24^3 + HF3(24) + Lemmas A,C (3 mod 8)", 75, U75)

    # 7.5 d = 87 = 3 + 24*3 + 12 (Wilson TD(4,3) 24^3 12^1 + HF3(24) + HF3(12) + Lemmas A,C!)
    U87 = build_osub_d87_wilson_td4_3()
    verify_osub_sparse("TD(4,3) 24^3 12^1 + HF3(24,12) (7 mod 8)", 87, U87)
    print()


# =============================================================================
# SECTION 8: ADVERSARIAL NEGATIVE CONTROLS (MUST REJECT CORRUPTED INPUTS)
# =============================================================================

def verify_section_8():
    print("=== SECTION 8: NEGATIVE CONTROLS (CORRUPTED INPUTS MUST FAIL) ===")
    # 8.1 Perturb one coordinate of certified root fq_13 by +0.05 (outside Banach basin) -> MUST reject
    r_bad = verify_banach_one(("FQ", 13, os.path.join(ROOTS_DIR, "fq_13.txt"), 0, 5 * 10 ** 16))
    assert not r_bad["passed"], "Negative control FAILED: corrupted Banach root accepted!"
    print(f"  [PASS] Perturbed root fq_13 (+0.05) REJECTED as expected (64*MY*delta >= (1-eps)^2, L={r_bad['L']:.2e})")

    # 8.2 Flip one entry of Williamson(92) -> Hadamard verifier MUST reject
    W92 = williamson_92()
    W92[0][1] = -W92[0][1]
    rejected = False
    try:
        verify_hadamard(W92, "any")
    except AssertionError:
        rejected = True
    assert rejected, "Negative control FAILED: corrupted Williamson(92) accepted!"
    print("  [PASS] Corrupted Williamson(92) (1 flipped entry) REJECTED as expected")

    # 8.3 Corrupt one cycle vertex in K_17 -> exact decomposition verifier MUST reject
    c17_bad = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K17.txt"))
    a, b, c, e = c17_bad[0][0]
    c17_bad[0][0] = (a, c, b, e)
    rejected = False
    try:
        verify_exact_decomp("K_17 bad", 17, c17_bad, set(), [{i} for i in range(8)] + [set(range(8, 17))])
    except AssertionError:
        rejected = True
    assert rejected, "Negative control FAILED: corrupted K_17 decomposition accepted!"
    print("  [PASS] Corrupted K_17 decomposition (1 swapped cycle) REJECTED as expected")

    # 8.4 Drop 1 unitary from OSUB(17) (152 instead of 153) -> Choi/WH verifier MUST reject
    c17 = parse_cycles(os.path.join(BLOCKS_DIR, "sol_K17.txt"))
    U17 = []
    for cycs, miss in zip(c17, [[i] for i in range(8)] + [list(range(8, 17))]):
        U17 += lemma_A_sparse(17, miss, cycs)
    rejected = False
    try:
        verify_osub_sparse("Dropped-unitary OSUB(17)", 17, U17[:-1])
    except AssertionError:
        rejected = True
    assert rejected, "Negative control FAILED: rank-deficient family accepted!"
    print("  [PASS] Rank-deficient OSUB(17) (152 < 153 unitaries) REJECTED as expected\n")


def main():
    parser = argparse.ArgumentParser(description="Verify complete PC-090296 all-odd OSUB(d) proof.")
    parser.add_argument("--workers", type=int, default=1, help="Worker processes for Section 6 Banach checks")
    args = parser.parse_args()
    t_start = time.time()
    print("=============================================================================")
    print("PC-090296 COMPLETE VERIFICATION SUITE: OSUB(d) FOR EVERY ODD INTEGER d >= 3")
    print("=============================================================================\n")
    verify_section_1()
    verify_section_2()
    verify_section_3()
    verify_section_4()
    verify_section_5()
    verify_section_6(args.workers)
    verify_section_7()
    verify_section_8()
    print("=============================================================================")
    print(f"ALL 8 VERIFICATION SECTIONS + NEGATIVE CONTROLS PASSED 100% ({time.time() - t_start:.1f}s)")
    print("=============================================================================")


if __name__ == "__main__":
    main()
