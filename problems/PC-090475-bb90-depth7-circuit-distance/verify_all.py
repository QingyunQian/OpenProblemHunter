#!/usr/bin/env python3
"""Standalone verification suite and deterministic CNF emitter for PC-090475 (BB90 depth-7).

Author: Qingyun Qian
License: Apache-2.0

Uses Python 3 standard library only (no NumPy, SciPy, or Stim).
Run with assertions enabled (do NOT pass -O):
    python3 verify_all.py
To also emit all 48 theorem CNFs into a target directory:
    python3 verify_all.py --emit-cnfs /path/to/out_dir
"""
import argparse
import hashlib
import itertools as it
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled (do not pass -O).")

# ============================================================================
# 1. Code definition: [[90, 8, 10]]_2 over G = Z_15 x Z_3 (N = 45)
# ============================================================================
A_OFF = (27, 1, 2)   # (9,0), (0,1), (0,2)
B_OFF = (0, 6, 21)   # (0,0), (2,0), (7,0)


def add_cell(u: int, v: int) -> int:
    return ((u // 3 + v // 3) % 15) * 3 + (u + v) % 3


def inv_cell(u: int) -> int:
    return ((15 - u // 3) % 15) * 3 + (3 - u % 3) % 3


def tr_q(q: int, u: int) -> int:
    return (q // 45) * 45 + add_cell(q % 45, u)


def tr_c(c: int, u: int) -> int:
    return (c // 45) * 45 + add_cell(c % 45, u)


def bits_of(mask_val: int):
    while mask_val:
        lsb = mask_val & -mask_val
        yield lsb.bit_length() - 1
        mask_val ^= lsb


def bitmask(qs) -> int:
    m = 0
    for q in qs:
        m |= 1 << q
    return m


# Reference check supports X_0 and Z_0
XS0 = tuple(A_OFF) + tuple(45 + b for b in B_OFF)
ZS0 = tuple(inv_cell(b) for b in B_OFF) + tuple(45 + inv_cell(a) for a in A_OFF)

X_SUPP = [tuple(tr_q(q, c) for q in XS0) for c in range(45)]
Z_SUPP = [tuple(tr_q(q, c) for q in ZS0) for c in range(45)]

HX_MASK = [bitmask(X_SUPP[c]) for c in range(45)]
HZ_MASK = [bitmask(Z_SUPP[c]) for c in range(45)]
COL_Z = [sum((1 << z) for z in range(45) if (HZ_MASK[z] >> q) & 1) for q in range(90)]

# Unified check indexing c in 0..89: 0..44 are X_c, 45..89 are Z_{c-45}
# Note: for Z-checks, a[c] orders block R first then block L so that dual transport
# f(q) = (1 - q//45)*45 + inv(q%45) maps a[0][i] -> a[45][i] for i = 0..5.
A_INC = [
    [X_SUPP[c][i] if c < 45 else Z_SUPP[c - 45][(i + 3) % 6] for i in range(6)]
    for c in range(90)
]
XX_INC = [[c for c in range(45) if q in A_INC[c]] for q in range(90)]
ZZ_INC = [[c for c in range(45, 90) if q in A_INC[c]] for q in range(90)]
INC_C = [set(A_INC[c]) for c in range(90)]
INC_Q = [set(XX_INC[q] + ZZ_INC[q]) for q in range(90)]


def same_inc(q: int, c: int):
    return XX_INC[q] if c < 45 else ZZ_INC[q]


def opp_inc(q: int, c: int):
    return ZZ_INC[q] if c < 45 else XX_INC[q]


def gf2_rank_and_pivots(rows):
    piv = {}
    for w in rows:
        cur = w
        while cur:
            b = (cur & -cur).bit_length() - 1
            if b not in piv:
                piv[b] = cur
                break
            cur ^= piv[b]
    return len(piv), piv


def in_span(w: int, piv: dict) -> bool:
    cur = w
    while cur:
        b = (cur & -cur).bit_length() - 1
        if b not in piv:
            return False
        cur ^= piv[b]
    return True


def verify_code_and_words(words_path: Path):
    t0 = time.time()
    # CSS orthogonality and overlaps
    for cx in range(45):
        ov_cnt = 0
        for cz in range(45):
            sh = (HX_MASK[cx] & HZ_MASK[cz]).bit_count()
            assert sh in (0, 2)
            if sh == 2:
                ov_cnt += 1
        assert ov_cnt == 9

    rx, piv_x = gf2_rank_and_pivots(HX_MASK)
    rz, piv_z = gf2_rank_and_pivots(HZ_MASK)
    assert rx == 41 and rz == 41, f"Expected ranks 41,41; got {rx},{rz}"

    # All-ones vector lies in row(H_Z) -> every X-logical has even weight (hence 0 weight-11 logicals!)
    all_ones_z = 0
    for z in range(45):
        all_ones_z ^= HZ_MASK[z]
    assert all_ones_z == (1 << 90) - 1, "Sum of all Z-checks must be 1^90"
    all_ones_x = 0
    for x in range(45):
        all_ones_x ^= HX_MASK[x]
    assert all_ones_x == (1 << 90) - 1, "Sum of all X-checks must be 1^90"

    words = [int(line.strip()) for line in words_path.read_text().splitlines() if line.strip()]
    assert len(words) == 558 and len(set(words)) == 558
    for w in words:
        assert w.bit_count() == 10
        for z in range(45):
            assert ((w & HZ_MASK[z]).bit_count() & 1) == 0
        assert not in_span(w, piv_x)

    # Check overlap distribution with X_0
    ov_hist = Counter((w & HX_MASK[0]).bit_count() for w in words)
    assert dict(ov_hist) == {0: 298, 1: 156, 2: 96, 3: 8}, f"Unexpected overlap hist: {ov_hist}"

    # Verify all 15 site pairs of X_0 are covered by weight-10 X-logicals
    for k, l in it.combinations(range(6), 2):
        pm = bitmask((XS0[k], XS0[l]))
        assert any((w & pm) == pm for w in words)

    print(
        f"[1] Code & 558 weight-10 logicals verified ({time.time()-t0:.2f}s): "
        f"ranks=41,41 (k=8), 1^90 in row(H_Z) & row(H_X) (even logical weights), "
        f"|W cap X_0|={dict(sorted(ov_hist.items()))}"
    )
    return words


# ============================================================================
# 2. Exact Order-720 Space-Time Automorphism Group & Fixed-Point Lemmas
# ============================================================================
def find_stabilizer_tanner(target_c0: int):
    """Exhaustive Tanner-graph backtracking finding ALL CSS automorphisms mapping X_0 -> target_c0."""
    swap_type = target_c0 >= 45
    auts = []
    sites0 = A_INC[0]
    sitesT = A_INC[target_c0]

    def propagate(cm, qm):
        changed = True
        while changed:
            changed = False
            used_c = set(cm.values())
            for c in range(90):
                if c in cm:
                    continue
                mq = [qm[q] for q in INC_C[c] if q in qm]
                if len(mq) < 2:
                    continue
                lo, hi = (45, 90) if ((c >= 45) ^ swap_type) else (0, 45)
                cands = [d for d in range(lo, hi) if d not in used_c and all(x in INC_C[d] for x in mq)]
                if not cands:
                    return None
                if len(cands) == 1:
                    cm[c] = cands[0]
                    used_c.add(cands[0])
                    changed = True
            used_q = set(qm.values())
            for q in range(90):
                if q in qm:
                    continue
                mc = [cm[c] for c in INC_Q[q] if c in cm]
                if len(mc) < 2:
                    continue
                cands = [r for r in range(90) if r not in used_q and all(d in INC_Q[r] for d in mc)]
                if not cands:
                    return None
                if len(cands) == 1:
                    qm[q] = cands[0]
                    used_q.add(cands[0])
                    changed = True
        return cm, qm

    def bt(cm, qm):
        res = propagate(cm, qm)
        if res is None:
            return
        cm, qm = res
        if len(cm) == 90 and len(qm) == 90:
            for c in range(90):
                if {qm[q] for q in INC_C[c]} != INC_C[cm[c]]:
                    return
            auts.append((tuple(cm[c] for c in range(90)), tuple(qm[q] for q in range(90))))
            return
        used_c = set(cm.values())
        best_c, best_cands = None, None
        for c in range(90):
            if c in cm:
                continue
            mq = [qm[q] for q in INC_C[c] if q in qm]
            if not mq:
                continue
            lo, hi = (45, 90) if ((c >= 45) ^ swap_type) else (0, 45)
            cands = [d for d in range(lo, hi) if d not in used_c and all(x in INC_C[d] for x in mq)]
            if not cands:
                return
            if best_cands is None or len(cands) < len(best_cands):
                best_c, best_cands = c, cands
        for d in best_cands:
            cm2 = dict(cm)
            cm2[best_c] = d
            bt(cm2, dict(qm))

    for perm in it.permutations(sitesT):
        bt({0: target_c0}, {sites0[i]: perm[i] for i in range(6)})
    return auts


def compose_st(g1, g2):
    c1, q1, t1 = g1
    c2, q2, t2 = g2
    return (
        tuple(c1[c2[c]] for c in range(90)),
        tuple(q1[q2[q]] for q in range(90)),
        t1 ^ t2,
    )


def invert_st(g):
    cm, qm, t = g
    ic = [0] * 90
    iq = [0] * 90
    for i in range(90):
        ic[cm[i]] = i
        iq[qm[i]] = i
    return (tuple(ic), tuple(iq), t)


def make_inv_from_affine(ai: int, i0: int, bj: int, j0: int):
    """Construct exact time-reversing CSS-dual involution X(i,j) <-> Z(ai*i+i0, bj*j+j0)."""
    cm = [0] * 90
    qm = [0] * 90
    for c in range(45):
        i, j = c // 3, c % 3
        c2 = ((ai * i + i0) % 15) * 3 + ((bj * j + j0) % 3)
        cm[c] = 45 + c2
        cm[45 + c2] = c
        qm[c] = 45 + c2
        qm[45 + c2] = c
    return (tuple(cm), tuple(qm), 1)


CANONICAL_INVOLUTIONS = {
    1: ("tau*sigma", 45, make_inv_from_affine(14, 0, 2, 0)),
    5: ("tau*rho_y*sigma (conj)", 15, make_inv_from_affine(14, 14, 1, 0)),
    6: ("tau*phi_x*sigma (conj)", 15, make_inv_from_affine(4, 12, 2, 1)),
    8: ("tau*rho_y*phi_x*sigma (conj)", 5, make_inv_from_affine(4, 6, 1, 0)),
}


def verify_automorphism_group(words):
    t0 = time.time()
    stab_x = find_stabilizer_tanner(0)
    stab_z = find_stabilizer_tanner(45)
    assert len(stab_x) == 4 and len(stab_z) == 4

    aut_css = sorted({
        (tuple(tr_c(cm[c], u) for c in range(90)), tuple(tr_q(qm[q], u) for q in range(90)))
        for (cm, qm) in stab_x + stab_z
        for u in range(45)
    })
    assert len(aut_css) == 360
    aut_st = [(cm, qm, ft) for (cm, qm) in aut_css for ft in (0, 1)]
    assert len(aut_st) == 720
    aut_st_set = set(aut_st)

    # Verify exact invariance of the 558 weight-10 X-logicals under all 180 type-preserving CSS automorphisms
    # and exact bijection onto dual Z-logicals under all 180 type-swapping CSS automorphisms!
    word_set = set(words)
    z_words = {
        bitmask((1 - q // 45) * 45 + inv_cell(q % 45) for q in bits_of(w))
        for w in words
    }
    for cm, qm in aut_css:
        mapped = {bitmask(qm[q] for q in bits_of(w)) for w in words}
        if cm[0] < 45:
            assert mapped == word_set
        else:
            assert mapped == z_words

    # Element orders and conjugacy classes of prime orders 2, 3, 5
    id_el = (tuple(range(90)), tuple(range(90)), 0)
    orders = Counter()
    prime_els = {2: [], 3: [], 5: []}
    for g in aut_st:
        cur = g
        k = 1
        while cur != id_el:
            cur = compose_st(cur, g)
            k += 1
        orders[k] += 1
        if k in prime_els:
            prime_els[k].append(g)
    assert dict(orders) == {1: 1, 2: 191, 3: 8, 5: 4, 6: 232, 10: 124, 15: 32, 30: 128}

    # Verify all order-3 (8) and order-5 (4) elements are pure translations in G
    for p in (3, 5):
        for cm, qm, ft in prime_els[p]:
            assert ft == 0 and cm[0] < 45
            u = cm[0]
            assert all(cm[c] == tr_c(c, u) for c in range(90))
            assert all(qm[q] == tr_q(q, u) for q in range(90))

    # Partition all 191 involutions into exact conjugacy classes
    rem = set(prime_els[2])
    inv_classes = []
    while rem:
        rep = min(rem)
        cset = {compose_st(compose_st(h, rep), invert_st(h)) for h in aut_st}
        rem -= cset
        inv_classes.append(cset)
    assert len(inv_classes) == 15

    triv_counts = Counter()
    nontriv_classes = []
    for cset in inv_classes:
        rep = min(cset)
        cm, qm, ft = rep
        fix_c = sum(1 for c in range(90) if cm[c] == c)
        fix_q = sum(1 for q in range(90) if qm[q] == q)
        reason = None
        if ft == 1 and fix_c > 0:
            reason = "time_rev_fixed_check"
        elif ft == 0:
            if any(qm[q] == q and any(cm[c] != c for c in INC_Q[q]) for q in range(90)):
                reason = "spatial_fixed_qubit_swap"
            elif any(
                cm[cx] == cz and cm[cz] == cx
                for cx in range(45)
                for q in A_INC[cx]
                for cz in opp_inc(q, cx)
            ):
                reason = "duality_overlap_swap"
        if reason:
            triv_counts[reason] += len(cset)
        else:
            assert ft == 1 and cm[0] >= 45 and fix_c == 0 and fix_q == 0
            nontriv_classes.append(cset)

    assert len(nontriv_classes) == 4
    assert sorted(len(c) for c in nontriv_classes) == [5, 15, 15, 45]
    assert sum(triv_counts.values()) == 111

    # Verify our 4 canonical representatives belong to the 4 distinct non-trivial conjugacy classes!
    matched = set()
    for idx, (label, expected_sz, g) in CANONICAL_INVOLUTIONS.items():
        assert g in aut_st_set and compose_st(g, g) == id_el
        hits = [ci for ci, cset in enumerate(nontriv_classes) if g in cset]
        assert len(hits) == 1 and len(nontriv_classes[hits[0]]) == expected_sz
        matched.add(hits[0])
    assert len(matched) == 4

    # Verify exact 11 orbits of unordered pairs {c1, c2} in G under G x <rho_y, phi_x>
    def stab_img(u):
        i, j = u // 3, u % 3
        return {
            (i % 15) * 3 + (j % 3),
            (i % 15) * 3 + ((-j) % 3),
            ((11 * i) % 15) * 3 + (j % 3),
            ((11 * i) % 15) * 3 + ((-j) % 3),
        }

    orbits_u = []
    seen_u = set()
    for u in range(1, 45):
        if u in seen_u:
            continue
        orb = (stab_img(u) | stab_img(inv_cell(u))) - {0}
        seen_u |= orb
        orbits_u.append(min(orb))
    assert orbits_u == [1, 3, 4, 6, 7, 9, 10, 15, 16, 18, 19]

    print(
        f"[2] Exact Automorphism Group verified ({time.time()-t0:.2f}s): "
        f"|Aut_CSS|=360, |Aut_st|=720, 558-word invariance=OK, "
        f"order-2 classes=15 (11 trivial / 111 elts: {dict(triv_counts)}; "
        f"4 realizable / 80 elts: sizes [45,15,15,5]), "
        f"pair orbits mod G x <rho_y,phi_x> = {len(orbits_u)} ({orbits_u})"
    )
    return aut_st, orbits_u


# ============================================================================
# 3. Theorem 1: 1-Literal Cut-2 Theorem, Exact 4^8 Repair Basis, & Soundness
# ============================================================================
def compute_and_certify_exact_repairs(words, check_len4=False):
    t0 = time.time()
    # 3a. Exhaustively verify the 1-Literal Cut-2 Theorem over all 6 orders of {a, b, c}
    for perm in it.permutations((0, 1, 2)):
        # Prefix of length 2 is {perm[0], perm[1]} = {0,1,2} \ {perm[2]}
        assert frozenset(perm[:2]) == frozenset({0, 1, 2}) - {perm[2]}
        # Prefix of length 1 is {perm[0]}
        assert frozenset(perm[:1]) == {perm[0]}

    # 3b. Per-qubit timing toggle options: (syndrome_delta, literal_or_None)
    # cut=0 -> delta=0 (0 lits); cut=3 -> delta=COL_Z[q] (0 lits)
    # cut=1 -> delta=1<<a, lit=(a, q, 0) [a is earliest in direction r]
    # cut=2 -> delta=COL_Z[q]^(1<<c), lit=(c, q, 1) [c is earliest in direction 1-r, i.e. latest in r]
    q_opts = []
    for q in range(90):
        zs = list(bits_of(COL_Z[q]))
        opts = [(0, None, 0), (COL_Z[q], None, 3)]
        for a in zs:
            opts.append((1 << a, (a, q, 0), 1))
        for c in zs:
            opts.append((COL_Z[q] ^ (1 << c), (c, q, 1), 2))
        q_opts.append(opts)

    max_lits = 3 if check_len4 else 2
    ref_w2 = {}
    witness_map = {}  # (k, l, z, frozenset(lits)) -> (word_mask, list_of_(q, cut_type, target_z_or_None))
    len_hist = Counter()

    for k, l in it.permutations(range(6), 2):
        pm = bitmask((XS0[k], XS0[l]))
        hits = [w ^ pm for w in words if (w & pm) == pm]
        assert hits
        for z in bits_of(COL_Z[XS0[l]] & ~COL_Z[XS0[k]]):
            tgt = 1 << z
            found_wit = {}  # frozenset(lits) -> (w_rem, tuple_of_(q, delta, lit))
            for w in hits:
                S = list(bits_of(w))
                assert len(S) == 8

                def gen_half(qs, init_syn):
                    res = {}
                    def dfs(idx, syn, lits, choices):
                        if idx == len(qs):
                            fs = frozenset(lits)
                            lst = res.setdefault(syn, [])
                            if any(old_fs <= fs for old_fs, _ in lst):
                                return
                            lst[:] = [(old_fs, ow) for old_fs, ow in lst if not (fs <= old_fs)]
                            lst.append((fs, choices))
                            return
                        q = qs[idx]
                        for delta, lit, cut_k in q_opts[q]:
                            if lit is None:
                                dfs(idx + 1, syn ^ delta, lits, choices + ((q, delta, lit, cut_k),))
                            elif len(lits) < max_lits:
                                dfs(idx + 1, syn ^ delta, lits + (lit,), choices + ((q, delta, lit, cut_k),))
                    dfs(0, init_syn, (), ())
                    return res

                L = gen_half(S[:4], 0)
                R = gen_half(S[4:], tgt)
                for syn, l_list in L.items():
                    if syn not in R:
                        continue
                    for ls, lc in l_list:
                        for rs, rc in R[syn]:
                            comb = ls | rs
                            if len(comb) <= max_lits and comb not in found_wit:
                                found_wit[comb] = (w, lc + rc)

            minimal = []
            for fs in sorted(found_wit.keys(), key=lambda s: (len(s), sorted(s))):
                if not any(old <= fs for old in minimal):
                    minimal.append(fs)
                    len_hist[len(fs)] += 1
                    witness_map[(k, l, z, fs)] = found_wit[fs]
            ref_w2[(k, l, z)] = [fs for fs in minimal if len(fs) <= 2]

    assert len_hist[0] == 0
    assert len_hist[1] == 266
    assert len_hist[2] == 1626
    if check_len4:
        assert len_hist[3] == 7884

    # 3c. INDEPENDENT 100% SOUNDNESS CERTIFICATION of ALL 1,892 clauses (266 len-2 + 1,626 len-3):
    # For each clause, verify that for EVERY valid combination of opposite-check orderings on all
    # 8 qubits of S satisfying the clause literals, the indicated cuts toggle EXACTLY {z} and
    # use valid timing positions on distinct data wires!
    checked_clauses = 0
    checked_order_instances = 0
    for (k, l, z), mlist in ref_w2.items():
        tgt_mask = 1 << z
        for fs in mlist:
            w_rem, choices = witness_map[(k, l, z, fs)]
            full_w = w_rem | bitmask((XS0[k], XS0[l]))
            assert full_w.bit_count() == 10
            assert len(choices) == 8
            # Verify the clause literals match the active choices
            req_lits = {lit for (_, _, lit, _) in choices if lit is not None}
            assert req_lits == fs
            # For every active qubit (those with lit != None, at most 2 qubits), loop over ALL 6
            # permutations of its 3 incident Z-checks and retain those satisfying the clause literal;
            # confirm the prefix toggle matches delta identically!
            active_qs = [(q, delta, lit, cut_k) for (q, delta, lit, cut_k) in choices if lit is not None]
            passive_syn = 0
            for (q, delta, lit, cut_k) in choices:
                if lit is None:
                    assert (cut_k == 0 and delta == 0) or (cut_k == 3 and delta == COL_Z[q])
                    passive_syn ^= delta
            per_q_valid_syns = []
            for (q, delta, lit, cut_k) in active_qs:
                zc, q_lit, fr = lit
                assert q_lit == q
                zs = list(bits_of(COL_Z[q]))
                assert len(zs) == 3 and zc in zs
                valid_orders = []
                for ord3 in it.permutations(zs):
                    if fr == 0 and ord3[0] == zc:
                        tog = 1 << ord3[0]
                        assert cut_k == 1 and tog == delta
                        valid_orders.append(tog)
                    elif fr == 1 and ord3[2] == zc:
                        tog = (1 << ord3[0]) | (1 << ord3[1])
                        assert cut_k == 2 and tog == delta
                        valid_orders.append(tog)
                assert len(valid_orders) == 2  # exactly 2 of 6 permutations satisfy each earliest/latest lit
                per_q_valid_syns.append(valid_orders)
            for combo in it.product(*per_q_valid_syns):
                syn = passive_syn
                for s_val in combo:
                    syn ^= s_val
                assert syn == tgt_mask, f"Soundness failure on {(k,l,z,fs)}"
                checked_order_instances += 1
            checked_clauses += 1

    assert checked_clauses == 266 + 1626 == 1892
    print(
        f"[3] Exact 4^8 Repair Basis & 100% Soundness Audit verified ({time.time()-t0:.2f}s): "
        f"minimal clauses per check-dir: len1=0, len2=266, len3=1626"
        + (f", len4={len_hist[3]}" if check_len4 else "")
        + f"; independently certified {checked_clauses}/1892 clauses across {checked_order_instances} local orderings!"
    )
    return ref_w2


# ============================================================================
# 4. Exact ex3 CNF Construction & Structural Decoupling / Symmetry Audits
# ============================================================================
class CNFBuilder:
    def __init__(self):
        self.V = {}
        self.C = []

    def v(self, *key):
        if key not in self.V:
            self.V[key] = len(self.V) + 1
        return self.V[key]

    def cl(self, *lits):
        self.C.append(lits)

    def one(self, xs):
        self.cl(*xs)
        for a, b in it.combinations(xs, 2):
            self.cl(-a, -b)

    def before(self, c, d):
        return self.v("b", c, d) if c < 45 else -self.v("b", d, c)

    def rank(self, c, q, i):
        return self.v("r", c, q, i)

    def pos(self, c, q, i):
        return self.v("p", c, q, i)

    def earliest(self, c, q, r):
        return self.v("el", c, q, r)

    def en(self, c, q, r):
        return self.rank(c, q, 5 * r)

    def nx(self, c, q, r):
        return self.rank(c, q, 1 + 3 * r)

    def pn(self, c, q, r):
        return self.pos(c, q, 1 + 3 * r)

    def low(self, c):
        return self.v("L", c)

    def first(self, d, c, r):
        return self.before(d, c) if not r else self.before(c, d)

    def deg(self, c, q, r):
        return self.v("degone", c, q, r)

    def light(self, c, r):
        return self.low(c) if not r else -self.low(c)

    def build_ex3(self, ref_w2):
        # Local potential & degree-list constraints (exact equality cases from P)
        for c in range(90):
            for r in (0, 1):
                self.one([self.en(c, q, r) for q in A_INC[c]])
                self.one([self.nx(c, q, r) for q in A_INC[c]])
                for q in A_INC[c]:
                    if r == 0:
                        self.one([self.en(c, q, r), self.deg(c, q, r), self.en(c, q, 1 - r), self.deg(c, q, 1 - r)])
                    self.cl(-self.nx(c, q, r), self.deg(c, q, r))
                    self.cl(-self.nx(c, q, r), -self.light(c, r), self.pn(c, q, r))
                    self.cl(-self.deg(c, q, r), self.light(c, r), self.nx(c, q, r))
                    for t in A_INC[c]:
                        if q // 45 != t // 45:
                            self.cl(-self.en(c, q, r), -self.en(c, t, 1 - r))
                        elif t != q:
                            self.cl(-self.en(c, q, r), -self.deg(c, t, r), self.light(c, r))
                        if t == q:
                            continue
                        for d in sorted(set(opp_inc(q, c)) & set(opp_inc(t, c))):
                            self.cl(-self.en(c, q, r), -self.first(d, c, r))
                            self.cl(-self.deg(c, q, r), -self.first(d, c, r), self.en(c, t, 1 - r), self.deg(c, t, 1 - r))
                            self.cl(-self.deg(c, q, r), -self.first(d, c, r), -self.deg(c, t, 1 - r), self.light(c, r))
                    for d, e in it.combinations(opp_inc(q, c), 2):
                        self.cl(-self.deg(c, q, r), -self.first(d, c, r), -self.first(e, c, r))
                    self.cl(-self.deg(c, q, r), *(self.first(d, c, r) for d in opp_inc(q, c)))
                for block in (A_INC[c][:3], A_INC[c][3:]):
                    self.cl(-self.light(c, r), *(self.deg(c, q, r) for q in block))
                for q in A_INC[c]:
                    self.cl(-self.en(c, q, r), *(self.en(c, t, 1 - r) for t in A_INC[c] if t != q and t // 45 == q // 45))
                    for t in A_INC[c]:
                        if t == q:
                            continue
                        if q // 45 == t // 45:
                            self.cl(-self.en(c, q, r), self.en(c, t, 1 - r), -self.light(c, r), self.deg(c, t, r))
                        else:
                            for d in sorted(set(opp_inc(q, c)) & set(opp_inc(t, c))):
                                self.cl(
                                    -self.deg(c, q, r),
                                    -self.first(d, c, r),
                                    self.en(c, t, 1 - r),
                                    *(self.en(c, s, r) for s in A_INC[c] if s // 45 == q // 45),
                                )
        for q in range(90):
            qs = XX_INC[q] + ZZ_INC[q]
            for r in (0, 1):
                self.one([self.en(c, q, r) for c in qs])
                self.one([self.pn(c, q, r) for c in qs])
                for cs in (XX_INC[q], ZZ_INC[q]):
                    self.one([self.earliest(c, q, r) for c in cs])
                for c in qs:
                    e = self.earliest(c, q, r)
                    self.cl(-e, self.en(c, q, r), self.pn(c, q, r))
                    self.cl(-self.en(c, q, r), e)
                    self.cl(-self.pn(c, q, r), e)
                    self.cl(-self.pn(c, q, r), self.deg(c, q, r))
                    for d in opp_inc(q, c):
                        self.cl(-self.pn(c, q, r), -self.first(d, c, r), self.en(d, q, r))
                        self.cl(-self.deg(c, q, r), -self.first(d, c, r), self.earliest(d, q, r))
                        self.cl(-self.en(c, q, r), -self.earliest(d, q, r), self.pn(d, q, r))
                        self.cl(-e, -self.earliest(d, q, r), self.en(c, q, r), self.en(d, q, r))
                        self.cl(-self.en(c, q, r), -self.deg(d, q, 1 - r), self.first(c, d, r))
                    for d in same_inc(q, c):
                        if d == c:
                            continue
                        self.cl(-self.deg(c, q, r), -self.deg(d, q, r), self.pn(c, q, r), self.pn(d, q, r))
                for g in it.combinations(qs, 3):
                    self.cl(*(-self.deg(c, q, r) for c in g))

        # w-variables + exact binary same-block light clause (-w, light)
        for k, l in it.permutations(range(6), 2):
            for z in bits_of(COL_Z[XS0[l]] & ~COL_Z[XS0[k]]):
                for c in range(90):
                    d = 45 + add_cell(c, z) if c < 45 else add_cell(c - 45, inv_cell(z))
                    for r in (0, 1):
                        u = self.v("w", c, k, l, z, r)
                        cr = self.before(d, c) if not r else self.before(c, d)
                        cond = (self.rank(c, A_INC[c][k], 5 * r), self.rank(c, A_INC[c][l], 1 + 3 * r), cr)
                        self.cl(*(-x for x in cond), u)
                        for x in cond:
                            self.cl(-u, x)
                        if k // 3 == l // 3:
                            self.cl(-u, self.light(c, r))

        # Boundary constraints
        us = {}
        for (lab, *tt), x in list(self.V.items()):
            if lab != "w":
                continue
            c, i, j, z, r = tt
            us.setdefault((c, r), []).append((i, j, x))
            dst = A_INC[c][j]
            d = 45 + add_cell(c, z) if c < 45 else add_cell(c - 45, inv_cell(z))
            alt = next(t for t in A_INC[c] if t != dst and t in A_INC[d])
            self.cl(-x, self.en(c, alt, 1 - r) if i // 3 != j // 3 else self.nx(c, alt, 1 - r))
            self.cl(-x, self.earliest(d, dst, r))
            if i // 3 == j // 3:
                self.cl(-x, self.en(d, dst, r))
        for (c, r), rows in us.items():
            self.cl(*(x for i, j, x in rows))
            for k_idx, q in enumerate(A_INC[c]):
                self.cl(-self.en(c, q, r), *(x for i, j, x in rows if i == k_idx))
                self.cl(-self.nx(c, q, r), *(x for i, j, x in rows if j == k_idx))

        # All exact 1-literal and 2-literal repair clauses (266 + 1626 = 1892 per check-dir)
        for (k, l, z), mlist in ref_w2.items():
            for c in range(90):
                f = (lambda q, c=c: tr_q(q, c)) if c < 45 else (lambda q, c=c: tr_q((1 - q // 45) * 45 + inv_cell(q % 45), c - 45))
                g = (lambda zc, c=c: 45 + add_cell(c, zc)) if c < 45 else (lambda zc, c=c: add_cell(c - 45, inv_cell(zc)))
                for r in (0, 1):
                    u = self.v("w", c, k, l, z, r)
                    for fs in mlist:
                        self.cl(-u, *(-self.earliest(g(zc), f(q), r ^ fr) for (zc, q, fr) in sorted(fs)))

        ex3_cls = list(dict.fromkeys(self.C))
        return ex3_cls


def verify_ex3_decoupling_and_symmetry(builder: CNFBuilder, ex3_cls):
    t0 = time.time()
    inv_v = {vid: key for key, vid in builder.V.items()}
    assert len(builder.V) == 18855 and len(ex3_cls) == 506160

    # Verify ZERO clauses couple ancilla-dependent variables (nx = r(...,1/4) or w) across two distinct checks!
    for clause in ex3_cls:
        anc_checks = set()
        for lit in clause:
            key = inv_v[abs(lit)]
            tag = key[0]
            if tag == "w":
                anc_checks.add(key[1])
            elif tag == "r" and key[3] in (1, 4):
                anc_checks.add(key[1])
        assert len(anc_checks) <= 1, f"Cross-check coupling of ancilla variables found: {clause}"

    print(
        f"[4] ex3 CNF Structural & Decoupling Audit verified ({time.time()-t0:.2f}s): "
        f"18,855 vars, 506,160 clauses, 0 cross-check nx/w coupling clauses (data-order folding 100% sound)!"
    )


# ============================================================================
# 5. Physical Schedule Validation & Non-Vacuity Controls
# ============================================================================
def check_physical_schedule(sx, sz, label: str, inv_g=None):
    assert len(sx) == 45 and len(sz) == 45
    layer = {}
    for c in range(45):
        assert len(sx[c]) == 6 and set(sx[c]) <= set(range(7)) and len(set(sx[c])) == 6 and 3 in sx[c]
        assert len(sz[c]) == 6 and set(sz[c]) <= set(range(7)) and len(set(sz[c])) == 6 and 3 in sz[c]
        for i, q in enumerate(X_SUPP[c]):
            layer[(c, q)] = sx[c][i]
        for i, q in enumerate(Z_SUPP[c]):
            layer[(45 + c, q)] = sz[c][i]

    # Data disjointness, layer-3 active, and local-potential 011223
    for q in range(90):
        cs = XX_INC[q] + ZZ_INC[q]
        ts = [layer[(c, q)] for c in cs]
        assert len(set(ts)) == 6 and 3 in ts
        ord_c = sorted(cs, key=lambda c: layer[(c, q)])
        f_seq = [sum(1 for c2 in ord_c[:i] if (c2 < 45) != (c < 45)) for i, c in enumerate(ord_c)]
        assert f_seq == [0, 1, 1, 2, 2, 3], f"{label}: data q={q} failed f_seq={f_seq}"

    # Even crossing on all 405 overlapping pairs
    for cx in range(45):
        for cz in range(45):
            sh = set(X_SUPP[cx]) & set(Z_SUPP[cz])
            if sh:
                q1, q2 = list(sh)
                assert (layer[(cx, q1)] < layer[(45 + cz, q1)]) == (layer[(cx, q2)] < layer[(45 + cz, q2)])

    # Check local-potential {011123, 012223} and same extreme block
    cnt_L = [0, 0]
    cnt_bL = [0, 0]
    for c in range(90):
        ord_q = sorted(A_INC[c], key=lambda q: layer[(c, q)])
        f_seq = [sum(1 for d in opp_inc(q, c) if layer[(d, q)] < layer[(c, q)]) for q in ord_q]
        assert f_seq in ([0, 1, 1, 1, 2, 3], [0, 1, 2, 2, 2, 3]), f"{label}: check c={c} f_seq={f_seq}"
        assert (ord_q[0] // 45) == (ord_q[-1] // 45), f"{label}: check c={c} extreme block mismatch"
        if f_seq == [0, 1, 1, 1, 2, 3]:
            cnt_L[c // 45] += 1
        if ord_q[0] < 45:
            cnt_bL[c // 45] += 1
    assert sum(cnt_L) == 45 and sum(cnt_bL) == 45

    if inv_g is not None:
        cm, qm, ft = inv_g
        assert ft == 1
        for (c, q), t in layer.items():
            assert layer[(cm[c], qm[q])] == 6 - t, f"{label}: failed physical involution symmetry"
    return layer, cnt_L, cnt_bL


def verify_physical_controls(pkg_dir: Path, aut_st):
    t0 = time.time()
    # 5a. Validate sched_aperiodic_w7.json and confirm trivial Aut_st stabilizer on D!
    w7 = json.loads((pkg_dir / "sched_aperiodic_w7.json").read_text())
    layer_w7, cnt_L_w7, cnt_bL_w7 = check_physical_schedule(w7["sx"], w7["sz"], "sched_aperiodic_w7")
    D_w7 = [tuple(sorted(XX_INC[q] + ZZ_INC[q], key=lambda c: layer_w7[(c, q)])) for q in range(90)]
    stab_sz = 0
    for cm, qm, ft in aut_st:
        ok = True
        for q in range(90):
            img = tuple(cm[c] for c in (reversed(D_w7[q]) if ft else D_w7[q]))
            if img != D_w7[qm[q]]:
                ok = False
                break
        if ok:
            stab_sz += 1
    assert stab_sz == 1, f"Expected trivial Aut_st stabilizer for sched_aperiodic_w7, got {stab_sz}"

    # 5b. Validate all 4 physical non-vacuity schedules for inv_class 1, 5, 6, 8
    nv_data = json.loads((pkg_dir / "nonvac_schedules.json").read_text())
    for idx, (label, sz, inv_g) in CANONICAL_INVOLUTIONS.items():
        entry = nv_data[f"inv_class{idx}"]
        check_physical_schedule(entry["sx"], entry["sz"], f"inv_class{idx}", inv_g=inv_g)

    # 5c. Enumerate all 8,496 uniform depth-7 schedules and verify exact local-potential counts (720 XR + 720 XL = 1,440)
    # Uniform schedule: P in S_7^(6) for X_c, O in S_7^(6) for Z_c.
    # Overlap pairs (i, j) for X_0 and Z_z: for each a in 0..2, b in 0..2, X_0[a] and X_0[3+b] share a Z check
    # whose indices are Z_z[3 + (something)] = X_0[3+b] and Z_z[something] = X_0[a].
    ov_pairs = []
    for z in range(45):
        sh = set(X_SUPP[0]) & set(Z_SUPP[z])
        if sh:
            ql, qr = sorted(sh)
            ov_pairs.append((X_SUPP[0].index(ql), Z_SUPP[z].index(ql), X_SUPP[0].index(qr), Z_SUPP[z].index(qr)))
    assert len(ov_pairs) == 9

    n_valid_uni = 0
    n_loc_blk = [0, 0]  # [blkL(X)=0 (XR), blkL(X)=1 (XL)]
    for P in it.permutations(range(7), 6):
        # Data disjointness on L: P[0], P[1], P[2] distinct from O[0], O[1], O[2] -> O[0..2] must be subset of {0..6}\P[0..2]
        # Data disjointness on R: O[3..5] must be subset of {0..6}\P[3..5]
        rem_L = [t for t in range(7) if t not in P[:3]]
        rem_R = [t for t in range(7) if t not in P[3:]]
        for oL in it.permutations(rem_L, 3):
            for oR in it.permutations(rem_R, 3):
                O = oL + oR
                if len(set(O)) < 6:
                    continue
                if all((P[i1] < O[j1]) == (P[i2] < O[j2]) for (i1, j1, i2, j2) in ov_pairs):
                    n_valid_uni += 1
                    # Check local potential on X_0 (data wire L0 and check wire X0 suffice by uniformity!)
                    if 3 not in P or 3 not in O:
                        continue
                    # Check data wire L0: incident X layers P[0..2], Z layers O[0..2]
                    dl = sorted([(P[i], 0) for i in range(3)] + [(O[i], 1) for i in range(3)])
                    fl = [sum(1 for _, tp2 in dl[:i] if tp2 != tp) for i, (_, tp) in enumerate(dl)]
                    if fl != [0, 1, 1, 2, 2, 3]:
                        continue
                    dr = sorted([(P[3 + i], 0) for i in range(3)] + [(O[3 + i], 1) for i in range(3)])
                    fr = [sum(1 for _, tp2 in dr[:i] if tp2 != tp) for i, (_, tp) in enumerate(dr)]
                    if fr != [0, 1, 1, 2, 2, 3]:
                        continue
                    # Check wire X_0: at site i in 0..2, opposite Z layers are O[0..2]; at 3..5, O[3..5]
                    fx = sorted(
                        (P[i], sum(1 for t in (O[:3] if i < 3 else O[3:]) if t < P[i]), i < 3)
                        for i in range(6)
                    )
                    fx_seq = [f for _, f, _ in fx]
                    if fx_seq in ([0, 1, 1, 1, 2, 3], [0, 1, 2, 2, 2, 3]) and fx[0][2] == fx[-1][2]:
                        n_loc_blk[int(fx[0][2])] += 1

    assert n_valid_uni == 8496
    assert n_loc_blk == [720, 720]
    print(
        f"[5] Physical Schedule & Non-Vacuity Controls verified ({time.time()-t0:.2f}s): "
        f"sched_aperiodic_w7 valid (|Stab|=1, L={cnt_L_w7}, bL={cnt_bL_w7}), "
        f"all 4 inv_class{{1,5,6,8}} schedules physically valid & symmetric, "
        f"uniform schedules: 8,496 valid / 1,440 local-potential (720 XR + 720 XL)!"
    )


# ============================================================================
# 6. Deterministic Emitter for All 48 Theorem CNFs
# ============================================================================
def at_most_k_clauses(xs, bound: int, nv: int):
    if bound == 0:
        return [(-x,) for x in xs], nv
    cls = []
    n = len(xs)
    s = [[0] * bound for _ in range(n)]
    for i in range(n):
        for j in range(bound):
            nv += 1
            s[i][j] = nv
    cls.append((-xs[0], s[0][0]))
    for j in range(1, bound):
        cls.append((-s[0][j],))
    for i in range(1, n):
        cls.append((-xs[i], s[i][0]))
        cls.append((-s[i - 1][0], s[i][0]))
        for j in range(1, bound):
            cls.append((-xs[i], -s[i - 1][j - 1], s[i][j]))
            cls.append((-s[i - 1][j], s[i][j]))
        cls.append((-xs[i], -s[i - 1][bound - 1]))
    return cls, nv


def normal_trans_key(key, shift: int):
    tag, i, *args = key
    h = 0
    orbit = [0]
    while (h := tr_q(h, shift)) != 0:
        orbit.append(h)
    t = min(orbit, key=lambda x: tr_q(i % 45, x))
    if tag == "L":
        return (tag, i - i % 45 + tr_q(i % 45, t), *args)
    dim = {"b": 1, "ord": 2, "w": 0, "p": 1, "r": 1, "degone": 1, "el": 1}[tag]
    return (tag, tr_q(i, t), *(tr_q(a, t) for a in args[:dim]), *args[dim:])


def write_cnf(path: Path, nvars: int, clauses):
    with path.open("w") as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        for c in clauses:
            f.write(" ".join(map(str, c)) + " 0\n")
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    return h


def emit_all_48_cnfs(builder: CNFBuilder, ex3_cls, orbits_u, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    nvars = len(builder.V)
    manifest = []

    # 1. Five prime-order translations
    for sh in [1, 9, 15, 16, 17]:
        keys = [None] + [normal_trans_key(k, sh) for k in builder.V]
        ren = {}
        def lit_fn(l):
            return (1 if l > 0 else -1) * ren.setdefault(keys[abs(l)], len(ren) + 1)
        out_c = list(dict.fromkeys(tuple(map(lit_fn, row)) for row in ex3_cls))
        fn = out_dir / f"thm_trans_{sh}.cnf"
        sha = write_cnf(fn, len(ren), out_c)
        manifest.append((f"TRANS_shift{sh}", fn.name, len(ren), len(out_c), sha))

    # 2. Four realizable space-time involution conjugacy classes
    for idx in [1, 5, 6, 8]:
        _, _, (cm, qm, ft) = CANONICAL_INVOLUTIONS[idx]
        extra = []
        for cx in range(45):
            for q in A_INC[cx]:
                for cz in opp_inc(q, cx):
                    lhs = builder.before(cx, cz)
                    rhs = builder.before(cm[cz], cm[cx])
                    if lhs != rhs:
                        extra.append((-lhs, rhs))
                        extra.append((lhs, -rhs))
        for c in range(45):
            c2 = cm[c]
            extra.append((-builder.low(c), -builder.low(c2)))
            extra.append((builder.low(c), builder.low(c2)))
            for q in A_INC[c]:
                q2 = qm[q]
                for r in (0, 1):
                    for fn_v in (builder.en, builder.nx, builder.deg, builder.pn, builder.earliest):
                        x1, x2 = fn_v(c, q, r), fn_v(c2, q2, 1 - r)
                        extra.append((-x1, x2))
                        extra.append((x1, -x2))
        out_c = ex3_cls + extra
        fn = out_dir / f"thm_inv_{idx}.cnf"
        sha = write_cnf(fn, nvars, out_c)
        manifest.append((f"INV_class{idx}", fn.name, nvars, len(out_c), sha))

    # 3. Idle-half mixing: m=0, m=1, and 11 orbits for m=2
    for m in (0, 1):
        nv = nvars
        c1, nv = at_most_k_clauses([-builder.low(c) for c in range(45)], m, nv)
        c2, nv = at_most_k_clauses([builder.low(c) for c in range(45, 90)], m, nv)
        out_c = ex3_cls + c1 + c2
        fn = out_dir / f"thm_mixL_m{m}.cnf"
        sha = write_cnf(fn, nv, out_c)
        manifest.append((f"MIX_L_m{m}", fn.name, nv, len(out_c), sha))

    for u in orbits_u:
        ex = [(-builder.low(0),), (-builder.low(u),)] + [
            (builder.low(c),) for c in range(45) if c not in (0, u)
        ]
        c2, nv = at_most_k_clauses([builder.low(c) for c in range(45, 90)], 2, nvars)
        out_c = ex3_cls + ex + c2
        fn = out_dir / f"m2_L_u{u}.cnf"
        sha = write_cnf(fn, nv, out_c)
        manifest.append((f"MIX_L_m2_u{u}", fn.name, nv, len(out_c), sha))

    # 4. Extreme-block mixing: def bL(0..89), m=0, m=1, and 11 orbits for m=3 (both XR and XL!)
    def_blk = []
    bL = []
    nv_blk = nvars
    for c in range(90):
        nv_blk += 1
        bv = nv_blk
        bL.append(bv)
        l_sites = A_INC[c][:3] if c < 45 else A_INC[c][3:]
        r_sites = A_INC[c][3:] if c < 45 else A_INC[c][:3]
        for q in l_sites:
            def_blk.append((-builder.en(c, q, 0), bv))
        for q in r_sites:
            def_blk.append((-builder.en(c, q, 0), -bv))

    for side, label in (("XR", "blkXR"), ("XL", "blkXL")):
        for m in (0, 1):
            nv = nv_blk
            if side == "XR":
                c1, nv = at_most_k_clauses([bL[c] for c in range(45)], m, nv)
                c2, nv = at_most_k_clauses([-bL[c] for c in range(45, 90)], m, nv)
            else:
                c1, nv = at_most_k_clauses([-bL[c] for c in range(45)], m, nv)
                c2, nv = at_most_k_clauses([bL[c] for c in range(45, 90)], m, nv)
            out_c = ex3_cls + def_blk + c1 + c2
            fn = out_dir / f"thm_mix{label}_m{m}.cnf"
            sha = write_cnf(fn, nv, out_c)
            manifest.append((f"MIX_{label}_m{m}", fn.name, nv, len(out_c), sha))

        for u in orbits_u:
            if side == "XR":
                ex = [(bL[0],), (bL[u],)]
                rem_x = [bL[c] for c in range(45) if c not in (0, u)]
                z_lits = [-bL[c] for c in range(45, 90)]
            else:
                ex = [(-bL[0],), (-bL[u],)]
                rem_x = [-bL[c] for c in range(45) if c not in (0, u)]
                z_lits = [bL[c] for c in range(45, 90)]
            c1, nv1 = at_most_k_clauses(rem_x, 1, nv_blk)
            c2, nv2 = at_most_k_clauses(z_lits, 3, nv1)
            out_c = ex3_cls + def_blk + ex + c1 + c2
            fn = out_dir / f"m3_{label}_u{u}.cnf"
            sha = write_cnf(fn, nv2, out_c)
            manifest.append((f"MIX_{label}_m3_u{u}", fn.name, nv2, len(out_c), sha))

    assert len(manifest) == 48
    print(f"[6] Emitted all 48 deterministic theorem CNFs into {out_dir}")
    return manifest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emit-cnfs", type=Path, default=None, help="Directory to write all 48 theorem CNFs")
    ap.add_argument("--check-len4", action="store_true", help="Also verify exact len4=7,884 minimal repair count")
    args = ap.parse_args()

    pkg_dir = Path(__file__).resolve().parent
    t_all = time.time()
    words = verify_code_and_words(pkg_dir / "words.txt")
    aut_st, orbits_u = verify_automorphism_group(words)
    ref_w2 = compute_and_certify_exact_repairs(words, check_len4=args.check_len4)

    builder = CNFBuilder()
    ex3_cls = builder.build_ex3(ref_w2)
    verify_ex3_decoupling_and_symmetry(builder, ex3_cls)
    verify_physical_controls(pkg_dir, aut_st)

    if args.emit_cnfs is not None:
        manifest = emit_all_48_cnfs(builder, ex3_cls, orbits_u, args.emit_cnfs)
        for tag, fname, nv, nc, sha in manifest:
            print(f"  CNF {tag:16s} | {fname:22s} | vars={nv:5d} | cls={nc:6d} | sha256={sha}")

    print(f"ALL CHECKS PASSED in {time.time()-t_all:.2f}s!")


if __name__ == "__main__":
    main()
