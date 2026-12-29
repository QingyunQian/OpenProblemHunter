from __future__ import annotations

import math
import multiprocessing as mp
import os
import sys
import time
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial

import sympy as sp
from sympy.polys.matrices import DomainMatrix

# =============================================================================
# CORE 0: Exact Borcherds/Thielemans VOA Engine & Rational Linear Algebra
# =============================================================================

FACT = [factorial(k) for k in range(32)]


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    return FACT[n] // (FACT[k] * FACT[n - k])


def fast_nullspace_rank(rows_frac, ncols: int):
    """Exact Q rank and nullspace via SymPy DomainMatrix over QQ."""
    dm_rows = [[sp.QQ(x.numerator, x.denominator) for x in r] for r in rows_frac]
    DM = DomainMatrix(dm_rows, (len(rows_frac), ncols), sp.QQ)
    ns_dm = DM.nullspace().to_Matrix()
    null_vecs = []
    for r in range(ns_dm.rows):
        null_vecs.append(
            [Fraction(int(ns_dm[r, c].p), int(ns_dm[r, c].q)) for c in range(ncols)]
        )
    rk = ncols - len(null_vecs)
    return rk, null_vecs


class AbstractVOA:
    """Exact Borcherds/Thielemans abstract VOA OPE engine over Q with PBW canonicalization."""

    def __init__(self, gens_info, ope_table):
        self.gens = gens_info
        self.n_gens = len(gens_info)
        self.ferm = [g[2] for g in gens_info]
        self.two_h = [g[1] for g in gens_info]
        self.names = [g[0] for g in gens_info]
        self.max_pole = defaultdict(int)
        self.raw_ope = {}
        for (i, j, n), st in ope_table.items():
            if st:
                self.raw_ope[(i, j, n)] = {
                    k: Fraction(v) for k, v in st.items() if v != 0
                }
                if n > self.max_pole[(i, j)]:
                    self.max_pole[(i, j)] = n
        self._ope_cache = {}
        self._pbw_cache = {}
        for key in list(self.raw_ope.keys()):
            self.raw_ope[key] = self.pbw_state(self.raw_ope[key])

    def mon_parity(self, mon) -> int:
        p = 0
        for let in mon:
            if self.ferm[let[0]]:
                p ^= 1
        return p

    def mon_2h(self, mon) -> int:
        s = 0
        for gid, d in mon:
            s += self.two_h[gid] + 2 * d
        return s

    def add(self, s1, s2, scale=Fraction(1)):
        if not s2 or scale == 0:
            return dict(s1)
        res = dict(s1)
        for m, c in s2.items():
            nv = res.get(m, Fraction(0)) + c * scale
            if nv:
                res[m] = nv
            elif m in res:
                del res[m]
        return res

    def deriv_mon(self, mon, order: int = 1):
        cur = {mon: Fraction(1)}
        for _ in range(order):
            nxt = defaultdict(Fraction)
            for m, c in cur.items():
                lst = list(m)
                for idx in range(len(lst)):
                    gid, d = lst[idx]
                    lst[idx] = (gid, d + 1)
                    nxt[tuple(lst)] += c
                    lst[idx] = (gid, d)
            cur = {m: v for m, v in nxt.items() if v}
        return cur

    def deriv(self, state, order: int = 1):
        if order == 0:
            return dict(state)
        res = defaultdict(Fraction)
        for m, c in state.items():
            dm = self.deriv_mon(m, order)
            for mm, vv in dm.items():
                res[mm] += c * vv
        return self.pbw_state({m: v for m, v in res.items() if v})

    def letter_ope_letter(self, let1, let2, n: int):
        if n <= 0:
            raise ValueError("n must be >= 1")
        i, k1 = let1
        j, k2 = let2
        mp_ij = self.max_pole.get((i, j), 0)
        if mp_ij == 0:
            return {}
        res = defaultdict(Fraction)
        sgn = -1 if (k1 & 1) else 1
        a_min = max(0, 1 - (n - k1 - k2))
        a_max = min(k2, mp_ij - (n - k1 - k2))
        for a in range(a_min, a_max + 1):
            q = n - k1 - k2 + a
            st = self.raw_ope.get((i, j, q))
            if not st:
                continue
            coeff = Fraction(sgn * binom(k2, a) * FACT[n - 1], FACT[q - 1])
            dst = self.deriv(st, a)
            for m, v in dst.items():
                res[m] += coeff * v
        return self.pbw_state({m: v for m, v in res.items() if v})

    def pbw_mon(self, mon):
        if len(mon) <= 1:
            return {mon: Fraction(1)}
        cached = self._pbw_cache.get(mon)
        if cached is not None:
            return cached
        is_ok = True
        for k in range(len(mon) - 1):
            a, b = mon[k], mon[k + 1]
            if a > b or (a == b and self.ferm[a[0]]):
                is_ok = False
                break
        if is_ok:
            res = {mon: Fraction(1)}
            self._pbw_cache[mon] = res
            return res
        a = mon[0]
        tail_st = self.pbw_mon(mon[1:])
        res = {}
        for tm, tc in tail_st.items():
            if not tm:
                res = self.add(res, {(a,): tc})
                continue
            b = tm[0]
            rest = tm[1:]
            if a < b or (a == b and not self.ferm[a[0]]):
                res = self.add(res, {(a,) + tm: tc})
            elif a == b and self.ferm[a[0]]:
                max_q = self.two_h[a[0]] + 2 * a[1]
                comm = {}
                for q in range(1, max_q + 1):
                    aa = self.letter_ope_letter(a, a, q)
                    if aa:
                        daa = self.deriv(aa, q)
                        sgn_q = 1 if (q & 1) else -1
                        comm = self.add(comm, daa, Fraction(sgn_q, 2 * FACT[q]))
                if comm:
                    term = self.no_state(comm, {rest: Fraction(1)})
                    res = self.add(res, term, tc)
            else:
                sgn_ab = -1 if (self.ferm[a[0]] and self.ferm[b[0]]) else 1
                swapped = self.pbw_mon((a,) + rest)
                for sm, sc in swapped.items():
                    part = self.pbw_mon((b,) + sm)
                    res = self.add(res, part, tc * sgn_ab * sc)
                max_q = (self.two_h[a[0]] + 2 * a[1] + self.two_h[b[0]] + 2 * b[1]) // 2
                comm = {}
                for q in range(1, max_q + 1):
                    ab = self.letter_ope_letter(a, b, q)
                    if ab:
                        dab = self.deriv(ab, q)
                        sgn_q = 1 if (q & 1) else -1
                        comm = self.add(comm, dab, Fraction(sgn_q, FACT[q]))
                if comm:
                    term = self.no_state(comm, {rest: Fraction(1)})
                    res = self.add(res, term, tc)
        self._pbw_cache[mon] = res
        return res

    def pbw_state(self, state):
        res = {}
        for m, c in state.items():
            if not c:
                continue
            pm = self.pbw_mon(m)
            res = self.add(res, pm, c)
        return res

    def no_mon_state(self, m1, s2):
        if not s2:
            return {}
        if len(m1) == 0:
            return self.pbw_state(s2)
        if len(m1) == 1:
            let = m1[0]
            res = {}
            for m2, c2 in s2.items():
                pm = self.pbw_mon((let,) + m2)
                res = self.add(res, pm, c2)
            return res
        A = (m1[0],)
        B = m1[1:]
        signAB = -1 if (self.mon_parity(A) and self.mon_parity(B)) else 1
        res = self.no_mon_state(A, self.no_mon_state(B, s2))
        for m2, c2 in s2.items():
            max_q1 = (self.mon_2h(B) + self.mon_2h(m2)) // 2
            for q in range(1, max_q1 + 1):
                bc = self.ope_mon(B, m2, q)
                if bc:
                    dA = self.deriv_mon(A, q)
                    term = self.no_state(dA, bc)
                    res = self.add(res, term, c2 / FACT[q])
            max_q2 = (self.mon_2h(A) + self.mon_2h(m2)) // 2
            for q in range(1, max_q2 + 1):
                ac = self.ope_mon(A, m2, q)
                if ac:
                    dB = self.deriv_mon(B, q)
                    term = self.no_state(dB, ac)
                    res = self.add(res, term, c2 * signAB / FACT[q])
        return self.pbw_state(res)

    def no_state(self, s1, s2):
        if not s1 or not s2:
            return {}
        res = {}
        for m1, c1 in s1.items():
            part = self.no_mon_state(m1, s2)
            res = self.add(res, part, c1)
        return res

    def ope_mon(self, m1, m2, p: int):
        if p <= 0:
            raise ValueError("use no_mon_state for p=0")
        if not m1 or not m2:
            return {}
        if 2 * p > self.mon_2h(m1) + self.mon_2h(m2):
            return {}
        key = (m1, m2, p)
        cached = self._ope_cache.get(key)
        if cached is not None:
            return cached
        if len(m1) == 1 and len(m2) == 1:
            res = self.letter_ope_letter(m1[0], m2[0], p)
        elif len(m1) == 1:
            a = m1
            b = (m2[0],)
            c = m2[1:]
            sign_ab = -1 if (self.mon_parity(a) and self.mon_parity(b)) else 1
            res = {}
            ac_p = self.ope_mon(a, c, p)
            if ac_p:
                res = self.add(res, self.no_mon_state(b, ac_p), Fraction(sign_ab))
            for j in range(p):
                ab = self.ope_mon(a, b, j + 1)
                if not ab:
                    continue
                rem_p = p - 1 - j
                bc_coeff = Fraction(binom(p - 1, j))
                if rem_p == 0:
                    term = self.no_state(ab, {c: Fraction(1)})
                else:
                    term = self.ope_state(ab, {c: Fraction(1)}, rem_p)
                if term:
                    res = self.add(res, term, bc_coeff)
            res = self.pbw_state(res)
        else:
            a = (m1[0],)
            b = m1[1:]
            c = m2
            sign_ab = -1 if (self.mon_parity(a) and self.mon_parity(b)) else 1
            res = {}
            max_j1 = (self.mon_2h(b) + self.mon_2h(c)) // 2 - p
            for j in range(0, max_j1 + 1):
                bc = self.ope_mon(b, c, p + j)
                if bc:
                    da = self.deriv_mon(a, j)
                    res = self.add(res, self.no_state(da, bc), Fraction(1, FACT[j]))
            for q in range(1, p):
                ac = self.ope_mon(a, c, q)
                if ac:
                    term = self.ope_state({b: Fraction(1)}, ac, p - q)
                    res = self.add(res, term, Fraction(sign_ab))
            max_l2 = (self.mon_2h(a) + self.mon_2h(c)) // 2 - p
            for l in range(0, max_l2 + 1):
                ac = self.ope_mon(a, c, p + l)
                if ac:
                    db = self.deriv_mon(b, l)
                    res = self.add(res, self.no_state(db, ac), Fraction(sign_ab, FACT[l]))
            res = self.pbw_state(res)
        self._ope_cache[key] = res
        return res

    def ope_state(self, s1, s2, p: int):
        if not s1 or not s2:
            return {}
        if p == 0:
            return self.no_state(s1, s2)
        res = {}
        for m1, c1 in s1.items():
            for m2, c2 in s2.items():
                part = self.ope_mon(m1, m2, p)
                if part:
                    res = self.add(res, part, c1 * c2)
        return self.pbw_state(res)


def check_in_imax(voa: AbstractVOA, state, probe_gens, prev_drop: int = 99, depth=0):
    global max_level,calls
    max_level=max(max_level,depth)
    calls+=1
    """Exact descending-drop DFS certifying that every positive-mode chain to weight 0 vanishes."""
    if not state:
        return True, None
    h2 = voa.mon_2h(next(iter(state)))
    if h2 == 0:
        v = state.get((), Fraction(0))
        return (v == 0), ([] if v != 0 else None)
    for gnm, g_st, g2h in probe_gens:
        max_p = (h2 + g2h) // 2
        min_p = g2h // 2 + 1
        for p in range(max_p, min_p - 1, -1):
            drop = 2 * p - g2h
            if drop <= 0 or drop > h2 or drop > prev_drop:
                continue
            nxt = voa.ope_state(g_st, state, p)
            if not nxt:
                continue
            nh2 = h2 - drop
            if nh2 == 0:
                if nxt.get((), Fraction(0)) != 0:
                    return False, [(gnm, p)]
            else:
                ok, wit = check_in_imax(voa, nxt, probe_gens, drop, depth+1)
                if not ok:
                    return False, [(gnm, p)] + wit
    return True, None


# =============================================================================
# CORE 1: Exact beta-gamma-bc Free-Field Engine for W_{I_2(p)} (N=4 rank-2)
# =============================================================================

def ff_is_fermion(base_id: int) -> bool:
    return (base_id & 3) >= 2


def ff_pair_eta(b1: int, b2: int) -> int:
    if (b1 >> 2) != (b2 >> 2):
        return 0
    t1, t2 = b1 & 3, b2 & 3
    if t1 == 0 and t2 == 1:
        return -1
    if t1 == 1 and t2 == 0:
        return 1
    if t1 == 2 and t2 == 3:
        return 1
    if t1 == 3 and t2 == 2:
        return 1
    return 0


def ff_canon_monomial(letters):
    n = len(letters)
    if n <= 1:
        return (1, tuple(letters))
    arr = list(letters)
    sign = 1
    for i in range(1, n):
        cur = arr[i]
        cur_f = ff_is_fermion(cur[0])
        j = i - 1
        while j >= 0 and arr[j] > cur:
            if cur_f and ff_is_fermion(arr[j][0]):
                sign = -sign
            arr[j + 1] = arr[j]
            j -= 1
        if j >= 0 and arr[j] == cur and cur_f:
            return (0, ())
        arr[j + 1] = cur
    return (sign, tuple(arr))


def ff_add(s1, s2, scale=Fraction(1)):
    if not s2 or scale == 0:
        return dict(s1)
    res = dict(s1)
    for m, c in s2.items():
        nv = res.get(m, Fraction(0)) + c * scale
        if nv:
            res[m] = nv
        elif m in res:
            del res[m]
    return res


def ff_deriv(s, order: int = 1):
    cur = s
    for _ in range(order):
        nxt = defaultdict(Fraction)
        for m, c in cur.items():
            lst = list(m)
            for i in range(len(lst)):
                b, d = lst[i]
                lst[i] = (b, d + 1)
                sgn, cm = ff_canon_monomial(lst)
                if sgn:
                    nxt[cm] += c * sgn
                lst[i] = (b, d)
        cur = {m: v for m, v in nxt.items() if v}
    return cur


def ff_mon_ope_pole(m1, m2, n: int):
    r, s = len(m1), len(m2)
    adj = []
    for i in range(r):
        b1, d1 = m1[i]
        row = []
        for j in range(s):
            b2, d2 = m2[j]
            eta = ff_pair_eta(b1, b2)
            if eta:
                row.append((j, d1 + d2 + 1, eta * ((-1) ** d1) * FACT[d1 + d2]))
        adj.append(row)
    f1 = [1 if ff_is_fermion(b) else 0 for b, _ in m1]
    f2 = [1 if ff_is_fermion(b) else 0 for b, _ in m2]
    out = defaultdict(Fraction)
    used2 = [False] * s
    matched = []

    def emit(total_pole, prod_val):
        if total_pole < n:
            return
        D = total_pole - n
        m_set1 = {x[0] for x in matched}
        m_set2 = {x[1] for x in matched}
        target_ferm = []
        for (i, j, _, _) in matched:
            if f1[i]:
                target_ferm.append(i)
            if f2[j]:
                target_ferm.append(r + j)
        u1 = [i for i in range(r) if i not in m_set1]
        u2 = [j for j in range(s) if j not in m_set2]
        for i in u1:
            if f1[i]:
                target_ferm.append(i)
        for j in u2:
            if f2[j]:
                target_ferm.append(r + j)
        inv = 0
        nf = len(target_ferm)
        for a in range(nf):
            ta = target_ferm[a]
            for b in range(a + 1, nf):
                if ta > target_ferm[b]:
                    inv += 1
        ksign = -1 if (inv & 1) else 1
        base = Fraction(ksign * prod_val)
        if D == 0:
            sgn, cm = ff_canon_monomial([m1[i] for i in u1] + [m2[j] for j in u2])
            if sgn:
                out[cm] += base * sgn
            return
        if not u1:
            return
        k_u1 = len(u1)
        tail2 = [m2[j] for j in u2]
        cur_u1 = [m1[i] for i in u1]

        def dist(idx, rem, fp):
            if idx == k_u1 - 1:
                b, d = cur_u1[idx]
                cur_u1[idx] = (b, d + rem)
                sgn, cm = ff_canon_monomial(cur_u1 + tail2)
                if sgn:
                    out[cm] += base * sgn / (fp * FACT[rem])
                cur_u1[idx] = (b, d)
                return
            b, d = cur_u1[idx]
            for dd in range(rem + 1):
                cur_u1[idx] = (b, d + dd)
                dist(idx + 1, rem - dd, fp * FACT[dd])
            cur_u1[idx] = (b, d)

        dist(0, D, 1)

    def dfs(i, tp, pv):
        if i == r:
            emit(tp, pv)
            return
        dfs(i + 1, tp, pv)
        for (j, p, val) in adj[i]:
            if not used2[j]:
                used2[j] = True
                matched.append((i, j, p, val))
                dfs(i + 1, tp + p, pv * val)
                matched.pop()
                used2[j] = False

    dfs(0, 0, 1)
    return {m: v for m, v in out.items() if v}


def ff_ope(s1, s2, n: int):
    res = defaultdict(Fraction)
    for m1, c1 in s1.items():
        for m2, c2 in s2.items():
            sub = ff_mon_ope_pole(m1, m2, n)
            c12 = c1 * c2
            for m, v in sub.items():
                res[m] += c12 * v
    return {m: v for m, v in res.items() if v}


def ff_no(s1, s2):
    return ff_ope(s1, s2, 0)


def ff_mon(*factors):
    kmap = {"beta": 0, "gamma": 1, "b": 2, "c": 3}
    sgn, cm = ff_canon_monomial([(4 * (c - 1) + kmap[k], d) for (c, k, d) in factors])
    return {cm: Fraction(sgn)} if sgn else {}


def ff_lincomb(terms):
    res = defaultdict(Fraction)
    for coeff, st in terms:
        c = Fraction(coeff)
        if not c:
            continue
        for m, v in st.items():
            res[m] += c * v
    return {m: v for m, v in res.items() if v}


def build_I2p(p: int, Lam: int = 1):
    """Exact beta-gamma-bc free-field realization of W_{I_2(p)} (Bonetti-Meneghelli-Rastelli 1810.03612)."""
    Jp = ff_mon((1, "beta", 0))
    J0 = ff_lincomb([
        (1, ff_mon((1, "b", 0), (1, "c", 0))),
        (2, ff_mon((1, "beta", 0), (1, "gamma", 0))),
        (p - 1, ff_mon((2, "b", 0), (2, "c", 0))),
        (p, ff_mon((2, "beta", 0), (2, "gamma", 0))),
    ])
    Jm = ff_lincomb([
        (1, ff_mon((1, "b", 0), (1, "c", 0), (1, "gamma", 0))),
        (1, ff_mon((1, "beta", 0), (1, "gamma", 0), (1, "gamma", 0))),
        (p - 1, ff_mon((1, "gamma", 0), (2, "b", 0), (2, "c", 0))),
        (p, ff_mon((1, "gamma", 0), (2, "beta", 0), (2, "gamma", 0))),
        (-1, ff_mon((1, "c", 0), (2, "b", 0), (2, "gamma", 0))),
        (-(p + 1), ff_mon((1, "gamma", 1))),
        (Lam, ff_mon(*([(1, "beta", 0)] * (p - 1) + [(2, "gamma", 0), (2, "gamma", 0)]))),
        ((p - 1) * Lam, ff_mon(*([(1, "b", 0)] + [(1, "beta", 0)] * (p - 2) + [(2, "c", 0), (2, "gamma", 0)]))),
    ])
    Gp = ff_mon((1, "b", 0))
    Gm = ff_lincomb([(1, ff_mon((1, "b", 0), (1, "gamma", 0))), (1, ff_mon((2, "b", 0), (2, "gamma", 0)))])
    tGp = ff_lincomb([
        (1, ff_mon((1, "c", 0), (1, "beta", 1))),
        (2, ff_mon((1, "c", 1), (1, "beta", 0))),
        (p - 1, ff_mon((2, "c", 0), (2, "beta", 1))),
        (p, ff_mon((2, "c", 1), (2, "beta", 0))),
    ])
    T = ff_lincomb([
        (Fraction(-3, 2), ff_mon((1, "b", 0), (1, "c", 1))),
        (Fraction(-1, 2), ff_mon((1, "b", 1), (1, "c", 0))),
        (-1, ff_mon((1, "beta", 0), (1, "gamma", 1))),
        (Fraction(-(p + 1), 2), ff_mon((2, "b", 0), (2, "c", 1))),
        (Fraction(-(p - 1), 2), ff_mon((2, "b", 1), (2, "c", 0))),
        (Fraction(-p, 2), ff_mon((2, "beta", 0), (2, "gamma", 1))),
        (Fraction(-(p - 2), 2), ff_mon((2, "beta", 1), (2, "gamma", 0))),
    ])
    F = ff_add({}, Jm, Fraction(-1))

    def make_mult(hw, two_j):
        assert len(ff_ope(Jp, hw, 1)) == 0
        arr = [hw]
        for k in range(1, two_j + 1):
            arr.append(ff_add({}, ff_ope(F, arr[-1], 1), Fraction(1, k)))
        assert len(ff_ope(F, arr[-1], 1)) == 0
        return arr

    J = make_mult(Jp, 2)
    G = make_mult(Gp, 1)
    tG = make_mult(tGp, 1)
    W = make_mult(ff_mon((2, "beta", 0)), p)
    GW_hw = ff_add(ff_ope(G[1], W[0], 1), ff_ope(G[0], W[1], 1), Fraction(-1, p))
    GW = make_mult(GW_hw, p - 1)
    tGW_hw = ff_add(ff_ope(tG[1], W[0], 1), ff_ope(tG[0], W[1], 1), Fraction(-1, p))
    tGW = make_mult(tGW_hw, p - 1)
    TW_hw = ff_add(ff_ope(tG[1], GW[0], 1), ff_ope(tG[0], GW[1], 1), Fraction(-1, p - 1))
    TW = make_mult(TW_hw, p - 2)
    return {"J": J, "G": G, "tG": tG, "T": [T], "W": W, "GW": GW, "tGW": tGW, "TW": TW}, T


def sl2_singlet_tensors(two_js):
    """Exact rational basis of sl(2)-invariant tensors in V_{j_1} x ... x V_{j_k}."""
    if sum(two_js) % 2 != 0:
        return []
    target_sum = sum(two_js) // 2
    tuples = []

    def gen(idx, rem, cur):
        if idx == len(two_js):
            if rem == 0:
                tuples.append(tuple(cur))
            return
        max_a = min(two_js[idx], rem)
        rem_cap = sum(two_js[idx + 1 :])
        min_a = max(0, rem - rem_cap)
        for a in range(min_a, max_a + 1):
            cur.append(a)
            gen(idx + 1, rem - a, cur)
            cur.pop()

    gen(0, target_sum, [])
    if not tuples:
        return []
    rows = defaultdict(lambda: [0] * len(tuples))
    for col, tup in enumerate(tuples):
        for i, a in enumerate(tup):
            if a > 0:
                coeff = two_js[i] - a + 1
                ntup = tup[:i] + (a - 1,) + tup[i + 1 :]
                rows[ntup][col] += coeff
    if not rows:
        return [{tuples[0]: Fraction(1)}]
    M = sp.Matrix(list(rows.values()))
    ns = M.nullspace()
    out = []
    for vec in ns:
        d = {}
        for idx, val in enumerate(vec):
            if val != 0:
                d[tuples[idx]] = Fraction(int(val.p), int(val.q))
        out.append(d)
    return out


def build_ff_singlet(mults, factors_spec):
    """Build exact sl(2)-singlet free-field state from [(mult_name, deriv_order), ...]."""
    two_js = [len(mults[m]) - 1 for m, _ in factors_spec]
    ts = sl2_singlet_tensors(two_js)
    assert len(ts) >= 1, f"No sl(2) singlet for {factors_spec}"
    t = ts[0]
    tot = {}
    for tup, cf in t.items():
        cur = ff_deriv(mults[factors_spec[-1][0]][tup[-1]], factors_spec[-1][1])
        for pos in range(len(factors_spec) - 2, -1, -1):
            lhs = ff_deriv(mults[factors_spec[pos][0]][tup[pos]], factors_spec[pos][1])
            cur = ff_no(lhs, cur)
            if not cur:
                break
        if cur:
            tot = ff_add(tot, cur, cf)
    return tot


def build_so_data(N: int):
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    d = len(pairs)
    p_idx = {p: idx for idx, p in enumerate(pairs)}
    kap_lo = [[-Fraction(1) if a == b else Fraction(0) for b in range(d)] for a in range(d)]
    kap_hi = [[-Fraction(1) if a == b else Fraction(0) for b in range(d)] for a in range(d)]
    C_lo = {}
    for a, (i, j) in enumerate(pairs):
        for b, (m, n) in enumerate(pairs):
            if a == b:
                continue
            t = defaultdict(Fraction)

            def add_M(p, q, c):
                if p == q:
                    return
                idx, s = (p_idx[(p, q)], c) if p < q else (p_idx[(q, p)], -c)
                t[idx] += s

            if j == m:
                add_M(i, n, Fraction(1))
            if i == m:
                add_M(j, n, Fraction(-1))
            if j == n:
                add_M(i, m, Fraction(-1))
            if i == n:
                add_M(j, m, Fraction(1))
            for idx, v in t.items():
                if v:
                    C_lo[(a, b, idx)] = v
    return d, N - 2, kap_lo, kap_hi, C_lo


def build_sl_sparse(N: int):
    mats = [{(i, i): Fraction(1), (i + 1, i + 1): Fraction(-1)} for i in range(N - 1)]
    for i in range(N):
        for j in range(N):
            if i != j:
                mats.append({(i, j): Fraction(1)})
    d = len(mats)

    def tr_sp(A, B):
        return sum(v * B.get((j, i), Fraction(0)) for (i, j), v in A.items())

    def comm_sp(A, B):
        out = defaultdict(Fraction)
        for (i, k), va in A.items():
            for (k2, j), vb in B.items():
                if k == k2:
                    out[(i, j)] += va * vb
        for (i, k), vb in B.items():
            for (k2, j), va in A.items():
                if k == k2:
                    out[(i, j)] -= vb * va
        return {p: v for p, v in out.items() if v}

    kap_lo = [[tr_sp(mats[a], mats[b]) for b in range(d)] for a in range(d)]
    K_sp = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in kap_lo]).inv()
    kap_hi = [[Fraction(int(K_sp[i, j].p), int(K_sp[i, j].q)) for j in range(d)] for i in range(d)]
    C_lo = {}
    for a in range(d):
        for b in range(d):
            if a == b:
                continue
            cm = comm_sp(mats[a], mats[b])
            if not cm:
                continue
            tr_c = [tr_sp(cm, mats[c]) for c in range(d)]
            nz_c = [c for c, v in enumerate(tr_c) if v]
            for e in range(d):
                v = sum(tr_c[c] * kap_hi[c][e] for c in nz_c if kap_hi[c][e])
                if v:
                    C_lo[(a, b, e)] = v
    tr0 = sum(C_lo.get((0, c, e), Fraction(0)) * C_lo.get((0, e, c), Fraction(0)) for c in range(d) for e in range(d))
    assert tr0 == 2 * N * kap_lo[0][0]
    return d, N, kap_lo, kap_hi, C_lo


# =============================================================================
# SUITE [1/12]: #60 N=4 SU(3) SYM (W_{I_2(3)}, c=-24) [PC-13566 Highlighted #1]
# =============================================================================

def suite_01_n4_su3():
    t0 = time.time()
    print("\n" + "=" * 78)
    print("[1/12] #60 N=4 SU(3) SYM (W_{I_2(3)}, c=-24) — Highlighted Theory #1")
    print("=" * 78, flush=True)
    mults, T = build_I2p(3)
    c_val = ff_ope(T, T, 4).get((), Fraction(0)) * 2
    assert c_val == -24, f"Expected c=-24, got {c_val}"

    # Weight-4 check: T^2 NOT in C_2(V)
    cands4 = [
        ("T^2", ff_no(T, T)),
        ("d2T", ff_deriv(T, 2)),
        ("d2J.J", build_ff_singlet(mults, [("J", 2), ("J", 0)])),
        ("dJ.dJ", build_ff_singlet(mults, [("J", 1), ("J", 1)])),
        ("dG.tG", build_ff_singlet(mults, [("G", 1), ("tG", 0)])),
        ("G.dtG", build_ff_singlet(mults, [("G", 0), ("tG", 1)])),
        ("dW.W", build_ff_singlet(mults, [("W", 1), ("W", 0)])),
        ("dJ.J.J", build_ff_singlet(mults, [("J", 1), ("J", 0), ("J", 0)])),
    ]
    all_m4 = sorted({m for _, st in cands4 for m in st})
    rows4 = [[st.get(m, Fraction(0)) for _, st in cands4] for m in all_m4]
    rk4, ns4 = fast_nullspace_rank(rows4, len(cands4))
    has_T2 = any(v[0] != 0 for v in ns4)
    assert not has_T2, "Unexpected T^2 in C_2 for N=4 SU(3)!"
    print(f"  Central charge c = {c_val}; weight-4 check: rank={rk4}/{len(cands4)}, T^2 in C_2? {has_T2} (n >= 3)")

    # Exact 26-term weight-6 candidate T^3 + phi == 0 verified IDENTICALLY in exact Q Fock space!
    T3 = ff_no(T, ff_no(T, T))
    null_spec = [
        (Fraction(1, 6), [("W", 0), ("W", 3)]),
        (Fraction(3, 16), [("GW", 0), ("tGW", 2)]),
        (Fraction(-1, 16), [("TW", 0), ("TW", 1)]),
        (Fraction(7, 18), [("T", 4)]),
        (Fraction(5, 6), [("T", 0), ("T", 2)]),
        (Fraction(4, 3), [("T", 1), ("T", 1)]),
        (Fraction(-41, 108), [("J", 0), ("J", 4)]),
        (Fraction(-14, 27), [("J", 1), ("J", 3)]),
        (Fraction(-1, 2), [("J", 2), ("J", 2)]),
        (Fraction(-1, 6), [("J", 0), ("J", 1), ("J", 2)]),
        (Fraction(-2, 9), [("J", 0), ("J", 0), ("T", 2)]),
        (Fraction(-5, 9), [("J", 0), ("J", 1), ("T", 1)]),
        (Fraction(-7, 9), [("J", 0), ("J", 2), ("T", 0)]),
        (Fraction(1, 18), [("J", 1), ("J", 1), ("T", 0)]),
        (Fraction(-5, 6), [("G", 0), ("tG", 3)]),
        (Fraction(-4, 3), [("G", 1), ("tG", 2)]),
        (Fraction(-7, 6), [("G", 2), ("tG", 1)]),
        (Fraction(-1, 3), [("G", 3), ("tG", 0)]),
        (Fraction(-2, 1), [("G", 0), ("tG", 1), ("T", 0)]),
        (Fraction(-1, 1), [("G", 0), ("tG", 0), ("T", 1)]),
        (Fraction(4, 9), [("J", 0), ("G", 0), ("tG", 2)]),
        (Fraction(-4, 9), [("J", 0), ("G", 1), ("tG", 1)]),
        (Fraction(-2, 9), [("J", 0), ("G", 2), ("tG", 0)]),
        (Fraction(5, 9), [("J", 1), ("G", 0), ("tG", 1)]),
        (Fraction(-1, 9), [("J", 1), ("G", 1), ("tG", 0)]),
        (Fraction(-2, 9), [("J", 2), ("G", 0), ("tG", 0)]),
    ]
    total = dict(T3)
    for cf, spec in null_spec:
        total = ff_add(total, build_ff_singlet(mults, spec), cf)
    assert len(total) == 0, f"N=4 SU(3) null failed with {len(total)} nonzero Fock monomials!"
    print(f"  EXACT 26-term weight-6 candidate T^3 + phi == 0 verified IDENTICALLY ZERO in Fock space! ({time.time()-t0:.2f}s)")



# =============================================================================
# SUITE [2/12]: #12 Conformal SU(3) SQCD (N_f=6, c=-34) [PC-13566 Highlighted #2]
# =============================================================================

_SQCD_VOA = None
_SQCD_N = None
_SQCD_PROBES = None


def _sqcd_res_worker(task):
    gnm, gst, p = task
    res = _SQCD_VOA.ope_state(gst, _SQCD_N, p)
    ok, wit = check_in_imax(_SQCD_VOA, res, _SQCD_PROBES)
    return (gnm, p, ok, wit)


def suite_02_su3_sqcd(ncpus: int):
    global _SQCD_VOA, _SQCD_N, _SQCD_PROBES
    t0 = time.time()
    print("\n" + "=" * 78)
    print("[2/12] #12 Conformal N=2 SU(3) SQCD (N_f=6, c=-34) — Highlighted Theory #2")
    print("=" * 78, flush=True)
    triples = list(combinations(range(6), 3))
    triple_idx = {t: idx for idx, t in enumerate(triples)}

    def j_gid(i, j): return 6 * i + j
    def b_gid(t): return 36 + triple_idx[t]
    def tb_gid(t): return 56 + triple_idx[t]

    def ordered_triple(a, b, c):
        if a == b or b == c or a == c:
            return 0, None
        lst = [a, b, c]
        sgn = 1
        for i in range(3):
            for j in range(i + 1, 3):
                if lst[i] > lst[j]:
                    lst[i], lst[j] = lst[j], lst[i]
                    sgn = -sgn
        return sgn, tuple(lst)

    def align_triples(t1_, t2_):
        common = [x for x in t1_ if x in t2_]
        rem1 = [x for x in t1_ if x not in common]
        rem2 = [x for x in t2_ if x not in common]
        s1, _ = ordered_triple(*(common + rem1))
        s2, _ = ordered_triple(*(common + rem2))
        return common, rem1, rem2, Fraction(s1 * s2)

    T_id = 76
    gens = (
        [(f"J_{i}{j}", 2, False) for i in range(6) for j in range(6)]
        + [(f"B_{t[0]}{t[1]}{t[2]}", 3, False) for t in triples]
        + [(f"tB_{t[0]}{t[1]}{t[2]}", 3, False) for t in triples]
        + [("T", 4, False)]
    )
    ope = {}
    ope[(T_id, T_id, 4)] = {(): Fraction(-17)}
    ope[(T_id, T_id, 2)] = {((T_id, 0),): Fraction(2)}
    ope[(T_id, T_id, 1)] = {((T_id, 1),): Fraction(1)}
    for gid, (_, h2, _) in enumerate(gens[:-1]):
        h = Fraction(h2, 2)
        ope[(T_id, gid, 2)] = {((gid, 0),): h}
        ope[(T_id, gid, 1)] = {((gid, 1),): Fraction(1)}
        ope[(gid, T_id, 2)] = {((gid, 0),): h}
        if h != 1:
            ope[(gid, T_id, 1)] = {((gid, 1),): h - 1}
    for i in range(6):
        for j in range(6):
            g1 = j_gid(i, j)
            for k in range(6):
                for l in range(6):
                    g2 = j_gid(k, l)
                    if i == l and k == j:
                        ope[(g1, g2, 2)] = {(): Fraction(-3)}
                    p1 = defaultdict(Fraction)
                    if k == j:
                        p1[((j_gid(i, l), 0),)] += Fraction(1)
                    if i == l:
                        p1[((j_gid(k, j), 0),)] -= Fraction(1)
                    p1 = {m: v for m, v in p1.items() if v}
                    if p1:
                        ope[(g1, g2, 1)] = p1
    for i in range(6):
        for j in range(6):
            gj = j_gid(i, j)
            for t in triples:
                gb, gtb = b_gid(t), tb_gid(t)
                p1b, p1tb = defaultdict(Fraction), defaultdict(Fraction)
                for pos in range(3):
                    if t[pos] == i:
                        nt = list(t); nt[pos] = j
                        sgn, ot = ordered_triple(*nt)
                        if sgn:
                            p1b[((b_gid(ot), 0),)] -= Fraction(sgn)
                    if t[pos] == j:
                        nt = list(t); nt[pos] = i
                        sgn, ot = ordered_triple(*nt)
                        if sgn:
                            p1tb[((tb_gid(ot), 0),)] += Fraction(sgn)
                p1b = {m: v for m, v in p1b.items() if v}
                p1tb = {m: v for m, v in p1tb.items() if v}
                if p1b:
                    ope[(gj, gb, 1)] = p1b
                    ope[(gb, gj, 1)] = {m: -v for m, v in p1b.items()}
                if p1tb:
                    ope[(gj, gtb, 1)] = p1tb
                    ope[(gtb, gj, 1)] = {m: -v for m, v in p1tb.items()}
    for t1_ in triples:
        gb = b_gid(t1_)
        for t2_ in triples:
            gtb = tb_gid(t2_)
            common, r1, r2, sgn = align_triples(t1_, t2_)
            nc_ov = len(common)
            if nc_ov == 0:
                continue
            p3, p2, p1 = {}, defaultdict(Fraction), defaultdict(Fraction)
            if nc_ov == 3:
                p3 = {(): Fraction(6) * sgn}
                for a in common:
                    p2[((j_gid(a, a), 0),)] += Fraction(2) * sgn
                    p1[((j_gid(a, a), 1),)] += Fraction(1) * sgn
                for a in common:
                    for b in common:
                        if a == b:
                            continue
                        p1[((j_gid(a, a), 0), (j_gid(b, b), 0))] += Fraction(1, 2) * sgn
                        p1[((j_gid(a, b), 0), (j_gid(b, a), 0))] -= Fraction(1, 2) * sgn
            elif nc_ov == 2:
                c_, n_ = r1[0], r2[0]
                p2[((j_gid(n_, c_), 0),)] += Fraction(2) * sgn
                p1[((j_gid(n_, c_), 1),)] += Fraction(1) * sgn
                for a in common:
                    p1[((j_gid(a, a), 0), (j_gid(n_, c_), 0))] += Fraction(1, 2) * sgn
                    p1[((j_gid(n_, c_), 0), (j_gid(a, a), 0))] += Fraction(1, 2) * sgn
                    p1[((j_gid(n_, a), 0), (j_gid(a, c_), 0))] -= Fraction(1, 2) * sgn
                    p1[((j_gid(a, c_), 0), (j_gid(n_, a), 0))] -= Fraction(1, 2) * sgn
            elif nc_ov == 1:
                b_, c_ = r1
                m_, n_ = r2
                p1[((j_gid(m_, b_), 0), (j_gid(n_, c_), 0))] += Fraction(1) * sgn
                p1[((j_gid(n_, b_), 0), (j_gid(m_, c_), 0))] -= Fraction(1) * sgn
            p2 = {m: v for m, v in p2.items() if v}
            p1 = {m: v for m, v in p1.items() if v}
            if p3:
                ope[(gb, gtb, 3)] = p3
                ope[(gtb, gb, 3)] = {m: -v for m, v in p3.items()}
            if p2:
                ope[(gb, gtb, 2)] = p2
                ope[(gtb, gb, 2)] = dict(p2)
            if p1:
                ope[(gb, gtb, 1)] = p1
            tb1 = defaultdict(Fraction, {m: -v for m, v in p1.items()})
            for m, v in p2.items():
                tb1[((m[0][0], m[0][1] + 1),)] += v
            tb1 = {m: v for m, v in tb1.items() if v}
            if tb1:
                ope[(gtb, gb, 1)] = tb1

    voa = AbstractVOA(gens, ope)
    Tf = {((T_id, 0),): Fraction(1)}
    dT = {((T_id, 1),): Fraction(1)}
    d2T = {((T_id, 2),): Fraction(1)}
    d4T = {((T_id, 4),): Fraction(1)}

    def J_tr(d1, d2):
        res = {}
        for i in range(6):
            for j in range(6):
                res = voa.add(res, voa.pbw_mon(((j_gid(i, j), d1), (j_gid(j, i), d2))))
        return res

    def U(d=0):
        return {((j_gid(i, i), d),): Fraction(1) for i in range(6)}

    def Tr3(d1, d2, d3):
        res = {}
        for i in range(6):
            for j in range(6):
                for k in range(6):
                    res = voa.add(res, voa.pbw_mon(((j_gid(i, j), d1), (j_gid(j, k), d2), (j_gid(k, i), d3))))
        return res

    def B_tB(d1, d2):
        res = {}
        for t in triples:
            res = voa.add(res, voa.pbw_mon(((b_gid(t), d1), (tb_gid(t), d2))))
        return res

    # Verify Sugawara central charge c = -34 and Formal-T singular vector N_sug = T - T_sug
    T_sug = voa.add(voa.add({}, J_tr(0, 0), Fraction(1, 6)), voa.no_state(U(0), U(0)), Fraction(-1, 18))
    c_sug = voa.ope_state(T_sug, T_sug, 4).get((), Fraction(0)) * 2
    assert c_sug == -34
    N_sug = voa.add(Tf, T_sug, Fraction(-1))
    J00 = {((j_gid(0, 0), 0),): Fraction(1)}
    J01 = {((j_gid(0, 1), 0),): Fraction(1)}
    J10 = {((j_gid(1, 0), 0),): Fraction(1)}
    B012 = {((b_gid((0, 1, 2)), 0),): Fraction(1)}
    tB012 = {((tb_gid((0, 1, 2)), 0),): Fraction(1)}
    assert voa.ope_state(Tf, N_sug, 4) == {} and voa.ope_state(Tf, N_sug, 3) == {}
    assert voa.ope_state(J00, N_sug, 3) == {} and voa.ope_state(J00, N_sug, 2) == {}
    assert voa.ope_state(B012, N_sug, 3) == {} and voa.ope_state(B012, N_sug, 2) == {}
    # Verify KZ null {B012, N_sug}_1 is singular (annihilated by {tB012, .}_4)
    kz = voa.ope_state(B012, N_sug, 1)
    assert voa.ope_state(tB012, kz, 4) == {}

    # Weight-4 check: T^2 NOT in C_2(V)
    w4 = [
        ("T^2", voa.no_state(Tf, Tf)),
        ("d2T", d2T),
        ("Tr2(2,0)", J_tr(2, 0)),
        ("Tr2(1,1)", J_tr(1, 1)),
        ("d2U*U", voa.no_state(U(2), U(0))),
        ("dU*dU", voa.no_state(U(1), U(1))),
        ("B*dtB-dB*tB", voa.add(B_tB(0, 1), B_tB(1, 0), Fraction(-1))),
    ]
    ch4 = [
        [(Tf, 4), (Tf, 4)],
        [(Tf, 5), (Tf, 3)],
        [(J00, 4), (J00, 2)],
        [(J00, 3), (J00, 3)],
        [(J01, 4), (J10, 2)],
        [(J01, 3), (J10, 3)],
        [(B012, 5), (tB012, 2)],
        [(B012, 4), (tB012, 3)],
        [(B012, 3), (tB012, 4)],
    ]
    M4 = []
    for ch in ch4:
        row = []
        for _, st in w4:
            cur = st
            for g, p in ch:
                cur = voa.ope_state(g, cur, p)
                if not cur:
                    cur = {}
                    break
            row.append(cur.get((), Fraction(0)) if cur else Fraction(0))
        M4.append(row)
    rk4, ns4 = fast_nullspace_rank(M4, len(w4))
    has_T2 = any(v[0] != 0 for v in ns4)
    assert not has_T2
    print(f"  Sugawara c = {c_sug}, N_sug & KZ singular verified; weight-4: rank={rk4}/{len(w4)}, T^2 in C_2? {has_T2} (n >= 3)")

    # Build exact 22-term C-symmetric weight-6 candidate T^3 + phi = 0 and exhaustively certify listed residues!
    N_sqcd = voa.no_state(Tf, voa.no_state(Tf, Tf))
    terms_sqcd = [
        (Fraction(25, 24), d4T), (Fraction(-23, 20), voa.no_state(d2T, Tf)), (Fraction(4, 5), voa.no_state(dT, dT)),
        (Fraction(-41, 90), J_tr(4, 0)), (Fraction(-49, 18), J_tr(3, 1)), (Fraction(11, 15), J_tr(2, 2)),
        (Fraction(67, 540), voa.no_state(U(4), U(0))), (Fraction(427, 540), voa.no_state(U(3), U(1))),
        (Fraction(-1, 2), Tr3(0, 1, 2)), (Fraction(1, 2), Tr3(0, 2, 1)),
        (Fraction(49, 60), voa.no_state(Tf, J_tr(2, 0))), (Fraction(-41, 60), voa.no_state(Tf, J_tr(1, 1))),
        (Fraction(-1, 3), voa.no_state(dT, J_tr(1, 0))), (Fraction(-1, 12), voa.no_state(Tf, voa.no_state(U(2), U(0)))),
        (Fraction(1, 270), voa.no_state(voa.no_state(U(0), U(0)), J_tr(2, 0))),
        (Fraction(1, 270), voa.no_state(voa.no_state(U(0), U(0)), J_tr(1, 1))),
        (Fraction(-1, 270), voa.no_state(voa.no_state(U(0), U(1)), J_tr(1, 0))),
        (Fraction(-1, 810), voa.no_state(voa.no_state(U(0), U(0)), voa.no_state(U(2), U(0)))),
        (Fraction(-1, 20), B_tB(0, 3)), (Fraction(9, 20), B_tB(1, 2)),
        (Fraction(-9, 20), B_tB(2, 1)), (Fraction(1, 20), B_tB(3, 0)),
    ]
    for cf, st in terms_sqcd:
        N_sqcd = voa.add(N_sqcd, st, cf)

    J11 = {((j_gid(1, 1), 0),): Fraction(1)}
    J12 = {((j_gid(1, 2), 0),): Fraction(1)}
    J20 = {((j_gid(2, 0), 0),): Fraction(1)}
    B013 = {((b_gid((0, 1, 3)), 0),): Fraction(1)}
    tB013 = {((tb_gid((0, 1, 3)), 0),): Fraction(1)}
    probes = [
        ("T", Tf, 4), ("J00", J00, 2), ("J11", J11, 2), ("J01", J01, 2),
        ("J10", J10, 2), ("J12", J12, 2), ("J20", J20, 2),
        ("B012", B012, 3), ("tB012", tB012, 3), ("B013", B013, 3), ("tB013", tB013, 3),
    ]
    tasks = [(gnm, gst, p) for gnm, gst, g2h in [("T", Tf, 4), ("J00", J00, 2), ("J01", J01, 2), ("B012", B012, 3), ("tB012", tB012, 3)] for p in range(g2h // 2 + 1, (12 + g2h) // 2 + 1)]
    _SQCD_VOA, _SQCD_N, _SQCD_PROBES = voa, N_sqcd, probes
    results = list(map(_sqcd_res_worker, tasks))
    for gnm, p, ok, wit in results:
        assert ok, f"SU(3) SQCD residue {{{gnm}, N}}_{p} failed: {wit}"
    print(f"  EXACT 22-term C-symmetric weight-6 candidate tested on listed {len(results)} positive-pole residues! ({time.time()-t0:.2f}s)")



# =============================================================================
# SUITE [3/12]: #11 Deligne Rank-2 d_4 (USp(4)+4F+1AS, c=-41) [Highlighted #3]
# =============================================================================

_D4_VOA = None
_D4_N = None
_D4_PROBES = None


def _d4_res_worker(task):
    gnm, gst, p, g2h = task
    res = _D4_VOA.ope_state(gst, _D4_N, p)
    ok, wit = check_in_imax(_D4_VOA, res, _D4_PROBES)
    return (gnm, p, len(res), ok, wit)


def suite_03_deligne_d4(ncpus: int):
    global _D4_VOA, _D4_N, _D4_PROBES
    t0 = time.time()
    print("\n" + "=" * 78)
    print("[3/12] #11 Deligne Rank-2 d_4 (USp(4)+4F+1AS, c=-41) — Highlighted Theory #3")
    print("=" * 78, flush=True)
    hv = Fraction(6)
    k1 = -(hv + 9) / 6  # -5/2
    k2 = -(hv + 6) / 3  # -4
    DIM_G = 28

    def eps_lo(a, b): return Fraction(-1) if (a == 1 and b == 2) else (Fraction(1) if (a == 2 and b == 1) else Fraction(0))
    def eps_hi(a, b): return Fraction(1) if (a == 1 and b == 2) else (Fraction(-1) if (a == 2 and b == 1) else Fraction(0))

    pairs8 = [(p, q) for p in range(8) for q in range(p + 1, 8)]
    p8_idx = {pq: idx for idx, pq in enumerate(pairs8)}
    C_dict = {}
    for A in range(DIM_G):
        p, q = pairs8[A]
        for B in range(DIM_G):
            r, s = pairs8[B]
            out = defaultdict(Fraction)

            def add_M(x, y, c):
                if x == y:
                    return
                if x < y:
                    out[p8_idx[(x, y)]] += c
                else:
                    out[p8_idx[(y, x)]] -= c

            if q == r: add_M(p, s, Fraction(1))
            if q == s: add_M(p, r, Fraction(-1))
            if p == r: add_M(q, s, Fraction(-1))
            if p == s: add_M(q, r, Fraction(1))
            d_ab = {k: v for k, v in out.items() if v}
            if d_ab:
                C_dict[(A, B)] = d_ab

    P_Y2s_sparse = defaultdict(dict)
    for A in range(DIM_G):
        for B in range(DIM_G):
            ordered = defaultdict(Fraction)
            ordered[(A, B)] += Fraction(1, 6)
            ordered[(B, A)] += Fraction(1, 6)
            for E in range(DIM_G):
                ae = C_dict.get((A, E))
                if not ae:
                    continue
                be = C_dict.get((B, E))
                if not be:
                    continue
                for D, v1 in ae.items():
                    for C, v2_neg in be.items():
                        val = Fraction(-1, 12) * v1 * (-v2_neg)
                        ordered[(C, D)] += val
                        ordered[(D, C)] += val
            if A == B:
                for C in range(DIM_G):
                    ordered[(C, C)] -= Fraction(1, 12)
            P_Y2s_sparse[(A, B)] = {k: v for k, v in ordered.items() if v}
    tr_y2s = sum(P_Y2s_sparse[(A, B)].get((A, B), Fraction(0)) for A in range(DIM_G) for B in range(DIM_G))
    assert tr_y2s == 105

    J_idx = {(1, 1): 0, (1, 2): 1, (2, 1): 1, (2, 2): 2}
    def g_gid(A): return 3 + A
    def w_gid(a, A): return 31 + 28 * (a - 1) + A
    T_id = 87
    gens = (
        [("j11", 2, False), ("j12", 2, False), ("j22", 2, False)]
        + [(f"J_{A}", 2, False) for A in range(DIM_G)]
        + [(f"W{a}_{A}", 3, False) for a in (1, 2) for A in range(DIM_G)]
        + [("T", 4, False)]
    )

    c2 = Fraction(-3) / (6 + hv)
    c3 = Fraction(6) / (9 + hv)
    c4 = c2 / 2
    c5 = c3 / 2
    c6 = Fraction(-3) / (4 * (hv - 3)) + Fraction(3) / (4 * (hv + 9))
    c7 = Fraction(-18) / ((6 + hv) * (9 + hv))
    c8 = Fraction(-9) / ((6 + hv) * (9 + hv))
    c9d = Fraction(-3) / (16 * (hv - 3)) + Fraction(3 * (2 + 5 * hv)) / (16 * (1 + hv) * (-6 + 5 * hv))
    c10 = Fraction(3) / (6 + hv)
    c_sym = c8 / 2
    c_y2s = c10 - c8
    c_tr = c9d - c8 / DIM_G

    ope = {}
    ope[(T_id, T_id, 4)] = {(): Fraction(-41, 2)}
    ope[(T_id, T_id, 2)] = {((T_id, 0),): Fraction(2)}
    ope[(T_id, T_id, 1)] = {((T_id, 1),): Fraction(1)}
    for gid, (_, h2, _) in enumerate(gens[:-1]):
        h = Fraction(h2, 2)
        ope[(T_id, gid, 2)] = {((gid, 0),): h}
        ope[(T_id, gid, 1)] = {((gid, 1),): Fraction(1)}
        ope[(gid, T_id, 2)] = {((gid, 0),): h}
        if h != 1:
            ope[(gid, T_id, 1)] = {((gid, 1),): h - 1}
    for a1, b1 in [(1, 1), (1, 2), (2, 2)]:
        for a2, b2 in [(1, 1), (1, 2), (2, 2)]:
            g1, g2 = J_idx[(a1, b1)], J_idx[(a2, b2)]
            p2 = k1 * Fraction(1, 2) * (eps_lo(b2, a1) * eps_lo(b1, a2) + eps_lo(b2, b1) * eps_lo(a1, a2))
            if p2:
                ope[(g1, g2, 2)] = {(): p2}
            p1 = defaultdict(Fraction)
            for x, y in [(a1, b1), (b1, a1)]:
                for u, v in [(a2, b2), (b2, a2)]:
                    e = eps_lo(x, u)
                    if e:
                        p1[((J_idx[(y, v)], 0),)] += Fraction(1, 2) * e
            p1 = {k: v for k, v in p1.items() if v}
            if p1:
                ope[(g1, g2, 1)] = p1
    for A in range(DIM_G):
        ope[(g_gid(A), g_gid(A), 2)] = {(): -k2}
        for B in range(DIM_G):
            cd = C_dict.get((A, B))
            if cd:
                ope[(g_gid(A), g_gid(B), 1)] = {((g_gid(C), 0),): v for C, v in cd.items()}
    for a1, b1 in [(1, 1), (1, 2), (2, 2)]:
        gj = J_idx[(a1, b1)]
        for al in (1, 2):
            for A in range(DIM_G):
                gw = w_gid(al, A)
                p1 = defaultdict(Fraction)
                for x, y in [(a1, b1), (b1, a1)]:
                    e = eps_lo(x, al)
                    if e:
                        p1[((w_gid(y, A), 0),)] += Fraction(1, 2) * e
                p1 = {k: v for k, v in p1.items() if v}
                if p1:
                    ope[(gj, gw, 1)] = p1
                    ope[(gw, gj, 1)] = {k: -v for k, v in p1.items()}
    for A in range(DIM_G):
        for B in range(DIM_G):
            cd = C_dict.get((A, B))
            if not cd:
                continue
            for al in (1, 2):
                p1 = {((w_gid(al, C), 0),): v for C, v in cd.items()}
                ope[(g_gid(A), w_gid(al, B), 1)] = p1
                ope[(w_gid(al, B), g_gid(A), 1)] = {k: -v for k, v in p1.items()}

    jj_m = defaultdict(Fraction)
    for a in (1, 2):
        for b in (1, 2):
            for c in (1, 2):
                for d in (1, 2):
                    e = eps_hi(a, c) * eps_hi(b, d)
                    if e:
                        jj_m[((J_idx[(a, b)], 0), (J_idx[(c, d)], 0))] += e
    JJ_tr = {((g_gid(A), 0), (g_gid(A), 0)): Fraction(-1) for A in range(DIM_G)}
    for al in (1, 2):
        for be in (1, 2):
            eab = eps_lo(al, be)
            jab = J_idx[(al, be)]
            for A in range(DIM_G):
                for B in range(DIM_G):
                    g1, g2 = w_gid(al, A), w_gid(be, B)
                    kAB = Fraction(-1) if A == B else Fraction(0)
                    p3 = {(): eab * kAB} if (eab and kAB) else {}
                    p2 = defaultdict(Fraction)
                    p1 = defaultdict(Fraction)
                    cd = C_dict.get((A, B))
                    if cd:
                        for C, fc in cd.items():
                            if eab:
                                p2[((g_gid(C), 0),)] += c2 * eab * fc
                                p1[((g_gid(C), 1),)] += c4 * eab * fc
                            p1[((jab, 0), (g_gid(C), 0))] += c7 * fc
                    if kAB:
                        p2[((jab, 0),)] += c3 * kAB
                        p1[((jab, 1),)] += c5 * kAB
                    if eab and kAB:
                        for m, v in jj_m.items():
                            p1[m] += c6 * kAB * eab * v
                        for m, v in JJ_tr.items():
                            p1[m] += c_tr * kAB * eab * v
                    if eab:
                        p1[((g_gid(A), 0), (g_gid(B), 0))] += c_sym * eab
                        p1[((g_gid(B), 0), (g_gid(A), 0))] += c_sym * eab
                        for (C, D), pv in P_Y2s_sparse[(A, B)].items():
                            p1[((g_gid(C), 0), (g_gid(D), 0))] += c_y2s * eab * pv
                    p2 = {k: v for k, v in p2.items() if v}
                    p1 = {k: v for k, v in p1.items() if v}
                    if p3: ope[(g1, g2, 3)] = p3
                    if p2: ope[(g1, g2, 2)] = p2
                    if p1: ope[(g1, g2, 1)] = p1

    voa = AbstractVOA(gens, ope)
    Tf = {((T_id, 0),): Fraction(1)}
    dT = {((T_id, 1),): Fraction(1)}
    d2T = {((T_id, 2),): Fraction(1)}
    d4T = {((T_id, 4),): Fraction(1)}

    def j_vv(d1, d2):
        res = {}
        for a in (1, 2):
            for b in (1, 2):
                for c in (1, 2):
                    for d in (1, 2):
                        e = eps_hi(a, c) * eps_hi(b, d)
                        if e:
                            res = voa.add(res, voa.no_state({((J_idx[(a, b)], d1),): Fraction(1)}, {((J_idx[(c, d)], d2),): Fraction(1)}), e)
        return res

    def J_vv(d1, d2):
        res = {}
        for A in range(DIM_G):
            res = voa.add(res, voa.no_state({((g_gid(A), d1),): Fraction(1)}, {((g_gid(A), d2),): Fraction(1)}), Fraction(-1))
        return res

    def j3(d1, d2, d3):
        res = {}
        for a in (1, 2):
            for b in (1, 2):
                for c in (1, 2):
                    for d in (1, 2):
                        for e in (1, 2):
                            for f in (1, 2):
                                v = eps_hi(b, c) * eps_hi(d, e) * eps_hi(f, a)
                                if v:
                                    res = voa.add(res, voa.pbw_mon(((J_idx[(a, b)], d1), (J_idx[(c, d)], d2), (J_idx[(e, f)], d3))), v)
        return res

    def J3(d1, d2, d3):
        res = {}
        for (A, B), cd in C_dict.items():
            for C, fc in cd.items():
                res = voa.add(res, voa.no_state({((g_gid(A), d1),): Fraction(1)}, voa.no_state({((g_gid(B), d2),): Fraction(1)}, {((g_gid(C), d3),): Fraction(1)})), -fc)
        return res

    def WW(d1, d2):
        res = {}
        for al in (1, 2):
            for be in (1, 2):
                e = eps_hi(al, be)
                if not e:
                    continue
                for A in range(DIM_G):
                    res = voa.add(res, voa.no_state({((w_gid(al, A), d1),): Fraction(1)}, {((w_gid(be, A), d2),): Fraction(1)}), -e)
        return res

    def j_WW(dj, dw1, dw2):
        res = {}
        for a in (1, 2):
            for b in (1, 2):
                for al in (1, 2):
                    for be in (1, 2):
                        e = eps_hi(a, al) * eps_hi(b, be)
                        if not e:
                            continue
                        for A in range(DIM_G):
                            res = voa.add(res, voa.no_state({((J_idx[(a, b)], dj),): Fraction(1)}, voa.no_state({((w_gid(al, A), dw1),): Fraction(1)}, {((w_gid(be, A), dw2),): Fraction(1)})), -e)
        return res

    def JW_JW(dJ1, dJ2, dW1, dW2):
        def dot(al, dJ, dW):
            r = {}
            for A in range(DIM_G):
                r = voa.add(r, voa.pbw_mon(((g_gid(A), dJ), (w_gid(al, A), dW))), Fraction(-1))
            return r
        return voa.add(voa.no_state(dot(1, dJ1, dW1), dot(2, dJ2, dW2)), voa.no_state(dot(2, dJ1, dW1), dot(1, dJ2, dW2)), Fraction(-1))

    # Verify Sugawara c = -41 & weight-4 T^2 not in C_2
    T_sug = voa.add(voa.add({}, j_vv(0, 0), Fraction(-1) / (2 * (k1 + 2))), J_vv(0, 0), Fraction(1) / (2 * (k2 + hv)))
    assert voa.ope_state(T_sug, T_sug, 4).get((), Fraction(0)) * 2 == -41
    j11, j12, j22 = {((0, 0),): Fraction(1)}, {((1, 0),): Fraction(1)}, {((2, 0),): Fraction(1)}
    J01, J02, J12, J23 = [{((g_gid(p8_idx[pq]), 0),): Fraction(1)} for pq in [(0, 1), (0, 2), (1, 2), (2, 3)]]
    W1_01, W2_01, W1_02, W2_12 = [{((w_gid(al, p8_idx[pq]), 0),): Fraction(1)} for al, pq in [(1, (0, 1)), (2, (0, 1)), (1, (0, 2)), (2, (1, 2))]]

    w4 = [("T^2", voa.no_state(Tf, Tf)), ("d2T", d2T), ("j(2,0)", j_vv(2, 0)), ("j(1,1)", j_vv(1, 1)), ("J(2,0)", J_vv(2, 0)), ("J(1,1)", J_vv(1, 1))]
    ch4 = [[(Tf, 4), (Tf, 4)], [(Tf, 5), (Tf, 3)], [(j11, 4), (j22, 2)], [(j11, 3), (j22, 3)], [(J01, 4), (J01, 2)], [(J01, 3), (J01, 3)], [(W1_01, 5), (W2_01, 2)]]
    M4 = []
    for ch in ch4:
        row = []
        for _, st in w4:
            cur = st
            for g, p in ch:
                cur = voa.ope_state(g, cur, p)
                if not cur:
                    cur = {}
                    break
            row.append(cur.get((), Fraction(0)) if cur else Fraction(0))
        M4.append(row)
    rk4, ns4 = fast_nullspace_rank(M4, len(w4))
    has_T2 = any(v[0] != 0 for v in ns4)
    assert not has_T2
    print(f"  Sparse P_{{Y_2^*}} (Tr=105), Sugawara c=-41 verified; weight-4: rank={rk4}/{len(w4)}, T^2 in C_2? {has_T2} (n >= 3)", flush=True)

    # Exact 23-term universal weight-6 candidate T^3 + phi = 0 (ZERO P_{Y_2^*} needed!)
    N_d4 = voa.no_state(Tf, voa.no_state(Tf, Tf))
    terms_d4 = [
        (Fraction(41, 12), d4T), (Fraction(41, 4), voa.no_state(d2T, Tf)), (Fraction(2), voa.no_state(dT, dT)),
        (Fraction(20), voa.no_state(Tf, j_vv(2, 0))), (Fraction(77, 4), voa.no_state(Tf, j_vv(1, 1))),
        (Fraction(37, 4), voa.no_state(dT, j_vv(1, 0))), (Fraction(-3, 16), voa.no_state(Tf, J_vv(2, 0))),
        (Fraction(-15, 4), voa.no_state(Tf, WW(0, 1))),
        (Fraction(8, 3), j_vv(4, 0)), (Fraction(52, 3), j_vv(3, 1)), (Fraction(15), j_vv(2, 2)),
        (Fraction(9, 16), J_vv(4, 0)), (Fraction(2), J_vv(3, 1)),
        (Fraction(-2), j3(0, 1, 2)), (Fraction(1, 4), J3(0, 1, 2)),
        (Fraction(25, 2), voa.no_state(j_vv(2, 0), j_vv(0, 0))), (Fraction(47, 4), voa.no_state(j_vv(1, 1), j_vv(0, 0))),
        (Fraction(3, 2), voa.no_state(j_vv(1, 0), j_vv(1, 0))),
        (Fraction(2), voa.no_state(j_vv(0, 0), J_vv(2, 0))), (Fraction(11, 4), voa.no_state(j_vv(0, 0), J_vv(1, 1))),
        (Fraction(-5, 2), WW(0, 3)), (Fraction(15, 2), j_WW(0, 2, 0)), (Fraction(-15, 32), JW_JW(1, 0, 0, 0)),
    ]
    for cf, st in terms_d4:
        N_d4 = voa.add(N_d4, st, cf)

    probes = [
        ("T", Tf, 4), ("j11", j11, 2), ("j12", j12, 2), ("j22", j22, 2),
        ("J01", J01, 2), ("J02", J02, 2), ("J12", J12, 2), ("J23", J23, 2),
        ("W1_01", W1_01, 3), ("W2_01", W2_01, 3), ("W1_02", W1_02, 3), ("W2_12", W2_12, 3),
    ]
    tasks = []
    for gnm, gst, g2h in [("T", Tf, 4), ("j11", j11, 2), ("J01", J01, 2), ("W1_01", W1_01, 3)]:
        for p in range(g2h // 2 + 1, (12 + g2h) // 2 + 1):
            tasks.append((gnm, gst, p, g2h))
    _D4_VOA, _D4_N, _D4_PROBES = voa, N_d4, probes
    results = list(map(_d4_res_worker, tasks))
    for gnm, p, ln, ok, wit in results:
        assert ok, f"Deligne d_4 residue {{{gnm}, N}}_{p} failed: {wit}"
    print(f"  EXACT 23-term universal weight-6 candidate tested on listed {len(results)} positive-pole residues! ({time.time()-t0:.2f}s)")



# =============================================================================
# SUITE [4/12]: #13 5-Punctured A_1 Class-S (c=-26) [PC-13566 Highlighted #4]
# =============================================================================

def suite_04_5pt_sphere():
    t0 = time.time()
    print("\n" + "=" * 78)
    print("[4/12] #13 5-Punctured Genus-Zero A_1 Class-S (c=-26) — Highlighted Theory #4")
    print("=" * 78, flush=True)

    def eps(a, b): return Fraction(1) if (a == 0 and b == 1) else (Fraction(-1) if (a == 1 and b == 0) else Fraction(0))
    def j_gid(i, a, b): return 1 + 3 * i + (0 if (a == 0 and b == 0) else (1 if a != b else 2))
    def q_gid(bits): return 16 + bits

    def build_5pt(s_eta: int):
        gens = [("T", 4, False)] + [(f"J{i}_{nm}", 2, False) for i in range(5) for nm in ["00", "01", "11"]] + [(f"Q_{b:05b}", 3, False) for b in range(32)]
        ope = {(0, 0, 4): {(): Fraction(-12)}, (0, 0, 2): {((0, 0),): Fraction(2)}, (0, 0, 1): {((0, 1),): Fraction(1)}}
        for g in range(1, 48):
            h = Fraction(gens[g][1], 2)
            ope[(0, g, 2)] = {((g, 0),): h}; ope[(0, g, 1)] = {((g, 1),): Fraction(1)}
            ope[(g, 0, 2)] = {((g, 0),): h}; ope[(g, 0, 1)] = {((g, 1),): h - 1}
        k = Fraction(-2)
        pairs = [(0, 0), (0, 1), (1, 1)]
        for i in range(5):
            for a, b in pairs:
                gi = j_gid(i, a, b)
                for c, d in pairs:
                    gj = j_gid(i, c, d)
                    p2 = -k * (eps(a, c) * eps(b, d) + eps(a, d) * eps(b, c)) / 2
                    if p2: ope[(gi, gj, 2)] = {(): p2}
                    p1 = defaultdict(Fraction)
                    for aa, bb in [(a, b), (b, a)]:
                        for cc, dd in [(c, d), (d, c)]:
                            e = eps(aa, cc)
                            if e: p1[((j_gid(i, bb, dd), 0),)] += Fraction(2) * e / 4
                    p1 = {m: v for m, v in p1.items() if v}
                    if p1: ope[(gi, gj, 1)] = p1
        for i in range(5):
            for a, b in pairs:
                gi = j_gid(i, a, b)
                for bits in range(32):
                    gq = q_gid(bits)
                    c = (bits >> (4 - i)) & 1
                    p1 = defaultdict(Fraction)
                    for aa, bb in [(a, b), (b, a)]:
                        e = eps(aa, c)
                        if e:
                            nbits = (bits & ~(1 << (4 - i))) | (bb << (4 - i))
                            p1[((q_gid(nbits), 0),)] += e / 2
                    p1 = {m: v for m, v in p1.items() if v}
                    if p1:
                        ope[(gi, gq, 1)] = p1
                        ope[(gq, gi, 1)] = {m: -v for m, v in p1.items()}
        S_sum = defaultdict(Fraction)
        for i in range(5):
            for f in (0, 1):
                for fp in (0, 1):
                    e1 = eps(f, fp)
                    if not e1: continue
                    for f2 in (0, 1):
                        for f3 in (0, 1):
                            e2 = eps(f2, f3)
                            if not e2: continue
                            S_sum[((j_gid(i, f, f2), 0), (j_gid(i, fp, f3), 0))] += e1 * e2
        S_sum = {m: v for m, v in S_sum.items() if v}
        alpha, beta, gamma, zeta, eta = Fraction(1, 2), Fraction(-1, 4), Fraction(-1, 20), Fraction(1, 4), s_eta * Fraction(1, 4)
        for b1 in range(32):
            g1 = q_gid(b1); idx1 = [(b1 >> (4 - i)) & 1 for i in range(5)]
            for b2 in range(32):
                g2 = q_gid(b2); idx2 = [(b2 >> (4 - i)) & 1 for i in range(5)]
                es = [eps(idx1[i], idx2[i]) for i in range(5)]
                zero_pos = [i for i in range(5) if es[i] == 0]
                nz = len(zero_pos)
                if nz > 2: continue
                if nz == 0:
                    prod_e = es[0] * es[1] * es[2] * es[3] * es[4]
                    ope[(g1, g2, 3)] = {(): prod_e}
                    p2, p1 = defaultdict(Fraction), defaultdict(Fraction)
                    p1[((0, 0),)] += beta * prod_e
                    for m, v in S_sum.items(): p1[m] += gamma * prod_e * v
                    for i in range(5):
                        pe_i = prod_e / es[i]; ji = j_gid(i, idx1[i], idx2[i])
                        p2[((ji, 0),)] += alpha * pe_i; p1[((ji, 1),)] += zeta * pe_i
                    for i in range(5):
                        for j in range(i + 1, 5):
                            pe_ij = prod_e / (es[i] * es[j])
                            p1[((j_gid(i, idx1[i], idx2[i]), 0), (j_gid(j, idx1[j], idx2[j]), 0))] += eta * pe_ij
                    ope[(g1, g2, 2)] = {m: v for m, v in p2.items() if v}
                    ope[(g1, g2, 1)] = {m: v for m, v in p1.items() if v}
                elif nz == 1:
                    i = zero_pos[0]
                    pe_i = Fraction(1)
                    for ki in range(5):
                        if ki != i: pe_i *= es[ki]
                    ji = j_gid(i, idx1[i], idx2[i])
                    ope[(g1, g2, 2)] = {((ji, 0),): alpha * pe_i}
                    p1 = defaultdict(Fraction); p1[((ji, 1),)] += zeta * pe_i
                    for j in range(5):
                        if j == i: continue
                        pe_ij = pe_i / es[j]; jj_g = j_gid(j, idx1[j], idx2[j])
                        a_g, b_g = (ji, jj_g) if i < j else (jj_g, ji)
                        p1[((a_g, 0), (b_g, 0))] += eta * pe_ij
                    ope[(g1, g2, 1)] = {m: v for m, v in p1.items() if v}
                elif nz == 2:
                    i, j = zero_pos
                    pe_ij = Fraction(1)
                    for ki in range(5):
                        if ki != i and ki != j: pe_ij *= es[ki]
                    ope[(g1, g2, 1)] = {((j_gid(i, idx1[i], idx2[i]), 0), (j_gid(j, idx1[j], idx2[j]), 0)): eta * pe_ij}
        return AbstractVOA(gens, ope)

    # Verify unique Jacobi sign s_eta = +1
    for s_eta, expect_zero in [(1, True), (-1, False)]:
        v = build_5pt(s_eta)
        Q0, Q31, Q3 = {((q_gid(0), 0),): Fraction(1)}, {((q_gid(31), 0),): Fraction(1)}, {((q_gid(3), 0),): Fraction(1)}
        lhs = v.ope_state(Q0, v.ope_state(Q31, Q3, 1), 2)
        rhs = v.ope_state(Q31, v.ope_state(Q0, Q3, 2), 1)
        rhs = v.add(rhs, v.ope_state(v.ope_state(Q0, Q31, 1), Q3, 2))
        rhs = v.add(rhs, v.ope_state(v.ope_state(Q0, Q31, 2), Q3, 1))
        diff = v.add(lhs, rhs, Fraction(-1))
        assert (len(diff) == 0) == expect_zero

    voa = build_5pt(1)
    T = {((0, 0),): Fraction(1)}; dT = voa.deriv(T, 1); d2T = voa.deriv(T, 2); d4T = voa.deriv(T, 4)

    def Si(i, d1=0, d2=0):
        res = {}
        for f in (0, 1):
            for fp in (0, 1):
                e1 = eps(f, fp)
                if not e1: continue
                for f2 in (0, 1):
                    for f3 in (0, 1):
                        e2 = eps(f2, f3)
                        if not e2: continue
                        res = voa.add(res, voa.pbw_mon(((j_gid(i, f, f2), d1), (j_gid(i, fp, f3), d2))), e1 * e2)
        return res

    def sum_Si(d1=0, d2=0):
        res = {}
        for i in range(5): res = voa.add(res, Si(i, d1, d2))
        return res

    def sum_J3(d1, d2, d3):
        res = {}
        for i in range(5):
            for a in (0, 1):
                for b in (0, 1):
                    for c in (0, 1):
                        e1 = eps(b, c)
                        if not e1: continue
                        for d in (0, 1):
                            for e in (0, 1):
                                e2 = eps(d, e)
                                if not e2: continue
                                for f in (0, 1):
                                    e3 = eps(f, a)
                                    if not e3: continue
                                    res = voa.add(res, voa.pbw_mon(((j_gid(i, a, b), d1), (j_gid(i, c, d), d2), (j_gid(i, e, f), d3))), e1 * e2 * e3)
        return res

    def Q_contract(d1, d2):
        res = {}
        for b1 in range(32):
            b2 = 31 ^ b1
            sgn = Fraction(1)
            for i in range(5):
                if (b1 >> (4 - i)) & 1: sgn = -sgn
            res = voa.add(res, voa.pbw_mon(((q_gid(b1), d1), (q_gid(b2), d2))), sgn)
        return res

    # Verify weight-4 T^2 not in C_2
    S_all = sum_Si(0, 0); S_d2_0 = sum_Si(2, 0); S_d1_1 = sum_Si(1, 1)
    gJ0_00 = {((j_gid(0, 0, 0), 0),): Fraction(1)}; gJ0_01 = {((j_gid(0, 0, 1), 0),): Fraction(1)}; gJ0_11 = {((j_gid(0, 1, 1), 0),): Fraction(1)}
    gJ1_00 = {((j_gid(1, 0, 0), 0),): Fraction(1)}; gJ1_11 = {((j_gid(1, 1, 1), 0),): Fraction(1)}
    gQ0 = {((q_gid(0), 0),): Fraction(1)}; gQ31 = {((q_gid(31), 0),): Fraction(1)}
    gQ15 = {((q_gid(15), 0),): Fraction(1)}; gQ16 = {((q_gid(16), 0),): Fraction(1)}

    c4 = [("T^2", voa.no_state(T, T)), ("d2T", d2T), ("d2S", voa.deriv(S_all, 2)), ("sum(d2J,J)", S_d2_0), ("sum(dJ,dJ)", S_d1_1), ("Q*dQ", Q_contract(0, 1))]
    ch4 = [
        [(T, 4), (T, 4)], [(T, 3), (T, 5)],
        [(gJ0_00, 2), (gJ0_11, 4)], [(gJ0_00, 3), (gJ0_11, 3)], [(gJ0_00, 4), (gJ0_11, 2)],
        [(gQ0, 2), (gQ31, 5)], [(gQ0, 3), (gQ31, 4)], [(gQ0, 4), (gQ31, 3)],
        [(T, 4), (gJ0_00, 2), (gJ0_11, 2)],
    ]
    M4 = []
    for ch in ch4:
        row = []
        for _, st in c4:
            cur = st
            for g, p in ch:
                cur = voa.ope_state(g, cur, p)
                if not cur: cur = {}; break
            row.append(cur.get((), Fraction(0)) if cur else Fraction(0))
        M4.append(row)
    rk4, ns4 = fast_nullspace_rank(M4, len(c4))
    has_T2 = any(v[0] != 0 for v in ns4)
    assert not has_T2
    print(f"  Unique Jacobi s_eta=+1 verified; weight-4: rank={rk4}/6, T^2 in C_2? {has_T2} (n >= 3)", flush=True)

    # Exact 11-term weight-6 candidate T^3 + phi = 0 tested on listed positive-pole residues!
    N5 = voa.no_state(T, voa.no_state(T, T))
    for cf, st in [
        (Fraction(3, 4), d4T), (Fraction(-1, 2), voa.no_state(d2T, T)), (Fraction(1), voa.no_state(dT, dT)),
        (Fraction(3, 10), voa.no_state(dT, voa.deriv(S_all, 1))),
        (Fraction(9, 20), voa.no_state(T, voa.deriv(S_all, 2))),
        (Fraction(-3, 2), voa.no_state(T, S_d2_0)),
        (Fraction(17, 60), sum_Si(4, 0)), (Fraction(13, 10), sum_Si(3, 1)), (Fraction(3, 5), sum_Si(2, 2)),
        (Fraction(-1), sum_J3(0, 1, 2)), (Fraction(2), Q_contract(1, 2)),
    ]:
        N5 = voa.add(N5, st, cf)
    probes = [
        ("T", T, 4), ("J0_00", gJ0_00, 2), ("J0_01", gJ0_01, 2), ("J0_11", gJ0_11, 2),
        ("J1_00", gJ1_00, 2), ("J1_11", gJ1_11, 2), ("Q0", gQ0, 3), ("Q31", gQ31, 3), ("Q15", gQ15, 3), ("Q16", gQ16, 3),
    ]
    checked = 0
    for gnm, gst, g2h in [("T", T, 4), ("J0_00", gJ0_00, 2), ("Q0", gQ0, 3)]:
        for p in range(g2h // 2 + 1, (12 + g2h) // 2 + 1):
            res = voa.ope_state(gst, N5, p)
            ok, wit = check_in_imax(voa, res, probes)
            assert ok, f"5-pt sphere residue {{{gnm}, N5}}_{p} failed: {wit}"
            checked += 1
    print(f"  EXACT 11-term weight-6 candidate tested on listed {checked} positive-pole residues! ({time.time()-t0:.2f}s)")



# =============================================================================
# SUITE [5/12]: Pure-Affine Rank-2 Series (#19, #15, #10, #3 D_1^{20}(E_8))
# =============================================================================

_E8_ALGS = None


def _eval_pure_affine_10(d: int, hv: int, kap_lo, kap_hi, C_lo, k_val: Fraction):
    c_val = k_val * d / (k_val + hv)
    T_id = d
    gens = [(f"J{a}", 2, False) for a in range(d)] + [("T", 4, False)]
    ope = {}
    for a in range(d):
        for b in range(d):
            if kap_lo[a][b]:
                ope[(a, b, 2)] = {(): k_val * kap_lo[a][b]}
            p1 = {((e, 0),): C_lo[(a, b, e)] for e in range(d) if (a, b, e) in C_lo}
            if p1:
                ope[(a, b, 1)] = p1
        ope[(T_id, a, 2)] = {((a, 0),): Fraction(1)}
        ope[(T_id, a, 1)] = {((a, 1),): Fraction(1)}
        ope[(a, T_id, 2)] = {((a, 0),): Fraction(1)}
    ope[(T_id, T_id, 4)] = {(): c_val / 2}
    ope[(T_id, T_id, 2)] = {((T_id, 0),): Fraction(2)}
    ope[(T_id, T_id, 1)] = {((T_id, 1),): Fraction(1)}
    voa = AbstractVOA(gens, ope)
    Tf = {((T_id, 0),): Fraction(1)}
    dT = voa.deriv(Tf)

    def tr2(a, b):
        res = {}
        for i in range(d):
            for j in range(d):
                if kap_hi[i][j]:
                    res = voa.add(res, voa.no_state({((i, a),): Fraction(1)}, {((j, b),): Fraction(1)}), kap_hi[i][j])
        return res

    def tr3_anti():
        res = {}
        for (a, b, e), fabe in C_lo.items():
            for A in range(d):
                if not kap_hi[a][A]:
                    continue
                for B in range(d):
                    if not kap_hi[b][B]:
                        continue
                    v = kap_hi[a][A] * kap_hi[b][B] * fabe
                    res = voa.add(res, voa.no_state({((A, 0),): Fraction(1)}, voa.no_state({((B, 1),): Fraction(1)}, {((e, 2),): Fraction(1)})), v)
        return res

    cands = [
        voa.no_state(Tf, voa.no_state(Tf, Tf)),
        tr2(4, 0), tr2(3, 1), tr2(2, 2),
        tr3_anti(),
        voa.no_state(Tf, tr2(2, 0)), voa.no_state(Tf, tr2(1, 1)),
        voa.no_state(dT, dT),
    ]
    J0 = {((0, 0),): Fraction(1)}
    k00 = kap_lo[0][0]
    # Pick a nonzero triple (a, b, c) with lowered C0 = sum_e C_lo[a,b,e]*kap_lo[e,c] != 0
    ta, tb, tc, C0 = None, None, None, None
    for (a, b, e), v in C_lo.items():
        for c in range(d):
            if kap_lo[e][c]:
                ta, tb, tc, C0 = a, b, c, v * kap_lo[e][c]
                break
        if ta is not None:
            break
    Ja, Jb, Jc = {((ta, 0),): Fraction(1)}, {((tb, 0),): Fraction(1)}, {((tc, 0),): Fraction(1)}

    def ev(st, ch):
        cur = st
        for gg, p in ch:
            cur = voa.ope_state(gg, cur, p)
            if not cur:
                return Fraction(0)
        return cur.get((), Fraction(0))

    M = []
    for ch, sc in [
        ([(Tf, 4), (Tf, 4), (Tf, 4)], Fraction(1)),
        ([(Tf, 5), (Tf, 4), (Tf, 3)], Fraction(1)),
        ([(Tf, 5), (Tf, 5)], Fraction(1)),
        ([(J0, 4), (Tf, 4), (J0, 2)], Fraction(d) / k00),
        ([(J0, 3), (J0, 3), (Tf, 4)], Fraction(d) / k00),
        ([(J0, 6), (J0, 2)], Fraction(d) / k00),
        ([(J0, 5), (J0, 3)], Fraction(d) / k00),
        ([(J0, 4), (J0, 4)], Fraction(d) / k00),
        ([(Ja, 5), (Jb, 2), (Jc, 2)], Fraction(2 * hv * d) / C0),
        ([(Ja, 4), (Jb, 3), (Jc, 2)], Fraction(2 * hv * d) / C0),
    ]:
        M.append([ev(st, ch) * sc for st in cands])
    return M


def _e8_train_worker(arg):
    a_idx, kv = arg
    d, hv, klo, khi, Clo = _E8_ALGS[a_idx]
    return (d, hv, kv, kv * d / (kv + hv), _eval_pure_affine_10(d, hv, klo, khi, Clo, kv))


def suite_05_pure_affine_series(ncpus: int):
    global _E8_ALGS
    t0 = time.time()
    print("\n" + "=" * 78)
    print("[5/12] Pure-Affine Rank-2 Series (#19 (A_1,D_5), #15 D_2(SU(5)), #10 USp(4)+6F, #3 D_1^{20}(E_8))")
    print("=" * 78, flush=True)

    # Part A: Exact analytical weight-4 3x3 determinant theorem det(M4) = 4*d*k^3*((6k+hv)*c + 12k - 10*hv)
    d_s, h_s, k_s = sp.symbols("d hv k")
    c_s = d_s * k_s / (k_s + h_s)
    M4_analytic = sp.Matrix([
        [c_s * (c_s + 8) / 2, 6 * d_s * k_s, 0],
        [3 * k_s, 2 * k_s * (3 * k_s + 2 * h_s), 2 * k_s * h_s],
        [0, 4 * k_s * h_s, 4 * k_s * (2 * k_s + h_s)],
    ])
    det4 = sp.factor(M4_analytic.det())
    det4_expected = sp.factor(4 * d_s * k_s**3 * ((6 * k_s + h_s) * c_s + 12 * k_s - 10 * h_s))
    assert sp.simplify(det4 - det4_expected) == 0

    # Cross-check M4_analytic against direct Borcherds evaluation on sl(2), sl(3), so(5), sl(5)
    for builder, N, kv in [(build_sl_sparse, 2, Fraction(-8, 5)), (build_sl_sparse, 3, Fraction(-3, 2)), (build_so_data, 5, Fraction(-2)), (build_sl_sparse, 5, Fraction(-5, 2))]:
        dd, hv, kp, kpi, C = builder(N)
        cc = kv * dd / (kv + hv)
        gs = [(f"J{a}", 2, False) for a in range(dd)] + [("T", 4, False)]
        op = {}
        for a in range(dd):
            for b in range(dd):
                if kp[a][b]: op[(a, b, 2)] = {(): kv * kp[a][b]}
                p1 = {((e, 0),): C[(a, b, e)] for e in range(dd) if (a, b, e) in C}
                if p1: op[(a, b, 1)] = p1
            op[(dd, a, 2)] = {((a, 0),): Fraction(1)}; op[(dd, a, 1)] = {((a, 1),): Fraction(1)}; op[(a, dd, 2)] = {((a, 0),): Fraction(1)}
        op[(dd, dd, 4)] = {(): cc / 2}; op[(dd, dd, 2)] = {((dd, 0),): Fraction(2)}; op[(dd, dd, 1)] = {((dd, 1),): Fraction(1)}
        vv = AbstractVOA(gs, op); Tf = {((dd, 0),): Fraction(1)}; J0 = {((0, 0),): Fraction(1)}
        def tr2_loc(a, b):
            res = {}
            for i in range(dd):
                for j in range(dd):
                    if kpi[i][j]: res = vv.add(res, vv.no_state({((i, a),): Fraction(1)}, {((j, b),): Fraction(1)}), kpi[i][j])
            return res
        sts = [vv.no_state(Tf, Tf), tr2_loc(2, 0), tr2_loc(1, 1)]
        M4_num = sp.Matrix([
            [sp.Rational(x.numerator, x.denominator) for x in [vv.ope_state(Tf, vv.ope_state(Tf, st, 4), 4).get((), Fraction(0)) for st in sts]],
            [sp.Rational(x.numerator, x.denominator) for x in [vv.ope_state(J0, vv.ope_state(J0, st, 4), 2).get((), Fraction(0)) / kp[0][0] for st in sts]],
            [sp.Rational(x.numerator, x.denominator) for x in [vv.ope_state(J0, vv.ope_state(J0, st, 3), 3).get((), Fraction(0)) / kp[0][0] for st in sts]],
        ])
        assert M4_analytic.subs({d_s: dd, h_s: hv, k_s: sp.Rational(kv.numerator, kv.denominator)}) == M4_num

    # Confirm det(M4) == 0 for rank-1 Deligne and det(M4) != 0 (hence T^2 not in C_2!) for all 4 rank-2 pure-affine theories
    for dd, hv, kv in [(3, 2, sp.Rational(-4, 3)), (28, 6, sp.Rational(-2)), (248, 30, sp.Rational(-6))]:
        assert det4.subs({d_s: dd, h_s: hv, k_s: kv}) == 0
    for nm, dd, hv, kv in [
        ("#19 (A_1,D_5) L_{-8/5}(sl_2)", 3, 2, sp.Rational(-8, 5)),
        ("#15 D_2(SU(5)) L_{-5/2}(sl_5)", 24, 5, sp.Rational(-5, 2)),
        ("#10 USp(4)+6F L_{-4}(so_12)", 66, 10, sp.Rational(-4)),
        ("#3 D_1^20(E_8) L_{-10}(e_8)", 248, 30, sp.Rational(-10)),
    ]:
        val_d = det4.subs({d_s: dd, h_s: hv, k_s: kv})
        assert val_d != 0
        print(f"  Weight-4 det(M4) for {nm:30s}: {val_d} != 0  =>  T^2 NOT in C_2 (n >= 3)")

    # Part B: Direct residue-tested 7-term weight-6 candidates for sl(2)_{-8/5}, sl(5)_{-5/2}, so(12)_{-4}
    def certify_affine(label, d, hv, kp, kpi, C, k_val, expect_null=True):
        c_val = k_val * d / (k_val + hv)
        gens = [(f"J{a}", 2, False) for a in range(d)] + [("T", 4, False)]
        ope = {}
        for a in range(d):
            for b in range(d):
                if kp[a][b]: ope[(a, b, 2)] = {(): k_val * kp[a][b]}
                p1 = {((e, 0),): C[(a, b, e)] for e in range(d) if (a, b, e) in C}
                if p1: ope[(a, b, 1)] = p1
            ope[(d, a, 2)] = {((a, 0),): Fraction(1)}; ope[(d, a, 1)] = {((a, 1),): Fraction(1)}; ope[(a, d, 2)] = {((a, 0),): Fraction(1)}
        ope[(d, d, 4)] = {(): c_val / 2}; ope[(d, d, 2)] = {((d, 0),): Fraction(2)}; ope[(d, d, 1)] = {((d, 1),): Fraction(1)}
        voa = AbstractVOA(gens, ope); Tf = {((d, 0),): Fraction(1)}; dT = voa.deriv(Tf)
        def tr2_loc(a, b):
            res = {}
            for i in range(d):
                for j in range(d):
                    if kpi[i][j]: res = voa.add(res, voa.no_state({((i, a),): Fraction(1)}, {((j, b),): Fraction(1)}), kpi[i][j])
            return res
        def tr3_loc():
            res = {}
            for (a, b, e), fabe in C.items():
                for A in range(d):
                    if not kpi[a][A]: continue
                    for B in range(d):
                        if not kpi[b][B]: continue
                        res = voa.add(res, voa.no_state({((A, 0),): Fraction(1)}, voa.no_state({((B, 1),): Fraction(1)}, {((e, 2),): Fraction(1)})), kpi[a][A] * kpi[b][B] * fabe)
            return res
        csts = [voa.no_state(Tf, voa.no_state(Tf, Tf)), tr2_loc(4, 0), tr2_loc(3, 1), tr2_loc(2, 2), tr3_loc(), voa.no_state(Tf, tr2_loc(2, 0)), voa.no_state(Tf, tr2_loc(1, 1)), voa.no_state(dT, dT)]
        cnames = ["T^3", "tr2(4,0)", "tr2(3,1)", "tr2(2,2)", "tr3_anti", "T*tr2(2,0)", "T*tr2(1,1)", "dT*dT"]
        J0 = {((0, 0),): Fraction(1)}
        ta, tb, tc = next((a, b, e) for (a, b, e), v in C.items() if v != 0 and a != b and b != e and a != e)
        Ja, Jb, Jc = {((ta, 0),): Fraction(1)}, {((tb, 0),): Fraction(1)}, {((tc, 0),): Fraction(1)}
        chains = [
            [(Tf, 4), (Tf, 4), (Tf, 4)], [(Tf, 5), (Tf, 4), (Tf, 3)], [(Tf, 5), (Tf, 5)],
            [(J0, 4), (Tf, 4), (J0, 2)], [(J0, 3), (J0, 3), (Tf, 4)],
            [(J0, 6), (J0, 2)], [(J0, 5), (J0, 3)], [(J0, 4), (J0, 4)],
            [(Ja, 5), (Jb, 2), (Jc, 2)], [(Ja, 4), (Jb, 3), (Jc, 2)],
        ]
        M = []
        for ch in chains:
            row = []
            for st in csts:
                cur = st
                for g, p in ch:
                    cur = voa.ope_state(g, cur, p)
                    if not cur: cur = {}; break
                row.append(cur.get((), Fraction(0)) if cur else Fraction(0))
            M.append(row)
        rk, ns = fast_nullspace_rank(M, 8)
        if not expect_null:
            assert rk == 8 and len(ns) == 0
            print(f"  Control {label}: rank={rk}/8, null_dim=0 (no T^3 null at generic k)")
            return
        vec = [v for v in ns if v[0] != 0][0]
        inv = Fraction(1) / vec[0]
        N_st = {}
        for i, cf in enumerate(vec):
            if cf: N_st = voa.add(N_st, csts[i], cf * inv)
        probes = [("T", Tf, 4), ("J0", J0, 2), ("Ja", Ja, 2), ("Jb", Jb, 2), ("Jc", Jc, 2)]
        for gn, gs, p_lo, p_hi in [("T", Tf, 3, 8), ("J0", J0, 2, 7), ("Ja", Ja, 2, 7)]:
            for p in range(p_lo, p_hi + 1):
                ok, wit = check_in_imax(voa, voa.ope_state(gs, N_st, p), probes)
                assert ok, f"{label} residue {{{gn}, N}}_{p} failed: {wit}"
        eq_s = " + ".join(f"({vec[i]*inv})*{cnames[i]}" for i in range(8) if vec[i])
        print(f"  TESTED {label} (c={c_val}): {eq_s}")

    certify_affine("#19 (A_1,D_5) L_{-8/5}(sl_2)", *build_sl_sparse(2), Fraction(-8, 5), True)
    certify_affine("#15 D_2(SU(5)) L_{-5/2}(sl_5)", *build_sl_sparse(5), Fraction(-5, 2), True)
    certify_affine("#10 USp(4)+6F L_{-4}(so_12)", *build_so_data(12), Fraction(-4), True)
    certify_affine("Generic L_{-100}(so_12)", *build_so_data(12), Fraction(-100), False)

def suite_06_deligne_series():
    t0 = time.time()
    print("\n" + "=" * 78)

    print("=" * 78, flush=True)

    # Exact verification of Deligne rank-2 a_2 (H_2 / T_X, #14, critical k_su2=-2, k_su3=-3, independent T, c=-26)
    mats = [
        [[1,0,0],[0,-1,0],[0,0,0]], [[0,0,0],[0,1,0],[0,0,-1]],
        [[0,1,0],[0,0,0],[0,0,0]], [[0,0,1],[0,0,0],[0,0,0]], [[0,0,0],[0,0,1],[0,0,0]],
        [[0,0,0],[1,0,0],[0,0,0]], [[0,0,0],[0,0,0],[1,0,0]], [[0,0,0],[0,0,0],[0,1,0]],
    ]
    def mmul(A, B): return [[sum(Fraction(A[i][k]) * Fraction(B[k][j]) for k in range(3)) for j in range(3)] for i in range(3)]
    def mtr(A): return sum(A[i][i] for i in range(3))
    kap_lo = [[mtr(mmul(mats[a], mats[b])) for b in range(8)] for a in range(8)]
    kap_hi_m = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in kap_lo]).inv()
    kap_hi = [[Fraction(int(kap_hi_m[i, j].p), int(kap_hi_m[i, j].q)) for j in range(8)] for i in range(8)]
    C_lo = {}
    for a in range(8):
        for b in range(8):
            ab, ba = mmul(mats[a], mats[b]), mmul(mats[b], mats[a])
            cm = [[ab[i][j] - ba[i][j] for j in range(3)] for i in range(3)]
            for e in range(8):
                val = sum(mtr(mmul(cm, mats[c])) * kap_hi[c][e] for c in range(8))
                if val: C_lo[(a, b, e)] = val
    M64, S64, P1_64 = sp.zeros(64, 64), sp.zeros(64, 64), sp.zeros(64, 64)
    for a in range(8):
        for b in range(8):
            r = 8 * a + b
            S64[r, 8 * a + b] += sp.Rational(1, 2); S64[r, 8 * b + a] += sp.Rational(1, 2)
            for c in range(8):
                for d in range(8):
                    P1_64[r, 8 * c + d] = sp.Rational(kap_lo[a][b].numerator, kap_lo[a][b].denominator) * sp.Rational(kap_hi[c][d].numerator, kap_hi[c][d].denominator) / 8
            for e in range(8):
                for f in range(8):
                    ke = kap_hi[e][f]
                    if not ke: continue
                    for c in range(8):
                        c1 = C_lo.get((e, a, c), Fraction(0))
                        if not c1: continue
                        for d in range(8):
                            c2 = C_lo.get((f, b, d), Fraction(0))
                            if not c2: continue
                            v = ke * c1 * c2
                            M64[r, 8 * c + d] += sp.Rational(v.numerator, v.denominator)
    MS = S64 * M64 * S64
    P_Y2_64 = (MS + 3 * S64) * (MS + 6 * S64) / 40
    P_Y2s_64 = S64 - P1_64 - P_Y2_64
    assert P_Y2_64.trace() == 27 and P_Y2s_64.trace() == 8

    hv_s = sp.Symbol("hv")
    c6_eff = sp.simplify(-3 / (4 * (hv_s - 3)) + 3 / (4 * (hv_s + 9)) + sp.Rational(-1, 4) / (2 * (-(hv_s + 9) / 6 + 2))).subs(hv_s, 3)
    c9d_eff = sp.simplify(-3 / (16 * (hv_s - 3)) + 3 * (2 + 5 * hv_s) / (16 * (1 + hv_s) * (-6 + 5 * hv_s)) - sp.Rational(-1, 4) / (2 * (-(hv_s + 6) / 3 + hv_s))).subs(hv_s, 3)
    def toF(x): return Fraction(int(x.p), int(x.q))
    c1, c2, c3, c4, c5, c6, c7, c8, c9d, c10, cT = (
        Fraction(1), Fraction(-1, 3), Fraction(1, 2), Fraction(-1, 6), Fraction(1, 4),
        toF(c6_eff), Fraction(-1, 6), Fraction(-1, 12), toF(c9d_eff), Fraction(1, 3), Fraction(-1, 4),
    )

    def eps_lo(a, b): return Fraction(-1) if (a == 1 and b == 2) else (Fraction(1) if (a == 2 and b == 1) else Fraction(0))
    def eps_hi(a, b): return Fraction(1) if (a == 1 and b == 2) else (Fraction(-1) if (a == 2 and b == 1) else Fraction(0))
    def j_gid(a, b): return 0 if (a, b) == (1, 1) else (2 if (a, b) == (2, 2) else 1)
    def g_gid(a): return 3 + a
    def w_gid(al, a): return (11 if al == 1 else 19) + a
    T_id = 27
    gens = [("j11", 2, False), ("j12", 2, False), ("j22", 2, False)] + [(f"J{a}", 2, False) for a in range(8)] + [(f"W{al}_{a}", 3, False) for al in (1, 2) for a in range(8)] + [("T", 4, False)]
    ope = {(T_id, T_id, 4): {(): Fraction(-13)}, (T_id, T_id, 2): {((T_id, 0),): Fraction(2)}, (T_id, T_id, 1): {((T_id, 1),): Fraction(1)}}
    for gid, (_, h2, _) in enumerate(gens[:-1]):
        h = Fraction(h2, 2)
        ope[(T_id, gid, 2)] = {((gid, 0),): h}; ope[(T_id, gid, 1)] = {((gid, 1),): Fraction(1)}
        ope[(gid, T_id, 2)] = {((gid, 0),): h}
        if h != 1: ope[(gid, T_id, 1)] = {((gid, 1),): h - 1}
    k1, k2 = Fraction(-2), Fraction(-3)
    for a1, b1 in [(1, 1), (1, 2), (2, 2)]:
        for a2, b2 in [(1, 1), (1, 2), (2, 2)]:
            g1, g2 = j_gid(a1, b1), j_gid(a2, b2)
            p2 = k1 * Fraction(1, 2) * (eps_lo(b2, a1) * eps_lo(b1, a2) + eps_lo(b2, b1) * eps_lo(a1, a2))
            if p2: ope[(g1, g2, 2)] = {(): p2}
            p1 = defaultdict(Fraction)
            for x, y in [(a1, b1), (b1, a1)]:
                for u, v in [(a2, b2), (b2, a2)]:
                    e = eps_lo(x, u)
                    if e: p1[((j_gid(y, v), 0),)] += Fraction(1, 2) * e
            p1 = {k: v for k, v in p1.items() if v}
            if p1: ope[(g1, g2, 1)] = p1
    for a in range(8):
        for b in range(8):
            if kap_lo[a][b]: ope[(g_gid(a), g_gid(b), 2)] = {(): k2 * kap_lo[a][b]}
            p1 = {((g_gid(c), 0),): C_lo[(a, b, c)] for c in range(8) if (a, b, c) in C_lo}
            if p1: ope[(g_gid(a), g_gid(b), 1)] = p1
    for a1, b1 in [(1, 1), (1, 2), (2, 2)]:
        gj = j_gid(a1, b1)
        for al in (1, 2):
            for A in range(8):
                gw = w_gid(al, A); p1 = defaultdict(Fraction)
                for x, y in [(a1, b1), (b1, a1)]:
                    e = eps_lo(x, al)
                    if e: p1[((w_gid(y, A), 0),)] += Fraction(1, 2) * e
                p1 = {k: v for k, v in p1.items() if v}
                if p1: ope[(gj, gw, 1)] = p1; ope[(gw, gj, 1)] = {k: -v for k, v in p1.items()}
    for A in range(8):
        for B in range(8):
            for al in (1, 2):
                p1 = {((w_gid(al, C), 0),): C_lo[(A, B, C)] for C in range(8) if (A, B, C) in C_lo}
                if p1: ope[(g_gid(A), w_gid(al, B), 1)] = p1; ope[(w_gid(al, B), g_gid(A), 1)] = {k: -v for k, v in p1.items()}
    jj_raw = defaultdict(Fraction)
    for a in (1, 2):
        for b in (1, 2):
            for c in (1, 2):
                for d in (1, 2):
                    e = eps_hi(a, c) * eps_hi(b, d)
                    if e: jj_raw[((j_gid(a, b), 0), (j_gid(c, d), 0))] += e
    JJ_raw = {((g_gid(a), 0), (g_gid(b), 0)): kap_hi[a][b] for a in range(8) for b in range(8) if kap_hi[a][b]}
    for al in (1, 2):
        for be in (1, 2):
            eab = eps_lo(al, be); gj_ab = j_gid(al, be)
            for A in range(8):
                for B in range(8):
                    g1, g2 = w_gid(al, A), w_gid(be, B); kAB = kap_lo[A][B]
                    p3 = {(): c1 * eab * kAB} if (eab and kAB) else {}
                    p2, p1 = defaultdict(Fraction), defaultdict(Fraction)
                    if eab:
                        for C in range(8):
                            if (A, B, C) in C_lo:
                                p2[((g_gid(C), 0),)] += c2 * eab * C_lo[(A, B, C)]
                                p1[((g_gid(C), 1),)] += c4 * eab * C_lo[(A, B, C)]
                    if kAB:
                        p2[((gj_ab, 0),)] += c3 * kAB
                        p1[((gj_ab, 1),)] += c5 * kAB
                    if eab and kAB:
                        p1[((T_id, 0),)] += cT * eab * kAB
                        for m, v in jj_raw.items(): p1[m] += c6 * eab * kAB * v
                        for m, v in JJ_raw.items(): p1[m] += c9d * eab * kAB * v
                    for C in range(8):
                        if (A, B, C) in C_lo: p1[((gj_ab, 0), (g_gid(C), 0))] += c7 * C_lo[(A, B, C)]
                    if eab:
                        row_ab = 8 * A + B
                        for C in range(8):
                            for D in range(8):
                                v2 = P_Y2_64[row_ab, 8 * C + D]; v2s = P_Y2s_64[row_ab, 8 * C + D]
                                if v2: p1[((g_gid(C), 0), (g_gid(D), 0))] += eab * c8 * toF(v2)
                                if v2s: p1[((g_gid(C), 0), (g_gid(D), 0))] += eab * c10 * toF(v2s)
                    p2 = {k: v for k, v in p2.items() if v}; p1 = {k: v for k, v in p1.items() if v}
                    if p3: ope[(g1, g2, 3)] = p3
                    if p2: ope[(g1, g2, 2)] = p2
                    if p1: ope[(g1, g2, 1)] = p1

    voa = AbstractVOA(gens, ope)
    Tf = {((T_id, 0),): Fraction(1)}; dT = voa.deriv(Tf); d2T = voa.deriv(dT); d4T = voa.deriv(voa.deriv(d2T))
    def j_vv(d1, d2):
        res = {}
        for a in (1, 2):
            for b in (1, 2):
                for c in (1, 2):
                    for d in (1, 2):
                        e = eps_hi(a, c) * eps_hi(b, d)
                        if e: res = voa.add(res, voa.no_state({((j_gid(a, b), d1),): Fraction(1)}, {((j_gid(c, d), d2),): Fraction(1)}), e)
        return res
    def J_vv(d1, d2):
        res = {}
        for a in range(8):
            for b in range(8):
                if kap_hi[a][b]: res = voa.add(res, voa.no_state({((g_gid(a), d1),): Fraction(1)}, {((g_gid(b), d2),): Fraction(1)}), kap_hi[a][b])
        return res
    def j3(d1, d2, d3):
        res = {}
        for (x, y, z), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1)]:
            res = voa.add(res, voa.pbw_mon(((x, d1), (y, d2), (z, d3))), Fraction(s))
        return res
    def J3(d1, d2, d3):
        res = {}
        for (a, b, e), fabe in C_lo.items():
            for A in range(8):
                if not kap_hi[a][A]: continue
                for B in range(8):
                    if not kap_hi[b][B]: continue
                    res = voa.add(res, voa.no_state({((g_gid(A), d1),): Fraction(1)}, voa.no_state({((g_gid(B), d2),): Fraction(1)}, {((g_gid(e), d3),): Fraction(1)})), kap_hi[a][A] * kap_hi[b][B] * fabe)
        return res
    def WW(d1, d2):
        res = {}
        for al in (1, 2):
            for be in (1, 2):
                e = eps_hi(al, be)
                if not e: continue
                for A in range(8):
                    for B in range(8):
                        if kap_hi[A][B]: res = voa.add(res, voa.no_state({((w_gid(al, A), d1),): Fraction(1)}, {((w_gid(be, B), d2),): Fraction(1)}), e * kap_hi[A][B])
        return res
    def j_WW(dj, dw1, dw2):
        res = {}
        for a in (1, 2):
            for b in (1, 2):
                for al in (1, 2):
                    for be in (1, 2):
                        e = eps_hi(a, al) * eps_hi(b, be)
                        if not e: continue
                        for A in range(8):
                            for B in range(8):
                                if kap_hi[A][B]: res = voa.add(res, voa.no_state({((j_gid(a, b), dj),): Fraction(1)}, voa.no_state({((w_gid(al, A), dw1),): Fraction(1)}, {((w_gid(be, B), dw2),): Fraction(1)})), e * kap_hi[A][B])
        return res
    def JW_JW(dJ1, dJ2, dW1, dW2):
        def dot(al, dJ, dW):
            r = {}
            for A in range(8):
                for B in range(8):
                    if kap_hi[A][B]:
                        r = voa.add(r, voa.pbw_mon(((g_gid(A), dJ), (w_gid(al, B), dW))), kap_hi[A][B])
            return r
        return voa.add(voa.no_state(dot(1, dJ1, dW1), dot(2, dJ2, dW2)), voa.no_state(dot(2, dJ1, dW1), dot(1, dJ2, dW2)), Fraction(-1))

    # Verify weight-4 T^2 not in C_2 for Deligne a_2 (c=-26)
    j11, j12, j22 = {((0, 0),): Fraction(1)}, {((1, 0),): Fraction(1)}, {((2, 0),): Fraction(1)}
    J0, J1, J2, J5 = [{((g_gid(i), 0),): Fraction(1)} for i in (0, 1, 2, 5)]
    W1_0, W2_0, W1_2, W2_5 = [{((w_gid(al, a), 0),): Fraction(1)} for al, a in [(1, 0), (2, 0), (1, 2), (2, 5)]]
    w4 = [("T^2", voa.no_state(Tf, Tf)), ("d2T", d2T), ("j(2,0)", j_vv(2, 0)), ("j(1,1)", j_vv(1, 1)), ("J(2,0)", J_vv(2, 0)), ("J(1,1)", J_vv(1, 1)), ("W*dW", WW(0, 1))]
    ch4 = [[(Tf, 4), (Tf, 4)], [(Tf, 5), (Tf, 3)], [(j11, 4), (j22, 2)], [(j11, 3), (j22, 3)], [(J0, 4), (J0, 2)], [(J0, 3), (J0, 3)], [(W1_0, 5), (W2_0, 2)], [(W1_0, 4), (W2_0, 3)]]
    M4 = [[(lambda st_: st_.get((), Fraction(0)) if st_ else Fraction(0))(voa.ope_state(ch[0][0], voa.ope_state(ch[1][0], st, ch[1][1]), ch[0][1])) for _, st in w4] for ch in ch4]
    rk4, ns4 = fast_nullspace_rank(M4, len(w4))
    assert not any(v[0] != 0 for v in ns4)
    print(f"  #14 Deligne a_2 (critical k1=-2, k2=-3, c=-26) weight-4: rank={rk4}/7, T^2 in C_2? False")

    N_a2 = voa.no_state(Tf, voa.no_state(Tf, Tf))
    for cf, st in [
        (Fraction(-37, 4), d4T), (Fraction(3, 2), voa.no_state(d2T, Tf)), (Fraction(-9), voa.no_state(dT, dT)),
        (Fraction(13), voa.no_state(Tf, j_vv(2, 0))), (Fraction(23, 2), voa.no_state(Tf, j_vv(1, 1))),
        (Fraction(-18), voa.no_state(dT, j_vv(1, 0))), (Fraction(-2), voa.no_state(Tf, J_vv(2, 0))),
        (Fraction(-6), voa.no_state(Tf, WW(0, 1))),
        (Fraction(-24), j_vv(4, 0)), (Fraction(-599, 6), j_vv(3, 1)), (Fraction(-75), j_vv(2, 2)),
        (Fraction(-1, 12), J_vv(4, 0)), (Fraction(5, 3), J_vv(3, 1)),
        (Fraction(2), j3(0, 1, 2)), (Fraction(-1), J3(0, 1, 2)),
        (Fraction(4), voa.no_state(j_vv(2, 0), j_vv(0, 0))), (Fraction(2), voa.no_state(j_vv(1, 1), j_vv(0, 0))),
        (Fraction(4), voa.no_state(j_vv(1, 0), j_vv(1, 0))), (Fraction(1, 2), voa.no_state(J_vv(2, 0), J_vv(0, 0))),
        (Fraction(9), WW(0, 3)), (Fraction(15), WW(1, 2)), (Fraction(12), j_WW(0, 2, 0)), (Fraction(-2), JW_JW(1, 0, 0, 0)),
    ]:
        N_a2 = voa.add(N_a2, st, cf)
    probes = [("T", Tf, 4), ("j11", j11, 2), ("j12", j12, 2), ("j22", j22, 2), ("J0", J0, 2), ("J1", J1, 2), ("J2", J2, 2), ("J5", J5, 2), ("W1_0", W1_0, 3), ("W2_0", W2_0, 3), ("W1_2", W1_2, 3), ("W2_5", W2_5, 3)]
    checked = 0
    for gn, gs, g2h in [("T", Tf, 4), ("j11", j11, 2), ("J0", J0, 2), ("J2", J2, 2), ("W1_0", W1_0, 3), ("W1_2", W1_2, 3)]:
        for p in range(g2h // 2 + 1, (12 + g2h) // 2 + 1):
            ok, wit = check_in_imax(voa, voa.ope_state(gs, N_a2, p), probes)
            assert ok, f"Deligne a_2 residue {{{gn}, N}}_{p} failed: {wit}"
            checked += 1
    print(f"  TESTED #14 Deligne a_2 23-term weight-6 candidate on listed {checked} positive-pole residues!")


if __name__=='__main__':
    for k,f in [(2,suite_02_su3_sqcd),(3,suite_03_deligne_d4),(4,suite_04_5pt_sphere),(5,suite_05_pure_affine_series),(6,suite_06_deligne_series),(1,suite_01_n4_su3)]:
        max_level=calls=0
        if k in (2,3,5):f(1)
        else:f()
        if k!=1: print('Suite, calls, longest reached recursion level after initial residue', k,calls,max_level,flush=True)
