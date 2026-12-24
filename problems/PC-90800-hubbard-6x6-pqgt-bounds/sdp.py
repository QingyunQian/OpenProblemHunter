"""Two-particle reduced-density-matrix semidefinite program for the Hubbard torus, all data exact.

The unknown is F(p,q;r,s) = <a+_{p,up} a+_{q,dn} a_{s,dn} a_{r,up}>, p+q = r+s, averaged over spin
rotations, translations, the point group and complex conjugation. See README.md for the definitions.
"""
from fractions import Fraction
from functools import cached_property
from math import lcm

import numpy as np
import scipy.sparse as sp

TWO_COS = {2: [2, -2], 4: [2, 0, -2, 0], 6: [2, 1, -1, -2, -1, 1]}
UP, DN = 0, 1


def normal_order(string):
    """string: list of (creator?, label, spin). Returns [(sign, deltas, creators+annihilators)]."""
    for i in range(len(string) - 1):
        if not string[i][0] and string[i + 1][0]:
            a, c = string[i], string[i + 1]
            swapped = string[:i] + [c, a] + string[i + 2:]
            out = [(-s, d, t) for s, d, t in normal_order(swapped)]
            if a[2] == c[2]:
                out += [(s, [(a[1], c[1])] + d, t) for s, d, t in normal_order(string[:i] + string[i + 2:])]
            return out
    return [(1, [], string)]


def dagger(string):
    return [(not c, l, s) for c, l, s in reversed(string)]


def bar(string):
    return [(c, l + "'", s) for c, l, s in string]


def sort_sign(items):
    items, sign = list(items), 1
    for i in range(len(items)):
        for j in range(len(items) - 1 - i):
            if items[j] > items[j + 1]:
                items[j], items[j + 1], sign = items[j + 1], items[j], -sign
    return sign, tuple(items)


def expand(left, right, orders):
    """Templates of <O_i O_j+> (order 'OOd') and <O_j+ O_i> ('OdO') for O_i in left, O_j in right."""
    terms = {}
    for cl, sl in left:
        for cr, sr in right:
            srd = dagger(bar(sr))
            for order in orders:
                for sign, deltas, t in normal_order(sl + srd if order == "OOd" else srd + sl):
                    n = len(t) // 2
                    s1, cre = sort_sign([(x[2], x[1]) for x in t[:n]])
                    s2, ann = sort_sign([(x[2], x[1]) for x in t[n:]])
                    if len({*cre}) < n or len({*ann}) < n:
                        continue
                    key = (tuple(sorted(deltas)), cre, ann)
                    terms[key] = terms.get(key, 0) + cl * cr * sign * s1 * s2
    return {k: v for k, v in terms.items() if v}


C = lambda label, spin: (True, label, spin)
A = lambda label, spin: (False, label, spin)

PAIR0 = [(1, [C("p", UP), C("q", DN)]), (1, [C("q", UP), C("p", DN)])]
PAIR1 = [(1, [C("p", UP), C("q", UP)])]
PH0 = [(1, [C("p", UP), A("q", UP)]), (1, [C("p", DN), A("q", DN)])]
PH1 = [(1, [C("p", UP), A("q", DN)])]
PPP = [(1, [C("p", UP), C("q", UP), C("r", DN)])]
PPH3 = [(1, [C("p", UP), C("q", UP), A("r", DN)])]
PPH1 = [(1, [C("p", UP), C("q", UP), A("r", UP)]), (1, [C("p", UP), C("q", DN), A("r", DN)])]
ONE = [(1, [C("p", UP)])]

# name: (operator, orders, index set, signs of the momenta in the total momentum)
BLOCKS = {
    "P0": (PAIR0, ["OOd"], "p<=q", (1, 1)),
    "P1": (PAIR1, ["OOd"], "p<q", (1, 1)),
    "Q0": (PAIR0, ["OdO"], "p<=q", (1, 1)),
    "Q1": (PAIR1, ["OdO"], "p<q", (1, 1)),
    "G0": (PH0, ["OOd"], "all", (1, -1)),
    "G1": (PH1, ["OOd"], "all", (1, -1)),
    "T1": (PPP, ["OOd", "OdO"], "p<q", (1, 1, 1)),
    "T2_3": (PPH3, ["OOd", "OdO"], "p<q", (1, 1, -1)),
    "T2_1": (PPH1, ["OOd", "OdO"], "all", (1, 1, -1)),
}
TIERS = {"PQG": ["P0", "P1", "Q0", "Q1", "G0", "G1"], "PQGT": list(BLOCKS)}


class Torus:
    def __init__(self, lx, ly, n, tp, u=8):
        self.lx, self.ly, self.n, self.m = lx, ly, n, lx * ly
        self.tp, self.u = Fraction(tp), Fraction(u)
        m = self.m
        kx, ky = np.divmod(np.arange(m), ly)
        self.kx, self.ky = kx, ky
        cx, cy = [TWO_COS[lx][i] for i in kx], [TWO_COS[ly][i] for i in ky]
        self.eps = [Fraction(-(a + b)) - self.tp * a * b for a, b in zip(cx, cy)]
        idx = lambda x, y: (x % lx) * ly + y % ly
        self.add = idx(kx[:, None] + kx, ky[:, None] + ky)
        self.neg = idx(-kx, -ky)
        group = [idx(a * kx, b * ky) for a in (1, -1) for b in (1, -1)]
        if lx == ly:
            group += [g[idx(ky, kx)] for g in group]
        self.group = group
        self.pairs = n * (n - 1) // 2
        self.k_reps, self.k_size = [], {}
        for k in range(m):
            images = {int(g[k]) for g in group}
            if k == min(images):
                self.k_reps.append(k)
                self.k_size[k] = len(images)

    @cached_property
    def orbit(self):
        """orbit number of F(p,q;r,s) as an array over (p,q,r), s = p+q-r."""
        m, add, neg = self.m, self.add, self.neg
        p, q, r = np.meshgrid(*[np.arange(m)] * 3, indexing="ij")
        p, q, r = p.ravel(), q.ravel(), r.ravel()
        s = add[add[p, q], neg[r]]
        code = lambda a, b, c: (a * m + b) * m + c
        best = code(p, q, r)
        for g in self.group:
            P, Q, R, S = g[p], g[q], g[r], g[s]
            for a, b, c in ((P, Q, R), (R, S, P), (Q, P, S), (S, R, Q)):
                best = np.minimum(best, code(a, b, c))
        return np.unique(best, return_inverse=True)[1].reshape(m, m, m)

    @cached_property
    def size(self):
        return int(self.orbit.max()) + 1

    @cached_property
    def rho_map(self):
        """(N-1) <n_{k,spin}> = rho_map[k] . F"""
        out = np.zeros((self.m, self.size), dtype=np.int64)
        for k in range(self.m):
            for q in range(self.m):
                out[k, self.orbit[k, q, k]] += 2
                out[k, self.orbit[k, q, q]] -= 1
        return out

    @cached_property
    def trace(self):
        """trace . F = N(N-1), the expectation value of the number of ordered pairs"""
        return 2 * self.rho_map.sum(0)

    @cached_property
    def energy(self):
        """energy . F = <H>, exact fractions"""
        out = [self.u / self.m * int(c) for c in np.bincount(self.orbit.ravel(), minlength=self.size)]
        for k in range(self.m):
            for o in np.flatnonzero(self.rho_map[k]):
                out[o] += 2 * self.eps[k] * int(self.rho_map[k, o]) / (self.n - 1)
        return out

    def labels(self, name, big_k):
        """momentum labels of the operators of one block, one row per operator"""
        _, _, index_set, signs = BLOCKS[name]
        m, add, neg = self.m, self.add, self.neg
        if len(signs) == 2:
            p = np.arange(m)
            q = add[big_k, neg[p]] if signs[1] == 1 else add[p, neg[big_k]]
            lab = np.stack([p, q])
        else:
            p, q = [x.ravel() for x in np.meshgrid(np.arange(m), np.arange(m), indexing="ij")]
            rest = add[big_k, neg[add[p, q]]]
            lab = np.stack([p, q, rest if signs[2] == 1 else neg[rest]])
        if index_set == "p<q":
            lab = lab[:, lab[0] < lab[1]]
        if index_set == "p<=q":
            lab = lab[:, lab[0] <= lab[1]]
        return lab

    def block(self, name, big_k):
        """Constraint matrix M(F) = sum_o F_o M_o, scaled to integers.

        Returns (n, scale, S): S is a sparse integer matrix of shape (n*n, orbits) with
        scale * M(F)_{ij} = (S F)_{i n + j} for every F with trace . F = N(N-1).
        """
        op, orders, _, _ = BLOCKS[name]
        lab = self.labels(name, big_k)
        n = lab.shape[1]
        pieces = [(op, op, orders, lab, lab, 0, 0)]
        size = n
        if name == "T2_1":
            one = np.array([[big_k]])
            pieces += [(op, ONE, ["OOd"], lab, one, 0, n), (ONE, op, ["OOd"], one, lab, n, 0),
                       (ONE, ONE, ["OOd"], one, one, n, n)]
            size = n + 1
        scale = self.n * (self.n - 1)
        rows, cols, vals = [], [], []
        for left, right, order, li, lj, oi, oj in pieces:
            for (deltas, cre, ann), coef in expand(left, right, order).items():
                value = {l: li[a][:, None] for a, l in enumerate("pqr"[:len(li)])}
                value |= {l + "'": lj[a][None, :] for a, l in enumerate("pqr"[:len(lj)])}
                mask = np.ones((li.shape[1], lj.shape[1]), dtype=bool)
                for a, b in deltas:
                    mask &= value[a] == value[b]
                i, j = np.nonzero(mask)
                at = lambda l: np.broadcast_to(value[l], mask.shape)[i, j]
                flat = (i + oi) * size + j + oj
                if len(cre) == 3:
                    raise ValueError("three-particle terms do not cancel")
                if len(cre) == 0:
                    lin = [(flat, self.trace, coef)]
                elif len(cre) == 1:
                    assert cre[0][0] == ann[0][0] and (at(cre[0][1]) == at(ann[0][1])).all()
                    lin = [(flat[at(cre[0][1]) == k], self.rho_map[k], coef * self.n) for k in range(self.m)]
                else:
                    x, y, w, z = at(cre[0][1]), at(cre[1][1]), at(ann[0][1]), at(ann[1][1])
                    assert [c[0] for c in cre] == [c[0] for c in ann]
                    # a+_x a+_y a_w a_z in the sorted order: equal to -a+_x a+_y a_z a_w
                    rows.append(flat), cols.append(self.orbit[x, y, w])
                    vals.append(np.full(len(flat), -coef * scale))
                    if cre[0][0] == cre[1][0]:
                        rows.append(flat), cols.append(self.orbit[x, y, z])
                        vals.append(np.full(len(flat), coef * scale))
                    lin = []
                for f, vec, c in lin:
                    nz = np.flatnonzero(vec)
                    rows.append(np.repeat(f, len(nz))), cols.append(np.tile(nz, len(f)))
                    vals.append(np.tile(vec[nz] * c, len(f)))
        s = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(size * size, self.size), dtype=np.int64).tocsr()
        s.eliminate_zeros()
        return size, scale, s

    def pair_weight(self, name, big_k):
        """w with sum_K sum_i w_i P0_ii + 3 P1_ii = N(N-1)/2 (P0 operators are not normalised)"""
        lab = self.labels(name, big_k)
        if name == "P0":
            return [Fraction(1, 4) if a == b else Fraction(1, 2) for a, b in lab.T]
        return [Fraction(3)] * lab.shape[1]

    def mixed_state(self):
        """F of the state with equal weight on all N-electron configurations"""
        sites = 2 * self.m
        nu = Fraction(self.n * (self.n - 1), sites * (sites - 1))
        out = [Fraction(0)] * self.size
        for p in range(self.m):
            for q in range(self.m):
                out[self.orbit[p, q, p]] = nu
        return out


def common_denominator(values):
    return lcm(*[Fraction(v).denominator for v in values])
