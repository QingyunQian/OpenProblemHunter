"""Exact quadratic-table test on already extracted scalar tables.

The caller has checked the finite abelian addition table (identity 0) and
the nonzero scalar table f on its r-fold power.  f is indexed by tuples.
Only exact multiplication and equality of scalars are needed.
Qingyun Qian, PC-15295.
"""
from itertools import product, combinations_with_replacement
from fractions import Fraction


def generators(add):
    """Successively close the current subgroup under one new generator."""
    subgroup = {0}
    out = []
    for a in range(len(add)):
        if a in subgroup:
            continue
        out.append(a)
        old = tuple(subgroup)
        b = a
        while b not in subgroup:
            subgroup.update(add[b][v] for v in old)
            b = add[b][a]
    return out


def obstruction(add, r, f):
    """Return a triple (x,h,k) violating (1), or None on success."""
    zero = (0,) * r
    gens = generators(add)
    dirs = [zero[:i] + (a,) + zero[i+1:] for i in range(r) for a in gens]

    def plus(x, y):
        return tuple(add[i][j] for i, j in zip(x, y))

    for h, k in combinations_with_replacement(dirs, 2):
        hk = plus(h, k)
        left, right = f[h] * f[k], f[hk] * f[zero]
        for x in product(range(len(add)), repeat=r):
            if f[plus(x, hk)] * f[x] * left != f[plus(x, h)] * f[plus(x, k)] * right:
                return x, h, k
    return None


class Phase:
    """Products of roots of unity, represented by exponents modulo m."""
    __slots__ = ('v', 'm')

    def __init__(self, v, m):
        self.v = v % m
        self.m = m

    def __mul__(self, other):
        assert self.m == other.m
        return Phase(self.v + other.v, self.m)

    def __eq__(self, other):
        return self.v == other.v and self.m == other.m


def exhaustive(add, r, m):
    """Compare with all shifts for every table taking values in mu_m."""
    pts = list(product(range(len(add)), repeat=r))
    idx = {p: i for i, p in enumerate(pts)}
    sums = [[idx[tuple(add[i][j] for i, j in zip(p, q))] for q in pts]
            for p in pts]
    indices = range(len(pts))

    def reference(a):
        for h in indices:
            step = [(a[sums[x][h]] - a[x]) % m for x in indices]
            for k in indices:
                for x in indices:
                    if (step[sums[x][k]] - step[x] - step[k] + step[0]) % m:
                        return False
        return True

    passed = total = 0
    for a in product(range(m), repeat=len(pts)):
        f = {p: Phase(v, m) for p, v in zip(pts, a)}
        expected = reference(a)
        bad = obstruction(add, r, f)
        assert (bad is None) == expected
        if bad is not None:
            x, h, k = map(idx.get, bad)
            delta = [a[sums[y][h]] - a[y] for y in indices]
            assert (delta[sums[x][k]] - delta[x] - delta[k] + delta[0]) % m
        passed += int(expected)
        total += 1
    return total, passed


def cyclic(n):
    return [[(a + b) % n for b in range(n)] for a in range(n)]


def main():
    klein = [[a ^ b for b in range(4)] for a in range(4)]
    total = 0
    for label, add, r, m in [
        ('C1', cyclic(1), 3, 4), ('C2', cyclic(2), 3, 2),
        ('C2', cyclic(2), 3, 4), ('C3', cyclic(3), 2, 3),
        ('C4', cyclic(4), 1, 8), ('C2xC2', klein, 1, 8),
        ('C6', cyclic(6), 1, 4),
    ]:
        count, passed = exhaustive(add, r, m)
        print(label, 'arity', r, 'order', m, 'tables', count, 'quadratic', passed)
        total += count

    # An arbitrary common scalar cancels, a nonconstant modulus cannot.
    good = {(0,): Fraction(3, 5), (1,): Fraction(-3, 5)}
    assert obstruction(cyclic(2), 1, good) is None
    bad = {(0,): Fraction(3, 5), (1,): Fraction(-3, 7)}
    assert obstruction(cyclic(2), 1, bad) is not None
    assert obstruction(cyclic(2), 0, {(): Fraction(2, 3)}) is None
    print('PASS', total, 'phase tables and 3 rational tests')


if __name__ == '__main__':
    main()
