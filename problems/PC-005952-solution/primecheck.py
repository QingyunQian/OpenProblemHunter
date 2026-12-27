"""Independent finite checks of the arithmetic in PC-5952, Python 3.9+.

These are synthetic labeled matrices, not counts of Floer trajectories.
Here A has two generators. "relations" is a list of integer pairs.
"""
from fractions import Fraction
from itertools import combinations, product


def diff(x, y):
    return (x[0] - y[0], x[1] - y[1])


def mult(f, g):
    h = {}
    for (a, b), c in f.items():
        for (u, v), d in g.items():
            h[a+u, b+v] = h.get((a+u, b+v), 0) + c*d
    return h


def minors(a, b, c, d):
    # Columns D=(a,b), e=(c,d).
    det = mult(a, d)
    for key, z in mult(b, c).items():
        det[key] = det.get(key, 0) - z
    return [[{}, a, b], [{}, a, b, c, d], [det]]


def partitions(items):
    if not items:
        yield []
        return
    x = items[0]
    for parts in partitions(items[1:]):
        yield [[x]] + parts
        for i in range(len(parts)):
            yield parts[:i] + [parts[i]+[x]] + parts[i+1:]


def rk(rows, p):
    v = next((r for r in rows if r[0] % p or r[1] % p), None)
    return 0 if v is None else 1 + int(any(
        (r[0]*v[1]-r[1]*v[0]) % p for r in rows))


def count(forms, excluded, p):
    # Inclusion-exclusion. Count extensions to both ambient coordinates.
    return sum((-1)**len(c) * p**(2-rk(forms + list(c), p))
               for k in range(len(excluded)+1)
               for c in combinations(excluded, k))


def by_blocks(M, relations, p):
    S = sorted({(0, 0)} | {x for group in M for f in group for x in f})
    total, good = 0, 0
    for B in partitions(S):
        if len(B) > p:
            continue
        K = relations + [diff(x, b[0]) for b in B for x in b[1:]]
        V = [diff(x[0], y[0]) for x, y in combinations(B, 2)]
        m = count(K, V, p)
        assert m >= 0
        if not m:
            continue
        total += m

        def survives(f):
            sums = [sum(f.get(x, 0) for x in block) for block in B]
            return len(set(sums + [0]*(p-len(B)))) > 1
        nonzero = [int(any(survives(f) for f in group)) for group in M]
        if nonzero[0] == nonzero[1] + nonzero[2]:
            good += m
    assert total == p**(2-rk(relations, p))
    return good


def rational_rank(matrix):
    a = [list(map(Fraction, row)) for row in matrix]
    r = 0
    for j in range(len(a[0])):
        ix = next((i for i in range(r, len(a)) if a[i][j]), None)
        if ix is None:
            continue
        a[r], a[ix] = a[ix], a[r]
        pivot = a[r][j]
        for i in range(r+1, len(a)):
            t = a[i][j]/pivot
            a[i] = [z-t*w for z, w in zip(a[i], a[r])]
        r += 1
    return r


def by_cyclic_action(cols, relations, p):
    # Independent method: multiplication on the augmentation ideal of Q[C_p]
    # in the basis e_j - e_0, 1 <= j < p. No cyclotomic root approximations.
    good = 0
    for u, v in product(range(p), repeat=2):
        def residue(x):
            return (u*x[0]+v*x[1]) % p
        if any(map(residue, relations)):
            continue

        def block(f):
            c = [0]*p
            for x, w in f.items():
                c[residue(x)] += w
            return [[c[(i-j) % p]-c[i] for j in range(1, p)]
                    for i in range(1, p)]
        A, B, C, D = map(block, cols)
        F, E = A+B, C+D
        if rational_rank(F) == rational_rank([x+y for x, y in zip(F, E)]):
            good += 1
    return good


if __name__ == "__main__":
    one = {(0, 0): 1}
    x = {(1, 0): 1}
    y = {(0, 1): 1}
    xm = {(1, 0): 1, (0, 0): -1}
    ym = {(0, 1): 1, (0, 0): -1}
    phi3 = {(0, 0): 1, (1, 0): 1, (2, 0): 1}
    tests = [(xm, {}, one, {}), (one, x, y, one),
             (phi3, {}, one, {}), (xm, ym, x, y),
             ({}, {}, {}, {}), ({}, {}, xm, ym)]
    cases = 0
    for R in [[], [(2, 0)], [(1, -3)], [(2, 0), (0, 3)]]:
        for p, data in product([2, 3, 5, 7], tests):
            m = by_blocks(minors(*data), R, p)
            n = by_cyclic_action(data, R, p)
            assert m == n, (R, p, data, m, n)
            cases += 1
    print("Exact comparisons passed:", cases)
