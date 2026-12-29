"""Direct enumeration of the entropy identity on two copies of small blocks."""
from collections import defaultdict
from itertools import product
from math import log, log2, prod, sqrt


def add(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def bracket(e, g):
    return sum(bool(a and b and a != b) for a, b in zip(e, g)) % 2


def entropy(d):
    return -sum(v*log2(v) for v in d.values() if v)


def law(rows, P):
    n = len(rows[0])
    assert all(not bracket(a, b) for a in rows for b in rows)
    span = [(0,)*n]
    for g in rows:
        span += [add(s, g) for s in span]
    assert len(set(span)) == 2**len(rows)
    joint, coset, synd = (defaultdict(float) for _ in range(3))
    for e in product(range(4), repeat=n):
        p = prod(P[j] for j in e)
        y = tuple(bracket(e, g) for g in rows)
        a = min(add(e, s) for s in span)
        joint[a, e[0] & 1] += p
        coset[a] += p
        synd[y] += p
    h = -n*sum(v*log2(v) for v in P)
    gain = h-entropy(coset)-len(rows)+entropy(synd)
    return gain, joint, coset, synd


def run(name, rows, p):
    # The deleted coordinate is paired with a Z on the first site.
    assert tuple(r[0] & 1 for r in rows) == (1,) + (0,)*(len(rows)-1)
    g, post, cosets, y = law(rows, p)
    zeros = (0,)*len(rows[0])
    t = [rows[0]*2] + [pair for r in rows[1:] for pair in (r+zeros, zeros+r)]
    gt = law(t, p)[0]
    orient, quotient = defaultdict(float), defaultdict(float)
    q = sum((post[c, 0]-post[c, 1])**2/w for c, w in cosets.items())
    b = sum(sqrt(w*y[(1-a[0],)+a[1:]]) for a, w in y.items())
    for (a, i), s in post.items():
        for (c, j), v in post.items():
            orient[a, c, i ^ j] += s*v
    for a, s in y.items():
        for c, v in y.items():
            quotient[a[1:], c[1:], a[0] ^ c[0]] += s*v
    h1 = entropy(orient)-2*entropy(cosets)
    h2 = 2*entropy(y)-entropy(quotient)
    assert abs(gt-2*g-(1-h1-h2)) < 1e-10
    assert 1-h1 >= q*q/(2*log(2)) - 1e-10
    assert h2 <= b*b+1e-10
    print(name, 'two-copy identity and bounds passed')


if __name__ == '__main__':
    assert __debug__
    for p in [(.82, .06, .06, .06), (.76, .11, .08, .05)]:
        print(p)
        run('XX', [(1, 1)], p)
        run('XXX', [(1, 1, 1)], p)
        run('GHZ', [(1, 1, 1), (2, 2, 0), (0, 2, 2)], p)
        run('mixed', [(1, 3, 2), (0, 1, 3)], p)
