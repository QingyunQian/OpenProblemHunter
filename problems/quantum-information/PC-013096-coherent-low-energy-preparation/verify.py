"""Integer path counts and exact signed power filters on a noncommuting instance."""
from itertools import product
from fractions import Fraction as Q
from math import prod


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def power(a, n):
    out = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        out = mul(out, a)
    return out


def gauge(a, signs):
    return [[x*signs[i]*signs[j] for j, x in enumerate(row)] for i, row in enumerate(a)]


def normsq(a):
    return sum(x*x for row in a for x in row)


def step(a):
    return [[abs(x) for x in row] for row in a]


def check(a):
    j = step(a)
    # Compute positive and negative path totals by direct enumeration.
    bins = [[[0, 0] for _ in range(4)] for _ in range(4)]
    for path in product(range(4), repeat=5):
        w = prod(a[x][y] for x, y in zip(path, path[1:]))
        bins[path[0]][path[-1]][int(w < 0)] += abs(w)
    signed = [[x-y for x, y in row] for row in bins]
    unsigned = [[x+y for x, y in row] for row in bins]
    assert signed == power(a, 4) and unsigned == power(j, 4)
    # Two paths with common endpoints and prefix constraints.
    weights = {f"{u:02b}{v:02b}": unsigned[u][v]**2 for u, v in product(range(4), repeat=2)}
    for w, weight in weights.items():
        p = Q(1)
        for l in range(4):
            parent = sum(x for word, x in weights.items() if word.startswith(w[:l]))
            child = sum(x for word, x in weights.items() if word.startswith(w[:l+1]))
            p *= Q(child, parent)
        assert p == Q(weight, normsq(unsigned))
    return Q(normsq(signed), normsq(unsigned))


if __name__ == "__main__":
    # The shift is 8, and H = 8I-G is a weighted graph Laplacian with E0=0.
    g = [[5, 2, 1, 0], [2, 5, 0, 1], [1, 0, 4, 3], [0, 1, 3, 4]]
    for signs in product((-1, 1), repeat=4):
        a = gauge(g, signs)
        assert check(a) == 1
        m = power(a, 128)
        energy = 8 - Q(sum(x*y for row, col in zip(m, mul(a, m))
                           for x, y in zip(row, col)), normsq(m))
        assert 0 <= energy < Q(1, 100)
    g[0][1] *= -1
    g[1][0] *= -1
    assert 0 < check(g) < 1
    print("PASS 16 sign gauges, signed and unsigned path sums, prefix ratios, one frustrated cycle")
