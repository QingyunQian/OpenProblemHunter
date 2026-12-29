"""Small exact diagnostics for the lifted construction. Requires verify.py."""
from itertools import combinations, product
from random import Random
from verify import (adjacency, bits, characteristic, coprime_away_from_zero,
                    gram_invertible, kernel, poly_product, reduced, span, xyz)


def incidence_graph(labels, lift):
    """K_4,4 with one local all-ones check per vertex, then a Walsh 2-lift."""
    sheets = 2 if lift else 1
    edges = []
    matrix = [0] * (16 * sheets)
    blocks = ((1, 2), (2, 3), (3, 1))
    for i, j in product(range(4), repeat=2):
        sign = ((i & j).bit_count() & 1) if lift else 0
        for s in range(sheets):
            pair = (i * sheets + s, (j + 4) * sheets + (s ^ sign))
            for endpoint, v in enumerate(pair):
                block = blocks[labels[2 * (4 * i + j) + endpoint]]
                for row in range(2):
                    matrix[2 * v + row] |= block[row] << (2 * len(edges))
            edges.append(pair)
    return edges, matrix


def check_lift():
    # Orthogonality of the sign matrix gives new singular values exactly two.
    signs = [[(-1) ** ((i & j).bit_count()) for j in range(4)] for i in range(4)]
    for i, j in product(range(4), repeat=2):
        assert sum(a * b for a, b in zip(signs[i], signs[j])) == 4 * (i == j)
    assert not gram_invertible(incidence_graph([0] * 32, False)[1], 32)
    rng = Random(90195)
    for _ in range(100):
        labels = [rng.randrange(3) for _ in range(32)]
        _, base = incidence_graph(labels, False)
        if gram_invertible(base, 32):
            break
    else:
        raise AssertionError("No valid base")
    edges, lifted = incidence_graph(labels, True)
    assert gram_invertible(lifted, 64)
    a, _ = adjacency(base, 32)
    b, _ = adjacency(lifted, 64)
    f = characteristic(a)
    assert characteristic(b) == poly_product(f, f)
    print("Walsh lift, Gram ranks, adjacency orders:", len(base), len(lifted), len(a), len(b))
    return edges, b


def check_recovery(edges, a):
    """Support-only peeling and independent polynomial left-inverse rank test."""
    n = len(edges)
    v = len(a) // 2 - n
    incident = [{e for e, pair in enumerate(edges) if x in pair} for x in range(v)]

    def rounds(support):
        f = {e for e in support if e < n}
        u = {x - n for x in support if x >= n}
        for r in range(1, 6):
            old = len(f) + len(u)
            # The row code has distance 4, the local kernel distance 2.
            recover = {x for x in u if any(all(y == x or y not in u for y in edges[e])
                                          for e in incident[x] - f)}
            u -= recover
            cleared = set()
            for x in range(v):
                if x not in u and len(incident[x] & f) == 1:
                    cleared.update(incident[x])
            f -= cleared
            if not f and not u:
                return r
            if len(f) + len(u) == old:
                return None
        raise AssertionError("too many rounds")

    def rank_test(support, h):
        # Rows of (A+tI) restricted to the 2*|support| input coordinates,
        # shifted by all powers 0..h-1. Test inclusion of every constant unit.
        cols = [2 * x + offset for x in support for offset in (0, 1)]
        size = len(cols)
        rows = {}
        for i, col in enumerate(cols):
            for j in bits(a[col]):
                rows[j] = rows.get(j, 0) | (1 << i)
            rows[col] = rows.get(col, 0) | (1 << (i + size))
        basis = span(row << (size * p) for row in rows.values() for p in range(h))
        return all(not reduced(1 << i, basis) for i in range(size))

    counts = {}
    for w in (1, 2, 3):
        for support in combinations(range(n + v), w):
            r = rounds(support)
            assert r is not None
            assert rank_test(support, 2 * r)
            counts[r] = counts.get(r, 0) + 1
    print("Supports of 1 to 3 symbols with polynomial recovery, by rounds:", counts)


def min_weight(rows, n, allowed=lambda z: True):
    basis = list(kernel(rows, n))
    assert len(basis) <= 20
    best, value = n + 1, 0
    for i in range(1, 1 << len(basis)):
        # Consecutive Gray-code labels differ at the trailing-set-bit index.
        value ^= basis[(i & -i).bit_length() - 1]
        if value.bit_count() < best and allowed(value):
            best = value.bit_count()
    assert best <= n
    return best


def check_pure():
    # Select a triple of rectangular matrices with separated nonzero spectra.
    checks = [([7], 3), ([9, 14], 4)]
    spectra = [characteristic(adjacency(h, n)[0]) for h, n in checks]
    assert coprime_away_from_zero(*spectra)
    for h in combinations(range(1, 16), 3):
        if h[0] | h[1] | h[2] != 15 or not gram_invertible(h, 4):
            continue
        f = characteristic(adjacency(h, 4)[0])
        if all(coprime_away_from_zero(f, g) for g in spectra):
            checks.append((h, 4))
            break
    assert len(checks) == 3
    coords, p, q = xyz([adjacency(h, n) for h, n in checks])
    n = len(coords)
    stab = span(y | x << n for x, y in zip(p, q))
    classical = [min_weight(h, m) for h, m in checks]
    actual = []
    for test, factor in ((q, 1 << n), (p, 1), ([x ^ y for x, y in zip(p, q)], 1 | 1 << n)):
        actual.append(min_weight(test, n, lambda z: bool(reduced(z * factor, stab))))
    x, y, z = classical
    assert actual == [y * z, x * z, x * y]
    print("Binary check rows as bit masks and bit counts:", checks)
    print("N, K, classical distances, exact pure distances:", n, n - len(stab), classical, actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_recovery(*check_lift())
    check_pure()
