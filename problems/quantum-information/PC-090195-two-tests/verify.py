"""Finite checks for PC-90195. Standard library, Python >=3.10, assertions on.

Rows of binary matrices and coefficients of binary polynomials use low-bit-first
integers. All finite tests use independent linear algebra and cannot certify an
asymptotic family. Run python3 -IBS verify.py on a remote CPU.
"""
from itertools import combinations, product
from math import prod


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def xor(terms):
    result = 0
    for term in terms:
        result ^= term
    return result


def multiply(a, b):
    return [xor(b[i] for i in bits(row)) for row in a]


def transpose(a, n):
    tr = [0] * n
    for j, row in enumerate(a):
        for i in bits(row):
            tr[i] |= 1 << j
    return tr


def reduced(x, basis):
    while x and x.bit_length() - 1 in basis:
        x ^= basis[x.bit_length() - 1]
    return x


def span(rows):
    basis = {}
    for row in rows:
        r = reduced(row, basis)
        if r:
            basis[r.bit_length() - 1] = r
    return basis


def kernel(rows, n):
    basis = span(rows)
    pivots = sorted(basis.items())
    for j in range(n):
        if j not in basis:
            z = 1 << j
            for p, row in pivots:
                z |= ((row & z).bit_count() % 2) << p
            yield z


def poly_product(a, b):
    return xor(b << i for i in bits(a))


def coprime_away_from_zero(a, b):
    a //= a & -a
    b //= b & -b
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a == 1


def characteristic(a):
    """Principal recursion using (xI+B)^(-1) as a series in x^(-1)."""
    result = 1
    for i, r in enumerate(a):
        # Border the leading i x i matrix B with column v and row w.
        w = r & ((1 << i) - 1)
        v = sum(((a[j] >> i) & 1) << j for j in range(i))
        old = result
        result = (old << 1) ^ (old if r >> i & 1 else 0)
        for power in range(i):
            if (w & v).bit_count() & 1:
                result ^= old >> (power + 1)
            v = sum(((a[j] & v).bit_count() % 2) << j for j in range(i))
    return result


def multiplier(k, f):
    c = [(1 << (i + 1)) if i + 1 < k else 0 for i in range(k)]
    for length in range(1, k + 1):
        if f >> (k - length) & 1:
            c[k // 2 + (length - 1) // 2] ^= 1 << (k // 2 - length // 2)
    ct = transpose(c, k)
    d = [c[i] | ct[i] << k for i in range(k)] + [x << k for x in ct]
    u = [1 << i for i in range(k)] + [(1 << i) | (1 << (i + k)) for i in range(k)]
    r = multiply(u, multiply(d, u))
    assert transpose(r, 2 * k) == r
    assert max(x.bit_count() for x in r) <= 24
    assert characteristic(c) == f
    assert characteristic(r) == poly_product(f, f)
    assert (len(span(r)) == 2 * k) == bool(f & 1)
    return r


def check_multipliers():
    counts = {}
    for k in (2, 4, 6, 8):
        for f in range(1 << k, 2 << k):
            multiplier(k, f)
        counts[k] = 1 << k
    print("All monic binary polynomials by degree:", counts)


def gram_invertible(h, n):
    return len(span(multiply(h, transpose(h, n)))) == len(h)


def weighted(h, n):
    """Find a working labeling of an incidence pattern by F4*."""
    blocks = ((1, 2), (2, 3), (3, 1))
    edges = [(i, j) for i, row in enumerate(h) for j in bits(row)]
    for labels in product(blocks, repeat=len(edges)):
        rows = [0] * (2 * len(h))
        for (i, j), block in zip(edges, labels):
            for k, value in enumerate(block):
                rows[2 * i + k] |= value << (2 * j)
        if gram_invertible(rows, 2 * n):
            return rows
    raise AssertionError("labeling failed")


def check_weights():
    count = initially_singular = 0
    for n in (2, 3, 4):
        for a, b in product(range(1, 1 << n), repeat=2):
            if (a | b).bit_count() < 2:
                continue
            count += 1
            initially_singular += not gram_invertible([a, b], n)
            h = weighted([a, b], n)
            assert gram_invertible(h, 2 * n)
    print("Matched supports, initially singular Grams:", count, initially_singular)


def adjacency(h, n):
    return [x << n for x in transpose(h, n)] + list(h), n


def kron(a, b):
    return [sum(y << (j * len(b)) for j in bits(x)) for x in a for y in b]


def cartesian(a, b):
    x, nx = a
    y, ny = b
    sites = sorted(product(range(len(x)), range(len(y))),
                   key=lambda z: (z[0] >= nx) ^ (z[1] >= ny))
    labels = {v: 1 << j for j, v in enumerate(sites)}
    n = nx * ny + (len(x) - nx) * (len(y) - ny)
    rows = [sum(labels[i, q] for i in bits(x[p])) ^ sum(labels[p, j] for j in bits(y[q]))
            for p, q in sites]
    return rows, n


def xyz(axes):
    """Rebuild physical qubits and the three direction incidences."""
    ranges = [range(len(a)) for a, _ in axes]
    physical = {}
    checks = []
    for site in product(*ranges):
        if sum(i >= n for i, (_, n) in zip(site, axes)) % 2:
            checks.append(site)
        else:
            physical[site] = 1 << len(physical)
    directions = []
    for axis, (a, _) in enumerate(axes):
        directions.append([sum(physical[v[:axis] + (i,) + v[axis + 1:]]
                               for i in bits(a[v[axis]])) for v in checks])
    x, y, z = directions
    p = [a ^ b for a, b in zip(x, z)]
    q = [a ^ b for a, b in zip(y, z)]
    return physical, p, q


def tests_complete(axes):
    coords, p, q = xyz(axes)
    n = len(coords)
    constraints = [x | y << n for x, y in zip(p, q)]
    constraints.extend(kernel(q, n))
    constraints.extend(x << n for x in kernel(p, n))
    dimension = 2 * n - len(span(constraints))
    stabilizers = span(y | x << n for x, y in zip(p, q))
    assert dimension >= len(stabilizers)
    return dimension == len(stabilizers)


def check_tests():
    graphs = [adjacency(h, n) for n, m in product((1, 2), repeat=2)
              for h in product(range(1 << n), repeat=m)]
    polys = [characteristic(a) for a, _ in graphs]
    split = [len(span(a)) == len(span(multiply(a, a))) for a, _ in graphs]
    counts = {}
    for i, j, k in product(range(len(graphs)), repeat=3):
        disjoint = coprime_away_from_zero(polys[i], polys[k])
        ok = tests_complete((graphs[i], graphs[j], graphs[k]))
        key = (disjoint, split[k])
        count, failures = counts.get(key, (0, 0))
        counts[key] = count + 1, failures + int(not ok)
    assert counts[True, True][1] == 0
    assert counts[True, False][1] > 0
    print("Two-test lemma (disjoint, split) -> (triples, failures):", counts)
    a = adjacency([1], 1)
    failures = 0
    for h in product(range(8), repeat=3):
        if len(span(h)) != 3:
            continue
        e = adjacency(h, 3)
        if not tests_complete([a, a, e]):
            assert not coprime_away_from_zero(characteristic(a[0]), characteristic(e[0]))
            failures += 1
    assert failures > 0
    print("Failures without spectral separation, A1=A2 from [1], H3 invertible 3x3:", failures)


def check_distance():
    # Hamming check, every pair of vertices can be peeled.
    h = [sum(((j + 1) >> bit & 1) << j for j in range(7)) for bit in range(3)]
    a, n = adjacency(h, 7)
    for i, j in combinations(range(len(a)), 2):
        assert (a[i] ^ a[j]) & ~((1 << i) | (1 << j))
    checked = 0
    for n3, m3 in product((1, 2), repeat=2):
        for h3 in product(range(1 << n3), repeat=m3):
            coords, p, q = xyz(((a, n), (a, n), adjacency(h3, n3)))
            size = len(coords)
            stabilizers = span(y | x << size for x, y in zip(p, q))
            # A zero syndrome single or pair is detected by equal syndromes.
            seen = {0: 0}
            for i, (x, y) in enumerate(zip(transpose(p, size), transpose(q, size))):
                for syn, value in ((x, 1), (y, 1 << size), (x ^ y, 1 | 1 << size)):
                    error = value << i
                    assert not reduced(error ^ seen.setdefault(syn, error), stabilizers)
                    checked += 1
    print("Single-Pauli syndromes compared for weights 1 and 2:", checked)


def check_product():
    # First two base graphs have spectrum {0,1}. Weighted rectangular graphs
    # have nonzero eigenvalues of order 3. Repeated eigenvalues in R are OK.
    a = adjacency([7], 3)
    h = weighted([3], 2)
    g = adjacency(h, 4)
    r = multiplier(2, 0b101)
    b = kron(g[0], r), 4 * len(r)
    assert coprime_away_from_zero(characteristic(a[0]), characteristic(b[0]))
    axes = a, cartesian(a, b), b
    coords, p, q = xyz(axes)
    n = len(coords)
    stabilizers = span(y | x << n for x, y in zip(p, q))
    k = prod(2 * bits_count - len(matrix) for matrix, bits_count in axes)
    assert n - len(stabilizers) == k == n - len(p)
    c = next(kernel([7], 3))
    t = next(kernel(h, 4))
    u = sum(1 << (i * len(r)) for i in bits(t))
    v = sum(u << (i * b[1]) for i in bits(c))
    witness = sum(coords[0, i, j] for i in bits(v) for j in bits(u))
    assert all((x & witness).bit_count() % 2 == 0 for x in q)
    assert reduced(witness << n, stabilizers)
    print("Integrated example N, K, witness weight:", n, k, witness.bit_count())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_multipliers()
    check_weights()
    check_tests()
    check_distance()
    check_product()
