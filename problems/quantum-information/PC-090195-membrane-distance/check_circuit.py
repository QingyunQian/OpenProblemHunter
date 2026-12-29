"""Finite binary algebra checks for circuit.md. Python 3.10+, no dependencies.

Rows are integer bitsets. Toy sizes deliberately do not model the
asymptotic expansion constants used in the proof.
"""

from itertools import combinations, product
from random import Random


def xor(values):
    v = 0
    for a in values:
        v ^= a
    return v


def indices(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def combine(row, mat):
    return xor(mat[j] for j in indices(row))


def apply(mat, x):
    return sum(((x & row).bit_count() & 1) << i for i, row in enumerate(mat))


def tr(mat, n):
    result = [0] * n
    for j, row in enumerate(mat):
        for i in indices(row):
            result[i] |= 1 << j
    return result


def identity(n):
    return [1 << j for j in range(n)]


def mult(a, b):
    return [combine(x, b) for x in a]


def plus(a, b):
    assert len(a) == len(b)
    return [x ^ y for x, y in zip(a, b)]


def power(a, t):
    y = identity(len(a))
    while t:
        if t & 1:
            y = mult(y, a)
        a = mult(a, a)
        t >>= 1
    return y


def rank(mat):
    piv = {}
    for r in mat:
        while r:
            j = r.bit_length() - 1
            if j not in piv:
                piv[j] = r
                break
            r ^= piv[j]
    return len(piv)


def diag(a, width, b):
    return a + [x << width for x in b]


def split(a, width, b):
    return [x | (y << width) for x, y in zip(a, b)]


def unipotent(size):
    i = identity(size)
    return i + [x | (x << size) for x in i]


def binary(field):
    blocks = [(0, 0), (1, 2), (2, 3), (3, 1)]
    return [sum(blocks[a][i] << (2*j) for j, a in enumerate(row))
            for row in field for i in range(2)]


def fprod(x, y):
    # Polynomial-basis multiplication modulo X^2 + X + 1.
    a = ((y & 1) * x) ^ ((y >> 1) * (x << 1))
    return a ^ (7 if a & 4 else 0)


def dot(row, values):
    return xor(fprod(a, b) for a, b in zip(row, values))


def pack(values):
    return sum(a << (2*i) for i, a in enumerate(values))


def next_power(t):
    return 1 << (t - 1).bit_length()


def make(p, lower):
    r, k = 2 * len(lower), 2 * len(p[0])
    b = k + 2*r
    u = unipotent(r)
    p2 = binary(p)
    l2 = binary(lower)
    m = plus(identity(r), l2)
    h0 = split(p2, k, m) + [x << (k+r) for x in identity(r)]
    h = mult(mult(u, h0), diag(identity(k), k, u))
    ht = tr(h, b)
    c = [a << b for a in ht] + h
    # Evaluate both sides of (4) directly.
    gram = mult(h, ht)
    ut = tr(u, 2*r)
    b0 = plus(mult(p2, tr(p2, k)), mult(m, tr(m, r)))
    mt = tr(m, r)
    conjugated = mt + split(plus(b0, mt), r, m)
    assert mult(mult(ut, gram), ut) == conjugated
    assert rank(gram) == 2*r
    assert rank(c) == 4*r
    # The nilpotence index of a strictly lower triangular matrix is at
    # most the number of gate symbols. Find its actual value in this test.
    index = 1
    tmp = l2
    while any(tmp):
        tmp = mult(tmp, l2)
        index += 1
    assert index <= r//2
    big = next_power(4*index)
    proj = plus(identity(len(c)), power(c, big))
    assert not any(mult(c, proj)) and not any(mult(proj, c))
    assert mult(proj, proj) == proj and rank(proj) == k
    # Independent GF(4) generation of all kernel words.
    distance = len(c)
    smallest = None
    for msg in product(range(4), repeat=k//2):
        w = []
        for row, inputs in zip(lower, p):
            w.append(dot(inputs, msg) ^ dot(row[:len(w)], w))
        z = pack([*msg, *w, *w])
        assert apply(h, z) == 0 and apply(c, z) == 0
        assert apply(proj, z) == z
        if z and z.bit_count() < distance:
            distance = z.bit_count()
            smallest = z
    assert smallest
    return c, big, distance, smallest


def observability(c, h, tmask):
    n = len(c)
    mat = identity(n)
    observations = []
    for i in range(h+2):
        if i == h:
            target = plus(mat, identity(n))
        observations.extend(x for j, x in enumerate(mat) if not tmask >> j & 1)
        mat = mult(mat, c)
    base = rank(observations)
    return base == rank(observations + target), n-base


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for a, b in product(range(4), repeat=2):
        assert apply(binary([[a]]), b) == fprod(a, b)
    print("Binary field multiplication pairs", 16)
    rng = Random(90195)
    runs = inputs = checks = nontrivial = negative = 0
    # Exhaust every P,L with one input, two gates, and arbitrary
    # coefficient on the one possible strictly lower entry.
    for a, b, f in product(range(4), repeat=3):
        c, h, distance, bad = make([[a], [b]], [[0, 0], [f, 0]])
        runs += 1
        inputs += 4
        for weight in range(min(3, distance)):
            for supp in combinations(range(len(c)), weight):
                ok, dim = observability(c, h, sum(1 << j for j in supp))
                assert ok
                checks += 1
                nontrivial += dim > 0
        ok, dim = observability(c, h, bad)
        assert not ok and dim > 0  # Contains an actual kernel word.
        negative += 1
    print("All two-gate one-input circuits", runs)
    print("Global observability tests on small erased sets", checks)
    print("Cases with a nonzero invisible orbit", nontrivial)
    print("Rejected sets containing a kernel support", negative)
    fast = effective = 0
    for trial in range(110):
        n = rng.randrange(1, 5)
        s = rng.randrange(3, 13)
        p = [[rng.randrange(4) for _ in range(n)] for _ in range(s)]
        lower = [[rng.randrange(4) if j < i else 0 for j in range(s)]
                 for i in range(s)]
        c, h, distance, bad = make(p, lower)
        inputs += 4**n
        runs += 1
        # Scan a local observed example, permitting an orbit to stay on
        # its erased coordinates. Search for the first admissible h.
        # The final gate has no successor in L. Its duplicated check
        # vector is a 1-eigenvector of the Gram matrix by (4). Probe its
        # two-cycle as well as generic individual coordinate orbits.
        last_pair = (1 << (len(c)-1)) | (1 << (len(c)-1-2*s))
        assert apply(c, apply(c, last_pair)) == last_pair
        for init in (1, 1 << (len(c)-1), 1 << rng.randrange(len(c)), last_pair):
            support = 0
            x = init
            for _ in range(h+2):
                support |= x
                x = apply(c, x)
            if support.bit_count() >= distance:
                continue
            l = 1
            while True:
                ok, dim = observability(c, l, support)
                if ok:
                    break
                l *= 2
                assert l <= h
            assert dim > 0
            fast += l < h
            effective += 1
    print("Seeded local tests with nonzero erased orbit", effective)
    print("Strictly shorter local heights found", fast)
    assert fast and effective
    print("Total Gram and projection tests", runs)
    print("Direct GF(4) kernel words including zero", inputs)
    print("PASS")


if __name__ == "__main__":
    main()
