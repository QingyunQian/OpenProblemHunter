"""Exact finite algebra checks for endpoint.md. Standard-library Python 3.10+.

These are identities for tiny operators, independent of the asymptotic
expansion and probability estimates. Rows are packed binary integers.
"""
from itertools import combinations


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def xor(items):
    value = 0
    for item in items:
        value ^= item
    return value


def eye(n):
    return tuple(1 << i for i in range(n))


def add(*matrices):
    return tuple(xor(rows) for rows in zip(*matrices, strict=True))


def mul(a, b):
    return tuple(xor(b[j] for j in bits(row)) for row in a)


def vec(a, x):
    return sum(((row & x).bit_count() & 1) << i for i, row in enumerate(a))


def kron(a, b):
    return tuple(xor(y << (len(b) * i) for i in bits(x)) for x in a for y in b)


def direct_sum(blocks):
    rows = []
    for block in blocks:
        offset = len(rows)
        rows.extend(row << offset for row in block)
    return tuple(rows)


def adjacency(ports, nbits):
    left = tuple(sum(((r >> k) & 1) << (i + nbits)
                     for i, r in enumerate(ports)) for k in range(nbits))
    return left + tuple(ports)


def powers(a, length):
    p = [eye(len(a))]
    for _ in range(length):
        p.append(mul(a, p[-1]))
    return p


def annihilator(a, p):
    aa = powers(a, p.bit_length() - 1)
    return add(*(aa[i] for i in bits(p)))


def product(p, q):
    return xor(p << i for i in bits(q))


def mat_factor(target, observation):
    """Solve target = answer * observation by row elimination, or return None."""
    basis = {}

    def reduce(row, coeff):
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                break
            b, c = basis[pivot]
            row ^= b
            coeff ^= c
        return row, coeff

    for i, row in enumerate(observation):
        r, w = reduce(row, 1 << i)
        if r:
            basis[r.bit_length() - 1] = (r, w)
    answer = []
    for row in target:
        r, w = reduce(row, 0)
        if r:
            return None
        answer.append(w)
    return tuple(answer)


def inverse_terms():
    # The strip contains bit 0 and check 0 (coordinate 4).
    # Read at bit 1 to recover check 0. Read at check 0,
    # correcting for C times the recovered symbol, to recover bit 0.
    return (16, 0, 0, 0, 2, 0), (2, 0, 0, 0, 0, 0)


def check_double(a, c):
    n, k = len(a), len(c)
    f, z = eye(n), eye(k)
    identity = eye(n * n * k)
    aa = kron(kron(a, f), z)
    bb = kron(kron(f, a), z)
    cc = kron(kron(f, f), c)
    p, q = add(aa, cc), add(bb, cc)
    j0, j1 = inverse_terms()
    ja0 = kron(kron(j0, f), z)
    ja = add(ja0, kron(kron(j1, f), c))
    jb = add(kron(kron(f, j0), z), kron(kron(f, j1), c))
    strip = (1, 0, 0, 0, 16, 0)
    sa, sb = kron(kron(strip, f), z), kron(kron(f, strip), z)
    assert mul(ja, mul(p, sa)) == sa and mul(jb, mul(q, sb)) == sb
    assert mul(ja0, mul(p, sa)) != sa  # omitting the C correction fails
    assert mul(ja, jb) == mul(jb, ja)
    ra, rb = add(identity, mul(ja, p)), add(identity, mul(jb, q))
    ta, tb = add(identity, mul(p, ja)), add(identity, mul(q, jb))
    fu, fv, fw = mul(tb, ra), mul(ta, rb), mul(ra, rb)
    for op in (fu, fv, fw):
        assert mul(op, op) == op
        assert mul(op, cc) == mul(cc, op)
    assert mul(fu, q) == mul(q, fw) and mul(fv, p) == mul(p, fw)
    assert mul(p, fu) == mul(mul(ta, tb), p)
    assert mul(q, fv) == mul(mul(ta, tb), q)
    assert not any(mul(ja, mul(p, fu))) and not any(mul(jb, mul(q, fv)))
    assert not any(mul(fu, sa)) and not any(mul(fv, sb))
    assert any(mul(tb, sa))  # using just the B projection is insufficient
    print("Double projections: operator identities on", len(identity), "coordinates")
    print("Negative controls: omitted C correction and single projection both fail")


def check_coefficient_identities(a, c, ell, mask, maps):
    """Verify (8)-(10) for every input by matrix equalities on A tensor C."""
    n, m = len(a), len(c)
    ac = kron(a, eye(m))
    cc = kron(eye(n), c)
    s = add(ac, cc)
    pc = powers(c, ell + 1)
    f = kron(eye(n), add(pc[0], pc[ell]))
    coeff = []
    for i in range(ell + 2):
        mi = kron(eye(n), maps[i])
        terms = [mi]
        for k in range(i + 1, ell + 2):
            t = kron(eye(n), mul(maps[k], pc[k - 1 - i]))
            terms.append(mul(t, s))
        coeff.append(add(*terms))
    y = [None] * (ell + 3)
    y[-1] = (0,) * (n * m)
    for i in reversed(range(ell + 2)):
        y[i] = add(mul(ac, y[i + 1]), coeff[i])
    assert y[0] == f
    e = [None] + [add(y[i - 1], mul(cc, y[i])) for i in range(1, ell + 3)]
    assert e[-1] == coeff[-1]
    for i in range(2, ell + 3):
        assert mul(ac, e[i]) == add(e[i - 1], coeff[i - 2], mul(cc, coeff[i - 1]))
    assert mul(ac, e[1]) == add(mul(f, s), mul(cc, coeff[0]))
    for i in range(1, ell + 2):
        assert mul(s, y[i]) == add(e[i], coeff[i - 1])
    # Each coefficient receives only exterior data or the syndrome,
    # even when the inferred maps are dense.
    exterior = kron(eye(n), tuple(0 if mask >> i & 1 else 1 << i for i in range(m)))
    for z in coeff:
        for a_site in range(n):
            rows = slice(a_site * m, (a_site + 1) * m)
            assert mat_factor(z[rows], exterior[rows] + s[rows]) is not None
    return any(mul(cc, coeff[0]))


def check_factor(a, c):
    m = len(c)
    pc = powers(c, 9)
    masks = [sum(1 << i for i in s) for k in range(4)
             for s in combinations(range(m), k)]
    n_ok = n_bad = checks = 0
    mixed = False
    for ell in (2, 4, 8):
        by_size = set()
        for mask in masks:
            obs = tuple(0 if mask >> i & 1 else row
                        for p in pc[:ell + 2] for i, row in enumerate(p))
            f = add(pc[0], pc[ell])
            w = mat_factor(f, obs)
            if w is None:
                n_bad += 1
                continue
            n_ok += 1
            assert mul(w, obs) == f
            if mask.bit_count() in by_size:
                continue
            by_size.add(mask.bit_count())
            maps = [tuple((row >> (j * m)) & ((1 << m) - 1) & ~mask for row in w)
                    for j in range(ell + 2)]
            mixed |= check_coefficient_identities(a, c, ell, mask, maps)
            checks += 1
    assert n_bad > 0 and n_ok > 0 and mixed
    # All coordinates hidden would falsely force the kernel projection to vanish.
    assert mat_factor(add(pc[0], pc[8]), (0,) * m) is None
    print("Observation factorizations:", n_ok, "valid,", n_bad, "rejected")
    print("Equations (8)-(10):", checks, "operator tests on", len(a) * len(c), "coordinates")
    print("Negative controls: fully hidden kernel and dropped C Z_0 are detected")


def check_control_strings(a, blocks):
    c = direct_sum(blocks)
    cc = powers(c, 9)
    pi = add(cc[0], cc[8])
    assert cc[1] == cc[9] and mul(pi, pi) == pi and any(pi)
    n, m = len(a), len(c)
    b = kron(a, eye(m))
    shift = kron(eye(n), c)
    q = add(b, shift)
    # Three vectors of exact generalized heights 2, 4 and >4, followed by
    # one nonzero kernel vector. Put each on a separate A and one common B site.
    seeds = []
    base = 0
    for block, lo, hi in zip(blocks, (1, 2, 4), (2, 4, 8), strict=True):
        pc = powers(block, hi)
        x = next(x for x in range(1, 1 << len(block))
                 if vec(pc[lo], x) != x and vec(pc[hi], x) == x)
        seeds.append(x << base)
        base += len(block)
    seeds.append(next(x for x in eye(m) if vec(pi, x)) )
    seeds[-1] = vec(pi, seeds[-1])
    g = 1
    stages = []
    killed = []
    for height in (2, 2, 4):
        g = product(g, 1 ^ (1 << height))
        stages.append(g)
        killed.append([i for i, x in enumerate(seeds) if vec(annihilator(c, g), x) == 0])
    assert killed == [[0], [0, 1], [0, 1, 2]]
    assert vec(annihilator(c, 1 ^ (1 << 4)), seeds[2])  # last filter alone fails
    count = 0
    for i, x in enumerate(seeds[:3]):
        s = vec(q, x)
        series = [s]
        for _ in range(16):
            series.append(vec(shift, series[-1]))
        polynomial = stages[i]
        ell = polynomial.bit_length() - 1
        for start in range(len(series) - ell):
            assert xor(series[start + j] for j in bits(polynomial)) == 0
            count += n * m
    # Closing at the last step with y_1 is necessary when C has nonzero spectrum.
    for x in eye(n * m):
        s = vec(q, x)
        y = [x]
        s_k = s
        for _ in range(9):
            y.append(vec(b, y[-1]) ^ s_k)
            s_k = vec(shift, s_k)
        assert y[1] == y[9]
        assert not (y[9] ^ y[1])
    assert any(shift)
    print("Killed vertex classes:", killed, "with one kernel survivor")
    print("Scalar recurrence windows:", count, "closure inputs:", n * m)
    print("Negative control: using only the last filter misses a previously filtered class")


def main():
    a = adjacency([0b0011, 0b1110], 4)
    blocks = (adjacency([1], 1), adjacency([0b011, 0b110], 3),
              adjacency([0b001, 0b111, 0b100], 3))
    c = direct_sum(blocks)
    check_double(a, c)
    check_factor(a, c)
    check_control_strings(a, blocks)
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
