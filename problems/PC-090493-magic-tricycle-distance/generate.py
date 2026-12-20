"""Build both regular representations and both sets of logical parity labels."""
from itertools import product
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Enable assertions")
n = 480
cells = list(product(range(4), range(5), range(8)))
poly = [
    [(2, 0, 5), (2, 1, 4), (3, 3, 4), (3, 4, 3)],
    [(2, 0, 3), (2, 4, 6), (3, 0, 5), (3, 1, 2)],
    [(0, 1, 5), (1, 0, 4), (2, 4, 4), (3, 2, 5)]
]


def translate(x, t):
    return 40*((x[0]+t[0]) % 4) + 8*((x[1]+t[1]) % 5) + (x[2]+t[2]) % 8


def transpose(rows, width):
    return [sum(((v >> i) & 1) << j for j, v in enumerate(rows)) for i in range(width)]


def matrices():
    # Column u is supported at u + support(polynomial).
    at, bt, ct = [[sum(1 << translate(x, u) for x in p) for u in cells] for p in poly]
    hx = [a | (b << 160) | (c << 320) for a, b, c in zip(at, bt, ct)]
    cols = ([c | (b << 320) for c, b in zip(ct, bt)] +
            [(c << 160) | (a << 320) for c, a in zip(ct, at)] +
            [a | (b << 160) for a, b in zip(at, bt)])
    hz = transpose(cols, n)
    assert all((x & z).bit_count() % 2 == 0 for x in hx for z in hz)
    mz = transpose(bt + at + ct, n)
    assert all((m & v).bit_count() % 2 == 0 for m in mz for v in cols)
    return hx, hz


def reduce_high(x, basis):
    for j in sorted(basis, reverse=True):
        if (x >> j) & 1:
            x ^= basis[j]
    return x


def span(rows):
    basis = {}
    for row in rows:
        x = reduce_high(row, basis)
        if x:
            basis[x.bit_length()-1] = x
    return basis


def kernel(rows):
    basis = span(rows)
    for free in range(n):
        if free not in basis:
            v = 1 << free
            for j in sorted(basis):
                if (v & basis[j]).bit_count() % 2:
                    v |= 1 << j
            yield v


def labels(h, s):
    basis = span(h)
    extra = []
    for v in kernel(s):
        y = reduce_high(v, basis)
        if y:
            extra.append(y)
            basis[y.bit_length()-1] = y
    assert len(extra) == 15
    assert len(span(h+extra)) + len(span(s)) == n
    assert all((v & r).bit_count() % 2 == 0 for v in extra for r in s)
    return transpose(extra, n)


def support(x):
    return [q for q in range(n) if (x >> q) & 1]


def write(sector, h, s):
    tag = labels(h, s)
    r, k = h[0].bit_count(), s[0].bit_count()
    assert all(x.bit_count() == r for x in h)
    assert all(x.bit_count() == k for x in s)
    assert not reduce_high((1 << n)-1, span(h))
    with open(sector, "w") as f:
        print(len(h), len(s), r, k, file=f)
        for row in h+s:
            print(*support(row), file=f)
        print(*tag, file=f)
    witness = json.loads(Path(sector+".json").read_text())
    q = witness["support"]
    assert witness["type"] == sector and sorted(set(q)) == q
    assert 0 <= q[0] and q[-1] < n
    v = sum(1 << i for i in q)
    assert all((v & r).bit_count() % 2 == 0 for r in h)
    assert reduce_high(v, span(s))
    print(sector, "weight", len(q), "syndrome 0, outside stabilizer")
    return v


if __name__ == "__main__":
    hx, hz = matrices()
    assert len(span(hx)) == 155 and len(span(hz)) == 310
    assert all(not reduce_high(((1 << 160)-1) << i, span(hz)) for i in (0, 160, 320))
    print("rank HX 155, rank HZ 310, k 15, CSS and metachecks OK, even parity OK")
    x = write("X", hz, hx)
    z = write("Z", hx, hz)
    assert support(x & z) == [332, 345, 359]
    print("X and Z intersection", support(x & z))
