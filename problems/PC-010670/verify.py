"""Exact small-period checks for the dephasing construction. Python 3.10+."""
from itertools import product


def span(rows):
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def test(L, m, f, g, varying=False):
    Q = L & -L
    a = Q.bit_length() - 1
    assert (2**m - 1) % (L // Q) == 0
    cells = list(product(range(L), repeat=3))
    N = len(cells)
    idx = {c: i for i, c in enumerate(cells)}
    origin = (0, 0, 0)

    def shift(c, d):
        return tuple((i + j) % L for i, j in zip(c, d))

    def bar(h):
        return [tuple(-i for i in v) for v in h]

    def to_bits(h, c=origin):
        res = 0
        for v in h:
            res ^= 1 << idx[shift(v, c)]
        return res

    def translated(v, c):
        out = 0
        while v:
            i = (v & -v).bit_length() - 1
            out ^= 1 << idx[shift(cells[i], c)]
            v &= v - 1
        return out

    def construct(h):
        def path(j):
            if j == 0:
                yield origin
            else:
                for v in h:
                    d = tuple((1 << (j-1))*x for x in v)
                    for u in path(j-1):
                        yield shift(u, d)

        v = syn = peak = length = 0
        for j in [a, a + m]:
            for c in path(j):
                length += 1
                v ^= 1 << idx[c]
                syn ^= to_bits(h, c)
                peak = max(peak, syn.bit_count())
        assert syn == 0
        assert length == len(h)**a + len(h)**(a+m)
        assert peak <= 2*len(h) + (a+m)*len(h)**2
        return v, peak

    bx, px = construct(f)
    bz, pz = construct(bar(f))
    bg, pg = construct(g)
    bh, ph = construct(bar(g))
    if varying:
        # L=6, f=(1+x)^2*(1+x+x^2), g=1+x.
        # For x=1 choose g and otherwise f.  The idempotent 1+x^2+x^4
        # projects to x=1 and is unchanged by inversion.
        assert L == 6
        def project1(v):
            return v ^ translated(v, (2, 0, 0)) ^ translated(v, (4, 0, 0))
        bx ^= project1(bx)
        bz ^= project1(bz)
        bg, bh = project1(bg), project1(bh)
    else:
        bg = bh = 0
    xx, zz = [], []
    for c in cells:
        xx.extend([to_bits(g, c) ^ (to_bits(f, c) << N),
                   translated(bx, c), translated(bg, c) << N])
        zz.extend([to_bits(bar(f), c) ^ (to_bits(bar(g), c) << N),
                   translated(bh, c), translated(bz, c) << N])
    assert all((x & z).bit_count() % 2 == 0 for x in xx for z in zz)
    rank = span(xx) + span(zz)
    assert rank == 2*N
    print(f"L={L}, n={2*N}, rank={rank}, k={rank-span(xx[::3])-span(zz[::3])}, "
          f"primitive_peak={max(px,pz,pg,ph)}, varying={varying}")


I, X, Y, Z = (0,0,0), (1,0,0), (0,1,0), (0,0,1)
for period, order in [(3,2), (7,3), (5,4), (6,2)]:
    test(period, order, [I,X,Y], [I,Z,(2,0,0)])
for period in [2,4,8]:
    test(period, 1, [I,X,Y,Z], [I,(1,1,0),(0,1,1),(1,0,1)])
test(6, 2, [I,X,(3,0,0),(4,0,0)], [I,X], varying=True)
