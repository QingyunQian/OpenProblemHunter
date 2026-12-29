"""Finite checks for reducing arbitrary supports to independent linear labels.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver
"""
from fractions import Fraction
from itertools import product


def d2(f, x, y):
    return f[x ^ y] - f[x] - f[y] + f[0]


def signs():
    # All odd-valued additive quadratics on three bits modulo eight.
    single = (1, 2, 4)
    pairs = (3, 5, 6)
    count = 0
    for const in (1, 3, 5, 7):
        for linear in product(range(0, 8, 2), repeat=3):
            for quad in product((0, 4), repeat=3):
                coeffs = list(zip(single + pairs, linear + quad))
                D = [(const + sum(a for mask, a in coeffs if x & mask == mask)) % 8
                     for x in range(8)]
                p = [int(d % 4 == 3) for d in D]
                q = [(d - 1 + 2*b)//4 % 2 for d, b in zip(D, p)]
                assert all((q[i] == 0) == (d in (1, 7)) for i, d in enumerate(D))
                for x, y in product(range(8), repeat=2):
                    assert d2(p, x, y) % 2 == 0 and d2(D, x, y) % 4 == 0
                    assert (d2(q, x, y) - d2(D, x, y)//4 -
                            (p[x] ^ p[0])*(p[y] ^ p[0])) % 2 == 0
                count += 1
    print("odd quadratic sign and polarization tables", count)


def four_translates():
    # Check the four-point density lower bound by exact counting.
    for mask in range(256):
        hits = 0
        S = {x for x in range(8) if mask >> x & 1}
        for h, u in product(range(8), repeat=2):
            hits += sum(x ^ h in S and x ^ u in S and x ^ h ^ u in S for x in S)
        assert 8*hits >= len(S)**4
    # For a linear image the information-set estimate works for any
    # 0 < z < 1. Check it for z=1/2 on every three-by-three matrix.
    for cols in product(range(8), repeat=3):
        ys = [0]
        for x in cols:
            ys += [y ^ x for y in ys]
        dim = len(set(ys)).bit_length()-1
        assert sum(Fraction(1, 2**y.bit_count()) for y in ys)/8 <= Fraction(3, 4)**dim
    print("sets in three bits", 256, "linear image estimates", 512)


def ar_extension():
    # h=0,1,w,w+1 are 0,1,2,3 in F4, with w^2=w+1.
    mul = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]

    def rank(m):
        a, b, c, d = m
        return 2 if mul[a][d] != mul[b][c] else int(any(m))

    for entries in product(range(2), repeat=8):
        rows = [entries[:4], entries[4:]]
        N2 = N4 = 0
        for h0, h1 in product(range(4), repeat=2):
            m = [mul[h0][a] ^ mul[h1][b] for a, b in zip(*rows)]
            r = rank(m)
            N4 += 4**(2-r)
            if h0 < 2 and h1 < 2:
                N2 += 2**(2-r)
        assert Fraction(N4, 256) >= Fraction(N2, 16)**4
    print("binary trilinear tensors extended to F4", 256)


def constants():
    # 2^(1/100)<51/49 implies the derivative bound on [0,1/100].
    assert 3**12 > 2**19 and 2*49**100 < 51**100
    eta_min = Fraction(49, 100)*Fraction(3, 16)/1501
    assert (4 + Fraction(300, 1501))/eta_min < 70000
    assert 12*70000 == 840000
    print("rational bounds for the rank constants verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    signs()
    four_translates()
    ar_extension()
    constants()
    print("PASS")
