"""Finite checks of rank.md and cubic.md. Run with Python 3.10+."""
from fractions import Fraction
from itertools import product
from math import comb, lcm
from random import Random


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def constants():
    assert Fraction(1, 256) * (1 - Fraction(160, 2072)) > Fraction(1, 300)
    for nu, M in product((4, 32, 96, 512), (257, 261, 375, 2001)):
        degrees = [M + 2*i for i in range(1, 9)]
        shift = nu * lcm(*degrees)
        density = Fraction(1)
        for n in degrees:
            m = 2*nu*n
            a = m//2 - nu - 6
            assert shift % m == m//2
            assert m//2 - a >= nu+3
            density *= Fraction(a, m)
        assert density > Fraction(1, 300)
    assert 2*6**5 < 7**5
    assert 3*194 == 582 and 582*300 == 174600
    assert 3*174600 == 523800 and 523800 == 900*582
    assert (2*523800+900+1)*840001 < 10**12
    print("projection parameters", 16, "constant bounds PASS")


def diagonals():
    # Stochastic domination by a sum of independent fair bits.
    rng = Random(90433)
    count = 0
    for n in range(1, 9):
        if n <= 3:
            cases = product(range(1 << n), repeat=n)
        else:
            cases = [[rng.randrange(1 << n) for _ in range(n)] for _ in range(64)]
        for rows in cases:
            hist = [0]*(n+1)
            for mask in range(1 << n):
                factor = rank(v ^ (mask & (1 << j)) for j, v in enumerate(rows))
                hist[factor] += 1
            for j in range(n+1):
                assert sum(hist[:j+1]) <= sum(comb(n, k) for k in range(j+1))
            count += 1
    # Negative control. With one shared bit the zero matrix occurs too often.
    assert sum(rank([b, b << 1]) == 0 for b in (0, 1)) * 4 > 2
    print("fixed matrices", count, "independent diagonal PASS, shared-bit control fails")


def monomials(coef):
    return [sum(a for j, a in enumerate(coef) if j & x == j) for x in range(len(coef))]


def delta(tab, h):
    return [tab[x ^ h]-y for x, y in enumerate(tab)]


def norm(tab):
    a = [0]*4
    for x in tab:
        a[x % 4] += 1
    return (a[0]-a[2])**2 + (a[1]-a[3])**2


def cubic_bias():
    # All normalized degree <=3 maps F_2^3 -> Z/4.
    tests = 0
    for coeff in product(*([range(4)]*6 + [(0, 2)])):
        table = monomials([0]+list(coeff))
        u = norm(table)  # squared bias times 64
        cube = 0
        zero = True
        polar = []
        for i in range(8):
            first = delta(table, i)
            cube += norm(first)
            if i not in (1, 2, 4):
                continue
            row = 0
            for j in range(3):
                d = delta(first, 1 << j)
                zero &= all((v-d[0]) % 4 == 0 for v in d)
                assert all((v-d[0]) % 2 == 0 for v in d)
                row |= ((d[0]//2) & 1) << j
            polar.append(row)
        # Mean of third differences, by summing squares of second-difference means.
        u3 = 0
        for i in range(8):
            d = delta(table, i)
            for j in range(8):
                e = delta(d, j)
                u3 += norm(e)
        assert u**2 <= cube * 8
        assert u**4 <= u3 * 8**4
        # A function is quadratic exactly when all third differences vanish.
        assert zero == (u3 == 8**4)
        if zero:
            assert u * (1 << rank(polar)) <= 64
        tests += 1
    print("normalized cubic phase tables", tests, "bias, third differences and quadratic rank PASS")


def translated_labels():
    # Generate F with additive degree <=4 modulo 16 and F/2 of linear lowest bit.
    rng = Random(90433)
    count = 0
    for _ in range(96):
        mask = rng.randrange(1, 16)
        lin = [(x & mask).bit_count() % 2 for x in range(16)]
        coeff = [0]+[rng.randrange(16//(w := 2**max(2, j.bit_count()-1)))*w
                     for j in range(1, 16)]
        full = [(2*l+q) % 16 for l, q in zip(lin, monomials(coeff))]
        for h in range(16):
            if not lin[h]:
                continue
            numer = [2-t-4*l for l, t in zip(lin, delta(full, h))]
            assert all(x % 4 == 0 for x in numer)
            p = [(x//4) % 4 for x in numer]
            for x in range(16):
                if full[x] == 2*lin[x] and full[x ^ h] == 2*lin[x ^ h]:
                    assert p[x] == 0
            # Check the cubic degree by mixed differences on basis vectors.
            for y in (1, 2, 4, 8):
                for z in (1, 2, 4, 8):
                    second = delta(delta(p, y), z)
                    old = delta(delta(delta(full, h), y), z)
                    assert all((4*d+e-8*lin[y]*lin[z]) % 16 == 0
                               for d, e in zip(second, old))
                    for a in (1, 2, 4, 8):
                        third = delta(second, a)
                        assert third[0] % 2 == 0
                        assert all((v-third[0]) % 4 == 0 for v in third)
            count += 1
    # Orthogonality needs coefficients uniform modulo four.
    assert 1+1j != 0 and sum(1j**j for j in range(4)) == 0
    print("translated differences", count, "mod-16 mixed identity and mod-four character PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    diagonals()
    cubic_bias()
    translated_labels()
