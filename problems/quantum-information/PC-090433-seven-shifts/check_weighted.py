"""Exact certificate for the two rows of the weighted spectral test.

Python 3.10+, standard library. Small-cube checks exercise the quotient step.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from collections import Counter


def log12(y):
    assert 1 <= y <= 2
    u = (y-1)/(y+1)
    a = sum(2*u**j/j for j in range(1, 33, 2))
    return a, a+2*u**33/(33*(1-u*u))


lo2, hi2 = log12(F(2))


def upper_bits(q):
    # Upper bound on -log_2(q)
    assert 0 < q <= 1
    k = 0
    while q < 1:
        q *= 2
        k += 1
    return k-log12(q)[0]/hi2


def H(p):
    return p*upper_bits(p)+(1-p)*upper_bits(1-p)


def gap(p):
    v = p*(1-p)
    scale = 10**12
    floor = F(isqrt(v.numerator*scale**2//v.denominator), scale)
    assert floor*floor <= v < (floor+F(1, scale))**2
    return 1-2*floor


def verify():
    rows = [(1, '2.5275', '.04931', '.04931'), (2, '2.1845', '.01065', '.25177')]
    coeff = F(7)
    for w, c, p, q in rows:
        c, p, q = map(F, (c, p, q))
        coeff += 2*c
        spectrum = 2-c*gap(p)-w*gap(q)
        volume = 1-c*H(p)-H(q)
        assert 0 < p <= q < F(1, 2) and min(spectrum, volume) > 0
        print('weight', w, 'certified gaps, units of 1e-9:',
              spectrum*10**9//1, volume*10**9//1)
    assert 1/coeff == F(125, 2053)
    print('common coefficient ceiling', 1/coeff)


def exact_quotients():
    # Enumerate graph codes (Lx,x), L binary 3 by 2. Quotient generators
    # are the three rows of L and the two message units.
    cases = 0
    for a, b, c, w in product(range(4), range(4), range(4), (1, 2)):
        gens = [a, b, c, 1, 2]
        weights = [1, 1, 1, w, w]
        degree = sum(weights)
        distance = min(sum(ww*((s & x).bit_count() % 2)
                           for s, ww in zip(gens, weights)) for x in (1, 2, 3))
        # Check exact nonconstant eigenvalues by applying translations.
        eig = []
        for x in range(4):
            v = [(-1)**((x & y).bit_count()) for y in range(4)]
            Av = [sum(ww*v[y ^ s] for s, ww in zip(gens, weights))
                  for y in range(4)]
            assert Av == [Av[0]*f for f in v]
            eig.append(Av[0])
        assert eig[0] == degree and max(eig[1:]) == degree-2*distance
        for r, s in product(range(4), range(3)):
            X = {t for t in range(32) if (t & 7).bit_count() <= r
                 and (t >> 3).bit_count() <= s}
            def project(t):
                y = 0
                for i, z in enumerate(gens):
                    if t >> i & 1:
                        y ^= z
                return y
            f = Counter({t: 1+(7*t % 3) for t in X})
            g = Counter()
            Ag = Counter()
            for t, ft in f.items():
                g[project(t)] += ft
                for j, weight in enumerate(weights):
                    Ag[project(t ^ (1 << j))] += ft*weight
            assert all(Ag[y] == sum(weight*g[y ^ z] for z, weight in zip(gens, weights))
                       for y in range(4))
            numer = sum(Ag[y]*g[y] for y in range(4))
            denom = sum(g[y]**2 for y in range(4))
            assert F(numer, denom) <= degree-2*distance+F(2*distance*len(g), 4)
            cases += 1
    print('exact small quotient and pushforward checks', cases)


if __name__ == '__main__':
    verify()
    exact_quotients()
