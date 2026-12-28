"""Exact finite portrait checks for PC-15000. Python 3 with python-flint.
Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
https://github.com/QingyunQian
SPDX-License-Identifier: Apache-2.0
"""
from math import gcd
from flint import fmpz_poly, nmod_poly

P = 1000000007


def divide(a, b):
    q, r = divmod(a, b)
    assert not r and q * b == a
    return q


def residue(a):
    # All polynomials changed to positive characteristic here are monic.
    assert a[a.degree()] == 1
    return nmod_poly([int(c) % P for c in a.coeffs()], P)


def check(d, total):
    t = fmpz_poly([0, 1])
    orbit = [fmpz_poly([0])]
    for _ in range(total):
        orbit.append(orbit[-1] ** d + t)

    def relation(m, p):
        return orbit[m + p] - orbit[m]

    cases = count = 0
    for m in range(total):
        primitive = {}
        for p in range(1, total - m + 1):
            raw = relation(m, p)
            assert raw.degree() == d ** (m + p - 1)
            h = raw
            if m:
                # Remove all shorter tails, then the critical cycle correction.
                h = divide(h, relation(m - 1, p))
                h = divide(h, orbit[gcd(m - 1, p)] ** (d - 1))
            before_period = h
            for q in range(1, p):
                if p % q == 0:
                    h = divide(h, primitive[q])
            primitive[p] = h
            # Independently exclude every lower portrait and all repeated roots.
            a = residue(h)
            assert a.gcd(a.derivative()).degree() == 0
            if m:
                assert a.gcd(residue(relation(m - 1, p))).degree() == 0
            for q in range(1, p):
                if p % q == 0:
                    assert a.gcd(residue(relation(m, q))).degree() == 0
            if m == 1:
                assert h == 1
            if m == 0:
                assert before_period == orbit[p]
            cases += 1
            count += h.degree()
            if m + p == total and m in (0, 1, total // 2, total - 1):
                print("d,m,p", (d, m, p), "exact roots", h.degree(),
                      "total degree", raw.degree())
    print("d", d, "cases", cases, "distinct exact portrait roots", count)
    return cases


if __name__ == "__main__":
    assert __debug__
    num = sum(check(d, n) for d, n in [(2, 12), (3, 8), (4, 6), (5, 5)])
    print("Checked", num, "portrait equations over Z with gcd witnesses mod", P)
