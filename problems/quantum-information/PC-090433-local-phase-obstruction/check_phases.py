"""Finite checks for phases.md. Run with Python 3.10+ and assertions."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm


def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s-1) & mask


def denominator():
    # Integer-valued polynomial. Express each monomial using real parities
    # and recover its coefficients with the inverse transform.
    n = 8
    tests = 0
    for S in range(1, 1 << n):
        f = {s: Fraction((-1)**(s.bit_count()-1), 2**(S.bit_count()-1)) for s in subsets(S)}
        assert all((2**(n-1)*t).denominator == 1 for t in f.values())
        got = {}
        for j in subsets(S):
            got[j] = (-2)**(j.bit_count()-1) * sum(t for s,t in f.items() if s & j == j)
        assert all(got[j] == int(j == S) for j in got)
        tests += 1
    print(f"Parity lift: all {tests} nonconstant square-free monomials on {n} bits recovered.")


def distance(i, j, a):
    return min((i-j) % a, (j-i) % a)


def spread(s, a, lo):
    return any(distance(i,j,a) >= lo for i in s for j in s)


def digits():
    # Illustrative small cyclic carries, including wraps at the last bit.
    a, nu = 24, 4
    modulus = 2**a - 1
    counts = []
    for h in range(1, 5):
        n = hit = 0
        for s in combinations_with_replacement(range(a), h):
            x = sum(1 << i for i in s) % modulus
            assert 0 < x < modulus and x.bit_count() <= h
            bits = tuple(i for i in range(a) if (x >> i) & 1)
            if spread(bits, a, nu+4):
                assert spread(s, a, nu+1)
                hit += 1
            n += 1
        counts.append((n,hit))
    print(f"Cyclic lists by length (all, separated): {counts}")
    # Check the uniform analytical bound at the worst stated parameters.
    M = 257
    lengths = [2*nu*(M+2*i) for i in range(1,9)]
    bound = Fraction(128*(2*nu+7),2*nu*(M+2))
    assert 16*sum(Fraction(2*nu+7,m) for m in lengths) <= bound < 1
    n = lcm(*lengths)
    for s in ([0], [0,1], [0,1,n-1], [0,1,10007,10039]):
        J = next(j for j in range(5000)
                 if all(distance(i,j+k,m) >= nu+4 for i in s for k in s for m in lengths))
        assert len(set(s) | {(i+J) % n for i in s}) == 2*len(s)
    print(f"Uniform failure bound at M=257, nu=4: {bound} < 1; four example shifts found.")


# Z/4[X]/(X^4+X+1); polynomial basis. A root of unity is obtained from
# the class of X by killing the principal-unit factor with the 16th power.
def multiply(a,b):
    t = [0]*7
    for i in range(4):
        for j in range(4):
            t[i+j] += a[i]*b[j]
    for i in range(6,3,-1):
        t[i-4] -= t[i]
        t[i-3] -= t[i]
    return tuple(z % 4 for z in t[:4])


def power(x,n):
    y = (1,0,0,0)
    for _ in range(n):
        y = multiply(y,x)
    return y


def characters():
    Q = 15
    w = power((0,1,0,0),16)
    assert power(w,Q) == (1,0,0,0)
    table = [power(w,j) for j in range(Q)]
    assert len({tuple(x % 2 for x in vals) for vals in table}) == Q
    # Test the Fourier projection on all 2^15 masks. For this toy test
    # the only allowed frequencies are the four powers of two.
    proj = [[tuple((3*x) % 4 for x in table[(-e*j)%Q]) for e in range(Q)]
            for j in range(Q)]
    A = [[0]*4 for _ in range(Q)]
    missing = [e for e in range(Q) if e.bit_count() != 1]
    mod2, mod4 = [], []
    mask = 0
    for i in range(1 << Q):
        g = i ^ (i >> 1)
        if i:
            z = g ^ mask
            assert z.bit_count() == 1
            sign = 1 if g & z else -1
            row = proj[z.bit_length()-1]
            for e in range(Q):
                for j in range(4):
                    A[e][j] = (A[e][j] + sign*row[e][j]) % 4
        mask = g
        units = {e for e in range(Q) if any(x & 1 for x in A[e])}
        assert bool(units) == bool(g) and {(2*e) % Q for e in units} == units
        if units.isdisjoint(missing):
            mod2.append(g)
            if not any(any(A[e]) for e in missing):
                mod4.append(g)
            if g:
                # Only {1,4} contributes as a pair of units at frequency 5.
                val = tuple(2*x % 4 for x in multiply(A[1],A[4]))
                assert tuple(A[5]) == val and any(val)
            for e in range(Q):
                products = [multiply(A[j],A[(e-j)%Q]) for j in range(Q)]
                assert A[e] == [sum(z) % 4 for z in zip(*products)]
    assert len(mod2) == 16 and mod4 == [0]
    print(f"Fourier test on {1<<Q} masks over F16*: mod 2 passes={len(mod2)}, mod 4 passes={len(mod4)}.")


if not __debug__:
    raise RuntimeError("assertions required")
denominator()
digits()
characters()
print("PASS")
