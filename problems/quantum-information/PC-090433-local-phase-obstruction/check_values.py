"""Finite arithmetic checks for values.md.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver

Run with Python 3.10+ and the standard library.
"""
from fractions import Fraction
from itertools import product
from math import factorial, gcd, lcm


def parameters(h, nu=4):
    L = (1 << h)-1
    return max(Fraction((L-1)*(d*(d-1)+1)*(2*nu+1+2*(4-d)*L), 2*nu)
               for d in range(1, 5))


def crt_lift(y, n, target, modulus):
    common = gcd(n, modulus)
    assert (target-y) % common == 0
    m = modulus//common
    step = 0 if m == 1 else ((target-y)//common)*pow(n//common, -1, m) % m
    return y+n*step, n*m


def shift(S, old, nu, L, M):
    # Build one list before any reduction by the eight axis lengths.
    ds = [M+2*i for i in range(1, 9)]
    d = len(S)
    B = nu+1+(4-d)*L
    offsets = {x-y for x in S for y in S}
    forbidden = [j+w+t for j in old for w in offsets for t in range(1-B, B)]
    step = 2*nu
    rows = [[] for _ in range(step)]
    for f in forbidden:
        q, r = divmod(f, step)
        rows[r].append(q)
    z = min(range(step), key=lambda r: len(rows[r]))
    F = rows[z]
    assert 2*len(F) < min(ds)
    gs = [gcd(n, 105) for n in ds]
    D = M+2
    Y = next(y for y in range(105)
             if all(g*sum((x-y) % g == 0 for x in F) < D for g in set(gs)))
    y, n = 0, 1
    for d_i, g_i in zip(ds, gs):
        used = {x % d_i for x in F}
        target = next(t for t in range(Y % g_i, d_i, g_i) if t not in used)
        y, n = crt_lift(y, n, target, d_i)
    J = z+step*y
    assert all((J-f) % (step*d_i) for d_i in ds for f in forbidden)
    return J


def check_crt():
    # All odd residue classes modulo 210, including possible triple divisors.
    for M in range(1, 211, 2):
        ds = [M+2*i for i in range(1, 9)]
        assert all(105 % gcd(x, y) == 0 for x in ds for y in ds if x != y)
        gs = [gcd(x, 105) for x in ds]
        if 105 in gs:
            assert gs.count(105) == 1 and not set(gs).intersection({15, 21, 35})
        else:
            assert not {15, 21, 35} <= set(gs)
    print("gcd and star test: 105 odd residue classes")
    assert parameters(2) == Fraction(234, 8)
    assert parameters(3) == Fraction(966, 8)
    for h, union, crt in [(2, 257, 57), (3, 1025, 239)]:
        K = parameters(h)
        assert 8*K < union+2
        assert 2*int(K) < crt+2
        L = (1 << h)-1
        tests = 0
        for M in (crt, 257, 299, 301, 313):
            a = lcm(*(8*(M+2*i) for i in range(1, 9)))
            assert a > 4*L
            # Clusters separated on the first axis only at initialization.
            m1 = 8*(M+2)
            for d in range(1, 5):
                S = [(k*k*1001*m1+k) % a for k in range(d)]
                old = [0]
                while len(old) < L:
                    old.append(shift(S, old, 4, L, M))
                assert len({(j+x) % a for j in old for x in S}) == d*L
                tests += 1
        print("target h", h, "K at nu=4", K, "shift examples", tests)


def mul(x, y, modulus):
    # Unramified extension with polynomial T^4+T+1.
    v = [0]*7
    for i, c in enumerate(x):
        for j, d in enumerate(y):
            v[i+j] += c*d
    for k in range(6, 3, -1):
        v[k-4] -= v[k]
        v[k-3] -= v[k]
    return tuple(t % modulus for t in v[:4])


def check_falling_factorials():
    for h in (2, 3):
        size = 1 << h
        L = size-1
        fact = factorial(L)
        lowbit = fact & -fact
        modulus = 2*lowbit
        lifts = list(product(range(0, modulus, size), repeat=4))
        total = 0
        for value, desired in product(range(size), repeat=2):
            x = value+(L-desired)
            for y in lifts:
                p = (1, 0, 0, 0)
                for j in range(L):
                    p = mul(p, (x+y[0]-j, *y[1:]), modulus)
                assert p == (lowbit*int(value == desired), 0, 0, 0)
                total += 1
        print("target h", h, "shifted factorial tests", total, "modulus", modulus)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check_crt()
    check_falling_factorials()
    print("PASS")
