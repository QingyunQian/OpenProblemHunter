"""Independent exact check of two algebraic parts of the certificate."""
from fractions import Fraction as R
from itertools import combinations
from math import comb
from collections import defaultdict

assert __debug__


def mul(p, q):
    result = defaultdict(R)
    for (i, j), x in p.items():
        for (a, b), y in q.items():
            result[i+a, j+b] += x*y
    return result


one = {(0, 0): R(1)}


def poly(ys):
    p = one
    for y in ys:
        p = mul(p, {(0, 0): 1, (1, 0): y, (0, 1): y*y})
    return p


def e2(ys):
    return sum(x*y for x, y in combinations(ys, 2))


def blocks():
    # Algebraic block data for a rescaling test. Compare every coefficient
    # obtained by sign averaging and by multiplying the two even parts.
    old = [R(1, 2), R(1, 2), R(-1)]
    assert sum(old) == 0 and e2(old) == R(-3, 4)
    k = 1-e2(old)
    rho = k/2
    a = R(1, 4)
    y = R(1, 2)
    # A new block launched at mass a with one small site
    # and reserve 2-a. Its success path in its own units.
    fresh = [R(1, 2), R(1, 2), R(7, 4)]
    assert e2(fresh) == 2 and e2(old) + rho * e2(fresh) == 1
    even = lambda p: {t:v for t,v in p.items() if not t[0] % 2}
    scaled = lambda p: {t:v*rho**(t[0]//2+t[1]) for t,v in p.items()}
    split = mul(even(poly(old)), scaled(even(poly(fresh))))
    direct = defaultdict(R)
    for i in (-1, 1):
        for j in (-1, 1):
            for b, x in poly([i*q for q in old]).items():
                for c, z in poly([j*q for q in fresh]).items():
                    direct[b[0]+c[0], b[1]+c[1]] += x*z*rho**(c[0]//2+c[1])/4
    # Terms with an odd exponent of sqrt(rho) cancel in the sign sum.
    assert all(direct[t] == split[t] for t in set(direct) | set(split))
    for m in (a, y, R(7, 4)):
        for t in (R(1, 2), R(7, 9), R(4)):
            p = t*t/(t*t+m)
            assert p*m/t == (1-p)*t
            assert p*(m/t)**2 + (1-p)*t*t == m
    print("PASS  balance, rescaling, sign average and local moments")


def explicit(n, k, j, ys, coeff):
    # Use the permutation-averaged matrix of a single ordinary leaf.
    # Omit the common kappa**k. Average by orbits without sector counts.
    sets = list(map(frozenset, combinations(range(n), k)))
    def entry(s):
        x = R(1)
        for i in s:
            x *= ys[i]
        return x
    products = {s:entry(s) for s in sets}
    by_distance, counts = defaultdict(R), defaultdict(int)
    for a in sets:
        for b in sets:
            r = len(a-b)
            by_distance[r] += products[a]*products[b]
            counts[r] += 1
    values = {r:v/counts[r] for r,v in by_distance.items()}

    state = {s:(-1)**sum(2*i in s for i in range(j)) for s in sets
             if all((2*i in s) != (2*i+1 in s) for i in range(j))}
    total = R(0)
    for r in range(k+1):
        c = sum((-1)**b * comb(j,b)*comb(k-j,r-b)*comb(n-k-j,r-b)
                for b in range(min(j,r)+1))
        total += R(c*comb(2*r,r), comb(n,k)*comb(k,r)*comb(n-k,r))*coeff[2*r,k-r]
    for s in sets:
        assert sum(values[len(s-b)]*v for b,v in state.items()) == total*state.get(s,0)


blocks()
for n in (8, 9):
    ys = [R((-1)**i*(i+1), i+3) for i in range(n)]
    coeff = poly(ys)
    for k in range(1,5):
        for j in range(k+1):
            explicit(n,k,j,ys,coeff)
print("PASS  exact action of all 28 test sectors at n=8,9")
