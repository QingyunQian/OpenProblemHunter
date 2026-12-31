"""Finite independent regression for distance-marked prefix identities.
N=6 and gaps 1,2 keep the 17:19 race strictly tie-free.
A coefficient (n,d) uses the implicit denominator 36**n.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter

N = 6
labels = list(product([1, 2], [19, 0, -17]))
weights = {19: 9, 0: 8, -17: 1}  # per gap
f, g, W = Counter(), Counter(), Counter()
total = 0
for n in range(1, N+1):
    for word in product(labels, repeat=n):
        total += 1
        x, v, w, d = [], [], 1, 0
        for gap, speed in word:
            d += gap
            x.append(d)
            v.append(speed)
            w *= weights[speed]
        # Times have common denominator 19*17*36.
        events = sorted(((x[j]-x[i])*(19*17*36//(v[i]-v[j])), i, j)
                        for j in range(n) for i in range(j) if v[i] > v[j])
        alive = set(range(n))
        for _, i, j in events:
            if i in alive and j in alive:
                alive.difference_update((i, j))
                if i == 0 and j == n-1 and v[i] == 19 and v[j] == -17:
                    W[n, d] += w
        if alive == {n-1} and v[-1] == -17:
            f[n, d] += w
        # The opposite boundary gap is assigned to the right end.
        # Reordering the iid gaps leaves their total and weight unchanged.
        if alive == {0} and v[0] == 19:
            g[n, d] += w


def combine(*terms):
    out = Counter()
    for scale, term in terms:
        for key, val in term.items():
            out[key] += scale*val
    return {key: val for key, val in out.items() if val}


def mul(A, B, sign=0):
    out = Counter()
    for (n, x), a in A.items():
        for (m, y), b in B.items():
            if n+m <= N:
                assert sign == 0 or 17*x != 19*y
                if sign == 0 or sign*(17*x-19*y) > 0:
                    out[n+m, x+y] += a*b
    return dict(out)


H, K = mul(g, f, -1), mul(g, f, 1)
unit = {(0, 0): 1}
gap = {(1, 1): 1, (1, 2): 1}
for hits, race, wt in [(f, H, 1), (g, K, 9)]:
    core = combine((wt, unit), (8, mul(hits, hits)), (8, race))
    assert hits == combine((1, mul(gap, core)), (1, mul(W, hits)))
    assert W == mul(gap, mul(hits, combine((10-wt, unit), (-8, race))))
assert combine((1, H), (1, K)) == mul(g, f)
print("prefixes", total, "nonzero (degree,distance) coefficients f,g,W,H,K",
      *(len(c) for c in [f, g, W, H, K]))
print("both first-hit equations, both insertion identities and race split OK")
e, s = Q(1, 10), Q(1, 8)
p0 = (1-2*e)/(2*(1-e))
assert p0 == Q(4, 9) and 1/(2*p0)-1 == s
D = 2*(1+s)/(1-5*s+2*s*s)
c = p0*(1-p0)
assert D < 6 and 6/c < 25
low = 2*(1-s*s)-(1+s*s)*(1+s)
high = (1+s*s)*(s+5*s)
assert low > high
print("D upper", D, "squared CDF constant below", 6/c)
print("incompatible inequalities", low, ">", high, "margin", low-high)
