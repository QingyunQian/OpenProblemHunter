# SPDX-License-Identifier: Apache-2.0
"""Integer distribution checks, without imposing a reflecting energy cutoff."""
from collections import Counter
from fractions import Fraction


def level(n, s):
    q = n-s
    residues = {1:(0,1), 0:(0,3), -1:(2,3)}
    return 4*q*q + residues[(q>0)-(q<0)][int(s<0)]


def r(n, s):
    return n, -s


def j(n, s):
    return n-s, -s


def push(weights, f):
    out = Counter()
    for x, a in weights.items():
        out[f(*x)] += a
    return out


def mean(weights):
    return Fraction(sum(level(*x)*a for x, a in weights.items()), sum(weights.values()))


labels = set()
for n in range(-300, 301):
    for s in [-1,1]:
        assert level(n,s) not in labels
        labels.add(level(n,s))
        assert level(n,s)+level(-n,-s) == 8*(n-s)**2+3
        assert r(*r(n,s)) == j(*j(n,s)) == (n,s)
        assert j(*r(n,s)) == (n+s,s)
print(len(labels), "distinct oscillator levels and both involutions checked")
p = Counter({(1,1):1, (-1,-1):1})
for l in range(200):
    initial = mean(p)
    assert initial == 4*l+Fraction(3,2)
    measured = p + push(p,r)
    p = push(push(measured,r),j)
    assert sum(p.values()) == 2**(l+2)
    assert mean(measured)-initial == 8
    assert mean(measured)-mean(p) == 4
print("200 exact cycles: Q = 8, work out = 4, final energy =",mean(p))

p = {frozenset()}
for l in range(14):
    assert not any(0 in x for x in p)
    measured = p | {x ^ {0} for x in p}
    assert 2*sum(0 in x for x in measured) == len(measured)
    p = {frozenset(i+1 for i in x) for x in measured}
    assert len(p) == 2**(l+1) and not any(0 in x for x in p)
print("14 bounded cycles: Q = work out = half a gap, final support =",len(p))
