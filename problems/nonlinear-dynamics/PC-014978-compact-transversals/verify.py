"""Finite illustrations of the compact transversal test. SPDX-License-Identifier: Apache-2.0"""
from fractions import Fraction as Q
from itertools import combinations

def hits(K, family):
    return all(K & L for L in family)

def minimum(family, good):
    for k in range(1,len(good)+1):
        for subset in combinations(good,k):
            if hits(set(subset),family):
                return k
    return None

for n in (2,4,8):
    family = [{Q(1,i),2+Q(1,i)} for i in range(1,n+1)]
    family.append({Q(0),Q(2)})
    good = {Q(1,i) for i in range(1,n+1)} | {Q(2)}
    assert minimum(family,good)==n+1
    assert minimum(family,good-{Q(1,n)}) is None
    print(f"{n+1} limit choices require {n+1} good hits; nearest hit to bad zero = 1/{n}")
# Independent graph choices at finite samples can tend to different members
# of the same passing compact set.
K={Q(1),Q(3)}
for i in range(2,100):
    q=Q(1,i)
    C={Q(1 if i%2 else 3)+q, Q(9)}
    assert min(abs(x-y) for x in C for y in K)==q
print("Two possible limit graphs suffice despite alternating optimal choices.")
