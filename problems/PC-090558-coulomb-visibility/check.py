"""Algebraic checks. No discretization enters the proof."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict


# Differential monomials g^(i) f^(j); Q = g' d + g''/2
Q = {(1,1):F(1), (2,0):F(1,2)}
terms = defaultdict(F)
for (i,j), c in Q.items():
    terms[i,j+2] -= c/2
    for a in range(3):
        terms[i+a,j+2-a] += comb(2,a)*c/2
assert {ij:v for ij,v in terms.items() if v} == {(2,2):1,(3,1):1,(4,0):F(1,4)}
print('Kinetic commutator QH-HQ passed',dict(terms))
for z in range(1,12):
    for k in range(101):
        assert F(k*k,2)-2*z*k >= F(k*k,4)-4*z*z
for r in (F(1,100), F(1,10), F(1), F(3)):
    assert (2*r)**2/r <= 4*r
print('Hardy energy completion and cutoff margins passed')
