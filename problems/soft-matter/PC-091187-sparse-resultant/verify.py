"""Exact certificate for the three finite comparisons in the entropy lemma."""
from fractions import Fraction as F
from math import factorial
from functools import reduce
from operator import mul

def L(d):
    return reduce(mul, (factorial(j) for j in range(d+1)))

# G(d) = log2(L(d))/(d+1). Linear combinations checked by clearing denominators.
def below(terms,rhs):
    exps = {n: F(c,n+1) for n,c in terms.items()}
    common = rhs.denominator
    for e in exps.values():
        common *= e.denominator
    val = F(1)
    for n,e in exps.items():
        val *= F(L(n))**int(common*e)
    return val < F(2)**int(common*rhs)
assert below({6:1,3:-2},F(43,25))
assert below({5:1,2:-1,6:-1,3:1},F(-3,8))
assert below({7:1,4:-1,6:-1,3:1},F(3,8))
print("Exact entropy comparisons passed for d = 5, 6, 7")
from math import log2
print("Upper exponent (display only)",1+log2(L(6))/7-log2(L(3))/2)
