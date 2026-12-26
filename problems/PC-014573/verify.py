"""Finite cross-checks. No numerical gap or finite-size extrapolation."""
from fractions import Fraction as F
from itertools import permutations
def check(x):
    if not x:
        raise ArithmeticError("identity failed")
for k in range(2,6):
    exponents=set()
    for p in permutations(range(k)):
        for q in permutations(range(k)):
            v=tuple(sorted(i+j for i,j in zip(p,q)))
            exponents.add(v)
    for v in exponents:
        for s in range(k+1):
            check(sum(v[:s])>=s*(s-1))
        for t in (F(1,2),F(9,10),F(99,100)):
            check(sum(t**j for j in v)<=sum(t**(2*j) for j in range(k)))
    print("particles", k, "sorted exponent patterns before cancellations",len(exponents))
for n in range(2,150):
    for h in range(1,n+1):
        m=n-h
        ell=m*(m-1)+h*m+h*(h-1)//2
        check(n*(n-1)-ell==h*n-h*(h+1)//2)
        check(2*ell==n*(n-1)+m*(m-1))
print("core and annulus angular momenta through N=149 passed")
