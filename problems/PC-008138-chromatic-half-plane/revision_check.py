"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
# Independent rational checks on all pieces of the fixed-q proof.
# The unbounded range follows by the symbolic inequalities in README.md.
for D in range(18,101):
    m=D-2
    P=F(m+1,m)
    U=1+F(1,m*(m+1))
    t=F(1,m)
    target2=t*t*P**m
    check(U**2<=P and U**D<=P**m)
    for R in (F(D-1),F(D-1)+F(1,4),F(2*D)):
        check(1+(R+1)/(R**3-1)<=U)
        check(D**2*P**D/(R**3-1)**2<=target2)
        check(D**2*(R/(R-1))**D/(R*(R+1))**2<=target2)
        for s in (R-1,R/U,(R-1+R/U)/2,R,R+1):
            qp=2*(R*R+1)-s*s
            A=max(1,R/s)
            B=max(A,U)
            if A>U:
                check(s*s<qp and s*A==R)
                check(D**2*(R/s)**D/(R*R*qp)<=target2)
            else:
                check(qp*s*s>=(R**2-1)**2)
                check(D**2*U**D/(R**2-1)**2<=target2)
            # actual M product majorant for a neighbor with both kinds of edges
            for j in (0,1,D//2,D-1,D):
                mixed=A**j*U**(D-j)
                check(mixed<=B**D)
                if j:check(D**2*mixed/(qp*s*s*A*A)<=target2)
                if j<D:check(D**2*mixed/(R**3-1)**2<=target2)
print("Coupled length two, long and mixed comparisons verified for D=18 through 100")
t=F(1,16)
P=1+t
y=F(31,25)
z=(y-1)/(y+1)
lo=2*sum(z**j/j for j in [1,3,5])
check(t*P**8*y<(1-P**9*(y-1))*lo)
t=F(1,17)
P=1+t
check(F(4,17)**2*P**37<(F(973,1000)-3*t*P**9)**2)
print("Degree 18 by the variational formula and degree 19 by the coarse JPS estimate checked")
print("Issue 4761 revision checks passed")
