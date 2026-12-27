"""Exact checks of the illustrative sphere calculation and parameter counts."""
from fractions import Fraction as F
from math import comb

P = {2: [F(-1,2),0,F(3,2)], 3: [0,F(-3,2),0,F(5,2)]}

def mode(m, ell):
    return sum(F((m+1)*comb(m,i)*(-1)**i, 2**m*(1+i+j))*p
               for i in range(m+1) for j,p in enumerate(P[ell]) if (i+j)%2 == 0)

for m,A in [(1,1),(2,F(7,5))]:
    c = [mode(m,l) for l in (2,3)]
    row = [1+(1+F(l*(l+1),m))*v for l,v in zip((2,3),c)]
    assert row == [A,1]
    def slope(u):
        return 3*A*u - F(15*u*u-3,20)
    assert 3*A-F(3,2)>0
    assert slope(-1)<0<slope(1) and slope(0)==F(3,20)
    lo,hi = (-F(1,16), -F(1,24)) if m == 1 else (-F(1,24),-F(1,32))
    assert slope(lo)<0<slope(hi)
    print("beta",2*m,"averages",*c,"first-order minimizing height in",lo,hi)
for free in (0,1,2):
    N=1 if free<2 else 2
    assert 4*N>2*N+free
print("Checks passed. The generic result is analytical.")
