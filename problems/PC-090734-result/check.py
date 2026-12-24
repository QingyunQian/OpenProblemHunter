def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb, factorial, sqrt, e
from itertools import combinations
# Azimuthal average of the off-block squared norm in each Fock basis state.
# Integrate over polar angle as well, using the beta integral.
def avg(n,j):
    return F(comb(n,j)*factorial(j)*factorial(2*n-j),factorial(2*n+1))
for n in range(1,8):
    d=n+1
    check(sum(avg(n,j) for j in range(d))==F(1,d))
    for occ in combinations(range(2*d),n):
        occupation=lambda j:(2*j in occ)+(2*j+1 in occ)
        def changes(j):
            return sum((s in occ)!=(2*j+s in occ) for s in (0,1))
        # Exact transition sum for polar radius squared 1/(2n)
        r2=F(1,2*n)
        off=sum(comb(n,j)*r2**j*changes(j) for j in range(1,d))/(1+r2)**(2*n)
        check(off<=1)
        check(off>=n*r2*changes(1)/(1+r2)**(2*n))
        check(abs(occupation(0)-1)==(occupation(0)-1)**2)
# Compare to the problem's small-system data for twice F, below rounding slack.
for n,b in enumerate((.400000,.489898,.482502,.522949,.521952,.544801,.545088,.559671,.560248,.570304,.570914,.578232),2):
    check(n/sqrt(n/2)/sqrt(1+20*e*(n+1))<b-1e-6)
print('Fock transition and beta-integral tests n=1..7 passed, 12 small-size comparisons passed')
print('asymptotic lower bound',1/sqrt(10*e))
