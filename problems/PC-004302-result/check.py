def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
# Verify the normal-ordered product rule for two identical spinless two-site
# systems on all occupation eigenstates of symmetric/antisymmetric modes.
from itertools import product
for occ in product([0,1],repeat=4):
    a,b,c,d=occ
    rho1=Q(a+b,2);rho2=Q(c+d,2)
    g1=Q(a-b,2);g2=Q(c-d,2)
    for u,v in [(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13))]:
        for s,t in [(Q(8,17),Q(15,17)),(Q(7,25),Q(24,25))]:
            check(u*u+v*v==s*s+t*t==1)
            det=(u*u*rho1+v*v*rho2)*(s*s*rho1+t*t*rho2)-(u*s*g1+v*t*g2)**2
            direct=u*u*s*s*a*b+v*v*t*t*c*d+(u*u*t*t+v*v*s*s)*rho1*rho2-2*u*s*v*t*g1*g2
            check(det==direct)
print("64 exact seam product checks passed")
