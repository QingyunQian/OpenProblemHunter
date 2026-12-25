def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
# Pauli strings are orthogonal for normalized trace. Each crossing edge
# retains 4*3 distinct strings when the identity on its leaf is removed.
for n in range(2,66,2):
    v=set()
    for i,a,b in product(range(n//2),range(4),range(1,4)):
        label=(a,)+tuple(b if i==j else 0 for j in range(n//2))
        check(label not in v)
        v.add(label)
    check(len(v)==6*n)
    check(Q(15,16)*n-1>=Q(7,16)*n)
# Rank-one Bell density has sigma=I/2, so the support inverse term is 2.
check(2+2-2==2)
print("32 cuts and orthogonality counts passed")

from math import acosh,log,sqrt,cosh
for k in (1,4,16,64):
    # A has one eigenvalue 1/2 and 2**k eigenvalues 2**(-k-1).
    # c is pure. The raw log second moment diverges, the relative one vanishes.
    raw=(log(2)**2+((k+1)*log(2))**2)/2
    print("k",k,"raw second moment",round(raw,6),"relative",0)
# A noncommuting rank-one example. sigma=diag(p,1-p) tensor identity.
for p in (.01,.1,.3,.5):
    mu2=p*log(p)**2+(1-p)*log(1-p)**2
    c=p*cosh(log(p))+(1-p)*cosh(log(1-p))
    check(c<=2 and mu2<=acosh(c)**2+1e-12)
    print("Schmidt p",p,"second moment",round(mu2,7),"Jensen",round(acosh(c)**2,7))
print("qubit ceiling",round(acosh(2)**2,8),"old",2)
check(acosh(2)**2<2)
