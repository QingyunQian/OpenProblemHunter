from itertools import product
from math import exp
# Small one-dimensional check of exact equality below a domain boundary.
# The bulk coexistence proof uses three dimensions.
def variance(n,d):
    Z=m2=0.
    for s in product((-1,1),repeat=n):
        w=exp(sum(s[j-1]*s[j] for j in range(1,n) if j%d))
        Z+=w;m2+=w*sum(s)**2
    return m2/Z
for n in (2,3,4,8,12):
    x=variance(n,4);y=variance(n,100)
    if n<=4 and x!=y:raise ArithmeticError
    if x>4*n+1e-9:raise ArithmeticError
    if n%4==0 and abs(x-n/4*variance(4,4))>1e-8:raise ArithmeticError
    print(n,"response per site",x/n,y/n)

from fractions import Fraction as Fr
from math import log,sqrt
for m in (Fr(1,2),Fr(3,4)):
    for w in (Fr(1,2),Fr(1,4),Fr(1,10)):
        law=[(m,w),(-m,1-w)]
        y=sum((a-b)**2*p*q/2 for a,p in law for b,q in law)
        if y!=4*w*(1-w)*m*m:raise ArithmeticError
        V=int(8/y)+1
        gap=float(y-Fr(8,V))
        n=int(8*log(20)/gap**2)+1
        if not 0<2*sqrt(2*log(20)/n)<gap:raise ArithmeticError
print("6 exact paired moments and positive finite-record margins verified")
