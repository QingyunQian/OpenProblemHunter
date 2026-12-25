def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
# Three bits and two correlated cells. Rational sin^2 parameters
# chosen inside the proven bounds. Enumerate the entire record law.
def raw(bits,p):
    return prod(p[j] if x else 1-p[j] for j,x in enumerate(bits))
def prod(xs):
    y=F(1)
    for x in xs:y*=x
    return y
def dist(on):
    z=[F(on,600),F(on,600),F(1,600)]
    out={}
    for h in product((0,1),repeat=3):
        ref=raw(h,z)
        sig=sum(raw(h,[k*x for x in z]) for k in (5,8))/2
        out[h]=sig-ref+int(not any(h))
    check(min(out.values())>=0 and sum(out.values())==1)
    return out
p,q=dist(0),dist(1)
for bit in (0,1):
    check(sum(v for h,v in p.items() if h[2]==bit)==sum(v for h,v in q.items() if h[2]==bit))
print("two switch settings, all histories positive or zero, remote marginal invariant")
check((2-F(8,600))**2*F(91,100)>1)
for n in range(1,12):
    active=F(2,3)
    for j in range(n):
        active=active*F(3,5)/(1-active*F(2,5))
    check(active==2*F(3,5)**n/(1+2*F(3,5)**n))
print("11 exact posterior updates for the split reference")
