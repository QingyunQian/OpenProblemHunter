"""Exact finite checks of triangle decimation, spin reversal and local tilts."""
from fractions import Fraction as Q
from itertools import product

signs = (-1, 1)
def wt(a,b,c,p,q):
    return (1-Q(p*q*a*b,4))*(1+Q(p*a*c,2))*(1+Q(q*b*c,2))
for p,q,a,b in product(signs, repeat=4):
    assert sum(wt(a,b,c,p,q) for c in signs)==Q(15,8)
print("16 conditioned triangle sums = 15/8")

def tilt(d,fun):
    z={s:v*fun(*s) for s,v in d.items()}
    return {s:v/sum(z.values()) for s,v in z.items()}
def mix(x,y):
    return {s:(x[s]+y[s])/2 for s in x}
def phase(x,y):
    d={(a,b,c):wt(a,b,c,1,-1)*(1+Q(3*a*x,4))*(1+Q(2*b*y,3))
       for a,b,c in product(signs,repeat=3)}
    return tilt(d,lambda a,b,c:1)
f=lambda a,b,c:1+Q(a*b,7)
g=lambda a,b,c:1-Q(a*c,3)
for z in signs:
    x,y=phase(1,z),phase(-1,-z)
    d=mix(x,y)
    assert all(d[a,b,c]==d[-a,-b,-c] for a,b,c in d)
    assert sum(d[a,b,c]*a*b for a,b,c in d)==Q(z,2)
    assert tilt(d,f)==mix(tilt(x,f),tilt(y,f))
    assert tilt(tilt(d,f),g)==tilt(d,lambda a,b,c:f(a,b,c)*g(a,b,c))
print("two symmetric finite marginals, correlations -1/2 and 1/2, tilt identities OK")
# e > 2, so 3 exp(-10) < 3/1024. Sum from length 1 for a looser bound.
r=Q(3,1024)
bound=8*r*(1+r)/(1-r)**3
assert bound<Q(1,4)
print("Peierls majorant <=",bound,"< 1/4")
print("PASS")
