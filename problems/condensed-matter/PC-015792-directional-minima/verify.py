"""Exact separation certificate and comparison of all eight-layer words."""
import itertools
from fractions import Fraction as Q
from math import comb
import sympy as s
a,b,v,T,U,X,Y,Z=s.symbols('a b v T U X Y Z',positive=True)
sol=s.solve([a*X+Z-Y-v*U/b,b*X-Z-Y-v*T/a,2*Y-(a-b)*Z],[X,Y,Z],dict=True)[0]
assert s.cancel(sol[Z]-2*v*(U-T)/((a-b)**2+2*(a+b)))==0
eps=Q(1,10**10)
t=48*eps
u=t*t*(2-t)/(1-t)**2
err=(2*t*u+u*u)/eps**2
assert err<Q(1,20000)
print('row bound',float(err))
out=[]
for loc in itertools.combinations(range(8),4):
    w=''.join('A' if j in loc else 'B' for j in range(8))
    h=sum(x!=y for x,y in zip(w,w[1:]+w[:1]))
    out.append((w,h,1/(2+Q(h,4)),Q(1,2)+Q(h,32)))
assert len(out)==70
for d in [2,3]:
    levels=sorted({a[d] for a in out})
    assert len(levels)==4
    for x,y in zip(levels,levels[1:]):
        assert x+2*err<y*(1-4*err)
    z=levels[0]
    print('axis',d,'interval',float(z*(1-4*err)),float(z+2*err))
    print('minimizers',[a[0] for a in out if a[d]==z])
    assert z==[Q(1,4),Q(9,16)][d-2]
    assert abs(z*4*err)<Q(1,1000)
rx=sum(Q(comb(4,j),8+j) for j in range(5))
assert (1-4*err)/3>Q(33,100) and (1-4*err)/rx>Q(60,100)
print('alloy lower bounds',float((1-4*err)/3),float((1-4*err)/rx))
