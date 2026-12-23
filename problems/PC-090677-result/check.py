def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import sqrt,pi,cos,sin
# Explicit occupation matrix elements on a small cyclic momentum group.
# Independent check of all ordering multiplicities in the trial expectation.
for V in (5,6,7,8,9):
    pairs=list(range(1,(V+1)//2))
    z={p:-.03*(p+1) for p in pairs}
    states={}
    for bits in product([0,1],repeat=len(pairs)):
        v=[0]*V
        amp=1.
        for p,b in zip(pairs,bits):
            amp*=z[p]**b/sqrt(1+z[p]**2)
            v[p]=v[V-p]=b
        v[0]=V-sum(v)
        states[tuple(v)]=amp
    check(abs(sum(a*a for a in states.values())-1)<1.e-12)
    direct=pred=0.
    for v,amp in states.items():
        m=V-v[0]
        pred+=amp**2*(v[0]*(v[0]-1)+4*m*v[0]+2*m*(m-1))
        for p in pairs:
            if v[p]: continue
            pred+=4*amp**2*z[p]*sqrt(v[0]*(v[0]-1))
            for q in pairs:
                if v[q]: pred+=4*amp**2*z[p]/z[q]
        for r,s,p in product(range(V),repeat=3):
            q=(r+s-p)%V
            u=list(v)
            if not u[r]:continue
            factor=sqrt(u[r]);u[r]-=1
            if not u[s]:continue
            factor*=sqrt(u[s]);u[s]-=1
            u[q]+=1;factor*=sqrt(u[q])
            u[p]+=1;factor*=sqrt(u[p])
            direct+=amp*factor*states.get(tuple(u),0.)
    check(abs(direct-pred)<1.e-10)
# Check the low-frequency Neumann coefficient bound directly.
for b in (3,7,16,31):
    for p in (.01/b,.1/b,.2/b):
        for j in range(1,b):
            dot=sum(sqrt(2)/b*cos(pi*j*(x+.5)/b)*complex(cos(p*x),sin(p*x)) for x in range(b))
            check(abs(dot)<=2*p*b/j**2)
print("five fixed-number pair expansions and 159 Neumann estimates passed")
