if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
def ln12(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    n=20
    low=2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return low, low+2*z**(2*n+1)/((2*n+1)*(1-z*z))
a,b=ln12(F(2))
def minus_log2(x):
    assert 0<x<=1
    j=0
    while x<1:
        x*=2
        j+=1
    l,u=ln12(x)
    return j-u/a,j-l/b
def H(p):
    assert sum(p)==1
    return tuple(sum(x*minus_log2(x)[i] for x in p if x) for i in (0,1))
labels=[(0,0),(1,0),(1,1),(0,1)]
for v,L,R in [((700,280,10,10),-7299,215382),((684,300,8,8),-7328,133283)]:
    p=[F(t,1000) for t in v]
    C,Y=defaultdict(F),defaultdict(F)
    for i,j in product(range(4),repeat=2):
        x,z=labels[i]
        u,w=labels[j]
        C[x,u,z^w]+=p[i]*p[j]
        Y[x^u]+=p[i]*p[j]
    a0,a1=H(p)
    c0,c1=H(C.values())
    y0,y1=H(Y.values())
    l,u=(1+y0-c1)/2,(1+y1-c0)/2
    assert F(L,10**6)<1-a1<=1-a0<F(L+1,10**6)<0
    assert 0<F(R,10**8)<l<=u<F(R+1,10**8)
    print(v,'center x 1e6 in', (L,L+1),'two-use rate x 1e8 in',(R,R+1))
