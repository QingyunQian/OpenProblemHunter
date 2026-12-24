def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,combinations
for L in (2,3,4,5,6):
    sites=list(product(range(L),repeat=3))
    def adj(x):
        return {tuple((v+s*(j==i))%L for j,v in enumerate(x)) for i in range(3) for s in [-1,1]}
    A={x:adj(x) for x in sites}
    count=0
    for x,y in combinations(sites,2):
        D=(A[x]^A[y])-{x,y}
        check(bool(D))
        count+=1
    for z in sites:
        x=next(x for x in sites if x!=z)
        C={y for y in sites if y!=z and (z in A[x])!=(z in A[y])}
        B=set(sites)-{z}-C
        check(min([B,C],key=len)==A[z])
    print("L",L,"distinguished off-diagonal pairs",count,"all neighbor sets recovered")
# Invert the transfer-momentum symbol independently on a small torus.
from cmath import exp
from math import pi,cos
L=4
grid=list(product(range(L),repeat=3))
for x in grid:
    w=sum(2*sum(cos(2*pi*j/L) for j in q)*exp(2j*pi*sum(i*j for i,j in zip(q,x))/L) for q in grid)/L**3
    check(abs(w-(x in adj((0,0,0))))<1e-12)
print("Fourier symbol inversion passed")
