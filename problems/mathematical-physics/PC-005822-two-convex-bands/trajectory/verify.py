"""Exact checks for the interpolation residual and cost balance."""
from fractions import Fraction as F
from math import prod, factorial

for m in range(2,25):
    nodes=list(range(1,m+1))
    weights=[prod(F(-z,j-z) for z in nodes if j!=z) for j in nodes]
    assert sum(map(abs,weights))==2**m-1
    for degree in range(m):
        assert sum(w*z**degree for w,z in zip(weights,nodes))==int(degree==0)
    def f(x,y):
        return (x+3)**(m-1)*(1+y**(2*m))+(x**(2*m)+1)*(y-1)**(m-1)
    def h(y):
        return f(0,y)-sum(w*f(z,y) for w,z in zip(weights,nodes))
    for y in range(2*m+1):
        assert h(y)==h(2)*(y-1)**(m-1)
    assert F(1,8)+m*F(1,8*m)==F(1,4)
print("Lagrange exactness and crossed residual, m=2..24, OK")
for d in range(2,33):
    r=F(d,2*d-1)
    assert 1+r/d==(d-r)/(d-1)==F(2*d,2*d-1)
    for k in range(201):
        rho=F(k,50)
        t=max(F(1),(d-rho)/(d-1))
        assert d*t>=d and (d-1)*t>=d-rho
        assert min(1+rho/d,t)<=F(2*d,2*d-1)
        if rho>=1:
            assert t==1
    if d<=6:
        print("dimension",d,"transition power of L",r,"uniform power of V",F(2,2*d-1))
print("Exceptional-set powers and balancing, d=2..32, OK")
