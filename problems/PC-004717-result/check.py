# SPDX-License-Identifier: Apache-2.0
from math import sqrt,cos,sin,pi,exp
d=2/sqrt(3)
u=pi/(4*d)
P=[]
for sig in (1,-1):
    a,b=0j,1+0j
    for E,t in [(1,u),(-1,2*u),(1,u)]:
        z,x=1+sig*E,d*E
        r=sqrt(z*z+x*x)
        c,f=cos(r*t),-1j*sin(r*t)/r
        a,b=c*a+f*(z*a+x*b),c*b+f*(x*a-z*b)
    assert abs(abs(a)**2+abs(b)**2-1)<1e-13
    P.append(abs(a)**2)
print('populations',*[round(p,9) for p in P])
assert abs(P[0]-P[1]+.75)<1e-13
for lam in (.1,1.,5.):
    # tau=1. Evaluate the causal mean and integrate the current at midpoints.
    N=20000
    charge=0.
    x=0.
    for E in (1.,-1.):
        for _ in range(N):
            x=E+(x-E)*exp(-lam/(2*N))
            charge+=E*E*x/N
            x=E+(x-E)*exp(-lam/(2*N))
    theory=(1-exp(-lam))**2/lam
    assert abs(charge-theory)<2e-9
    print('relaxation',lam,'charge',round(charge,8))
