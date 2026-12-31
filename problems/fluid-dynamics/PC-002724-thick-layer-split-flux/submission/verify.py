"""Finite Fourier diagnostics with a zero tail at 8N+1."""
from math import fsum
from fractions import Fraction as Q

e=[Q(x,25) for x in (9,12,20)]
p=[Q(x,5) for x in (4,-3,0)]
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
assert dot(e,e)==dot(p,p)==1 and dot(e,p)==0
print('m   b2/b1   shear input   low flux   flux at sqrt(N)   total budget error')
for m in (2,4,8,16,32):
    N=m*m
    for i,w in enumerate((25*m**3,25*m**3,25*m)):
        assert (w*e[i]).denominator==(w*p[i]/N).denominator==1
    q=1/N
    v=N**-3
    M=8*N
    r=[0.]*(M+2)
    for n in range(M,1,-1):r[n]=1/(2*v*(n*n+q*q)+r[n+1])
    b=[0.,1+v*q*q]
    for n in range(2,M+2):b.append(r[n]*b[-1])
    F=v*(1+q*q)*b[1]+(1+b[2])/2
    shear=v*N*N/2
    A2=(1-shear)/(F*b[1])
    low=A2*b[1]/2
    def flux(k):
        return 1-shear-low-A2*v*fsum((n*n+q*q)*b[n]**2 for n in range(1,k+1))
    err=abs(flux(M))
    assert err<1e-10
    diff=abs(b[1]**2-b[2]**2)
    bound=2*v*((4+q*q)*b[1]*b[2]+fsum((2*n+1)*b[n]*b[n+1] for n in range(2,M)))
    assert diff<=bound+1e-11
    print(m,*('%.9g'%x for x in (b[2]/b[1],shear,-low,flux(m-1),err)))
assert abs(low-.5)<.002 and abs(flux(m-1)-.5)<.002
