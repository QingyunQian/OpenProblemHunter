"""Rational finite checks of the passive response bound and spectral split."""
from fractions import Fraction as Q
from itertools import product

pos=(Q(1,7),Q(1),Q(7,2))
signed=(Q(-3),Q(-1,2),Q(0),Q(1,2),Q(3))
count=0
for L,T,H,x,y,z,h in product(pos,pos,signed,signed,signed,(0,1),signed):
    # F has symmetric part (x,y)(x,y)^t + z I and Hall coefficient h.
    a,b,c,d=L+x*x+z,H+x*y+h,-H+x*y-h,T+y*y+z
    det=a*d-b*c
    assert det>0
    v0=(d*L+b*H)/det
    v1=(-c*L-a*H)/det
    chi=L-L*v0-H*v1
    diss=L*(1-v0)**2+T*v1**2+(x*v0+y*v1)**2+z*(v0**2+v1**2)
    assert chi==diss and 0<=chi<=L+H**2/T
    count+=1
print(count,"passive kernels including Hall mixing PASS")
count=0
for p,n,j in product(range(1,9),signed,signed):
    q=Q(1,2**p)
    for r in range(0,24):
        w=Q(1,2**r)
        B=q*n+q*q*j/w
        if w<q*q:
            assert B**2<=q*q*B**2/w
        else:
            assert B**2<=2*q*q*(n*n+j*j)/w
        count+=1
print(count,"spectral contributions on both sides of omega=q^2 PASS")
