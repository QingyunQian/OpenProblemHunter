"""Visibility-only test and phase calibration. Standard library."""
from math import sin, cos, sqrt, pi
from cmath import exp
from random import Random
rng=Random(173)
s=0.8
c=0.6
def vis(a,u,t):
    return abs(a[0]+a[3]*cos(t)+(u[0]*a[1]+u[1]*a[2])*sin(t))**2
def ft(v,k):
    return sum(x*exp(-2j*pi*k*j/9) for j,x in enumerate(v))/9
def test(a,b):
    err=0.
    for u in [(1,0),(0,1),(1/sqrt(2),1/sqrt(2))]:
        t=[2*pi*j/9 for j in range(9)]
        bv=[vis(b,u,x) for x in t]
        f=[vis(a,u,x)-y*(c*c+s*s*cos(x)**2) for x,y in zip(t,bv)]
        for k in [3,4]:
            assert abs(ft(f,k)+s*s/4*ft(bv,k-2))<1e-12
        err=max(err,max(map(abs,f)))
    return err
def sample():
    return [complex(rng.uniform(-.15,.15),rng.uniform(-.15,.15)) for _ in range(4)]
for _ in range(1000):
    test(sample(),sample())
print("Third and fourth harmonics for 1000 pairs of contractions OK")
for sign in [-1,1]:
    a=[.7*c,0,0,sign*.7j*s]
    b=[.7,0,0,0]
    assert test(a,b)<1e-14
    b[2]=.03j
    err=test(a,b)
    assert err>0
    print("adjoint choice",sign,"perturbed reference max residual %.9g"%err)
rate=2*pi*4.3e14*9.81/299792458**2
print("phase rate, ratio at 5 s, first zero in seconds","%.8g %.8g %.8g"%(rate,abs(cos(2.5*rate)),pi/rate))
