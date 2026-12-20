if not __debug__:
    raise SystemExit("Enable assertions")
"""Finite identities behind the field estimates, not a Gibbs sampler."""
from math import pi,sin,cos
from cmath import exp
from random import Random
from itertools import product
from fractions import Fraction as Q
rng=Random(4060)
err=[]
for d in [1,2,3]:
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    def add(a,b):return tuple(x+y for x,y in zip(a,b))
    null=(0,)*d
    waves=[k for k in product(range(-2,3),repeat=d)if any(k)]
    points=[tuple(rng.random()*2*pi for _ in range(d))for _ in range(9)]
    def eta(k):return sum(exp(-1j*dot(k,x))for x in points) if any(k) else 0
    # unit Haar measure on a torus of side 2*pi
    test={(1,)*d:.5,(-1,)*d:.5,null:1.5}
    def psi(x):return sum(v*exp(1j*dot(k,x))for k,v in test.items())
    for s in [-1.8,0.,d-1]:
        coeff={k:1j*k[0]*dot(k,k)**((s-d)/2) for k in waves}
        def kernel(x,y):return sum(b*exp(1j*(dot(k,x)-dot(k,y)))for k,b in coeff.items())
        direct=sum(psi(x)*kernel(x,y) for x in points for y in points if x!=y)
        pair=sum((psi(x)-psi(y))*kernel(x,y)for x in points for y in points)*.5
        linear=len(points)*sum(test.get(k,0)*b*eta(k) for k,b in coeff.items())
        quadratic=sum(t*b*eta(k)*eta(tuple(-z for z in add(k,h)))
                      for k,b in coeff.items()for h,t in test.items())
        err.extend([abs(direct-pair),abs(direct-linear-quadratic)])
        # differentiate the potential energy under x_i -> x_i+u psi(x_i)e1
        def energy(u):
            moved=[(x[0]+u*psi(x).real,)+x[1:]for x in points]
            return .5*sum(dot(k,k)**((s-d)/2)*abs(sum(exp(1j*dot(k,x))for x in moved))**2 for k in waves)
        h=1.e-5
        assert abs((energy(h)-energy(-h))/(2*h)-direct)<5.e-6
assert max(err)<1.e-9
print('9 force, pair and spectral decompositions plus finite differences')
# Test the polynomial split of a band-limited field against independent
# signed measures. Coefficients need not be small.
for m in range(7):
    A=[Q(10)**(3+i)for i in range(m+1)]
    diff=[Q((-1)**i,i+2)for i in range(m+1)]
    poly=lambda a,x:sum(t*x**j for j,t in enumerate(a))
    x=[Q(i,13)for i in range(-15,16)]
    w=[Q(rng.randint(-17,17),200) for _ in x]
    M=[sum(v*y**j for y,v in zip(x,w))for j in range(m+1)]
    left=sum(v*(poly(A,y)+poly(diff,y)+y**(m+1))for y,v in zip(x,w))
    assert left==sum(a*z for a,z in zip(A,M))+sum(v*(poly(diff,y)+y**(m+1))for y,v in zip(x,w))
print('7 exact polynomial extractions')
for d in range(1,11):
    for s in [Q(-199,100),Q(-1),Q(0),Q(d-1)]:
        alpha=d-s
        m=d+1
        assert d+2-alpha>0 and 2*(m+2)-alpha>0 and alpha>=1
print('40 infrared exponent checks')
