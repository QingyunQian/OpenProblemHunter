"""Rational inequalities and direct geometric checks for the WDM example."""
from fractions import Fraction as F
from math import sqrt, log2, cos, sin, e, pi
from cmath import exp
eps, a, sigma = F(1,10000), F(1,100), F(1,5000)
D2 = (eps/2)**2+a*a*(1+eps)
assert (2*(a-a**3/6))**2 > D2
umax = eps/2+(3*a)**2/2
vmax = (1+eps/2)*3*a
assert umax <= F(5,10000) and vmax <= F(30002,1000000)
S = (1+(umax/(2*sigma))**2)*(1+(vmax/(2*sigma))**2)
# pi < 22/7 and e < 2.719 imply 2*pi*e < 17.1
assert 2*F(22,7)*F(2719,1000) < F(171,10)
assert S < (a*(1-a*a/2)/sigma)**4/F(171,10)**2

eps, a, sigma = map(float,(eps,a,sigma))
u, v = sqrt(1+eps)-cos(3*a), sqrt(1+eps)*sin(3*a)
L = log2(a*cos(a)/(sigma*sqrt(2*pi*e)))
U = .5*log2((1+(u/(2*sigma))**2)*(1+(v/(2*sigma))**2))
print(f"direct slope <= {sqrt(D2):.9f}, cross chord >= {2*sin(a):.9f}")
print(f"axis >= {L:.8f}, sum <= {U:.8f}, shortfall >= {2*L-U:.8f} bits/use")

def mean(x,y):
    return sqrt(1+eps*x)*exp(1j*a*(x+2*y))
for iy in range(11):
    for ix in range(51):
        for iz in range(ix+1,51):
            x,y,z = ix/50,iy/10,iz/50
            assert abs(mean(x,y)-mean(z,y)) < abs(mean(y,x)-mean(y,z))
print("all sampled conditional distance comparisons passed")

# Discrete analogue of the uniform aggregate phase law.
for m in (3,7,29):
    counts = [0]*m
    for i in range(m):
        for j in range(m):
            counts[(i+j)%m] += 1
    assert counts == [m]*m
print("uniform aggregate phase grids passed")
