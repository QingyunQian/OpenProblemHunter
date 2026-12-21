"""Periodic 1D check of the test transport sign and cubic Gaussian subtraction."""
import math
from fractions import Fraction as F
pi=math.pi
def w(k):
    return math.sqrt(4+4*math.sin(pi*k)**2)
def vel(k):
    return math.sin(2*pi*k)/w(k)
for N in (31,63,125,251):
    h=1/N
    err=max(abs((w((a+.5)*h)-w((a-.5)*h))/h -2*pi*vel(a*h)) for a in range(N))
    assert err<100*h*h
    print('N',N,'midpoint transport error',err)
# Compare Wick subtraction to direct degree-four quadrature for two normals.
from itertools import product
nodes = [(0.,2/3),(-math.sqrt(3),1/6),(math.sqrt(3),1/6)]
for a,b,c,d in product((-3,1,2),repeat=4):
    residual=0
    for (x,px),(y,py) in product(nodes,repeat=2):
        q=a*x+b*y
        residual+=px*py*(c*x+d*y)*(q**3-3*(a*a+b*b)*q)
    assert abs(residual)<1e-10
print("81 Wick contractions checked by cubature")
# Integrated commutator cost lambda epsilon times tau/epsilon.
for a in (F(1,10),F(1,20),F(1,100)):
    eps=a*a
    assert (a*eps+eps**3)/eps==a+a**4
print('Normalization checks passed.')
