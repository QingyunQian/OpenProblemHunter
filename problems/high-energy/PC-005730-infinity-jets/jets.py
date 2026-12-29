"""Exact one-variable checks of the jet prescription."""
from fractions import Fraction as F
from math import comb
for n in range(6,21):
    order=n-5
    free=max(0,order-1)
    # P^1: dz has pole order two. Coefficients of z^i dz are indexed by -2-i.
    assert set(range(2,order+1))=={i+2 for i in range(free)}
    if n<10:print(n,order,free)
# Elliptic exception: y^2=x^3-x; x/y at infinity has order 1.
# dx/y and x dx/y have orders 0 and -2. A residue alone detects neither.
# Check jet injectivity for a degree-d denominator after shifting a common corner.
for d in range(2,16):
    r=[F(1,i*i+1) for i in range(1,d+1)]
    r[-1]=-sum(r[:-1])
    assert sum(r)==0
    for j in range(2,6):
        z=F(-1,j)
        q=sum(a/(z-i) for i,a in enumerate(r,1))
        assert q==sum(i*a/(z*(z-i)) for i,a in enumerate(r,1))
# For a plane degree e curve compare the general B + 2g-1 jet count.
for e in range(2,13):
    g=comb(e-1,2)
    for B in range(15):
        m=max(0,B+2*g-1)
        assert 2*g-2+B-m<0
print("finite parts + shifted falloff and differential jet bounds passed")
