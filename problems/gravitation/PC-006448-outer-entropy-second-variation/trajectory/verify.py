"""Exact angular checks. Coefficients in the Legendre basis on a round sphere."""
from fractions import Fraction as F
def inner(h,g):
    return sum(x*y/F(2*j+1) for j,(x,y) in enumerate(zip(h,g)))
def inverse(h,r):
    return [x*r*r/F(1+j*(j+1)) for j,x in enumerate(h)]
for r in (F(1),F(3,2),F(7,3)):
    for degree in (0,1,2,6,20):
        h=[F(1)]+[F((-1)**j,4*2**j) for j in range(1,degree+1)]
        assert sum(map(abs,h[1:]))<1
        loss=inner(h,inverse(h,r))/2
        for c in (2,5,11):
            k=[F(c)]+[0]*degree
            f=inverse([a-b for a,b in zip(k,h)],r)
            outer=inner([a+b for a,b in zip(k,h)],f)/2-r*r*c*c/2
            assert -outer==loss
        if degree==0:
            assert loss==r*r/2
        if degree<4:
            print("radius",r,"degree",degree,"fractional area loss coefficient",loss)
print("45 outer collar checks including constant-data Schwarzschild limit OK")
