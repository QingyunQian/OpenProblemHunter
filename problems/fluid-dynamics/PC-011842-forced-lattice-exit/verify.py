"""Rational checks for the drift/killing inequalities. These are
generic constants, not estimated physical rates."""
from fractions import Fraction as F
for q in [F(1,2),F(1,32),F(1,100)]:
    for b in [F(1,10),F(1),F(17,3)]:
        R=4*(1+b)/(1-q)
        for p in [F(1,2),F(1,10),F(1,10**9)]:
            a=p/(2*(1+b))
            gap=(1-q)*R-b
            eps=min(p/(2*(1+a*R)),a*gap/(1+a*R))
            # In the low ball the worst upper ratio is bounded
            # using absolute gap p-ab, and V <= 1+aR.
            assert p-a*b>=eps*(1+a*R)
            # Outside it, both intercept at R and slope work.
            assert a*gap>=eps*(1+a*R) and (1-q)>eps>0
            for x in [F(0),R/2,R,2*R,1000*R]:
                bound=1-p*(x<=R)+a*(q*x+b)
                assert bound<=(1-eps)*(1+a*x)
print("27 analytic drift/killing examples, 135 endpoint and interior checks")
# On the specified horizontal cell, k=(20,0,0) lies in the shell.
# A transverse polarization is divergence free and its self-advection vanishes.
from itertools import product
for sign in [-1,1]:
    k=(sign*20,0,0)
    u=(0,1,0)
    assert 20**2<=sum(x*x for x in k)<=22**2
    assert sum(x*y for x,y in zip(k,u))==0
    for a,b in product(range(-4,5),repeat=2):
        assert k[:2]!=(a,b)
print("Shell shear orthogonal to the low rectangular block, either sign")
