"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Interval arithmetic for the angular constants.
D=10**18
def rt(x,up=False):
    q=isqrt((x.numerator*D*D)//x.denominator)
    return F(q+int(up),D)
def at(x,up):
    check(0<=x<=F(1,2))
    return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(20+int(up)))
pl=16*at(F(1,5),False)-4*at(F(1,239),True)
ph=16*at(F(1,5),True)-4*at(F(1,239),False)
def ac(x,up):return 2*at(rt((1-x)/(1+x),up),up)
rl=rt(F(8,9));rh=rt(F(8,9),True)
al=ac((1+rh)/2,False)/ph;ah=ac((1+rl)/2,True)/pl
bl=ac(F(11,12),False)/ph;bh=ac(F(11,12),True)/pl
ul=1-F(1,12)/(1+rl);uh=1-F(1,12)/(1+rh)
ql=F(1,2)-3*ac(ul,True)/(4*pl);qh=F(1,2)-3*ac(uh,False)/(4*ph)
zh=(1-rl)/(pl*(1+rl**2))
bound=6*(qh*(3*bh+2*zh)+(F(1,2)-ql)*(4*ah+bh))
check(bound<F(1246,1000))
check(F(92,10)*1246/1346<F(8517,1000))
print("Certified field bound below 1.246 and ratio below 8.517")
print("PC-90546 passed")
