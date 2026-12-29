"""Finite exact checks of the Bernstein polynomial and escaping limit."""
from fractions import Fraction as Q
from itertools import product

count=0
for V,U,Y in product((Q(1),Q(1,2),Q(1,137)),(Q(0),Q(1,9),Q(3),Q(23)),(Q(0),Q(2),Q(19))):
    a=Q(4,3)+V
    ap=-V
    M11=a*Y/2
    M22=1-U-M11
    contracted=2*(M11**2+M22**2)+2*Y-4*U*Y-a*Y*(1-U)+(-a*a-ap)*Y**2
    collected=2*(1-U)**2+(3*a-4)*Y*U+(2-3*a)*Y+V*Y**2
    assert contracted==collected and 3*a-4==3*V
    count+=1
print("Bernstein polynomial fixtures:",count)
# x=p.dot(direction).  l(x)=-log((1-x)/2), Delta l=1 off the pole.
for k in range(-9,10):
    x=Q(k,10)
    assert (1-x*x)/(1-x)**2-2*x/(1-x)==1
# First moment parallel to p divided by 2*pi, integrate x*(1-x)/2.
moment=-Q(1,2)*Q(2,3)
assert moment==-Q(1,3)
print("escape moment / (2*pi):",moment)
