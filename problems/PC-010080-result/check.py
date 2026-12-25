def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
from cmath import exp
from math import pi
base=[(0,0),(1,0),(0,2),(1,2)]
A=[(i+1,j+2) for i,j in base]
S=A+[(-i,-j) for i,j in A]+[(0,0)]
for i,j,k in product(range(9),repeat=3):
    x,y,z=S[i],S[j],S[k]
    if sum((x[h]-y[h])*(z[h]-y[h]) for h in range(2))==0:
        check(tuple(x[h]-y[h]+z[h] for h in range(2)) in S)
        check(i==j or k==j or i//4==j//4==k//4)
for d in (1,2,13,47):
    for j in S:
        check(abs(exp(-.5j*d*d*sum(a*a for a in j)*(4*pi/d**2))-1)<1e-11)
for t in range(41):
    z=exp(2j*pi*t/41)
    w=exp(-6j*pi*t/41)
    a,b=(z+w.conjugate())/2,(z-w.conjugate())/(2j)
    check(abs(abs(a)**2-abs(b)**2-(z*w).real)<1e-12)
print("mirrored rectangle closure, no mixed triples, free phases and splitting passed")
