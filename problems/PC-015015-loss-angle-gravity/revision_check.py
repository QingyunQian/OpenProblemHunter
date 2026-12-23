"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for gamma,omega in [(1,1),(1,3),(3,1)]:
    z=-1j/complex(gamma,omega)
    for a in (0,pi/6,pi/2):
        w=z/abs(z)*complex(cos(a),sin(a))
        q=z*w.conjugate()
        check(abs(q.real**2/abs(z)**2-cos(a)**2)<1e-14)
        for dy in (-.1,.2):
            check(abs(2*(q*dy-(q*q+abs(q)**2)*.005).real-(2*q.real*dy-2*q.real**2*.01))<1e-14)
    check(isclose(2*gamma*omega*abs(z)**2,gamma*(2*omega/(gamma**2+omega**2))))
print("Issue 5175 revision checks passed")
