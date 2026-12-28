"""Checks of the folded Fourier identity and exponent bookkeeping."""
from fractions import Fraction as F
from math import pi, sin
import cmath

for m in range(2,36):
    n = 2*m
    z = {j:complex((j%13)-6,j%7-3)/(1+abs(j)**3) for j in range(2,4*n)}
    z.update({-j:v.conjugate() for j,v in z.items()})
    h = complex(m/10,-1/4)
    def term(k):
        a = 2*pi*k/n
        return 8*sin(a/2)**2*h + sum(w*z.get(n-j,0)*4*sin(j*a/2)**2 for j,w in z.items())
    folded = sum(term(k)*(-1)**k for k in range(n))/n
    aliases = sum(w*z.get(n-j,0) for j,w in z.items() if j%n == m)
    assert abs(folded+2*aliases) < 1e-10
a = F(8,57)
b = 2/(1+a)
assert b > F(7,4)
assert 2*b-2-F(10,57)>0
assert 2*(F(1,3**3)+F(1,2*3**2))<F(1,2)
print("34 alias checks, tail estimate and bootstrap powers passed")
