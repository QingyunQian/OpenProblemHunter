"""Exact determinant and dyadic kernel checks."""
from itertools import product
from fractions import Fraction as F
def det2(x,y):
    return x[0]*y[1]-x[1]*y[0]
def v(x):
    a,b=x
    return (a*a,a*b,b*b)
def det3(x,y,z):
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3]) for i in range(3))
vec=list(product(range(-3,4),repeat=2))
for u,w,z in product(vec,repeat=3):
    assert det3(v(u),v(w),v(z))==det2(u,w)*det2(u,z)*det2(w,z)
for n in range(1,81):
    for h in range(n+1):
        # Dyadic h=2^h and shell radius 2^n.
        assert sum(F(2**i,2**n)*(n-i+1) for i in range(h+1))<=F(2**h,2**n)*(2*(n-h)+4)
print(len(vec)**3,'determinants and all dyadic scales through 2^80 passed')
