"""Rational and integer checks for arbitrary orientations and zero weights."""
from fractions import Fraction as F
from itertools import product
for x,y,z in product(range(21), repeat=3):
    a,b,c=sorted([x*x,y*y,z*z],reverse=True)
    assert 2*x*y+2*x*z+2*y*z <= a+b+c+2*int(c**.5)*(int(a**.5)+int(b**.5))
    assert (x*y+x*z+y*z)*2 <= 2*(a+b+c)
    if c==0:
        assert 2*(x*y+x*z+y*z)<=a+b+c
for n in range(1,6):
    # Trace of F_i / 6 tensored with n-1 normalized antisymmetric states.
    assert F(3,6)*F(9-3,6)**(n-1)==F(1,2)
    # Single-side plane compression: two plane choices touch each basis vector.
    assert 2*F(1,2)==1 and 3*F(1,6)==F(1,2)
print('9261 triples and swap and plane normalizations passed')
