def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
# Scalar fibers test both eliminations, using z=i with exact integer factors
for h,d,v in product([-4,-1,1,4],[-3,0,2],[-2,0,5]):
    z=1j
    a=h+d*d*v-z;b=d*v;c=v-z
    det=a*c-b*b
    k=h-z*(1+d*d)
    schur=v-z-z*z*d*d/k
    q=v/(v-z)
    p=h-z*(1+d*d*q)
    check(abs(det-k*schur)<1e-12 and abs(det-c*p)<1e-12)
    check(abs(a/det-1/c-q*d*d*q/p)<1e-12)
# Check scalar nature of self-dual blocks and cone signs.
for a,b,c,d in product(range(-2,3),repeat=4):
    check(((a,b,c,d)==(d,-b,-c,a))==(a==d and b==c==0))
for m in (-.9,-.001,.001,.9):
    check(sum(m+2-x-y<0 for x,y in product((-1,1),repeat=2))==int(m<0))
print('36 Schur checks, 625 transpose tests, 4 cone signs passed')
