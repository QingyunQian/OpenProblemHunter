def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
# Nonseparable 2 by 2 block in a determinant-one metric.
for a,b in product(range(1,14),range(-5,6)):
    c=F(1+b*b,a)
    determinant=(a*c-b*b)
    check(determinant==1)
    check(a*c-b*b+a*c-b*b+1==3)
# Verify the normalization correction as an exact quadratic identity.
for n in range(2,40):
    u=list(range(1,n+1));v=[(-1)**i*(i+3) for i in range(n)]
    d=F(sum(x*x for x in u),n)
    dp=F(2*sum(x*y for x,y in zip(u,v)),n)
    check(sum((y-x*dp/(2*d))**2/d for x,y in zip(u,v))==sum(y*y for y in v)/d-n*dp**2/(4*d**2))
print("143 metric checks and 38 frame derivative identities passed")
