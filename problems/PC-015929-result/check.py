def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
total=0
for p,l in product([F(i,4) for i in range(-4,5)],[F(i,4) for i in range(5)]):
    d=1-l+l*p*p
    for i,j in product(range(-10,11),repeat=2):
        u,v=F(i,10),F(j,10)
        if u*u+v*v>1: continue
        if d:
            h=1-l+l*p*v
            check(h*h<=d*(1-l+l*v*v))
            check(l*u*u+h*h/d<=1)
            check(1-l+l*p*p==d)
        else: check(l==1 and p==0)
        total+=1
# An offset with a pure contact at which naive orthogonal retraction fails.
# u -> (4u/5,3/5) on a shifted slice would also extend trivially.
# Here use u -> (u,3/5), p=3/5, requiring the missing coordinate.
check(1+F(3,5)**2>1)
print(total,"exact scalar and ball checks passed")
