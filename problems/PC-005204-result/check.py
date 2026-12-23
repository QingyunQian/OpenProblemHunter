def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
for d,b in [(2,3),(3,2)]:
    points=list(product(range(b),repeat=d))
    edges=[(i,j) for i,x in enumerate(points) for j,y in enumerate(points[:i]) if sum(abs(t-u) for t,u in zip(x,y))==1]
    for mask in range(1,2**len(points)-1):
        signs=[mask>>i&1 for i in range(len(points))]
        m=min(sum(signs),len(points)-sum(signs))
        s=sum(signs[i]!=signs[j] for i,j in edges)
        check((s*b+m)**d>=m**(d-1)*b**d)
for j in range(4,15):
    for s in range(1,200):
        check(sum(Q(min(s*s,4**k),2**k) for k in range(4,j+1))<=4*min(s,2**j))
print("764 nonconstant small-cube sign fields and 2189 dyadic inequalities passed")
