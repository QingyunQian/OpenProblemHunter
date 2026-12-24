def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
for d in range(3,10):
    for p in range(d+2):
        r=[1]*p+[0]*(d+1-p)
        check((min(1-sum(r)+d*x for x in r)>=0)==(p<=1 or p==d+1))
    check(F(4*d+d*(d-1),d*d*(d+1)**2)==F(d+3,d*(d+1)**2))
for v in product(range(5),repeat=3):
    t=sum(v)
    eig=[4+t]+[4-t+2*j for j in v]
    check(sum(eig)==16)
    check((min(eig)>=0)==(4+v[2]>=v[0]+v[1] and 4-v[2]>=abs(v[0]-v[1])))
print("7 dimensions, projection and moment checks plus 125 qubit pencils passed")
