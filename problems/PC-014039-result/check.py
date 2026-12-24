def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import ceil
for a in range(1,15):
    for b in range(1,15):
        for s in range(a+1):
            for t in range(b+1):
                p,q=F(s,a),F(t,b)
                check((p+q+abs(p-q))/2==max(p,q))
                check(p*q<=min(p,q))
for e in (F(1,10),F(1,8),F(1,4)):
    b=10**6
    a=int(e*e*b/16)
    check(ceil(e*b)-ceil((1-e)*b/2)<0)
    check((e/2)**2*b/2-ceil(F(a,2))>0)
print("all touch counts to 14 cells per register and three robust sign reversals passed")
