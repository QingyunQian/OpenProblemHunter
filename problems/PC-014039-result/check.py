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
from itertools import combinations_with_replacement
for w in combinations_with_replacement(range(1,5),5):
    f=[F(sum(w[::-1][:j]),sum(w)) for j in range(6)]
    for s in range(6):
        for t in range(6):
            check(f[s]*f[t]<=f[(s+t+1)//2]**2)
    for j in range(1,10):
        h=F(j,10)
        k=next(i for i,v in enumerate(f) if v>=h)
        check(all(f[s]*f[t]<h*h for s in range(6) for t in range(6) if s+t<=2*(k-1)))
print("exact touch bounds for 56 nonuniform weight lists at nine thresholds")
