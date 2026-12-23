def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import combinations
from math import log
for m in range(3,10):
    for n in range(2,m+1):
        subsets=list(combinations(range(m),n))
        check(Q(sum(0 in s for s in subsets),len(subsets))==Q(n,m))
        check(Q(sum(0 in s and 1 in s for s in subsets),len(subsets))==Q(n*(n-1),m*(m-1)))
for p in ([.1,.2,.7],[.05,.35,.6],[.2,.3,.5]):
    for b in range(1,20):
        w=[(p[i],p[j],(1+i+3*j+b*i*j)**2) for i in range(3) for j in range(3)]
        x=sum(a*c for a,d,c in w)
        y=sum(d*c for a,d,c in w)
        check(sum(a*c*log(a/d) for a,d,c in w)>=x*log(x/y)-1e-10)
print("35 exact sector-retention tests and 57 numerical log-sum tests passed")
