"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
signs=list(product((-1,1),repeat=4))
pairs=list(combinations(range(4),2))
r={(i,j):cos((i-j)*pi/12)/2 for i,j in pairs}
def f(s):return sum(v*s[i]*s[j] for (i,j),v in r.items())
lo=max(-1-f(s) for s in signs if prod(s)==1)
hi=min(1+f(s) for s in signs if prod(s)==-1)
check(lo<=hi)
p={s:(1+f(s)+(lo+hi)/2*prod(s))/16 for s in signs}
check(min(p.values())>=0 and isclose(sum(p.values()),1))
for i,j in pairs:
    check(isclose(sum(q*s[i]*s[j] for s,q in p.items()),r[i,j]))
    val=sum((1/32+(1/4 if abs(sum(s))==4 else 0))*cos((s[i]-s[j])*pi/2+(i-j)*pi/12) for s in signs)
    check(isclose(val,r[i,j]))
print("Four-sign correction law",min(p.values()),max(p.values()))
print("PC-90584 passed")
