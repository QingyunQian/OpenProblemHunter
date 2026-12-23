"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for n,d,m in [(6,2,3),(4,3,4),(3,4,4)]:
    S=[x for x in product(range(d),repeat=n) if sum(x)==m]
    reach={S[0]};edges=thin=0
    for x,y in combinations(S,2):
        if sum(abs(a-b) for a,b in zip(x,y))!=2:continue
        i,j=[k for k in range(n) if x[k]!=y[k]]
        fiber=[v for v in S if all(x[k]==v[k] for k in range(n) if k not in (i,j))]
        for k in (i,j):check([v for v in fiber if v[k] in (x[k],y[k])]==[x,y])
        if x in reach:reach.add(y)
        edges+=1;thin+=len(fiber)==2
    check(len(reach)==len(S) and (d!=2 or thin==edges))
    print(n,d,len(S),edges,thin)
for r in [1,.4,.07]:
    t=atan(r);s=sin(2*t);a=2*cos(2*t)/sqrt(1+s*s)
    check(isclose(a*cos(2*t)+2*sqrt(1+s*s),sqrt(8+2*a*a)))
print("PC-90575 passed")
