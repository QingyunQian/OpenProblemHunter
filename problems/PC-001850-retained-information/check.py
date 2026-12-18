from fractions import Fraction as F
from itertools import product
from collections import defaultdict
def require(v):
    if not v: raise ArithmeticError()
for p in (F(0),F(1,10),F(1,4),F(1,2)):
    for t in (1,2,3):
        T=t+1
        hist=defaultdict(F)
        for path in product(range(2),repeat=2*T+1):
            weight=F(1,2)
            for x,y in zip(path,path[1:]): weight*=p if x!=y else 1-p
            hist[path[:2],path[-2:]]+=weight
        require(sum(hist.values())==1)
        q=(1-(1-2*p)**(2*t))/2
        for (u,v),a in hist.items():
            w=F(1,2)*(p if u[0]!=u[1] else 1-p)*(p if v[0]!=v[1] else 1-p)
            require(a==w*(q if u[1]!=v[0] else 1-q))
print('All 12 two-window models passed exact path marginal and nearest-snapshot factorization')

import math
def h2(x):
    return 0.0 if x in (0.0, 1.0) else -(x * math.log(x) + (1.0 - x) * math.log(1.0 - x))
q1 = (1.0 - (1.0 - 2.0 * 0.01) ** 2) / 2.0
q2 = (1.0 - (1.0 - 2.0 * 0.001) ** 2) / 2.0
s_single = math.log(2.0) - h2(q1)
s_two = 2.0 * math.log(2.0) - h2(q1) - h2(q2)
require(s_single < math.log(2.0) < s_two)
print(f'Extensive-Delta check (p=0.01, p2=0.001, t=1): s_single={s_single:.6f} < log2={math.log(2.0):.6f} < s_two={s_two:.6f}')
