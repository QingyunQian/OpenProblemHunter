from audit import count,shifted,test
from graphs import graphs
from itertools import product
from fractions import Fraction as F
from math import factorial
from collections import Counter

def exp_bound(x):
    return sum(x**i/factorial(i) for i in range(9))+x**9/factorial(9)/(1-x/10)
for d,h in [(3,5),(4,4),(5,3),(24,2)]:
    t=F(d,(d-1)**h-1)
    assert t*exp_bound((d-1)*t)<F(1,7)
assert exp_bound(F(2,7))<F(4,3)
print('subdivision constants passed')
def value(p,x):
    out=0
    for a in p:out=out*x+a
    return out
total=0
for g in graphs(6):
    a=count(g)
    for q in range(1,5):
        actual=sum(all(not(g[i]>>j&1) or c[i]!=c[j] for i in range(len(g)) for j in range(i)) for c in product(range(q),repeat=len(g)))
        assert value(shifted(a,7,4),F(q)-F(7,4))==4**len(g)*actual
        total+=1
print('direct coloring counts',total)
rows=Counter()
for line in open('counts.txt'):
    r=line.split()
    if not r[0].isdigit():continue
    n,d,kind,k,f=r
    rows[kind,k]+=int(f)
assert sum(rows.values())==273191
assert all(int(k)>=1 or kind in ('clique','cycle') for kind,k in rows)
print(rows)
