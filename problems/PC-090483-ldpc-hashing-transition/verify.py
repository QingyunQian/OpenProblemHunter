if not __debug__:
    raise SystemExit("Enable assertions")
from math import log2, sqrt, isqrt, prod
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
def H(p):
    return -sum(x*log2(x) for x in p if x)
def gap(p):
    return 2*log2(sum(sqrt(x) for x in p))-H(p)
def add(a,b):
    return tuple(x^y for x,y in zip(a,b))
def span(g):
    s=[(0,)*4]
    for v in g:
        s += [add(a,v) for a in s]
    return s
def cost(S):
    cells=defaultdict(list)
    for e in product(range(4),repeat=4):
        cells[min(add(e,g) for g in S)].append(prod(P[x] for x in e))
    return sum(sum(c)*gap([p/sum(c) for p in c]) for c in cells.values())
# Order I, X, Z, Y. The three checks commute.
G=[(2,2,0,0),(0,0,2,2),(1,1,1,1)]
P=[.88,.04,.04,.04]
whole=cost(span(G))
packed=cost(span(G[:2]))
single=cost(span(G[:1]))
onepair=(P[0]**2+P[2]**2)*gap([x*x/(P[0]**2+P[2]**2) for x in (P[0],P[2])])
assert whole+1e-12>=packed>=2*onepair>0
assert abs(packed-2*single)<1e-12
print('whole, packed, selected pair floor: %.8f %.8f %.8f'%(whole,packed,2*onepair))
# Exact sign test at total error 37/200. Bound sqrt downwards.
p=F(37,200)
z=(1-p)*p/3
D=10**8
u=F(isqrt((z*D**2).numerator//(z*D**2).denominator),D)
assert u*u<=z<(u+F(1,D))**2
B=2*u+2*p/3
A=1-4*p/3
m=4096
assert (B/A**2)**(2*m)>2**38*(m+1)**4
# H(P)<1 iff ((163/200)^163 (37/600)^37) > 2^-200.
assert (1-p)**163*(p/3)**37>F(1,2**200)
print('p=37/200, check weight',2*m,'certified ratio > 2^38')
