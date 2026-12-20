"""Bound the third derivative tensor and last-angle displacement, all comparisons rational."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from functools import lru_cache
from math import factorial
from stationary import tree,pert,derivatives,fround
from girth5 import DATA
assert __debug__
x=[Q(a,b)for a,b in DATA]
mid=[Q(t)for t in ('.4218611331','.7984024732','.9369806192','1.2179004148','.9191354374','.4713403534')]
for v,t in zip(x,mid):
    u=sum((-1)**j*v**(2*j+1)/(2*j+1)for j in range(61))
    assert abs(2*u-t)+2*v**123/123<Q(1,10**9)
D,A=derivatives(x)
assert A[5][5]<-Q(72,100)-Q(1,10**5)
assert sum((abs(v)+Q(1,10**5))**2 for v in A[5][:5])<Q(1,4)
print('negative last curvature',float(-A[5][5]),'last row norm squared',float(sum(v*v for v in A[5][:5])),flush=True)
h=Q(1,10**12)
@lru_cache(None)
def value(z):
    p=x
    for j,c in enumerate(z):
        for k in range(abs(c)):p=pert(p,j,(h/2 if c>0 else -h/2))
    return tree(p)
total=Q(0)
for I in combinations_with_replacement(range(6),3):
    d=0
    for a,b,c in product([-1,1],repeat=3):
        v=[0]*6
        v[I[0]]+=a;v[I[1]]+=b;v[I[2]]+=c
        d+=a*b*c*value(tuple(v))
    z=fround(d/(8*h**3))
    mult=6
    for j in set(I):mult//=factorial(I.count(j))
    total+=mult*(abs(z)+Q(1,10**5))**2
print('third Frobenius squared bound',float(total),'evaluations',value.cache_info(),flush=True)
assert total<8**2
