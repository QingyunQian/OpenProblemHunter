"""Exact auxiliary bounds for the proof. No trajectory sampling."""
from fractions import Fraction as Q
from math import factorial
from itertools import product
from collections import Counter
r=Q(1,10**6)
delta=Q(1,64)
# exp(20) and exp(1/3). The latter is below the geometric sum.
assert 21*10**6<sum(Q(20**i,factorial(i)) for i in range(40))
assert 4/(1-Q(1,3)) < 8
# Multiaffine interpolation and flat directions
def M(a,b,c):
    return (a+b+c-a*b*c)*Q(1,2)
for x in product((-1,1),repeat=3):
    assert M(*x)==(1 if sum(x)>0 else -1)
for a in (-1,1):
    assert M(a,a,0)==M(a,a,1)==M(a,a,-1)==a
# Deterministic margins
assert Q(1,8)+4*delta<Q(1,2)
assert r*(1+1+2*delta+1)+2*delta<Q(1,8)
# During pin: rR+2+w. During write the other register contributes
# at most 8*(rR+5+2w) per interaction to its input.
assert 2+2+8*3*5<=128
assert 1+8<=32 and 2+16<=32
assert 128/(1-96*r)<129
assert 129*r<1-delta
assert 3+96*r/(1-96*r)<4
print('all stage, memory and threshold inequalities passed')
# K on the torus, with neighbor coincidences counted.
for L in (1,2,3,5,8):
    sites=list(product(range(L),repeat=2))
    rows={}
    cols=Counter()
    for i,j in sites:
        rows[i,j]=Counter([(i,j),((i+1)%L,j),(i,(j+1)%L)])
        cols.update(rows[i,j])
    assert set(cols.values())=={3}
    assert all(sum(x.values())==3 for x in rows.values())
print('row and column sums checked including coincident sites')
# Elementary parameters for a joint exponential moment
# P(B>u) <= 16 exp(-u^2/40) gives E exp(B^2/80)<=17.
assert 1+16==17
assert Q(1,80*16*4)==Q(1,5120)
assert 4*Q(1,5120)*16<=Q(1,80)
print('quadratic exponent for the Brownian noise weights',Q(1,5120))
