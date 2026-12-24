# SPDX-License-Identifier: Apache-2.0
"""Exact amplitudes over Z[omega]. Common positive normalizations kept outside."""
from itertools import product
from fractions import Fraction as Q
from collections import defaultdict
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def conj(a):return (a[0]-a[1],-a[1])
def root(t):return ((1,0),(0,1),(-1,-1))[t%3]
def pair_table(d):
    if d==3:return {(i,j):(1,0) for j in range(3) for i in range(j)}
    tab={(i,j):root(0 if (j-i)%5 in (1,4) else 1) for j in range(5) for i in range(j)}
    for k in range(5,d,2):tab[k,k+1]=(2,0)
    return tab
def verify(d):
    tab=pair_table(d)
    norms=sum(mul(a,conj(a))[0] for a in tab.values())
    assert norms==(3 if d==3 else 2*d)
    # input mode j -> physical bin q with integer numerator and denominator t.
    t=2 if d==3 else 1
    V=[[1-2*(j==q) if d==3 else int(j==q) for j in range(d)] for q in range(d)]
    if d==3:
        for i,j in product(range(3),repeat=2):
            assert sum(V[q][i]*V[q][j] for q in range(3))+1==4*(i==j)
    good=0
    for k in product(range(3),repeat=d):
        # Expand each auxiliary configuration and assign input photons to its holes.
        M=defaultdict(lambda:(0,0))
        for (a,b),coeff in tab.items():
            for i,q in [(a,b),(b,a)]:
                for j,r in enumerate(V[q]):
                    if r:M[i,j]=add(M[i,j],mul((r,0),mul(coeff,root(k[i]+2*k[q]))))
        gram=defaultdict(lambda:(0,0))
        for j in range(d):
            rows=[i for i in range(d) if M.get((i,j),(0,0))!=(0,0)]
            for i,l in product(rows,repeat=2):
                gram[i,l]=add(gram[i,l],mul(M[i,j],conj(M[l,j])))
        ok=all(gram[i,l]==(4*int(i==l),0) for i,l in product(range(d),repeat=2))
        assert ok==(d!=3 or len(set(k))==1)
        good+=ok
    prob=Q(good*4*d,t*t*norms*3**d*d*d)
    print('d',d,'photons',d-2,'terms',len(tab),'accepted',good,'swap success',prob)
    assert prob==(Q(1,81) if d==3 else Q(2,d*d))
for d in (3,5,7,9):verify(d)
