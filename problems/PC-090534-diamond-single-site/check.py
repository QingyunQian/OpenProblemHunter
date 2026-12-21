"""Integer checks for highest-weight edge tests and continuation counts."""
from itertools import product
from math import comb, factorial
from collections import defaultdict


def highest(r):
    # key = down-boson degrees at endpoints, both of total degree four
    return {(j,r-j):(-1)**j*comb(r,j) for j in range(r+1)}


def lower(v):
    out=defaultdict(int)
    for (m,n),c in v.items():
        out[m+1,n]+=c*(4-m)
        out[m,n+1]+=c*(4-n)
    return out


for ell in range(1,5):
    for r in (ell,ell-1):
        if not r:
            continue
        v=highest(r) if r==ell else lower(highest(r))
        coeff=v[ell,0]*factorial(ell)
        flip=v[0,ell]*factorial(ell)
        assert coeff and flip==(-1)**r*coeff
        print('rank',ell,'deficit',r,'two amplitudes',coeff,flip)
steps=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
for a in range(4):
    valid=0
    for word in product(range(4),repeat=6):
        ss=(a,)+word
        if any(u==v for u,v in zip(ss,ss[1:])):
            continue
        pos=(0,0,0)
        edges=set()
        for i,j in enumerate(ss):
            nxt=tuple(x+(-1)**i*y for x,y in zip(pos,steps[j]))
            edges.add((pos,nxt) if i%2==0 else (nxt,pos))
            pos=nxt
        valid+=len(edges)==7
    print('after edge',a,valid,'of',3**6)
    assert valid<=3**6-6
