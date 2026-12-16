"""Offline schedule audit adapted from PC-90086 check_small.py (Apache-2.0)."""
from itertools import combinations
from math import comb
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError('Enable assertions')

group=[tuple(map(int,row.split())) for row in Path(sys.argv[1]).read_text().splitlines()[1:18]]
assert len(set(group))==17 and all(set(p)==set(range(17)) for p in group)
def mask(s):
    return sum(1<<v for v in s)
def reps(size):
    return {min(mask(p[v] for v in s) for p in group)
            for s in combinations(range(17),size)}

def degrees(n,budget=30,limit=30):
    if n==0:
        yield ()
    else:
        for w in range(3,min(limit,budget-3*(n-1))+1):
            for rest in degrees(n-1,budget-w,w):
                yield (w,)+rest

R={i:len(reps(i)) for i in (3,4)}
assert all(17*R[i]==comb(17,i) for i in R)
for s,limit in ((5,6),(6,5),(7,4)):
    profiles=list(degrees(s))
    assert all(d[4]<=limit for d in profiles)
    print(f's={s} profiles={len(profiles)} maximum 5th degree={max(d[4] for d in profiles)}')
print('s=1..7 systems',R[4],'inserts',R[4]*13*(948+228),'queries',R[4]*(13*948+78*228**2))
assert all(sum(x>=5 for x in d)<=3 for d in degrees(8))
placements=set()
put=probe=0
for j in range(1,11):
    put+=j*228**2
    probe+=(11-j)*228**2
    for a,b in combinations(range(j+1),2):
        for k in range(j+2,13):
            placements.add((a,b,j+1,k))
assert placements==set(combinations(range(13),4))
assert put==probe==55*228**2
print('s=8 systems',R[4],'placements',len(placements),'inserts and queries each',R[4]*put)
assert all(sum(x>=4 for x in d)<=3 for d in degrees(9))
assert list(degrees(10))==[(3,)*10]
for s,r,systems in [(9,14,R[3]),(10,13,3)]:
    placements=set()
    put=probe=0
    for first in range(3,r-2):
        put+=comb(first-1,2)
        probe+=comb(r-first-1,2)
        for left in combinations(range(first),3):
            for right in combinations(range(first+1,r),2):
                placements.add(left+(first,)+right)
    assert placements==set(combinations(range(r),6))
    assert put==probe==comb(r-3,3)
    assert 48*r<=1024
    print(f's={s} systems',systems,'placements',len(placements),'inserts and queries each',systems*put*48**3)
cover=(139,531,39)
assert all(m.bit_count()==4 for m in cover)
for occupied in combinations(range(17),10):
    assert any(any((mask(p[v] for v in occupied)&m)==m for m in cover) for p in group)
print('All',comb(17,10),'ten-sets contain a translate of a free mask from',cover)
