"""Boundary block and nonnormality check using integers only."""
from collections import Counter


def add(p,q):
    return p[0]+q[0],p[1]+q[1]


steps = [(1,0),(-1,0),(0,1),(0,-1)]
two = Counter(add(a,b) for a in steps for b in steps)
for L in range(1,36):
    disk = {(x,y) for x in range(-L,L+1) for y in range(-L,L+1) if x*x+y*y<=L*L}
    outside = {add(a,b) for a in disk for b in list(two)+steps} - disk
    assert len(outside) <= 50*L
    for d in list(two)+steps:
        assert sum(add(a,d) not in disk for a in disk)<=len(outside)
    # g+ig^2. Commutator of the two compressed Hermitian parts.
    start, end = (L,0),(L-1,0)
    def ab(p,q):
        return sum(two[(q[0]-x,q[1]-y)] for x,y in (add(p,u) for u in steps)
                   if (x,y) in disk)
    assert ab(start,end) != ab(end,start)
    if L in (1,2,5,10,20,35):
        print(L,len(disk),len(outside),ab(start,end),ab(end,start))
