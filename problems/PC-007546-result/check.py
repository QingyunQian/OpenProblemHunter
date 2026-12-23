def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations,combinations
from math import factorial
for n in range(2,8):
    pairs=list(combinations(range(n),2))
    for p in permutations(range(n)):
        interior={(x,y):sum(p[x]<p[k]<p[y] for k in range(x+1,y)) for x,y in pairs if p[x]<p[y]}
        for k in (0,1,2):
            edges=[(x,y) for (x,y),j in interior.items() if j<=k]
            active={x for x in range(n) if sum(x in e for e in edges)>=2}
            m=len(active)
            check(4*sum(x in active and y in active for x,y in edges)<=m*(m+3*k))
# Markers for all horizontal assignments to two lower and two upper labels.
from itertools import product
for j in (0,1,2,4):
    seen=set()
    for bins in product(range(3),repeat=4):
        pts=[]
        for off,block in ((0,bins[:2]),(10,bins[2:])):
            for i,a in enumerate(block):
                x=a+.2+i*.1
                pts.append((off+x,off+3-x))
        pts.extend((5+i/10,5+i/10) for i in range(j))
        pts.extend((x,20+x) for x in (1,2))
        pts.extend((10+x,-5+x) for x in (1,2))
        E={(a,b) for a,(x,y) in enumerate(pts) for b,(u,v) in enumerate(pts) if x<u and y<v}
        for a,b in product((0,1),(2,3)):
            check(sum((a,c) in E and (c,b) in E for c in range(len(pts)))==j)
        seen.add(frozenset(E))
    check(len(seen)==81)
print('short graph checks through seven labels and 324 marker diagrams passed')
