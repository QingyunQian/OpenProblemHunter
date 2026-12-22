"""Exact syndrome and counting tests for the seven-site proof."""
from itertools import combinations,product
H=[sum(1<<i for i in v) for v in [[0,1,2,3],[1,2,4,5],[2,3,5,6]]]
def syndrome(w):
    return tuple((h&w).bit_count()%2 for h in H)
S={0}
for h in H:
    S|={w^h for w in S}
single={syndrome(w):w for w in [0]+[1<<i for i in range(7)]}
assert len(single)==8 and len(S)==8
C={w for w in range(128) if syndrome(w)==(0,0,0)}
assert C==S|{127^w for w in S} and min(w.bit_count() for w in C-{0})==3

def pauli(a,i):
    return (int(a in 'XY')<<i,int(a in 'ZY')<<i)

for i,j in combinations(range(7),2):
    seen=set()
    allowed=[]
    for a,b in product('XYZ',repeat=2):
        x,z=[u^v for u,v in zip(pauli(a,i),pauli(b,j))]
        sx,sz=syndrome(x),syndrome(z)
        assert (sx,sz) not in seen
        seen.add((sx,sz))
        dx=x^single[sx]
        dz=z^single[sz]
        assert dx in C and dz in C
        if dx in S and dz in S:
            allowed.append(a+b)
    assert allowed==['XZ','ZX']
print('All 21 pairs and 189 products passed. Allowed axes: XZ and ZX.')

def feasible(g):
    for m in range(8,g+2):
        for u in range(0,2*(g-m)+1,2):
            for x in range(8):
                for y in range(u//2+1):
                    if x+2*y>u or 7+u-x-y>g:continue
                    if 14<=2*u-x-2*y:
                        yield (g,m,u,x,y)
assert not any(list(feasible(g)) for g in range(13))
w=list(feasible(13))
assert w
print('First counts allowed by the relaxation:',w[0])
