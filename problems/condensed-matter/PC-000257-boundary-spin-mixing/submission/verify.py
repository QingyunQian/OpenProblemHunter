"""S3 Schmidt blocks and local cut cancellation using integer arithmetic."""
from itertools import permutations,product
from collections import defaultdict
from fractions import Fraction as F
G=list(permutations(range(3)))
def compose(x,y):
    return tuple(x[j] for j in y)
def div(x,y):
    return compose(x,tuple(y.index(j) for j in range(3)))
assert any(compose(x,y)!=compose(y,x) for x in G for y in G)
assert 4*(F(101,100)**4-1)<1
edges=[(0,1),(2,3),(0,4),(1,4),(2,4),(3,4)]
def check(left,groups):
    right=set(range(6))-left
    matrix={}
    rows={}
    cols={}
    masses=defaultdict(int)
    for spins in product(G,repeat=5):
        labels=tuple(div(spins[i],spins[j]) for i,j in edges)
        a=tuple(labels[t] for t in sorted(left))
        b=tuple(labels[t] for t in sorted(right))
        key=tuple(tuple(div(spins[i],spins[part[0]]) for i in part)
                  for part in groups)
        assert rows.setdefault(a,key)==cols.setdefault(b,key)==key
        amp=1
        for t,x in enumerate(labels):
            amp*=101 if x==G[t] else 100
        block=matrix.setdefault(key,{})
        assert block.setdefault((a,b),amp)==amp
        masses[key]+=amp**2
    for k,block in matrix.items():
        a,b=next(iter(block))
        assert len(block)==sum(s==k for s in rows.values())*sum(s==k for s in cols.values())
        for (i,j),v in block.items():
            assert v*block[a,b]==block[i,b]*block[a,j]
        assert masses[k]==6*sum(v*v for v in block.values())
    assert len(set(masses.values()))>1
    print("cut",sorted(left),"rank-one blocks",len(matrix),"distinct masses",len(set(masses.values())))
check({0,1},[(0,1),(2,3)])
check({0,3,4},[(0,2,4)])
# For the second cut, left edges 01,14,24 and right edges 23,04,34.
def mask(cells,subset):
    return tuple(bool(cell&subset) and bool(cell&(15^subset)) for cell in cells)
for cells in product(range(1,16),repeat=3):
    seen=cells[0]|cells[1]|cells[2]
    if seen!=15:
        bal=defaultdict(int)
        for subset in range(8):
            bal[mask(cells,subset)]+=(-1)**bin(subset).count("1")
        assert not any(bal.values())
    if not (seen&1 and seen&4):
        assert sorted([mask(cells,3),mask(cells,6)])==sorted([mask(cells,2),mask(cells,7)])
print("local entropy mask identities PASS")
