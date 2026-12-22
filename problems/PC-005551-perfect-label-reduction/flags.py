"""Finite stress cases for the two quantitative conclusions, standard library only."""
from itertools import product, combinations
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Use ordinary Python for assertion tests")

@lru_cache(None)
def leaves(rows):
    # Classical diagonal states. Test every possible shared binary split order.
    candidates=set()
    for i,j in combinations(range(3),2):
        for v in (0,1):
            if all(a[i]^a[j]==v for a in rows):
                left=tuple(a for a in rows if a[i]==0)
                right=tuple(a for a in rows if a[i]==1)
                if left and right:
                    candidates.add(leaves(left)|leaves(right))
    if not candidates:
        return frozenset([rows])
    assert len(candidates)==1
    return candidates.pop()

universe=list(product(range(2),repeat=3))
for mask in range(1,256):
    rows=tuple(x for j,x in enumerate(universe) if mask>>j&1)
    blocks=leaves(rows)
    assert sum(map(len,blocks))==len(rows)
    assert set().union(*map(set,blocks))==set(rows)
print("255 diagonal supports, every shared binary order agreed")

# Three parties, two settings, signed success outcomes and one failure.
# Evaluate CHSH times spectator success, averaged over spectator settings
# with the constant -2 distributed across the four inputs as -1/2.
# Integer scaling by two gives B=8 over all eight tuples.
for table in product((-1,0,1),repeat=6):
    val=pen=success=0
    for x,y,z in universe:
        a,b,c=table[x],table[2+y],table[4+z]
        pen+=((a,b,c).count(0)==1)
        if a*b*c:
            success+=1
            val+=2*(-1)**(x*y)*a*b-1
    if 0<success<8:
        assert pen>0
    assert val<=8*pen
print("729 deterministic tables, single-failure bound verified")
