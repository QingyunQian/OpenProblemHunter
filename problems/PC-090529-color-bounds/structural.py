"""Finite ingredients for the converse. Standard library, assertions on."""
from itertools import combinations
from collections import Counter

def span(xs):
    V={0}
    for v in xs:
        V|={v^a for a in V}
    return V

def mask(s):
    return sum(1<<i for i in s)

H=[[0,1,2,3],[0,2,4,6],[11,12,13,14],[0,1,4,5,7,8],[5,8,15,18],
   [15,16,17,18],[9,10,11,14],[7,8,9,10,15,16],[4,6,7,10,11,12]]
B=[[(0,2),(1,3),(4,6)],[(5,8),(15,18),(16,17)],[(9,10),(11,14),(12,13)]]
S=span(map(mask,H))
T=span(w for w in S if w.bit_count()==4)
assert len(S)==512 and len(T)==64 and all(w.bit_count()%2==0 for w in S)
assert min(w.bit_count() for w in S if w)==4
assert T==span(mask(a+b) for block in B for a,b in combinations(block,2))
seen=Counter()
for w in S:
    s=[]
    for block in B:
        parities={(w&mask(pair)).bit_count()%2 for pair in block}
        assert len(parities)==1
        s.append(next(iter(parities)))
    assert (w in T)==(sum(s)==0)
    if w.bit_count()<=6:
        assert sum(s)<=1
    seen[tuple(s)]+=1
assert len(seen)==8 and set(seen.values())=={64}
print('19-site quotient sizes:',sorted(seen.items()))
# Confirm the three-dimensional even spaces at length 6 must contain a pair.
U={frozenset(span(xs)) for xs in combinations([j for j in range(1,64)
     if j.bit_count()%2==0],3)}
U={v for v in U if len(v)==8}
assert len(U)==155 and all(min(i.bit_count() for i in v if i)==2 for v in U)
print('Rank-three even subspaces checked:',len(U))
H17=[[0,1,2,3],[0,2,4,5],[4,5,8,9],[6,7,10,11],[8,9,12,13],
     [10,11,14,15],[7,11,15,16],[2,3,5,6,9,10,13,14]]
S=span(map(mask,H17))
T=span(w for w in S if w.bit_count()==4)
pairs=[(0,2),(1,3),(4,5),(8,9),(12,13)]
b=mask((6,7,10,11,14,15,16))
assert len(S)==256 and len(T)==128
assert min(w.bit_count() for w in S if w)==4
assert min(w.bit_count() for w in S-T)==8
assert all((w&b).bit_count()>=3 and all((w&mask(p)).bit_count()==1
    for p in pairs) for w in S-T)
assert {w for w in T if not w&b}==span(mask(a+c) for a,c in combinations(pairs,2))
assert Counter((w&b).bit_count() for w in T if w&b==w)=={0:1,4:7}
print('17-site quotient sizes:',len(T),len(S-T))
