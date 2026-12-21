"""Small exact checks. Run with standard Python, assertions enabled."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
def step(v,S):
    return tuple(sum(v)-x if j in S else 0 for j,x in enumerate(v))

def prefixes(q):
    # Vectors of exact counts by final color.
    L=[set(s) for k in range(3,q+1) for s in combinations(range(q),k)]
    start=[set(s) for k in range(2,q+1) for s in combinations(range(q),k)]
    tested=0
    for U,A,B in product(start,L,L):
        v=tuple(int(j in U) for j in range(q))
        a=step(v,A);b=step(a,B)
        assert 2*max(a)<=sum(a)
        assert all(2*len(A)*a[j]>=sum(a)for j in A)
        assert sum(b)>=2*sum(a)
        if not (len(A)==3 and A==B):assert 8*sum(b)>=17*sum(a)
        tested+=1
    print('q, prefix triples',q,tested)

def book(q):
    # Four consecutive internal vertices share the same q-3 exterior neighbors.
    # Use an independent common neighborhood for a concrete exact example.
    s=q-3
    assert s>=1 and 4<=q-1
    total=q**s
    good=0
    for c in product(range(q),repeat=s):
        if len(set(c))<s:good+=1
    assert 5*good>=total
    print('book q, saturation failure probability',q,F(good,total))
def mixtures():
    # A path with both repeated and changing off-path neighbor sets.
    n=9;q=5
    outside=[(),(0,1),(0,1),(0,1),(0,1),(2,3),(2,4),(3,4),()]
    assert len(outside)==n
    edges=[(0,1),(2,3),(3,4)]
    edges=[(i,j) for i,j in edges if sum(i in a for a in outside)<4 and sum(j in a for a in outside)<4]
    assert all(sum(i in a for a in outside)+sum(i in e for e in edges)<=q-1 for i in range(5))
    tot=ext=alt=0
    for col in product(range(q),repeat=5):
        if any(col[i]==col[j] for i,j in edges):continue
        L=[set(range(q))-{col[i]for i in a}for a in outside]
        v=tuple(int(i in L[0])for i in range(q))
        for S in L[1:]:v=step(v,S)
        ext+=sum(v);tot+=1
        alt+=int(all(i%2 in S for i,S in enumerate(L)))
    assert F(ext,tot*2**(n-1))**6>=F(17,16)**(n-5)
    print("outside assignments, extensions, prescribed alternation",tot,ext,alt)
if __name__=='__main__':
    for q in range(4,8):prefixes(q)
    for q in range(5,9):book(q)
    mixtures()
    assert F(3,2)**6>F(17,16)**5
