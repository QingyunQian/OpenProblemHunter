# SPDX-License-Identifier: Apache-2.0
"""Construct a cubic certificate over F2. Reference code for small instances."""
from itertools import combinations, permutations, product
from functools import reduce
from operator import xor
from random import Random
from collections import Counter

def plus(s):
    return reduce(xor, s, 0)

def dot(a,b):
    return (a & b).bit_count() & 1

def span(b):
    for bits in product(range(2), repeat=len(b)):
        yield plus(x for x,t in zip(b,bits) if t)

def kernel(n, rows):
    piv = {}
    for r in rows:
        while r:
            h = r.bit_length()-1
            if h not in piv:
                piv[h] = r
                break
            r ^= piv[h]
    ans = []
    for j in range(n):
        if j in piv:
            continue
        v = 1 << j
        for h in sorted(piv):
            if dot(v, piv[h]):
                v ^= 1 << h
        ans.append(v)
    return ans

def forms(edges):
    terms = [tuple(1<<i for i in e) for e in edges]
    triples = [p for e in terms if len(e)==3 for p in permutations(e)]
    def f(v):
        return sum(all(v & i for i in e) for e in terms) % 2
    def row(x,y):
        return plus(k for i,j,k in triples if x&i and y&j)
    return f, row

def build(n, row, m):
    r = m*m
    def T(a,b,c):
        return dot(row(a,b),c)
    def rank(a):
        return n-len(kernel(n,(row(a,1<<j) for j in range(n))))
    rows = []
    blocks = []
    for step in range(m):
        basis = kernel(n, rows)
        low = []
        while len(basis) > r:
            a = next((a for a in span(basis[:r+1]) if a and rank(a)<=2*r),None)
            if a is None:
                high = list(span(basis[:r+1]))[1:]
                X,Y,Z = [],[],[]
                for _ in range(m):
                    x = next(v for v in high if not any(T(v,y,z) for y in Y for z in Z))
                    X.append(x)
                    B = kernel(n,[row(u,z) for u in X for z in Z])
                    C = kernel(n,[row(u,y) for u in X for y in Y])
                    y,z = next((b,c) for b in B for c in C if T(x,b,c))
                    Y.append(y)
                    Z.append(z)
                # Later x's have no entries on the previous square.
                # For earlier x's, cross entries between old and new vanish.
                # Future x's must also vanish on the entire old square.
                for i in reversed(range(m)):
                    for j in range(i+1,m):
                        if T(X[i],Y[j],Z[j]):
                            X[i] ^= X[j]
                return "pencil",(X,Y,Z)
            # Find the pivot of a in the independent working set.
            idx = next(i for i,b in enumerate(basis[:r+1])
                       if a & (b & ~reduce(int.__or__,basis[:i]+basis[i+1:],0)))
            low.append(a)
            basis.pop(idx)
        triple = next((w for w in combinations(low,3) if T(*w)),None)
        if triple is None:
            assert n-len(low) <= 6*m**3 + r
            return "cosets",low
        blocks.append(triple)
        rows.extend(row(x,1<<i) for x in triple for i in range(n))
    return "blocks",tuple(zip(*blocks))

def check(n,edges,m,small=False):
    f,row = forms(edges)
    def D(x,y,z):
        return plus(f(v) for v in span([x,y,z]))
    kind,cert = build(n,row,m)
    if kind=="cosets":
        assert all(not D(*w) for w in combinations(cert,3))
        if small:
            occupied = set()
            for shift in range(1<<n):
                if shift in occupied:
                    continue
                c = f(shift)
                L = [c ^ f(shift^a) for a in cert]
                Q = [(i,j) for i,j in combinations(range(len(cert)),2)
                     if c ^ L[i] ^ L[j] ^ f(shift^cert[i]^cert[j])]
                for bits in product(range(2),repeat=len(cert)):
                    x = shift ^ plus(a for a,b in zip(cert,bits) if b)
                    assert x not in occupied
                    occupied.add(x)
                    assert f(x)==(c+sum(l*b for l,b in zip(L,bits))
                                     +sum(bits[i]*bits[j] for i,j in Q))%2
            assert len(occupied)==1<<n
    else:
        X,Y,Z = cert
        for i,j,k in product(range(m),repeat=3):
            assert D(X[i],Y[j],Z[k]) == int(i==j==k)
        supp = reduce(int.__or__,[*X,*Y,*Z],0)
        assert supp.bit_count() <= 6*m**3+3*m*(m*m+1)
        g,_ = forms([e for e in edges if all(supp & 1<<i for i in e)])
        for i,j,k in product(range(m),repeat=3):
            assert plus(g(v) for v in span([X[i],Y[j],Z[k]])) == int(i==j==k)
        if small:
            # Full trilinear bias by direct pair count versus diagonal restriction.
            pairs = sum(not row(u,v) for u,v in product(range(1<<n),repeat=2))
            assert pairs * 4**m <= 3**m * 4**n
    return kind

if __name__=="__main__":
    rng = Random(12866)
    counts = Counter()
    edges = list(combinations(range(5),3))
    for mask in range(1<<len(edges)):
        E = [e for i,e in enumerate(edges) if mask & (1<<i)]
        for m in (1,2):
            counts[check(5,E,m,True)] += 1
    print("all five-vertex cubic parts, m=1,2",sorted(counts.items()))
    for n,m,reps in [(8,2,24),(17,2,18),(26,3,6)]:
        counts.clear()
        for _ in range(reps):
            E = [e for d in (1,2,3) for e in combinations(range(n),d) if rng.getrandbits(1)]
            counts[check(n,E,m,n==8)] += 1
        print("seeded",n,m,sorted(counts.items()))
    for m in (1,2,3):
        n = 3*(m*m+3*m)
        E = [(i,i+1,i+2) for i in range(0,n,3)]
        assert check(n,E,m)=="blocks"
        print("matching",n,m,"blocks")
    print("OK")
