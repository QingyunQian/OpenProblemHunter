# SPDX-License-Identifier: Apache-2.0
from itertools import product, permutations, combinations

def test(n):
    V=range(n)
    edges=list(permutations(V,2))
    cycles=[p for r in range(2,n+1) for p in permutations(V,r) if p[0]==min(p)]
    yes=0
    for mask in range(1<<len(edges)):
        child=[set() for i in V]
        for j,(u,v) in enumerate(edges):
            if mask>>j&1: child[u].add(v)
        good=True
        for p in cycles:
            if all(v in child[u] for u,v in zip(p,p[1:]+p[:1])):
                if all(len(C.intersection(p))<2 for C in child):
                    good=False
                    break
        labels=[sorted(C)+[-1] for C in child]
        parents=[[u for u in V if v in child[u]] for v in V]
        data=[]
        conflict=False
        for w in product(*labels):
            bits=tuple(all(w[u]==v for u in parents[v]) for v in V)
            for t,b in data:
                if all(w[i]==t[i] or bits[i]!=b[i] for i in V):
                    conflict=True
                    break
            if conflict: break
            data.append((w,bits))
        assert good!=conflict,(child,w,bits)
        yes+=int(good)
    print(n,'vertices',1<<len(edges),'graphs',yes,'admissible')
for n in range(1,5):test(n)
