"""Exhaust the boundary model (q,k)=(4,3). Python 3, standard library.
No existence claim for the range k >= 5 is inferred from this example.
"""
from itertools import combinations, product
from collections import defaultdict

def check(cond):
    if not cond:
        raise ValueError("failed incidence test")

def mul(a,b):
    # Binary polynomial basis with z^2 = z + 1.
    return (a if b&1 else 0) ^ (((a<<1) ^ (7 if a&2 else 0)) if b&2 else 0)

def code():
    for a,b,c in product(range(4),repeat=3):
        yield tuple(a ^ mul(b,t) ^ mul(c,mul(t,t)) for t in range(4))+(b,c)

def run():
    I=frozenset(range(6))
    F=set(range(4))
    C=list(code())
    check(len(set(C))==64)
    for T in combinations(I,3):
        check(len({tuple(w[i] for i in T) for w in C})==64)
    planes=0
    maps=0
    for r in C:
        X=[F-{x} for x in r]
        rows=defaultdict(list)
        for w in C:
            U=frozenset(i for i in I if w[i]!=r[i])
            if len(U)==4:
                rows[U].append(w)
        check(len(rows)==15)
        P={}
        for U,words in rows.items():
            check(len(words)==3)
            for a in U:
                for b in U-{a}:
                    phi={w[a]:w[b] for w in words}
                    check(set(phi)==X[a] and set(phi.values())==X[b])
                    P[U,a,b]=phi
        for (U,a,b),phi in P.items():
            check(P[(I-U)|{a,b},a,b]==phi)
        for T in combinations(I,3):
            S=frozenset(T)
            blocks=[{frozenset((a,x) for x in X[a]) for a in S}]
            for j in I-S:
                blocks.append({frozenset((a,w[a]) for a in S) for w in rows[S|{j}]})
            for group in blocks:
                check(len(group)==3 and len(set.union(*(set(L) for L in group)))==9)
            for G,H in combinations(blocks,2):
                check(all(len(L&M)==1 for L in G for M in H))
            planes+=1
        for outside in I:
            Y=I-{outside}
            B={w for w in C if w[outside]==r[outside]}
            check(len(B)==16)
            for a in Y:
                cyc=sorted(X[a])
                g={i:{r[i]:r[i]} for i in I}
                g[a].update(dict(zip(cyc,cyc[1:]+cyc[:1])))
                for b in Y-{a}:
                    candidates=[]
                    for j in Y-{a,b}:
                        phi=P[Y-{j},a,b]
                        candidates.append({phi[x]:phi[g[a][x]] for x in X[a]})
                    check(all(d==candidates[0] for d in candidates))
                    g[b].update(candidates[0])
                for b in Y:
                    for c in Y-{b}:
                        for j in Y-{b,c}:
                            phi=P[Y-{j},b,c]
                            check(all(g[c][phi[x]]==phi[g[b][x]] for x in X[b]))
                def move(w):
                    return tuple(g[i][x] for i,x in enumerate(w))
                check({move(w) for w in B}==B)
                for w in B-{r}:
                    check(move(w)!=w and move(move(move(w)))==w)
                maps+=1
    print("q=4 boundary model OK:",len(C),"roots,",planes,"rooted planes,",maps,"root/fiber/axis tests")
    print("No search at q=72.")
if __name__=="__main__":
    run()
