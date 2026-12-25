def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from collections import defaultdict
def add(G,x,y):
    G[x].add(y)
    G[y].add(x)
def lattice(n,m,kagome):
    G=defaultdict(set)
    A={}
    for i,j in product(range(n),range(m)):
        if not kagome:
            for dx,dy in [(1,0),(0,1),(1,-1)]:add(G,(i,j),((i+dx)%n,(j+dy)%m))
            if (i-j)%3==0:A[i,j]=1+2*(i%3)
        else:
            for t in ([(i,j,0),(i,j,1),(i,j,2)],[(i,j,0),((i-1)%n,j,1),(i,(j-1)%m,2)]):
                for k in range(3):add(G,t[k],t[k-1])
            A[i,j,0]=1+2*((i+j)%2)
    check(len(G)==3*len(A))
    check(all(len(s)==(4 if kagome else 6) for s in G.values()))
    check(all(G[a].isdisjoint(A) for a in A))
    if n>=12:
        b=(6,6,1) if kagome else (7,6)
        pins={(5,6,1),(7,6,1)} if kagome else {(5,6),(6,8),(8,4)}
        check(all(x not in A and G[x].isdisjoint(pins|{b}) for x in pins))
        check(all(G[x]&pins for x in G[b] if x in A))
    types=set()
    for b in G.keys()-A.keys():
        atoms=[A[x] for x in G[b] if x in A]
        check(sorted(atoms)==([1,3] if kagome else [1,3,5]))
        types.add(tuple(sorted(atoms)))
    for p in types:
        for y in product((-1,0,1),repeat=len(p)):
            if any(y):check(sum(i*j for i,j in zip(p,y))!=0)
        # Exact Fourier numerators of the row <0...0|exp(-it sum a_i X_i)
        # for all conditional free subsets and every input word.
        for mask in product((0,1),repeat=len(p)):
            free=[v for v,j in zip(p,mask) if j]
            for src in product((0,1),repeat=len(free)):
                c=defaultdict(int)
                for signs in product((-1,1),repeat=len(free)):
                    k=sum(x*y for x,y in zip(free,signs))
                    c[k]+=(-1)**sum(s for s,t in zip(src,signs) if t<0)
                check(c[0]==int(not free))
    print('kagome' if kagome else 'triangular',n,m,len(A),sorted(types))
for g in (0,1):
    for n,m in [(6,6),(12,18),(24,30)]:lattice(n,m,g)
print('local Fourier tests passed')
