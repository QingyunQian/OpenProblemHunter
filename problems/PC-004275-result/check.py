# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
# Each parallel pair has one color by zero winding.
states=[s for s in product(range(3),repeat=4) if Counter(s[:2])==Counter(s[2:])]
h=len(states)
V=list(product(range(2),repeat=2))
G=[]
for y,x in V:
    rows=defaultdict(set)
    for t,s in enumerate(states):
        if s[y]==s[2+x]:
            key=s[1-y],s[3-x]
            assert key[0]==key[1]
            rows[key[0]].add(t)
    G.append([rows[k] for k in range(3)])
for i,j,k,l in product(range(4),range(4),range(3),range(3)):
    dist=sum(a!=b for a,b in zip(V[i],V[j]))
    assert len(G[i][k]&G[j][l])==[3*(k==l),int(k==l),1][dist]
def add(basis,vec):
    v={i:F(x) for i,x in enumerate(vec) if x}
    while v:
        i=min(v)
        a=v[i]
        if i not in basis:
            basis[i]={j:b/a for j,b in v.items()}
            return True
        for j,b in basis[i].items():
            v[j]=v.get(j,0)-a*b
            if not v[j]: del v[j]
    return False
cols={}
for groups in G:
    for g in groups: add(cols,[i in g for i in range(h)])
basis={}
words=[[int(i==j) for i in range(h) for j in range(h)]]
add(basis,words[0])
for w in words:
    for groups in G:
        v=[0]*(h*h)
        for g in groups:
            for j in range(h):
                val=sum(w[i*h+j] for i in g)
                for i in g: v[i*h+j]=val
        if add(basis,v): words.append(v)
print('L2 configurations',h,'kernel',h-len(cols),'word rank',len(basis))
assert (h,h-len(cols),len(basis))==(15,5,21)
L=4
black=[(x,y) for x,y in product(range(L),repeat=2) if (x+y)%2==0]
choices=[]
for x,y in black:
    skip=((x+y)//2)%2+((x-y)//2)%2
    choices.append([i for i in range(3) if i!=skip])
rows=defaultdict(int)
for bits in product(range(2),repeat=len(black)):
    colors={pt:pair[b] for pt,pair,b in zip(black,choices,bits)}
    for x,y in product(range(L),repeat=2):
        if (x,y) in colors: continue
        incident={colors[(x+i)%L,(y+j)%L] for i,j in [(1,0),(-1,0),(0,1),(0,-1)]}
        assert len(incident)>1
    for v in black:
        rows[v,tuple(c for w,c in colors.items() if w!=v)]+=(-1)**sum(bits)
assert not any(rows.values())
print('L4 supported colorings',2**len(black),'cancelling rows',len(rows))
