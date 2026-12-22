"""Independent prefix recursion, labeled-row transposition enumeration and contrast test."""
from itertools import combinations, permutations, product
from functools import lru_cache
from fractions import Fraction as F

def mark(sizes,prefix=()):
    @lru_cache(None)
    def rec(left):
        # Once a class is exhausted and another untouched, a hit is certain.
        if min(left)==0 and any(x==y for x,y in zip(sizes,left)):
            return F(1)
        if not any(x==y for x,y in zip(sizes,left)):
            return F(0)
        return sum(F(x,sum(left))*rec(left[:i]+(x-1,)+left[i+1:])
                   for i,x in enumerate(left) if x)
    return rec(tuple(x-prefix.count(i) for i,x in enumerate(sizes)))
t=(5,6,6)
assert [mark(t,v)*90090 for v in [(0,),(1,),(0,0),(0,1),(1,1),(1,2)]]==[981,890,2106,606,1420,685]
assert mark(t)==F(1039,102102)
# An ordered pair of labels and a 7-subset ahead of it describes a boundary.
U=(1<<17)-1
def mask(indices):
    return sum(1<<i for i in indices)
def losses(V):
    out=set()
    for a,b,c in permutations(V):
        for x in range(17):
            if not a>>x&1:continue
            for y in range(17):
                if not b>>y&1:continue
                ids=[i for i in range(17) if c>>i&1]
                for p in combinations(ids,8-a.bit_count()):
                    if not p or len(p)==len(ids):continue
                    out.add((x,y,(a^(1<<x))|mask(p)))
    return out
A=[31,63<<5,63<<11]
lost=losses(A)
assert len(lost)==2820
# Representatives of tables modulo within-class permutations of individual rows.
def vectors(k):
    return [v for v in product(range(1,k),repeat=3) if sum(v)==k]
count=0
for rows in product(*map(vectors,t)):
    if list(map(sum,zip(*rows)))!=list(t):continue
    B=[0,0,0]
    index=0
    for row in rows:
        for j,s in enumerate(row):
            B[j]|=((1<<s)-1)<<index
            index+=s
    assert index==17 and sum(B)==U
    reverse={(y,x,p) for x,y,p in losses(B)}
    g=len(lost&reverse)
    w=0
    for i,j in combinations(range(17),2):
        pair=(1<<i)|(1<<j)
        if any(a&pair==pair for a in A):
            w+=sum(k for b,k in zip(B,[1579,735,735]) if b&pair==pair)
    assert w>=7568+196*g
    count+=1
print('Row-labeled transition tables:',count)
for a in range(3,7):
    for b in range(a,(18-a)//2+1):
        v=a,b,18-a-b
        assert sum((i-6)**2 for i in v)<=F(544544,397)*mark(v)+F(1943452,3573*98)-F(544544,397*98)
print('18-row prefix checks passed.')

# Evaluate both sides directly in an orthonormal basis, with integer numerators.
dirs=[(1,-1,0),(1,1,-2)]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def form(T,u,v):
    rows=list(map(sum,T))
    cols=list(map(sum,zip(*T)))
    return 169*dot(u,[dot(x,v) for x in T])-dot(rows,u)*dot(cols,v)
def value(T,u):
    return sum(F(form(T,u,v)**2,dot(u,u)*dot(v,v)) for v in dirs)
for a,b,c in [(1,1,5),(1,2,4),(1,3,3),(2,2,3)]:
    s=[a+54,b+54,c+54]
    base=[[i*(r==j) for j in range(3)] for r,i in enumerate(s)]
    worst=[0,0]
    for alloc in product(range(3),repeat=7):
        if len(set(alloc))<3:continue
        pieces=alloc[:a],alloc[a:a+b],alloc[a+b:]
        T=[[18+part.count(j) for j in range(3)] for part in pieces]
        for k,u in enumerate(dirs):
            worst[k]=max(worst[k],value(T,u))
    assert sum(F(form(base,u,u),dot(u,u))**2/(value(base,u)+99*w)
               for u,w in zip(dirs,worst))>F(168,100)
print('Independent two-direction Gram checks passed.')
