"""PC-90147. Python 3.10+, standard library only. Keep assertions enabled."""
from itertools import combinations, product
from collections import Counter
from math import comb
from fractions import Fraction as F
from functools import reduce
from operator import xor

def parity(a):
    return a.bit_count() & 1

def kraw(n, t, j):
    return sum((-1)**l * 3**(t-l) * comb(j,l) * comb(n-j,t-l)
               for l in range(t+1))

def purity_certificate():
    # A_ij ordered first by i, then by j. Each coefficient below is
    # reconstructed from the physical seven-qubit character sums.
    cells=list(product(range(3), range(6)))
    coeff=[]
    dual={(0,0):24,(0,1):10,(0,2):4,(1,0):7,(1,1):3,(2,0):2}
    for i,j in cells:
        def b(r,s):
            return 3*kraw(2,r,i)*kraw(5,s,j)
        h=sum(t*(b(r,s)-128*int((i,j)==(r,s))) for (r,s),t in dual.items())
        coeff.append(h-(-1)**(i+j)*(4*b(0,1)+6*b(1,0)))
    assert coeff==[-768,640,256,576,0,0,1216,576,672,96,0,0,896,768,192,0,0,0]
    print("pair bound: 1216 A10 + 896 A20 <= 768; purity <= 13/28")

def line(a,b):
    return tuple(sorted((a,b,a^b)))

LINES=sorted({line(a,b) for a,b in combinations(range(1,16),2)})

def wedge(t):
    a,b,c=t
    assert a^b==c
    return sum((((a>>i & 1)*(b>>j & 1)) ^ ((a>>j & 1)*(b>>i & 1)))<<k
               for k,(i,j) in enumerate(combinations(range(4),2)))

WEDGES=[wedge(t) for t in LINES]
assert len(LINES)==len(set(WEDGES))==35

def enumerate_lines(n,lo,m,w):
    if n==1:
        if w in WEDGES:
            j=WEDGES.index(w)
            if j>=lo and all(m[x]<2 for x in LINES[j]):
                yield (LINES[j],)
        return
    for j in range(lo,len(LINES)):
        t=LINES[j]
        if any(m[x]>=2 for x in t):
            continue
        c=m.copy()
        for x in t:
            c[x]+=1
        for tail in enumerate_lines(n-1,j,c,w^WEDGES[j]):
            yield (t,)+tail

def all_shapes():
    for single in (0,1):
        # Rank-one site consumes syndromes 0,1,1. Identity consumes 0.
        count=[1+single,2*single]+[0]*14
        for v in enumerate_lines(7-single,0,count,0):
            yield v+((0,1,1),)*single

def sym(x,y):
    return parity(((x<<1)&0x2aaa | (x>>1)&0x1555) & y)

def inspect(v):
    # Local X,Z,Y have syndromes a,b,a^b and labels 1,2,3.
    gens=[sum(((b>>j&1)+2*(a>>j&1))<<(2*i) for i,(a,b,c) in enumerate(v))
          for j in range(4)]
    S=[0]
    for g in gens:
        S+=[g^s for s in S]
    assert len(set(S))==16
    assert all(not sym(x,y) for x,y in combinations(gens,2))
    buckets=[[0]]+[[] for _ in range(15)]
    for i,t in enumerate(v):
        for z,h in enumerate(t,1):
            assert h==sum(sym(z<<(2*i),g)<<j for j,g in enumerate(gens))
            buckets[h].append(z<<(2*i))
    assert max(map(len,buckets))==2
    def red(x):
        return min(x^s for s in S)
    L=sorted({red(b[0]^b[1]) for b in buckets if len(b)==2})
    assert 0 not in L
    assert all(any(y!=x and not sym(x,y) for y in L) for x in L)
    pairs=[(x,y) for x,y in combinations(L,2) if not sym(x,y)]
    T={red(x^y) for x,y in pairs}
    if T.intersection(L):
        return 'one product'
    if any(red(t^u) in L for t,u in combinations(sorted(T),2)):
        return 'two products'
    # Seven distinct vertices, noncommutation graph a connected 2-regular graph.
    assert len(L)==7 and len(pairs)==14
    assert red(reduce(xor,L))==0
    Q={0}
    for x in L:
        Q |= {red(q^x) for q in Q}
    assert len(Q)==64
    adj={x:{y for y in L if sym(x,y)} for x in L}
    assert all(len(row)==2 for row in adj.values())
    visited={L[0]}
    for _ in range(6):
        visited |= set().union(*(adj[x] for x in visited))
    assert set(L)==visited
    return 'cycle'

def leakage():
    d=F(1,500)
    # eta > 9d
    assert 1-36*d>0 and (1-36*d)**2>F(6,7)
    c=F(2,3)*(1-3*d)**2
    assert 36*d*d<2*c-1-4*d<c-4*d
    assert 7*(1-c)/2<F(120,100)<F(124,100)<2*((1-d)**2-F(3,8))
    print("leakage: excluded through",d,"product bound",c)

def cycle_certificate():
    # The 2-step cycle consists of commuting pairs.
    edges=[(i,(i+2)%7) for i in range(7)]
    for a in range(1,128):
        if not parity(a):
            assert sum(((a>>i)^(a>>j))&1 for i,j in edges)>=2
    assert 2*5*6>7*8

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    purity_certificate()
    leakage()
    cycle_certificate()
    totals=Counter((v[-1][0]==0,inspect(v)) for v in all_shapes())
    for key,count in sorted(totals.items()):
        print("one rank-one site" if key[0] else "all rank two",key[1],count)
    assert totals==Counter({(False,"cycle"):2880,(True,"one product"):1344,(True,"two products"):336})
    print("checked",sum(totals.values()),"shapes")
