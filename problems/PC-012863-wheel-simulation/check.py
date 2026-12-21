"""Finite checks of the reductions. Only exact integers and Fractions."""
from itertools import combinations,product
from fractions import Fraction as F
from random import Random
from math import prod
r=Random(12863)

class Z(tuple):
    def __new__(cls,a,b=0):return tuple.__new__(cls,(a,b))
    def __mul__(self,x):
        a,b=self
        if not isinstance(x,Z):return Z(a*x,b*x)
        c,d=x
        return Z(a*c-b*d,a*d+b*c)
    __rmul__=__mul__
    def __add__(self,x):
        if not isinstance(x,Z):x=Z(x)
        return Z(self[0]+x[0],self[1]+x[1])
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,x):return self+(-x)
    def sq(self):return self[0]**2+self[1]**2

def mat(n,test):
    return [[int(i!=j and test(min(i,j),max(i,j))) for j in range(n)] for i in range(n)]
def graph(n):
    e={ij:r.getrandbits(1) for ij in combinations(range(n),2)}
    return mat(n,lambda i,j:e[i,j])
def weights(n):
    return [(Z(r.randrange(-2,3),r.randrange(-2,3)),Z(r.randrange(-2,3),r.randrange(-2,3))) for _ in range(n)]
def amp(g,w):
    edges=[(i,j) for i,j in combinations(range(len(g)),2) if g[i][j]]
    return sum(prod(w[i][b] for i,b in enumerate(x))*(-1)**(sum(x[i]*x[j] for i,j in edges)%2) for x in product((0,1),repeat=len(g)))
def join(g,h):
    n=len(g)-1
    return mat(n+len(h)-1,lambda i,j:g[i][j] if j<n else h[i-n][j-n] if i>=n else g[i][-1]*h[j-n][-1])
def glue(g,h,w,v):
    a,b=[amp(g,w+[(Z(1),Z(s))]) for s in (1,-1)]
    return amp(h,v+[(a,b)])*F(1,2)
def selector(i):
    return (Z(1-i),Z(i))
for mask in range(8):
    g=mat(3,lambda i,j:mask>>(i+j-1)&1)
    for other in range(8):
        h=mat(3,lambda i,j:other>>(i+j-1)&1)
        for bits in product(range(2),repeat=4):
            w=list(map(selector,bits))
            assert glue(g,h,w[:2],w[2:])==amp(join(g,h),w)
print('1024 boundary tensor entries passed')
wheel=mat(8,lambda i,j:j==7 or j-i in (1,6))
cube=mat(8,lambda i,j:(i^j).bit_count()==1)
for g,h in [(wheel,cube)]+[(graph(r.randrange(3,7)),graph(r.randrange(3,6))) for _ in range(42)]:
    w=weights(len(g)-1)
    v=weights(len(h)-1)
    assert glue(g,h,w,v)==amp(join(g,h),w+v)
print('43 complex contractions passed, including W7 joined to Q3')

def recover(g,w):
    grid=range(2*len(g)+1)
    def lag(u,k):
        return prod((u-j)*F(1,k-j) for j in grid if j!=k)
    a=[lag(Z(F(1,2)),i) for i in grid]
    b=[lag(Z(0,F(-1,2)),i) for i in grid]
    def square(x,y):
        z=Z(x,y)
        return amp(g,[(1+z*(u-1),z*v) for u,v in w]).sq()
    return sum(a[i]*b[j]*square(i,j) for i in grid for j in grid)
for n in range(1,6):
    g=graph(n)
    for w in [weights(n),[(Z(0),Z(0))]*n,[(Z(-1),Z(0))]*n]:
        assert recover(g,w)==amp(g,w)
print('15 phase retrievals passed, including zeros on the grid')

def dot(i,j):return (i&j).bit_count()%2
def toggles(g,w,U):
    k=len(U)
    a=Z(0)
    for y in range(1<<k):
        out=[]
        for i,(s,t) in enumerate(w):
            mask=sum((i in u)<<l for l,u in enumerate(U))
            out.append((s,t*prod(Z(0,1) for _ in range(mask.bit_count()))*(-1)**dot(mask,y)))
        coeff=prod((Z(1,1) if (y>>j)&1 else Z(1,-1))*F(1,2) for j in range(k))
        a+=coeff*amp(g,out)
    return a
for n in range(2,9):
    for k in range(4):
        g=graph(n)
        w=weights(n)
        U=[set(j for j in range(n) if r.getrandbits(1)) for _ in range(k)]
        h=mat(n,lambda i,j:(g[i][j]+sum(i in u and j in u for u in U))%2)
        assert toggles(g,w,U)==amp(h,w)
print('28 overlapping clique toggle sums passed')
# Whole tree with a central node receiving three independent messages.
for _ in range(12):
    root=graph(5)
    wr=weights(2)
    children=[graph(3) for i in range(3)]
    ws=[weights(2) for i in range(3)]
    msgs=[]
    for child,w in zip(children,ws):
        c=[amp(child,w+[selector(i)]) for i in (0,1)]
        p=tuple(amp(child,w+[(Z(1),Z(s))])*F(1,2) for s in (1,-1))
        assert p==((c[0]+c[1])*F(1,2),(c[0]-c[1])*F(1,2))
        msgs.append(p)
    # Attach one leaf to the final vertex of root, move its real sites
    # to the front so the next free marker is last.
    combined=root
    rows=wr
    for child,w in zip(children[::-1],ws[::-1]):
        h=join(combined,child)
        keys=[len(h)-2,len(h)-1]+list(range(len(h)-2))
        combined=[[h[i][j] for j in keys] for i in keys]
        rows=w+rows
    assert amp(root,wr+msgs)==amp(combined,rows)
print('12 three-child contractions passed')
