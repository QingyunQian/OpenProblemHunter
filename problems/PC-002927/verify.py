"""Integer checks on reduced cube sizes. No library dependencies."""
from itertools import combinations
from fractions import Fraction as Q

def require(test):
    if not test:
        raise ValueError("certificate mismatch")

def cut(x, edges):
    return sum(((x >> a) ^ (x >> b)) & 1 for a,b in edges)

def verify(E, m):
    N=4
    n=N*(1<<m)
    base=[(x*N+i,x*N+j) for x in range(1<<m) for i,j in E]
    cube=[(x*N+i,(x^(1<<k))*N+i) for x in range(1<<m)
          for i in range(N) for k in range(m) if not (x>>k)&1]
    opt=max(cut(z,E) for z in range(1<<N))
    best=max(m*cut(z,base)+cut(z,cube) for z in range(1<<n))
    val=Q(4*best,12*m*n)
    require(val==Q(4*opt,12*N)+Q(1,6))
    return val

E=list(combinations(range(4),2))
for mask in range(64):
    verify([e for j,e in enumerate(E) if (mask>>j)&1],1)
print("64 base graphs on four vertices with one cube bit passed")
print("Triangle and one bridge with two cube bits:",verify([(0,1),(1,2),(0,2),(2,3)],2))
print("K4 with two cube bits:",verify(E,2))
