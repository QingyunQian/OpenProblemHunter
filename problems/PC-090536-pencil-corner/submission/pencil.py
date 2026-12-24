"""Python 3.10+ standard library, exact checks for the two-slice restriction."""
from math import isqrt
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")
unit=10**12
def root(v):
    v*=unit**3
    x=1<<((v.bit_length()+2)//3)
    while x**3>v:
        x=(2*x+v//(x*x))//3
    assert x**3<=v<(x+1)**3
    return x

def check(m):
    r,s=3,4
    n=m+r+s
    # Disjoint row and column sets for diagonal pencil on eigenvalues 1..n.
    R=set(range(r))
    S=set(range(r,r+s))
    K=list(range(r+s,n))
    assert (R|set(K))&(S|set(K))==set(K)
    # Evaluate both slices after multiplication by the first m-1 Vandermonde columns.
    for t in K:
        for j in range(m-1):
            for b in [0,1]:
                assert (t+1)**b*(t+1)**j==(t+1)**(j+b)
    # Polynomial interpolation proves the m powers are independent.
    dist={(b,j+b,j): F(j+1 if b else m-1-j,m*(m-1)) for b in [0,1] for j in range(m-1)}
    for a,d in enumerate([2,m,m-1]):
        sums=[F() for _ in range(d)]
        for z,p in dist.items():sums[z[a]]+=p
        assert sums==[F(1,d)]*d
    # Tight labels. Add displacements (M,M,-2M) to the corner block.
    M=10*(m+r*s)
    wt=[list(range(2))+[M+i*s+j for i in range(r) for j in range(s)],
        [-i for i in range(m)]+[M-i*s for i in range(r)],
        list(range(m-1))+[-2*M-j for j in range(s)]]
    assert all(len(w)==len(set(w)) for w in wt)
    corner=[(2+i*s+j,m+i,m-1+j) for i in range(r) for j in range(s)]
    assert all(sum(w[i] for w,i in zip(wt,z))==0 for z in list(dist)+corner)

for m in range(2,101):
    check(m)
print("Support and exact marginal tests passed, m=2..100")
for n in range(8,1001):
    r=isqrt(n-2)
    s=(n-2)//r
    m=n-r-s
    assert m>=2 and r*s<=n-2
    best=root(2*m*(m-1))+root((r*s)**2)
    # Upper enclosure for the entire earlier family using max(r,s)=j.
    old=max(root((n-j)**2)+root(min(j*j,n-1)**2)+2 for j in range(1,n))
    if n in (16,20,30,40,45,50,55,60,64,75,80,90,96,100,121,144,180,200,256,512,1000):
        print(n,r,s,m,best/unit,old/unit,(best-old)/unit)
    if best<=old:last=n
print('Last inconclusive or losing comparison up through 1000',last)

assert last==36
