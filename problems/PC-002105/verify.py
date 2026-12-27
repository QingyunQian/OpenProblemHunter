"""Reconstruct extremal Hermitian enumerators from published distances.
All threshold brackets below are in the epsilon convention of PC-2105."""
from fractions import Fraction as F
from math import comb
def poly(n,j):
    # coefficient at y^(2k), x=1 in i2^(3j) h6^(m-j)
    m=n//6
    v=[0]*(n//2+1)
    for u in range(3*j+1):
        for t in range(2*(m-j)+1):
            v[m-j+u+t]+=3**u*comb(3*j,u)*(-1)**t*comb(2*(m-j),t)
    return v
def check(n,lo,hi):
    m=n//6
    W=[0]*(n//2+1)
    a=[0]*(m+1)
    # d=2m+2 for n=6 and n=30
    for i in range(m+1):
        a[m-i]=int(i==0)-W[i]
        W=[x+a[m-i]*b for x,b in zip(W,poly(n,m-i))]
    assert min(W)>=0 and sum(W)==2**n
    P=[F(0)]*(n+1)
    for i,v in enumerate(W):
        for j in range(n-2*i+1):
            for k in range(2*i+1):
                P[j+k]+=F(v*comb(n-2*i,j)*comb(2*i,k)*(-1)**(i+k),2**n*3**i)
    assert P[0]==F((-1)**m*a[0],108**m)
    assert sum(P)==1 and min(P)>=0 and all(not x or j%3==0 for j,x in enumerate(P))
    assert P[3]/P[0]==-2*m-108*F(a[1],a[0])
    assert all(x<=F(comb(n,j),2**(n//2)) for j,x in enumerate(P))
    # H is the signed improvement polynomial after division by z.
    H=[F(0)]*(n+1)
    for k,x in enumerate(P):
        H[k]+=(n-k)*x
        if k: H[k-2]-=k*x
    # All Bernstein coefficients on [0,z_lo] positive suffices
    def odds(q):return F(q,200000-q)
    b=[sum(H[j]*odds(lo)**j*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    assert min(b)>0 and sum(v*odds(hi)**j for j,v in enumerate(H))<0
    print("p",n-1,"a0",a[0],"a1",a[1],"A3/A0",P[3]/P[0],"epsilon x 100000 in",lo,hi)
check(6,34534,34536)
check(30,24188,24192)
