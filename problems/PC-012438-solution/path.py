# SPDX-License-Identifier: Apache-2.0
"""Certify both straight segments by a reduction mod 65537 of a pencil minor."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gm import np,s,inputs,mon,add,dec,product,e
p=65537
def inv(x):return pow(int(x),-1,p)
def modular(c,i):
    a,b=s.expand(c).as_real_imag()
    return int((int(a.p)*inv(a.q)+i*int(b.p)*inv(b.q))%p)
def grad(f,i):
    rows=list(mon(6))
    pos={m:j for j,m in enumerate(mon(9))}
    M=np.zeros((4*len(rows),len(pos)),np.int64)
    for j,(k,u) in enumerate(product(range(4),rows)):
        for v,z in f.items():
            if v[k]:M[j,pos[add(u,dec(v,k))]]=v[k]*modular(z,i)%p
    return M
def normalize(A,B):
    H=np.hstack([A,B])
    for j in range(len(A)):
        h=j+np.flatnonzero(H[j:,j])[0]
        H[[j,h]]=H[[h,j]]
        H[j]=H[j]*inv(H[j,j])%p
        vec=H[:,j].copy()
        vec[j]=0
        H=(H-vec[:,None]*H[j])%p
    return H[:,len(A):]
def detpoly(H):
    # Hessenberg similarity, then characteristic polynomials of leading blocks
    n=len(H)
    for j in range(n-2):
        rows=np.flatnonzero(H[j+1:,j])
        if not len(rows):continue
        k=rows[0]+j+1
        H[[j+1,k]]=H[[k,j+1]]
        H[:,[j+1,k]]=H[:,[k,j+1]]
        t=H[j+2:,j]*inv(H[j+1,j])%p
        H[j+2:]=(H[j+2:]-t[:,None]*H[j+1])%p
        H[:,j+1]=(H[:,j+1]+H[:,j+2:]@t)%p
    assert not np.tril(H,-2).any()
    P=np.zeros((n+1,n+1),np.int64)
    P[0,0]=1
    for j in range(n):
        P[j+1,1:]=P[j,:-1]
        P[j+1]-=H[j,j]*P[j]
        if j:
            t=np.cumprod(np.ones(j,dtype=np.int64))
            for b in reversed(range(j)):
                t[b]=H[b+1,b]*(t[b+1] if b+1<j else 1)%p
            P[j+1]-=(H[:j,j]*t%p)@P[:j]
        P[j+1]%=p
    c=P[n,::-1].copy()
    c[1::2]*=-1
    return c%p
def divroot(v):
    assert sum(v)%p==0
    return np.cumsum(v[:-1])%p
def trim(v):return np.trim_zeros(v,'b')
def gcd(f,g):
    while len(g):
        while len(f)>=len(g):
            f[-len(g):]=(f[-len(g):]-((f[-1]*inv(g[-1]))%p)*g)%p
            f=trim(f)
        f,g=g,f
    return len(f)-1
def translate(d,a,b):
    x=np.zeros_like(d)
    for c in d[::-1]:
        x=(x*a+np.r_[0,x[:-1]]*b)%p
        x[0]=(x[0]+c)%p
    return x
def certificate():
    G,P,_=inputs()
    # Integer test matrix, with precisely reproducible pseudorandom entries.
    rng=np.random.RandomState(4663)
    U=rng.randint(-5,6,(220,336)).astype(np.int64)
    lines=[]
    for i in (256,-256):
        A=U@grad(G,i)%p
        B=U@grad(P,i)%p
        d=detpoly(normalize(A,B))
        assert d[0]==1 and d[-1]!=0
        if hasattr(e,'nodes'):
            for _ in range(4):d=divroot(d)
        assert sum(d)%p
        lines.append((translate(d,0,1+i),translate(d,1,-1+i)))
    for j,(v,w) in enumerate(zip(*lines)):
        assert v[-1] and w[-1]
        k=gcd(v.copy(),w.copy())
        print('path',j,'reduced degree',len(v)-1,'gcd degree',k)
        assert k==0
if __name__=='__main__':certificate()
