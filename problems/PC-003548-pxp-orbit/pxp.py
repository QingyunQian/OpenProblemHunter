# SPDX-License-Identifier: Apache-2.0
"""Periodic PXP. Build the exact seed symmetry block; no FSA truncation in H."""
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.integrate import simpson, cumulative_simpson
from scipy.fft import dct

def ring(n):
    # Generate all strings without 11. Add the closing bond last.
    a,b=np.array([0],np.int64),np.array([1],np.int64)
    for i in range(1,n):
        a,b=np.r_[a,b],a+(1<<i)
    return np.r_[a,b[b%2==0]]

def rep(x,n):
    # Reflection i -> -i fixes both sublattices.
    r=x&1
    for i in range(1,n):
        r|=((x>>i)&1)<<(n-i)
    m=(1<<n)-1
    u=np.minimum(x,r)
    best=u.copy()
    for _ in range(1,n//2):
        # Rotate both pointwise. A minimum need not remain the minimum on rotation.
        x=((x<<2)&m)|(x>>(n-2))
        r=((r<<2)&m)|(r>>(n-2))
        np.minimum(best,np.minimum(x,r),out=best)
    return best

def matrix(n):
    x=ring(n)
    assert np.all(x[1:]>x[:-1])
    keys=rep(x,n)
    u,inv,size=np.unique(keys,return_inverse=True,return_counts=True)
    seed=((1<<n)-1)//3
    j0=np.searchsorted(u,seed)
    assert u[j0]==seed and size[j0]==1 and size.sum()==len(x)
    I=[];J=[]
    for i in range(n):
        allowed=((u>>((i+1)%n))|(u>>((i-1)%n)))&1==0
        src=np.flatnonzero(allowed)
        target=u[src]^(1<<i)
        loc=np.searchsorted(x,target)
        assert np.array_equal(x[loc],target)
        I.append(src);J.append(inv[loc])
    I=np.concatenate(I);J=np.concatenate(J)
    H=coo_matrix((np.sqrt(size[I]/size[J]),(I,J)),shape=(len(u),len(u))).tocsr()
    assert np.max(np.abs((H-H.T).data),initial=0)<1.e-12
    layers=np.bitwise_count(u^seed).astype(int)
    assert np.all(abs(layers[I]-layers[J])==1)
    return H,layers,j0,len(x)

def fsa(n,H,layers,j0):
    # Each real column is kept only on its layer.
    v=np.zeros(len(layers));v[j0]=1
    amps=v.copy()
    h=[];b=[0.]
    for j in range(n+1):
        w=H@v
        if j:
            back=np.where(layers==j-1,w-h[-1]*amps,0)
            b.append(np.linalg.norm(back))
        if j<n:
            v=np.where(layers==j+1,w,0)
            h.append(np.linalg.norm(v))
            v/=h[-1]
            amps+=v
    assert abs(h[0]**2-n/2)<1e-11 and abs(h[1]**2-(n-2))<1e-11
    return np.array(h),np.array(b),amps

def orbit(h,b,steps=2048):
    n=len(h)
    theta=np.linspace(0,2*np.pi,steps+1)
    c,s=np.cos(theta/2),np.sin(theta/2)
    basis=np.sqrt([float(math.comb(n,j)) for j in range(n+1)])
    m=np.array([basis[j]*c**(n-j)*s**j for j in range(n+1)])
    assert np.max(abs((m*m).sum(axis=0)-1))<1.e-12
    v=(2/n)*sum(h[j]*basis[j]*basis[j+1]*c**(2*(n-1-j))*s**(2*j)
                for j in range(n))
    dm=np.zeros_like(m)
    g=np.zeros_like(m)
    for j in range(n):
        a=.5*math.sqrt((j+1)*(n-j))
        dm[j+1]+=a*m[j]
        dm[j]-=a*m[j+1]
        g[j+1]+=h[j]*m[j]
        g[j]-=h[j]*m[j+1]
    res=g-dm*v
    assert np.max(abs((res*dm).sum(axis=0)))<1.e-10 and v.min()>0
    rhoin=(res*res).sum(axis=0)
    rhoout=(b**2)@(m*m)
    rho=rhoin+rhoout
    t=cumulative_simpson(1/v,x=theta,initial=0)
    def integral(y):
        return simpson(y/v,x=theta)
    T=t[-1]
    omega=2*np.pi/T
    pred=integral(m[0]*np.cos(omega*t))/T
    return (np.array([T,integral(np.sqrt(rho)),integral(rho),integral(rhoout),pred]),
            (theta,m,dm,v,t))

def moments(n,H,j0,d):
    # mu[2r] from cos(2r theta)=2 cos(r theta)^2-1.
    a=np.zeros(H.shape[0]);a[j0]=1
    z=np.zeros_like(a)
    mu=np.zeros(d+1);mu[0]=1
    for i in range(1,1+d//2):
        z,a=a,(H@a)*((1 if i==1 else 2)/n)-z
        mu[2*i]=2*(a@a)-1
    return mu

def quadrature(n,mu):
    # Interpolation functional. Weights need not be positive.
    E=n*np.cos(np.pi*(np.arange(len(mu))+.5)/len(mu))
    q=dct(mu,type=3)/len(mu)
    assert abs(q.sum()-1)<1e-12
    return E,q
