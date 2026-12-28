"""Joint count law using shared Poisson counts and disjoint private counts."""
import numpy as np
from math import comb
from functools import lru_cache
N=12
cap=37
t=np.arange(cap)
def poisson(mu):
    p=np.ones((len(mu),cap))
    p[:,1:]=mu[:,None]/np.arange(1,cap)
    return np.exp(-mu[:,None])*np.cumprod(p,axis=1)
def split(n,k):
    if n==0:return np.array([0.]),np.ones(1)
    u=n*k
    return 2*np.arange(u+1)/u-1,np.array([comb(u,i)/2**u for i in range(u+1)])
@lru_cache(None)
def moms(x,m,r,k,c):
    f=r/N
    fun=(t[:,None]+t[None,:])//m
    if c:
        x1,p=split(1,k)
        v=mu*(1+.12*x+.7*x1)
        z=p[:,None]*poisson(f*v)
        pr=poisson((1-f)*v)
    else:
        x1,p=split(r,k);x2,q=split(N-r,k)
        z=(p@poisson(mu*f*(1+.12*x+.7*x1)))[None,:]
        pr=(q@poisson(mu*(1-f)*(1+.12*x+.7*x2)))[None,:]
    g=pr@fun.T
    u=np.sum(z*g)
    return np.array([u,np.sum(z*(pr@(fun*fun).T)),np.sum(z*g*g)])
def result(m,r,k,c):
    a,b=[(1-c)*moms(x,m,r,k,0)+c*moms(x,m,r,k,1) for x in [-1,1]]
    v,w=(a[1:]+b[1:]-a[0]**2-b[0]**2)/2
    assert -1e-12<w<=v+1e-11
    return np.array([b[0]-a[0],v,w])
def snr(row,P):
    return row[0]/np.sqrt(row[2]+(row[1]-row[2])/P)
def fmt(a):
    return ' '.join('%.9g'%v for v in a)
for mu in [.4,1.,2.]:
    moms.cache_clear()
    print('mu',mu,' m r k c |delta v cov | ratios M=1,2,8,32,128,512,4096')
    for m in (1,2,4,5,7):
        for r in (0,3,9,12):
            for k in (1,4,16):
                b=result(m,r,k,0)
                for c in (0,.5,1):
                    a=result(m,r,k,c)
                    rr=[snr(a,P)/snr(b,P) for P in (1,2,8,32,128,512,4096)]
                    if m==1:
                        # linear counts
                        assert abs(a[1]-(mu+(.7*mu)**2/k*(c+(1-c)/N)))<1e-11
                    if (r==0 and (c==1 or (c==0 and k==1))) or (m==7 and k==1):
                        print(m,r,k,c,fmt(a),fmt(rr))
