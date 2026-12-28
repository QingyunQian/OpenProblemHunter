"""Exact finite mixtures, no time stepping. Per-slot observations."""
import numpy as np
from itertools import product
from math import factorial
from functools import lru_cache
def po(v,L):
    v=np.atleast_1d(v)
    p=np.ones((len(v),L));p[:,1:]=v[:,None]/np.arange(1,L)
    return np.cumprod(p,axis=1)*np.exp(-v[:,None])
def risk(p,q):
    assert min(p.sum(),q.sum())>1-5e-12
    return (2*p*q/np.maximum(p+q,1e-300)).sum()
def weights(c):
    return (1+c*np.outer([-1.,1],[-1.,1]))/4
def inputs(u,c,shared):
    x=np.array([-1.,1])
    p=po(u/2*(1+.12+.7*x),24)
    q=po(u/2*(1-.12+.7*x),24)
    w=weights(c)
    if shared:
        # sums sufficient since conditional rates identical
        p=po(u*(1+.12+.7*x),38)
        q=po(u*(1-.12+.7*x),38)
        y=p.T@w@q
    else:
        a=p.T@w@q
        y=np.kron(a,a)
    return risk(y,y.T)
@lru_cache(None)
def obs(u,m,order):
    # For m=1 the counts already suffice.
    v=np.array([u*(1+.12*x+.7*z) for x in (-1,1) for z in (-1,0,1)])
    if m==1:return po(v,38)
    t,w=np.polynomial.legendre.leggauss(order)
    t=(t+1)/2; w=w/2
    out=[po(v,m).sum(1)[:,None]]
    for k in range(m,39,m):
        a=v[:,None]*t
        g=po(a.ravel(),k)[:,-1].reshape(a.shape)*v[:,None]
        h=po((v[:,None]-a).ravel(),m).sum(1).reshape(a.shape)
        out.append(g*h*w)
    return np.column_stack(out)
def output(u,c,shared,m,order):
    x=obs(u,m,order)
    w=weights(c)
    if shared:
        p,q=x[[3,5]],x[[0,2]]
    else:
        w=np.kron(w,w)
        p,q=x[[3,4,4,5]],x[[0,1,1,2]]
    y=p.T@w@q
    return risk(y,y.T)
for u in [.4,1.,1.5,2.,3.]:
    for c in [0.,.05,.5,.95]:
        a,b=[inputs(u,c,z) for z in (0,1)]
        print('duration',u,'corr',c,'input risk iid, shared',a,b)
        print('m, 1-risk iid/shared, risk reduction')
        for m in (1,2,4,5,7):
            vals=np.array([[output(u,c,z,m,r) for z in (0,1)] for r in (16,32)])
            assert np.max(abs(vals[0]-vals[1]))<5e-11
            v,w=vals[1]
            assert v>=a-1e-11 and w>=b-1e-11
            if m==1:assert abs(w-b)<1e-11
            print(m,'%.11g %.11g %+.11g'%(1-v,1-w,v-w))
# Aggregate the ordered pair of binned output spike counts.
# An independent check that the effect does not require sub-slot timing.
def reduced(u,c,shared,m):
    z=1 if shared else 2
    vals=np.array([-1.,1.]) if shared else np.array([-1.,0.,0.,1.])
    w=weights(c) if shared else np.kron(weights(c),weights(c))
    def probs(sign):
        return po(u*(1+.12*sign+.7*vals),m*40).reshape(len(vals),40,m).sum(2)
    y=probs(1).T@w@probs(-1)
    return risk(y,y.T)
for u in (1.,1.5):
    for m in (2,5,7):
        a,b=[reduced(u,.05,s,m) for s in [False,True]]
        print("ordered counts",u,m,a,b,a-b)
        for s,p in enumerate([a,b]):
            assert output(u,.05,s,m,32)<=p+1e-12
