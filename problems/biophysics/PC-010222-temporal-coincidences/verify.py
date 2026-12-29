noise=.7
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
    p=po(u/2*(1+.12+noise*x),24)
    q=po(u/2*(1-.12+noise*x),24)
    w=weights(c)
    if shared:
        # sums sufficient since conditional rates identical
        p=po(u*(1+.12+noise*x),38)
        q=po(u*(1-.12+noise*x),38)
        y=p.T@w@q
    else:
        a=p.T@w@q
        y=np.kron(a,a)
    return risk(y,y.T)
@lru_cache(None)
def obs(u,m,order):
    # For m=1 the counts already suffice.
    v=np.array([u*(1+.12*x+noise*z) for x in (-1,1) for z in (-1,0,1)])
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
        return po(u*(1+.12*sign+noise*vals),m*40).reshape(len(vals),40,m).sum(2)
    y=probs(1).T@w@probs(-1)
    return risk(y,y.T)
for u in (1.,1.5):
    for m in (2,5,7):
        a,b=[reduced(u,.05,s,m) for s in [False,True]]
        print("ordered counts",u,m,a,b,a-b)
        for s,p in enumerate([a,b]):
            assert output(u,.05,s,m,32)<=p+1e-12

# Hold all settings except noise amplitude fixed.
noise=.30
obs.cache_clear()
from fractions import Fraction as F
def coeff(m):
    def M(x,shared):
        a=F(1)+F(12,100)*x
        z=F(3,10)
        g=((a+z)**m+(a-z)**m)/2
        return g if shared else (g+a**m)/2
    def c(shared):
        high,low=M(1,shared),M(-1,shared)
        return (high-low)**2/(high+low)/factorial(m)
    return c(1)-c(0)
assert coeff(5)>0
c=F(1,20)
s,t=F(9,200),F(9,100)
d=F(12,100)
linear=4*d*d*(t-s)*((1+c)/2-1/((1+d*d+t)*(1+d*d+s)))
assert linear<0
print('small-slot leading gain coefficients for m=1 and m=5',linear,coeff(5))
for u in [.05,.1,.25,.4,.75,1.]:
    for c in [0.,.05,.5,.95]:
        a,b=[inputs(u,c,z) for z in (0,1)]
        row=[a-b]
        for m in [1,2,4,5,7]:
            vals=np.array([[output(u,c,z,m,r) for z in (0,1)] for r in (16,32)])
            assert np.max(abs(vals[0]-vals[1]))<5e-11
            vp,vq=vals[1]
            if m==1: assert abs(vq-b)<1e-10
            row.append(vp-vq)
        print('.30 gain labelled,1,2,4,5,7',u,c,*['%+.8g'%z for z in row])
