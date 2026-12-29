'''Event-time quadrature with count strata and independent random batches.'''
from itertools import product
from math import comb, factorial
import numpy as np
from scipy.stats import poisson
rng=np.random.default_rng(219131)
B=16
batch=1800
cap=23
def rate(x,z):return 2*(1+.12*x+.7*z)
def mixture(n):
    z=2*np.arange(n+1)/n-1
    return z,np.array([comb(n,i)*2.**(-n) for i in range(n+1)])
def firing(t,tau,weights):
    V=np.zeros(len(t));Y=np.zeros(len(t))
    old=0.
    for j,time in enumerate(t.T):
        V=V*np.exp((old-time)/tau)+weights[j]
        hit=V>=6.22
        V[hit]=0.
        Y+=hit
        old=time
    return Y
M=np.array([1,8,32,128,4096])
def metrics(rows):
    # stimulus, sharing, means and second moments and pair product
    a,b=rows
    d=b[:,0]-a[:,0]
    v,w=((a[:,1:]+b[:,1:]-a[:,:1]**2-b[:,:1]**2)/2).T
    return d[:,None]/np.sqrt(w[:,None]+(v-w)[:,None]/M)
def summarize(name,obs):
    def f(y):
        D=metrics(y)
        assert np.all(D>0)
        return np.r_[D[:,2],D[1]/D[0]]
    R=f(obs.mean(0))
    loo=np.array([f((obs.sum(0)-row)/(B-1)) for row in obs])
    print(name,'base shared M32, ratios M=1,8,32,128,4096')
    print('est',R)
    print('SE ',np.sqrt(B-1)*loo.std(axis=0),flush=True)
print('omitted tag second moment bound',3.64**2*poisson.sf(cap-2,3.64)+3.64*poisson.sf(cap-1,3.64))
for k in (1,2,4):
    signs=np.array(list(product((-1.,1.),repeat=k)))
    z,p=mixture(12)
    result=np.zeros((B,3,2,2,3))
    for block in range(B):
        acc=np.zeros((3,2,1+len(signs),2))
        for j in range(7,cap+1):
            t=np.sort(rng.random((batch,j)),axis=1)
            hit=np.array([firing(t,tau,np.ones(j)) for tau in (.5,1.,10.)])
            counts=np.array([((t*k).astype(int)==i).sum(1) for i in range(k)])
            for xi,x in enumerate([-1,1]):
                l=rate(x,z)
                tab=np.exp(-l/k)[:,None]*l[:,None]**np.arange(j+1)
                independent=np.prod((p@tab)[counts],axis=0)
                L=rate(x,signs)
                common=np.exp(np.log(L)@counts-L.mean(1,keepdims=True))
                W=np.vstack([independent,common])/factorial(j)
                for power in (1,2):
                    acc[:,xi,:,power-1]+=(hit**power)@W.T/batch
        for c,sl in enumerate([slice(0,1),slice(1,None)]):
            Z=acc[:,:,sl,:]
            result[block,:,:,c,:2]=Z.mean(2)
            result[block,:,:,c,2]=(Z[...,0]**2).mean(2)
        result[block,:,:,0,2]=result[block,:,:,0,0]**2
    # For independent rates and disjoint sets covariance vanishes identically.
    for a,tau in enumerate((.5,1.,10.)):
        mat=result[:,a].copy()
        mean=mat[:,:,0,0].mean(0)
        mat[:,:,0,2]=2*mat[:,:,0,0]*mean-mean**2
        summarize(('disjoint k,tau',k,tau),mat)
    if k==1:
        saved=result.copy()
# Distinct overlap contributions at one-block noise using shared and private
# Poisson processes conditioned on their counts. Sample shared timestamps once.
for r in (3,9):
    frac=np.array([r,12-r,12-r])/12
    # Proposal has expected 7 spikes per cell.
    grid=np.arange(100)
    tables=np.empty((2,2,3,len(grid)))
    for xi,x in enumerate((-1,1)):
        for idx,n in enumerate([r,12-r,12-r]):
            z,p=mixture(n)
            l=rate(x,z)
            for c in range(2):
                if c==1:l=rate(x,np.array([-1.,1.]));p=np.array([.5,.5])
                W=np.exp((7-l)*frac[idx])[:,None]*(l[:,None]/7)**grid
                tables[xi,c,idx]=p@W
    cross=np.zeros((B,2,2))
    for b in range(B):
        for _ in range(20):
            times=[];counts=[]
            for f in frac:
                n=rng.poisson(7*f,5000)
                counts.append(n)
                times.append(np.where(np.arange(n.max())[None,:]<n[:,None],rng.random((len(n),n.max())),2.))
            count=np.array(counts)
            vals=[]
            for i in (1,2):
                t=np.sort(np.c_[times[0],times[i]],axis=1)
                vals.append(firing(t,1.,(t<1.).T))
            term=vals[0]*vals[1]
            for xi,x in enumerate((-1,1)):
                weight=np.prod([tables[xi,0,h,count[h]] for h in range(3)],axis=0)
                ratecommon=rate(x,np.array([[-1.],[1.]]))
                both=(np.exp((7-ratecommon)*frac.sum())*(ratecommon/7)**count.sum(0)).mean(0)
                cross[b,xi]+=np.array([(term*weight).mean(),(term*both).mean()])/20
    mat=saved[:,1].copy()
    mat[:,:,:,2]=cross
    summarize(('overlap r,tau,k',r,1.,1),mat)
