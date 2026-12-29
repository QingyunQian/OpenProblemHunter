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
# Two groups of 16 with different uniform input weights, no afferent overlap.
for k in (1,2,4):
    signs=np.array(list(product((-1.,1.),repeat=k)))
    z,p=mixture(12)
    result=np.zeros((B,3,2,1+len(signs),2,2))
    for block in range(B):
        for j in range(6,cap+1):
            t=np.sort(rng.random((batch,j)),axis=1)
            hit=np.array([[firing(t,tau,np.full(j,weight)) for weight in (1.,1.11)] for tau in (.5,1.,10.)])
            counts=np.array([((t*k).astype(int)==i).sum(1) for i in range(k)])
            for xi,x in enumerate([-1,1]):
                l=rate(x,z)
                tab=np.exp(-l/k)[:,None]*l[:,None]**np.arange(j+1)
                independent=np.prod((p@tab)[counts],axis=0)
                L=rate(x,signs)
                common=np.exp(np.log(L)@counts-L.mean(1,keepdims=True))
                W=np.vstack([independent,common])/factorial(j)
                for power in (1,2):
                    result[block,:,xi,:,:,power-1]+=np.swapaxes((hit**power)@W.T,1,2)/batch
    def calc(A):
        out=[]
        for sl in (slice(0,1),slice(1,None)):
            means=[]
            cov=np.zeros((2,2))
            for x in (0,1):
                R=A[x,sl]
                d=R[:,:,0]
                means.append(d.mean(0))
                centered=d-d.mean(0)
                cov+=(centered.T@centered/len(d)+np.diag((R[:,:,1]-d**2).mean(0))/16)/2
            delta=means[1]-means[0]
            assert np.linalg.eigvalsh(cov).min()>0
            out.append(np.sqrt(delta@np.linalg.solve(cov,delta)))
        return np.r_[out,out[1]/out[0]]
    for at,tau in enumerate((.5,1.,10.)):
        A=result[:,at]
        est=calc(A.mean(0))
        loo=np.array([calc((A.sum(0)-x)/(B-1)) for x in A])
        print('weighted k tau, base shared ratio, SE',k,tau,est,np.sqrt(B-1)*loo.std(0))
