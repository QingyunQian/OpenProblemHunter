import numpy as np
from scipy.stats import nchypergeom_fisher
from scipy.optimize import brentq
from itertools import product
# K,R,K,R basis. A=00 and B=11 in the individual two-state spaces.
index=np.arange(16).reshape((2,)*4)
I=np.eye(16)
K=I[index.swapaxes(0,2).ravel()]
R=I[index.swapaxes(1,3).ravel()]
P=[(I+i*K)@(I+j*R)/4 for i,j in [(1,1),(1,-1),(-1,1),(-1,-1)]]
def rho(v,phi):
    m=np.zeros((4,4),complex)
    m[0,0]=m[3,3]=.5
    m[3,0]=.5*v*np.exp(1j*phi)
    m[0,3]=m[3,0].conjugate()
    return m
def probs(v,w,phi):
    r=np.kron(rho(v,0),rho(w,phi))
    p=np.array([np.trace(q@r).real for q in P])
    x=v*w*np.cos(phi)
    assert np.allclose(p,np.array([5+x,1-x,1-x,1+x])/8)
    return p
for v,w,phi in product([0,.5,1],[.1,.7,1],np.linspace(0,np.pi*2,61)):probs(v,w,phi)
for phi in [0,np.pi/2,np.pi]:print('phase and eo ee oo oe',phi,probs(1,1,phi))
rng=np.random.default_rng(12830)
def ci(tbl,alpha=.025):
    # given total, total Ee, total first row, only the odds ratio matters
    x=int(tbl[0,0])
    M=int(tbl.sum())
    n=int(tbl[:,0].sum())
    N=int(tbl[0].sum())
    mn=max(0,N-(M-n))
    mx=min(n,N)
    # Direct normalized log weights including the endpoints.
    from scipy.special import gammaln as g,logsumexp
    k=np.arange(mn,mx+1)
    base=-g(k+1)-g(n-k+1)-g(N-k+1)-g(M-n-N+k+1)
    def tail(a,upper):
        weights=base+k*a
        return np.exp(logsumexp(weights[k>=x] if upper else weights[k<=x])-logsumexp(weights))-alpha/2
    left=-np.inf if x==mn else brentq(lambda a:tail(a,True),-60,60)
    right=np.inf if x==mx else brentq(lambda a:tail(a,False),-60,60)
    return -np.tanh(np.array([right,left])/4)
delta=.46
for phase in [0,np.pi/2]:
    p=np.array([probs(.9,.8,delta+phase+i*np.pi)[[1,3]] for i in range(2)])
    mu=np.array([[3600],[950]])*np.array([2.4,.6])*p
    def invert(z):
        od=z[0,0]*z[1,1]/(z[1,0]*z[0,1])
        return (1-np.sqrt(od))/(1+np.sqrt(od))
    target=.72*np.cos(delta+phase)
    assert abs(invert(mu)-target)<1.e-12
    y=rng.poisson(mu)
    bounds=ci(y)
    print('ee oe synthetic rows',y,'target, estimate, joint limits',target,invert(y),bounds)
    assert bounds[0]<target<bounds[1]
for tbl in [np.array([[0,300],[100,0]]),np.zeros((2,2),int)]:
    print('boundary',tbl,ci(tbl))
