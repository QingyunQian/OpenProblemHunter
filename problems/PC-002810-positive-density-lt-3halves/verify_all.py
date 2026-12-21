"""Finite-dimensional sanity checks only. Requires NumPy."""
import numpy as np
rng=np.random.default_rng(2810)
def require(b):
    if not b: raise ArithmeticError("check failed")
minimum=1e10
for n in (3,7,11):
    e=np.arange(n,dtype=float)-2
    v=rng.normal(size=(n,n))
    v=(v+v.T)/3
    h=np.diag(e)+v
    ev,U=np.linalg.eigh(h)
    for t in (-1.5,0.,1.23,3.8):
        P=np.diag((e<=t).astype(float))
        R=(U*(ev<=t))@U.T
        Q=R-P
        D=np.maximum(t-ev,0).sum()-np.maximum(t-e,0).sum()+np.trace(P@v)
        weight=np.sum((Q@U)**2*abs(ev-t))
        require(D>=-1e-11 and abs(D-weight)<1e-10)
        trial=.6*Q
        require(abs(-np.trace((h-t*np.eye(n))@trial)-.6*D)<1e-10)
        minimum=min(minimum,D)
print("12 relative identities including free levels, minimum",minimum)
# For d=1, gamma=3/2 and mu=1 the averaged free density is 3/16.
# The derivative is 3/8. A single twist need not have these values.
for L in (3,9):
    theta=2*np.pi*(np.arange(40000)+.5)/40000
    z=np.maximum(1-((2*np.pi*np.arange(-5,6)[:,None]+theta)/L)**2,0)
    a=np.sum(z**1.5,axis=0)/L
    b=1.5*np.sum(np.sqrt(z),axis=0)/L
    require(abs(a.mean()-3/16)<1e-7 and abs(b.mean()-3/8)<2e-6)
    require(np.ptp(a)>1e-4)
    print("L, twist average, first variation, single twist range",L,a.mean(),b.mean(),np.ptp(a))
print("PASS finite checks only")
