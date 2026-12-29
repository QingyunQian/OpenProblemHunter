"""A numerical regression for the comparison homeomorphism on diagonal SL2 models."""
import numpy as np
rng=np.random.default_rng(13475)
def normalize(B):
    return B/np.sqrt(np.linalg.det(B))
def inverse_root(B):
    # B is SPD with det=1. Cayley-Hamilton gives sqrt(B)=(B+I)/sqrt(tr(B)+2).
    return np.linalg.solve(B+np.eye(2),np.eye(2))*np.sqrt(np.trace(B)+2)
def point(Z,weights):
    return normalize((Z*weights)@Z.T)
def go(Z,w):
    return inverse_root(point(Z,w))@Z
err=0.
for m in (2,3,4,7):
    for _ in range(100):
        W=np.exp(rng.uniform(-1,1,m))
        Z=np.linalg.qr(rng.normal(size=(m,2)))[0].T
        Y=go(Z,W)
        angle=rng.uniform(-3.,3.)
        c,s=np.cos(angle),np.sin(angle)
        R=np.array([[c,-s],[s,c]])
        err=max(err,np.max(abs(point(Y,W)-np.eye(2))),np.max(abs(go(Y,np.ones(m))-Z)),
                np.max(abs(go(R@Z,W)-R@Y)))
        # Continuous minimax in this model can use a weight depending on p.
        # Along a diagonal geodesic the squared adjoint norm is 1+2cosh(4t).
        t=rng.uniform(-1,1)
        def adcost(t): return 1+2*np.cosh(4*t)
        assert adcost(t-.1)+adcost(t+.1)>2*adcost(t)
assert err<1e-11
print("400 weighted comparisons and inverse/rotation checks, max error",err)
