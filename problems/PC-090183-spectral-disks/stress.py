"""Diagnostics only. Test the jump-space bound directly in the orthogonal complements."""
import numpy as np
rng=np.random.default_rng(90183)
def require(b):
    if not b:raise ArithmeticError
def rand(m,k):return rng.normal(size=(m,k))+1j*rng.normal(size=(m,k))
def one(X,W,T):
    c=X[:,0];b=W[:,0]
    S=(np.linalg.norm(c)**2+np.linalg.norm(b)**2)/2
    C=(np.linalg.norm(X[:,1:])**2+np.linalg.norm(W[:,1:])**2)/2
    delta=S-abs(np.vdot(c,b))
    scale=S+C
    p=np.linalg.svd(X.conj().T@W,compute_uv=False).sum()
    m=max(scale-p,0.)
    g=abs(np.vdot(X,W@T.T))
    need=max(0.,np.sqrt(max(delta,0.))-np.sqrt(C))**2
    eps=5e-12*max(scale,1.)
    require(g<=p+eps and p<=scale+eps and need<=m+eps)
    return delta,C,scale-g
for k in range(1,7):
    for j in range(500):
        d=1+j%10
        X,W=rand(d,k+1),rand(d,k+1)
        if j%3==0:
            X[:,1:]*=.02;W[:,1:]*=.02
        if j%5==0:W[:,0]=0
        if j%7==0:X[:,0]=W[:,0]*1j
        T=rand(k+1,k+1)
        T/=np.linalg.norm(T,ord=2)
        one(X,W,T)
print('PASS 3000 complex contractions in dimensions 3 to 8')
# Orthogonal leading vectors, swapped with a one-dimensional complement.
for a in np.linspace(0,1,101):
    d,C,m=one(np.diag([1,a]),np.array([[0,a],[1,0]]),np.array([[0,1],[1,0]]))
    require(abs(d-1)<1e-12 and abs(C-a*a)<1e-12 and abs(m-(1-a)**2)<1e-12)
print('PASS 101 equality examples for the auxiliary inequality')
