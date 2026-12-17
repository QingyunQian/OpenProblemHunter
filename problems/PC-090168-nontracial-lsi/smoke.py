"""Numerical sanity checks only. No floating-point tests enter the proof."""
import numpy as np
from numpy.linalg import norm, svd
from scipy.special import xlogy

rng = np.random.default_rng(81068)


def raw(x):
    p = svd(x,compute_uv=False)**2
    return np.sum(xlogy(p,p))


def trial(x,p):
    d = len(p)
    x = x/norm(x)
    blocks = x.reshape(d,-1,d,x.shape[1]//d).transpose(0,2,1,3)
    m = norm(blocks,axis=(-1,-2))
    w = np.sqrt(p)
    s = min(p)
    target = np.log(1/s-1)/(1-2*s)
    T = w@m.diagonal()
    charge = np.sum(m*m*np.log(w[:,None]*w[None,:]))
    gap = raw(x) - sum(raw(y) for row in blocks for y in row)
    gap += xlogy(m*m,m*m).sum()-charge
    margin = target*(1-T*T)-gap
    if margin < -1e-9:
        raise ArithmeticError(margin)
    return margin


n = 0
for d in [3,4,6,9]:
    for seed in range(40):
        p = rng.uniform(.02,1,size=d)**rng.uniform(.1,5)
        p /= p.sum()
        m = p.argmin()
        a = np.sqrt(p)
        a[m] *= (1-p[m])/p[m]
        U = rng.normal(size=(3,2))+1j*rng.normal(size=(3,2))
        X = np.kron(np.diag(a),U)
        if abs(trial(X,p))>1e-9:
            raise ArithmeticError("lost equality")
        for b in [X,np.kron(np.diag(np.sqrt(p)),U)]:
            for eps in [1e-5,.005,.2,5]:
                V = rng.normal(size=b.shape)+1j*rng.normal(size=b.shape)
                trial(b+eps*norm(b)/norm(V)*V,p)
                n += 1
print("saturation tests",160,"complex rectangular perturbations",n)
