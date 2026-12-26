# SPDX-License-Identifier: Apache-2.0
"""Finite Fourier checks. The continuum proof is independent of these cutoffs."""
import numpy as np
from itertools import combinations, product

def destroy(k,n):
    b=list(combinations(range(k),n))
    c={v:i for i,v in enumerate(combinations(range(k),n-1))}
    a=np.zeros((k,len(c),len(b)))
    for j,row in enumerate(b):
        for m,r in enumerate(row):
            a[r,c[row[:m]+row[m+1:]],j]=(-1.)**m
    return a

def verify(K,beta):
    L=64.
    P=2*np.pi/L*np.arange(-K,K+1)
    k=len(P)
    # Even nonnegative interaction, range 0.8. Fourier coefficients include 1/L.
    r,g=np.polynomial.legendre.leggauss(160)
    v=.8/L*np.cos(np.arange(k)[:,None]*2*np.pi/L*.8*r) @ (g*np.exp(1-1/(1-r*r)))
    a,b,c=[destroy(k,n) for n in (3,2,1)]
    def ham(up,lo):
        T=sum(p**2*x.T @ x for p,x in zip(P,up))
        Y=np.zeros_like(T)
        pair={(x,y):lo[y] @ up[x] for x,y in product(range(k),repeat=2) if x!=y}
        for (x,y),A in pair.items():
            for r in range(k):
                s=x+y-r
                if (r,s) in pair:
                    Y+=.5*v[abs(r-x)]*(pair[r,s].T @ A)
        assert np.max(abs(Y-Y.T))<1e-12 and np.linalg.eigvalsh(Y)[0]>-1e-12
        return T+Y,Y
    H,J=ham(a,b)
    h,j=ham(b,c)
    E,U=np.linalg.eigh(H)
    e,u=np.linalg.eigh(h)
    prob,z=np.exp(-beta*E),np.exp(-beta*e)
    ratio=z.sum()/prob.sum()
    prob/=prob.sum()
    z/=z.sum()
    D=S=0.
    biggest=0.
    min_slack=np.inf
    for r in range(k):
        R=np.zeros_like(a[r])
        for x,y in product(range(k),repeat=2):
            l=x+y-r
            if 0<=l<k and x!=y:
                R+=v[abs(r-x)]*b[l].T @ (b[y] @ a[x])
        biggest=max(biggest,np.max(abs(a[r] @ J-j @ a[r]-R)))
        amp=(u.T @ a[r] @ U)**2
        D+=np.sum(z[:,None]*amp)
        S+=np.sum(z[:,None]*amp*(E-e[:,None]))
        if P[r]:
            n=(amp @ prob).sum()
            rem=np.sum((R @ U)**2*prob)
            bound=ratio*np.exp(-beta*P[r]**2/2)+4*rem/P[r]**4
            min_slack=min(min_slack,bound-n)
    assert abs(D-(k-2))<1.e-10 and biggest<1e-11 and min_slack>=-1e-10
    upper=3*np.exp(beta*S/D)/D
    assert ratio<=upper+1e-12
    print(K,beta,*['%.7g'%x for x in (ratio,upper,biggest,min_slack)])

if __name__=='__main__':
    print('K beta Z2/Z3 insertion_upper max_removal_identity_error min_occupation_slack')
    for k in (3,4):
        for beta in (2.,20.,100.):
            verify(k,beta)
    # Exponents from the cell estimates. Check both cutoff inequalities with rounding.
    from math import ceil
    for d in range(1,10001):
        m=ceil(d**.25)
        assert m**4<=16*d and m**12>=d**3
    print('cutoff checks passed')
