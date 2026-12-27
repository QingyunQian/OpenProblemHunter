# SPDX-License-Identifier: Apache-2.0
"""Transfer-matrix checks for the constrained row gas, a=h=J=1."""
import math
from itertools import product
import numpy as np
from scipy.special import roots_legendre, logsumexp
from scipy.optimize import brentq

r=.2
e=.3
kappa=2.
p=1-2*r

def matrix(beta,n):
    x,w=roots_legendre(n)
    u=np.sqrt(w/2)
    return u, np.outer(u,u)*np.exp(-beta*(x[:,None]-x[None,:])**2)
def rates(beta,n):
    u,T=matrix(beta,n)
    ev,V=np.linalg.eigh(T)
    lam=ev[-1]
    return beta*e+np.log(lam),lam,(u @ V[:,-1])**2,(u @ T @ u)/lam
def model(beta,M,n=64):
    u,T=matrix(beta,n)
    v=u.copy()
    runs=[0.]
    A0=math.sqrt(math.pi/(beta*kappa*M))*math.erf(r*math.sqrt(beta*kappa*M))
    for j in range(1,M+1):
        v=T @ v
        runs.append(j*(math.log(A0)+M*beta*e)+M*math.log(u @ v))
    return np.array(runs)
def partition(L,run):
    # f[n] for n consecutive inter-row bonds, first run followed by a free bond
    z=[0.]
    for n in range(1,L+1):
        options=[run[n]]+[run[j]+math.log(p)+z[n-j-1] for j in range(n)]
        z.append(logsumexp(options))
    return z[L]
def direct(L,run):
    logs=[]
    for word in product([0,1],repeat=L):
        m=0
        l=0.
        for b in word:
            if b:
                m+=1
            else:
                l+=run[m]+math.log(p)
                m=0
        logs.append(l+run[m])
    return logsumexp(logs)
if __name__=='__main__':
    roots=[]
    for n in (20,40,80):
        root=brentq(lambda beta: rates(beta,n)[0],.01,30)
        roots.append(root)
        h=.0001
        derivative=(rates(root+h,n)[0]-rates(root-h,n)[0])/(2*h)
        _,lam,c,c1=rates(root,n)
        assert 0<c<c1<1 and derivative>0
        print(n,'critical beta, lambda, c, c1, slope',
              *['%.9f'%z for z in (root,lam,c,c1,derivative)])
    assert np.ptp(roots)<1.e-8
    for beta in (1.,root,6.):
        H=rates(beta,80)[0]
        print('beta %.9f H %.9f'%(beta,H))
        for M in (8,32,128,256):
            L=M-1
            run=model(beta,M)
            z=partition(L,run)
            if M==8:
                assert abs(z-direct(L,run))<1.e-11
            probs=[math.exp(min(0.,x-z)) for x in [L*math.log(p),run[L]]]
            print('M, pressure, Pr(all free), Pr(all active)',
                  M,'%.7f %.7f %.7f'%(z/(M*M),*probs))
    for q in (.1,.01,.001):
        print('S(0,ky) / ky^2',q,'%.7f'%((1-(math.sin(q)/q)**2)/q**2))
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from planar import main
    main()
