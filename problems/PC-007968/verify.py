import numpy as np
from itertools import combinations
n=12
T=np.roll(np.eye(n),1,axis=0)
K=3*np.eye(n)-T-T.T
# Solve independently by a finite neighbor polynomial, using Cayley-Hamilton
p=np.poly(K)
q=np.zeros_like(K)
for c in p[:-1]:q=q@K+c*np.eye(n)
Q=-q/p[-1]
R=np.linalg.inv(K)
err=np.linalg.norm(Q-R)
if err>1e-7:raise ValueError('mediator')
D=[]
for idx in combinations(range(n),3):
    x=np.zeros(n); x[list(idx)]=1
    y=R@x
    for k in range(1,n):
        u=np.roll(x,k)-x
        v=R@u
        if np.linalg.norm(v-(np.roll(y,k)-y))>1e-12:raise ValueError('translation')
        if not np.any(u):
            continue
        ratio=(v@v)/(u@u)
        if ratio<1/25-1e-10 or ratio>1+1e-10:raise ValueError('spectral')
        D.append(ratio)
print('direct vs polynomial',err,'distinct comparisons',len(D),min(D),max(D))
s=(-1.)**np.arange(n)
if np.linalg.norm((np.eye(n)+T)@s)>1e-12:raise RuntimeError('dark pattern')
