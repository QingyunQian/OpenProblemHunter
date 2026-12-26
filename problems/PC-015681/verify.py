"""Periodic half torus. All numbers for one real component."""
import numpy as np
from scipy.linalg import toeplitz, cholesky, cho_solve
def need(ok):
    if not ok:
        raise ArithmeticError
def ent(L, only, r, check=False):
    p=4*np.sin(np.pi*np.arange(L)/L)**2
    N=L//2
    H=0.
    for y in range(N+1):
        w=np.sqrt(p+p[y]+(0 if only else (r/L)**2))
        if only and not y: w[0]=r/L
        blocks=[toeplitz(np.fft.ifft(v).real[:N]) for v in (1/w,w)]
        fac=[cholesky(b,lower=True) for b in blocks]
        H+=(1 if y in (0,N) else 2)*sum(np.log(np.diag(c)).sum() for c in fac)
        if not y and only:
            u=np.ones(N)
            a,b=[u@cho_solve((c,True),u) for c in fac]
            A=a/r
            B=b*r/L**2
    if check:
        J=np.arange(L*L)
        i,j=J//L,J%L
        q=np.sqrt(p[:,None]+p)
        q[0,0]=r/L
        z=0.
        for v in (1/q,q):
            C=np.fft.ifft2(v).real
            for ix in [i<N,i>=N]:
                x,y=i[ix],j[ix]
                M=C[x[:,None]-x,y[:,None]-y]
                sign,det=np.linalg.slogdet(M)
                need(sign==1)
                z+=det/4
        need(abs(z-H)<2.e-10)
    return (H,A,B) if only else H

def shift(r,A,B):
    return .5*(np.log1p(A*(1/r-1))+np.log1p(B*(r-1)))

for L in [8,12]:
    h,a,b=ent(L,True,1,True)
    for r in [.01,2,10]:
        need(abs(ent(L,True,r,True)[0]-h-shift(r,a,b))<1.e-10)
print("Direct 2D, complements and rank-one update passed")
print("L A B ; intercepts at r=0.01, 0.1, 1, 2, 4, 8 ; mass r=1 ; subtracted soft limit")
for L in [24,48,96,192,384,768]:
    h,a,b=ent(L,True,1)
    need(0<a<1 and 0<b<1)
    v=np.array([h+shift(t,a,b) for t in [.01,.1,1,2,4,8]]+[ent(L,False,1),h+.5*np.log(a*(1-b))])
    if L>24: print(L,'%.6f %.6f'%(a,b),*(f'{x:.7f}' for x in 2*old-v))
    old=v
