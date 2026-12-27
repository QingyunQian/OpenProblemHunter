# Independent endpoint integration vs the compressed Blaschke formula.
import numpy as np
from scipy.linalg import toeplitz
from scipy.special import xlogy
for R in [3,4,7,13]:
    a=.41+.23j
    # B(z)=+i or -i at the 2R endpoints.
    ends=[]
    for h in [1j,-1j]:
        pol=np.zeros(R+1,complex)
        pol[0]=1
        pol[1]=-a
        pol[-2]=h*a.conjugate()
        pol[-1]=-h
        ends.extend(np.angle(np.roots(pol)))
    e=np.sort(ends)
    f=np.r_[e[1:],e[0]+2*np.pi]
    z=np.exp(.5j*(f+e))
    sel=(z**(R-1)*(z-a)/(1-a.conjugate()*z)).real>0
    if abs(np.sum((f-e)[sel])-np.pi)>1.e-9:raise ValueError
    for N in (R+1,2*R,3*(R-1)):
        j=np.arange(1,N)[:,None]
        c=(np.exp(-1j*j*e[sel])-np.exp(-1j*j*f[sel])).sum(1)/(2j*np.pi*j[:,0])
        C=toeplitz(np.r_[.5,c])
        J=np.eye(N,k=-1)
        I=np.eye(N)
        T=np.linalg.matrix_power(J,R-1)@(J-a*I)@np.linalg.inv(I-a.conjugate()*J)
        U=np.linalg.matrix_power(J,R)
        err=np.max(abs(C-I/2-(T+T.conj().T)/np.pi))
        def entropy(C):
            x=np.linalg.eigvalsh(C)
            return -sum(xlogy(x,x)+xlogy(1-x,1-x))
        gap=entropy(I/2+(U+U.T)/np.pi)-entropy(C)
        if err>1.e-9 or gap<=0:raise ArithmeticError
        print(R,N,'error < 1e-9, gap %.8f'%gap)
