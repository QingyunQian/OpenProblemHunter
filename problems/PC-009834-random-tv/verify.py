"""Checks of replica probabilities, the Mellin kernel and final-Haar averaging."""
import numpy as np
from scipy.special import comb,ndtr
from itertools import product
from math import factorial
from scipy.integrate import quad
from scipy.stats import unitary_group
# One noiseless pair. Haar gives Dirichlet(1,1,1,1).
# Therefore counting M reads gives a uniform weak composition.
for M in [4,16,64,128]:
    s=m=0
    for i in range(M+1):
        for j in range(M+1-i):
            k=np.arange(M+1-i-j)
            tv=(abs(4*i-M)+abs(4*j-M)+abs(4*k-M)+abs(4*(M-i-j-k)-M))/(8*M)
            s+=tv.sum()
            m+=len(k)
    assert m==comb(M+3,3,exact=True)
    assert abs(s/m-(3/4)**4)<1/np.sqrt(M)
    print('reads, outcomes, mean and exact TV mean',M,m,s/m,(3/4)**4)
rng=np.random.default_rng(9834)
P=rng.dirichlet([1,2,3,4],3)
p=np.kron(np.kron(*P[:2]),P[2])
exact=abs(p-1/64).sum()/2
# Fourier integration of the tensor-product Mellin factors via independent
# cosine quadrature on each frequency in the expanded product.
loss=0.
for z in 64*p:
    area,err=quad(lambda t:1/(t*t+.25),0,np.inf,weight='cos',wvar=abs(np.log(z)),epsabs=1e-11,limlst=400)
    loss+=np.sqrt(z)*area/(64*np.pi)
print('direct and Mellin TV',exact,1-loss)
assert abs(exact+loss-1)<1e-9
# E X plus a numerical illustration of the critical-scale approximation
# The illustration evaluates the variance proxy and its limiting prefactor.
I=np.eye(2)
pauli=[I,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
basis=np.array([np.kron(x,y) for x,y in product(pauli,repeat=2)])
for lam,d in [(.85,5),(.85,11),(.93,24)]:
    N=16000
    rho=np.zeros((N,4,4),complex)
    rho[:,0,0]=1
    powers=np.array([int(i>0)+int(j>0) for i,j in product(range(4),repeat=2)])
    for _ in range(d):
        U=unitary_group.rvs(4,size=N,random_state=rng)
        rho=U@rho@U.conj().transpose(0,2,1)
        b=np.einsum('ijk,nkj->ni',basis,rho).real
        rho=np.einsum('ni,ijk->njk',b*lam**powers,basis)/4
    y=4*np.diagonal(rho,axis1=1,axis2=2).real-1
    x=(y*y).mean(axis=1)
    ex=(2*lam**2+lam**4)/5*((6*lam**2+9*lam**4)/15)**(d-1)
    assert abs(x.mean()-ex)<6*x.std()/np.sqrt(N)
    assert x.max()<=3*lam**(2*d)
    m=round(1/ex)
    s=m*ex
    print('lambda d theory mean MC mean se m predicted TV and width proxy',lam,d,ex,x.mean(),x.std()/np.sqrt(N),m,2*ndtr(np.sqrt(s)/2)-1,np.exp(-s/8)*np.sqrt(m)*x.std()/np.sqrt(8*np.pi*s))
