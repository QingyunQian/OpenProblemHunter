"""Finite-depth check. Integrate the conditional transform before averaging."""
import numpy as np
from scipy.stats import unitary_group
from scipy.special import ndtr,roots_legendre
from itertools import product
from multiprocessing import Pool
I=np.eye(2)
pauli=[I,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
basis=np.array([np.kron(x,y) for x,y in product(pauli,repeat=2)])
powers=np.array([int(i>0)+int(j>0) for i,j in product(range(4),repeat=2)])
def integrate(p,stop,n):
    a,b=roots_legendre(n)
    tau=(a+1)*stop/2
    lp=np.log(p)
    A=np.exp((.5+1j*tau[:,None,None])*lp[None,:,:]).mean(2)
    return 1-stop/(2*np.pi)*np.sum(A.prod(1).real*b/(.25+tau*tau))
def sample(args):
    lam,d,m,i=args
    rng=np.random.default_rng([30834,round(100*lam),d,i])
    rho=np.zeros((m,4,4),complex)
    rho[:,0,0]=1
    for _ in range(d):
        U=unitary_group.rvs(4,size=m,random_state=rng)
        rho=U@rho@U.conj().transpose(0,2,1)
        b=np.einsum('ijk,nkj->ni',basis,rho).real
        rho=np.einsum('ni,ijk->njk',b*lam**powers,basis)/4
    p=4*np.diagonal(rho,axis1=1,axis2=2).real
    S=((p-1)**2).mean(1).sum()
    V=integrate(p,20.,112)
    err=abs(integrate(p,36.,192)-V) if i<40 else 0
    return S,V,err
if __name__=='__main__':
    with Pool(8) as pool:
        for lam,d in [(.85,5),(.85,11),(.93,24)]:
            mu=(2*lam**2+lam**4)/5*((6*lam**2+9*lam**4)/15)**(d-1)
            m=round(1/mu)
            S,V,err=np.array(pool.map(sample,[(lam,d,m,i) for i in range(768)],chunksize=6)).T
            u=m*mu
            print(lam,d,m,'s',u,'TV mean,sd',V.mean(),V.std(),'limit curve and linearized width',2*ndtr(np.sqrt(u)/2)-1,np.exp(-u/8)*S.std()/np.sqrt(8*np.pi*u),'correlation',np.corrcoef(S,V)[0,1],'resolution check',err.max(),flush=True)
