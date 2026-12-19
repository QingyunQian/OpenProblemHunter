import numpy as np
from scipy.special import expit,entr
rng=np.random.default_rng(17)
for n in (32,95):
    h=np.diag(rng.uniform(-.4,.4,n))
    a=np.diag(rng.uniform(.5,1,n-1),1)
    h+=a+a.T
    e,U=np.linalg.eigh(h)
    for b in (1,20,500):
        C=(U*expit(-b*e))@U.T
        k=n//2
        C0=C.copy()
        C0[k:,:k]=0;C0[:k,k:]=0
        def S(x):
            z=np.clip(np.linalg.eigvalsh(x),0,1)
            return sum(entr(z)+entr(1-z))
        I=S(C0)-S(C)
        J=max(0,int(np.ceil(np.log2(2*b*max(abs(e))/np.pi))))
        v=np.sum(np.sqrt(np.linalg.svd(C[:k,k:],compute_uv=False)))
        assert -1e-10<I<=8*v<=16*np.sqrt(2)*(J+1)/(1-2**(-.5))
        print(n,b,round(I,8),round(8*v,8))
