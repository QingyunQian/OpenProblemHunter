import numpy as np
from scipy.linalg import expm
for n in range(2,5):
    labels=np.arange(4**n)
    Q=np.ones((1,1))
    D=Q.copy()
    for i in range(n):
        Q=np.kron(Q,3*np.eye(4)-.5)
        D=np.kron(D,np.eye(4)/3+1/6)
    energy=sum(((labels//4**i)%2)^((labels//4**(i+1))%2) for i in range(n-1))
    for b in [0.,1e-9,.1]:
        G=np.zeros_like(Q)
        for i in range(n):
            for a in (1,2,3):
                u=labels^(a*4**i)
                w=np.exp(.5*b*(energy-energy[u]))
                G[u,labels]+=w
                G[labels,labels]-=w
        p=expm(np.log(6)/4*G)[:,0]
        q=Q@p
        assert np.allclose(D@q,p) and abs(q.sum()-1)<1e-10
        print(n,b,q.min())
        if b<.1:assert q.min()>0
        elif n==2:assert q.min()<0
