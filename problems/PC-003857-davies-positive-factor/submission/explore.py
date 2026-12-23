import numpy as np
from scipy.linalg import expm
for n in range(1,5):
 labels=np.arange(4**n)
 Q=np.ones((1,1))
 for i in range(n):Q=np.kron(Q,3*np.eye(4)-.5)
 for b in [0.,.1,.35,.7]:
    G=np.zeros_like(Q)
    energy=sum(((labels//4**i)%2)^((labels//4**(i+1))%2) for i in range(n-1)) if n>1 else labels*0
    for i in range(n):
        for a in (1,2,3):
            u=labels^(a*4**i)
            w=np.exp(.5*b*(energy-energy[u]))
            G[u,labels]+=w;G[labels,labels]-=w
    p=expm(np.log(6)/4*G)[:,0];q=Q@p
    print(n,b,q.min(),q.sum())
