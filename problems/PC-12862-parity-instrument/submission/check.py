import numpy as np
from itertools import product
I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
K=np.kron
S=K(X,X)
C=[]
for a,b,u,t in product(range(2),repeat=4):
    for s in (0,1):
        P=(np.eye(4)+(-1)**s*K(Z,Z))/2
        v=K([I,X][a]@[I,Z][u],[I,X][b])@P
        assert np.allclose(S@v,(-1)**u*v@S)
        C.append(K(I[s^t],v.ravel()))
G=np.array(C)@np.array(C).T
assert np.array_equal(G,2*np.eye(32))
print('orthogonal flagged maps',len(C))
