import numpy as np
from scipy.linalg import expm
U=np.diag(np.exp(1j*np.array([0,.71,1.88])))
A=np.array([[.4,.7,.2],[.7,.1,.3],[.2,.3,-.2]])
o=np.eye(3)[:,0]
for N in (16,64,256,1024):
    u=U.copy()
    v=o.copy()
    M=expm(-1j*A/N)
    for j in range(N):
        v=u@M@u.conj().T@v
        u=u@U
    e=np.linalg.norm(v-np.exp(-.4j)*o)
    print(N,e)
    assert e<6/N
