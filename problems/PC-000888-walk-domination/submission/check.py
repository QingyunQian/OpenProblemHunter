import numpy as np
from scipy.linalg import expm
for d in (18,28):
    a=np.diag(np.sqrt(np.arange(1,d)),1)
    Q=(a+a.T)/np.sqrt(2)
    H=np.kron(np.eye(3),np.diag(np.arange(d)+.5)).astype(complex)
    for i,g in enumerate([.6,.8,1.1]):
        T=np.kron(np.outer(np.eye(3)[i],np.eye(3)[(i+1)%3]),expm(1j*g*Q))
        H-=T+T.conj().T
    def F(h):
        return np.log(np.exp(-np.linalg.eigvalsh(H-h*np.kron(np.eye(3),Q))).sum())
    for h in (.1,.4,.8):
        print(d,h,F(h)-F(0),h*h/2)
        assert 0<=F(h)-F(0)<=h*h/2
