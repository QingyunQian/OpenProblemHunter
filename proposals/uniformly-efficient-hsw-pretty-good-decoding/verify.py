"""Weak entropy windows on a commuting test ensemble. Illustrative only."""
import math,itertools
import numpy as np
states=np.array([[.95,.05],[.05,.95]])
for n in [4,8]:
    avg=states.mean(axis=0)
    h=lambda v:-sum(p*math.log2(p) for p in v if p)
    hbar=h(avg)
    hc=sum(h(x) for x in states)/2
    delta=.1
    assert 2*delta<hbar-hc
    words=[[i]*n for i in (0,1)]
    def window(prob,H):
        return int(prob>0 and abs(-math.log2(prob)/n-H)<=delta)
    for out in itertools.product(range(2),repeat=n):
        P=window(math.prod(avg[j] for j in out),hbar)
        G=[P*window(math.prod(states[i,j] for i,j in zip(w,out)),hc) for w in words]
        S=sum(G)
        povm=[float(S==0)]+[x/S if S else 0 for x in G]
        assert abs(sum(povm)-1)<1e-12
    print(n,"support and failure normalization passed, target TV",1/n**2)

from fractions import Fraction as F
# A dyadic test spectrum (1/2,1/4,1/4) has entropy 3/2.
# Total surprisal of a length-n type with b rare letters is n+b.
for n in [4,8,12]:
    for b in range(n+1):
        inside = abs(F(n+b,n)-F(3,2)) <= F(1,4)
        assert inside == (n <= 4*b <= 3*n)
    assert all(abs(F(n+b,n)-F(3,2))==F(1,4) for b in (n//4,3*n//4))
# Noncommuting P,Q. A fresh flag per projection avoids coherent leakage back.
P=np.diag([1.,0.])
Q=np.ones((2,2))/2
anc=np.eye(8)
U=np.eye(16)
for bit,A in enumerate([P,Q,P]):
    U=(np.kron(A,anc)+np.kron(np.eye(2)-A,anc[:,np.arange(8)^(1<<bit)]))@U
assert np.allclose(U.T@U,np.eye(16))
assert np.linalg.norm(U[::8,::8]-P@Q@P,ord=2)==0
print("Inclusive type ties and independent-flag clean block passed")
