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
