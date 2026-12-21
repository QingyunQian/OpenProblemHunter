import numpy as np
from itertools import combinations
for d in (2,3,4,5):
    I=np.eye(d)
    V=list(I)+[I[i]+s*I[j] for i,j in combinations(range(d),2) for s in (1,1j)]
    P=np.array([np.outer(v,v.conj())/(v.conj()@v) for v in V])
    e,U=np.linalg.eigh(P.sum(axis=0))
    A=(U/e**.5)@U.conj().T
    F=A@P@A
    w=np.trace(F,axis1=1,axis2=2).real
    assert np.allclose(F.sum(axis=0),I) and w.min()>0
    rays=(F/w[:,None,None]).reshape(d*d,-1)
    assert np.linalg.matrix_rank(rays)==d*d
    print(d,d*d*(d-1),min(w),np.linalg.cond(rays))
