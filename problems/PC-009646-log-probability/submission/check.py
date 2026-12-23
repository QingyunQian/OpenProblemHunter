import numpy as np
from itertools import combinations
def comp(n,m):
    if m==1:
        yield (n,)
    else:
        for i in range(n+1):
            for u in comp(n-i,m-1):
                yield (i,)+u
for m in range(2,7):
    s=list(comp(m,m))
    idx={v:i for i,v in enumerate(s)}
    L=np.zeros((len(s),len(s)))
    for i,j in combinations(range(m),2):
        for h,v in enumerate(s):
            k=v[i]+v[j]
            L[h,h]+=1
            for t in range(k+1):
                y=list(v)
                y[i],y[j]=t,k-t
                L[h,idx[tuple(y)]]-=1/(k+1)
    gap=np.linalg.eigvalsh(L)[1]
    print(m,len(s),gap)
    assert abs(gap-(m+1)/3)<1e-9
