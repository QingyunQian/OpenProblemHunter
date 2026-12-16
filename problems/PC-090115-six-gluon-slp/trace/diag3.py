from itertools import combinations
import numpy as np
E=list(combinations(range(1,7),2))
M=np.array([[int(i in t) for t in E] for i in range(1,7)])
A=np.array([[int(set(t)<=set(s)) for t in E] for s in [(1,2,3),(2,3,4),(3,4,5)]])
import itertools as it
l=lambda i,j:E.index(tuple(sorted([i,j])))
I=np.eye(15)
extra=[I[l(i,i+1)] + k*I[l(i+3,(i+3)%6+1)] for i in range(1,4) for k in [1,-1]]
B=np.vstack([I,*extra])
W=np.linalg.svd(M,full_matrices=True)[2][6:].T
from collections import Counter
import sympy as sp
cnt=Counter()
for mask in it.combinations(range(len(B)),6):
    if mask[-1]<15:continue
    Z=B[list(mask)]@W
    if np.linalg.matrix_rank(Z)==np.linalg.matrix_rank(np.vstack((Z,A@W))):
        nums=tuple(i for i in mask if i>=15)
        cnt[nums]+=1
        if cnt[nums] <=2:
            print(nums, [''.join(map(str,E[i])) if i<15 else i for i in mask]);print(np.rint(2*A@W@np.linalg.pinv(Z)).astype(int))
print(cnt)
