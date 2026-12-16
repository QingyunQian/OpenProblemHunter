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
for n in [5,6]:
 for mask in it.combinations(range(len(B)),n):
    if mask[-1]<15:continue
    Z=B[list(mask)]@W
    if np.linalg.matrix_rank(Z)==np.linalg.matrix_rank(np.vstack((Z,A@W))):
        print(mask,[E[i] if i<15 else i for i in mask]);print(np.round(A@W@np.linalg.pinv(Z),4));break
 else:print(n,'none')
