from itertools import combinations
import numpy as np
E=list(combinations(range(1,7),2))
M=np.array([[int(i in t) for t in E] for i in range(1,7)])
A=np.array([[int(set(t)<=set(s)) for t in E] for s in [(1,2,3),(2,3,4),(3,4,5)]])
for n in (5,6,7):
 z=[]
 for mask in combinations(range(15),15-n):
    if np.linalg.matrix_rank(M[:,mask])==np.linalg.matrix_rank(np.vstack((M,A))[:,mask]):
        z.append([t for j,t in enumerate(E) if j not in mask])
 print(n,len(z),z[:4])
