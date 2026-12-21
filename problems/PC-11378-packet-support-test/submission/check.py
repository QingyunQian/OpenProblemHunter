import numpy as np
S=np.eye(3,k=-1)
def bound(A):return max(np.linalg.eigvalsh((A+A.T)/2))
assert abs(bound(S-S@S)-.5)<1e-12
w=np.array([1,2,2,1])*np.exp(1j*np.arange(4)*np.pi/3)/np.sqrt(10)
v=[np.vdot(w[k:],w[:-k]).real for k in (1,2)]
print(v,bound(S),bound(S@S),bound(S-S@S))
assert abs(v[0])<bound(S) and abs(v[1])<bound(S@S) and v[0]-v[1]>.59
