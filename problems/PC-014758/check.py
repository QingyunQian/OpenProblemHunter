import numpy as np
Q=np.array([[1,2,3],[2,4,5],[3,5,-5.]])
r=np.array([1.1,1.4,2.,3.])
V=np.stack([r**i for i in (0,1,-3,-4)],axis=1)
I=np.eye(3)
K=np.array([.3,.4])
m=np.array([9,8,7])
M=[];Y=[]
for j,n in enumerate(I[:2]):
    P=np.outer(n,n)
    d=(3*P-I)@(m+j*I[:,:2]@K)
    G=(5*P-2*I)@Q@n
    B=V@np.array([n+1,n-3,d,G])
    _,_,u,w=np.linalg.solve(V,B)
    M.append(np.linalg.solve(3*P-I,u))
    Y.append(np.linalg.solve(5*P-2*I,w))
assert np.allclose(np.array(Y).T,Q[:,:2])
assert np.allclose((M[1]-M[0])[:2],K)
print("radial gain",round(np.linalg.norm(np.linalg.inv(V),2),9),"response",(M[1]-M[0])[:2])
