import numpy as np
from itertools import product
c = np.roots([8,4,2,3])[2].real
c = min(x.real for x in np.roots([8,4,2,3]) if abs(x.imag)<1e-10)
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
M=np.array([np.kron(np.kron(a,b),np.kron(r,s)) for a,b,r,s in product(P,repeat=4)])
v=np.ones(16,dtype=complex)/4
v[0]+=c+1j*np.sqrt(1-c*c)
v/=np.linalg.norm(v)
z=M@v
e=(z@v.conj()).real
F=e**4
print("cos, F",c,F.sum())
print("gradient residual",np.linalg.norm((e**3)@z-F.sum()*v))
basis=np.column_stack([np.eye(16),1j*np.eye(16)])
y=(z.conj()@basis).real
A=6*(y.T*(e*e))@y*4+4*(basis.conj().T@(np.einsum("k,kij->ij",e**3,M)-F.sum()*np.eye(16))@basis).real
w=v.conj()@basis
proj=np.eye(32)-np.outer(w.real,w.real)-np.outer(w.imag,w.imag)
print("tangent second coefficient",np.linalg.eigvalsh(proj@A@proj))
# Curvature in a nontrivial GL module
u=(np.eye(16)[1]-np.eye(16)[2])/np.sqrt(2)
Q=np.column_stack([np.r_[u,u*0],np.r_[u*0,u]])
print(Q.T@A@Q)
