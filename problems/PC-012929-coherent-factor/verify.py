"""Finite algebra tests only. A single-site erasure code substitutes for a macroscopic topological code."""
import numpy as np
from itertools import product
rng=np.random.default_rng(12929)
I=np.eye(2);X=I[::-1];Z=np.diag([1.,-1.])
paulis=[I,X,1j*X@Z,Z]
def kron(*xs):
    a=np.array([1.])
    for x in xs:a=np.kron(a,x)
    return a
def norm(a):return np.linalg.norm(a,2)
def adj(a):return a.conj().T
def rho(v):return np.outer(v,v.conj())
def vector(n):
    z=rng.normal(size=n)+1j*rng.normal(size=n)
    return z/np.linalg.norm(z)
C=np.zeros((16,4))
for i,rep in enumerate([0,3,5,6]):C[[rep,15-rep],i]=2**-.5
assert norm(adj(C)@C-np.eye(4))<1.e-14
# Logical space of dimension 4 tensored with a residual qubit
D=kron(C,I)
joint=vector(8)
M=rho(joint).reshape(4,2,4,2)
gauge=np.einsum('iaib->ab',M)
def embed(M):return D@M@adj(D)
base=embed(rho(joint))
def replace(z):return embed(kron(rho(z),gauge))
worst=0.
for a in range(4):
    for u,b in product(paulis,repeat=2):
        ops=[I]*4+[b];ops[a]=u
        local=kron(*ops)
        worst=max(worst,norm(adj(D)@local@D-kron(np.eye(4)*np.trace(u)/2,b)))
        alt=replace(vector(4))
        assert abs(np.trace(local@(alt-base)))<1e-13
assert worst<1e-13
print("64 local compression identities and replacements passed")
# Fixing all residual one-qubit expectations gives the singleton gauge set.
# Supported traceless variations at pure logical x gauge are forbidden.
z=vector(4);A=replace(z)
B=D@kron(z[:,None],I)
T=np.array([[np.trace(kron(np.eye(16),p)@B@q@adj(B))for p in paulis]for q in paulis])
assert np.linalg.matrix_rank(T)==4
print("product sheet extremality, residual constraint rank",np.linalg.matrix_rank(T))
# Trace over code and over gauge recover both specified marginals.
logical=np.einsum('iaja->ij',(adj(D)@A@D).reshape(4,2,4,2))
assert norm(logical-rho(z))<1e-13
# Polar return with a nontrivial leakage operator acting on residual space.
# Input dimension 8, one ancillary qubit. A rotation conditioned on
# the residual flag leaks out of the initialized input sector.
for e in [.125,.01,.001]:
    U=np.zeros((16,16))
    for i in range(8):
        c,s=np.cos(e*(i%2)),np.sin(e*(i%2))
        U[2*i:2*i+2,2*i:2*i+2]=[[c,-s],[s,c]]
    A=U[::2,::2]
    err=norm(np.eye(8)-adj(A)@A)
    u,_,v=np.linalg.svd(A)
    W=u@v
    assert norm(adj(W)@W-np.eye(8))<1e-13
    assert norm(A-W)<=err+1e-13
    assert norm(U[:,::2]-kron(W,np.array([[1.],[0.]])))<=np.sqrt(err)+err
    print('leakage and polar correction %.9f %.9f'%(err,norm(A-W)))
print("all checks passed")
