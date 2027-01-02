"""Finite lattice, one-particle density propagation and pole identities."""
import numpy as np
from scipy.sparse import diags,identity,kron
from scipy.sparse.linalg import expm_multiply
from numpy.linalg import solve

# Centered initial density matrix. Open ends far outside this light cone.
n=71
J=.7
g=.42
t=3.1
h=-J*diags([np.ones(n-1)]*2,[-1,1])
I=identity(n)
j=np.arange(n)
p=2*np.pi*np.arange(128)/128
for a in [.0,.32,-.33]:
    gap=np.abs(j[:,None]-j)
    decay=g*((gap>0).astype(float)-a*(gap==1))
    L=-1j*(kron(h,I)-kron(I,h))-diags(decay.ravel())
    A=np.zeros((n,n),dtype=complex)
    A[n//2,n//2]=1
    rho=expm_multiply(t*L,A.ravel()).reshape(n,n)
    assert abs(np.trace(rho)-1)<1.e-11
    Q=g*((1+2*a*np.cos(p[:,None]-p))/len(p)-np.eye(len(p)))
    for k in [.06,.54,1.7]:
        exact=np.sum(np.diag(rho)*np.exp(1j*k*(j-n//2)))
        V=4*J*np.sin(k/2)*np.sin(p)
        op=Q+1j*np.diag(V)
        avg=expm_multiply(t*op,np.ones(len(p))).mean()
        assert abs(exact-avg)<1.e-10
        if a==0:
            s=.86
            value=solve(s*np.eye(len(p))-op,np.ones(len(p))).mean()
            expected=1/(np.hypot(s+g,4*J*np.sin(k/2))-g)
            assert abs(value-expected)<1.e-10
    print('PASS dephasing and momentum-jump comparison',a)
print('PASS uniform-kick resolvent')
