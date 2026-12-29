"""Static Fourier Hessian checks in the specified locked-frame model.
Requires numpy. Dimensionless test matching data are illustrative.
"""
import numpy as np
from itertools import combinations

E=np.eye(3,dtype=complex)
def pair(i,j):
    w=np.outer(E[i],E[j])
    return [(w+w.T)/2,(w-w.T)/(2j)]
T=np.array(pair(0,1)+[np.diag([1,-1,0])/2]+pair(0,2)+pair(1,2)+[np.diag([1,1,-2])/np.sqrt(12)])
assert np.allclose(2*np.einsum("aij,bji->ab",T,T),np.eye(8))
f=(-2j*np.einsum("aij,bjk,cki->abc",T,T,T))
f=f-f.transpose(1,0,2)
assert np.max(np.abs(f.imag))<1e-10
f=f.real
assert abs(f[0,1,2]-1)<1e-10
def bracket(x,y):
    return np.einsum("i,j,ijk->k",x,y,f)

pairs=list(combinations(range(3),2))
eye=np.eye(24).reshape(24,3,8)
def comm(A):
    return np.array([bracket(A[i],A[j]) for i,j in pairs])
def L(A,p):
    return np.array([bracket(A[i],p[j])+bracket(p[i],A[j]) for i,j in pairs])
def d(k,p):
    return np.array([k[i]*p[j]-k[j]*p[i] for i,j in pairs])
def calc(m,r,mu2):
    # The homogeneous matched part is quadratic in these test fixtures.
    lam=(m*m-.5*r*r)/r**4
    eta=2*m*m/r**4
    cross=(300+mu2/(r*r))/(r*r)
    A=np.zeros((3,8))
    A[0,0]=A[1,1]=r/np.sqrt(2)
    assert np.isclose(comm(A)[0,2],r*r/2)
    # All six other color modes initially unstable, testing simultaneous repair.
    M=np.diag([-m*m]*2+[-mu2]*6)
    Q=np.kron(np.eye(3),np.diag([0.,0.]+[1.]*6))
    H=np.kron(np.eye(3),M)+cross*r**4*Q+lam*r**4*(np.eye(24)-Q)
    H+=4*lam*r*r*np.outer(A.ravel(),A.ravel())
    for u in [np.array([sum(A[:,0]*p[:,0]-A[:,1]*p[:,1]) for p in eye]),
              np.array([sum(A[:,1]*p[:,0]+A[:,0]*p[:,1]) for p in eye])]:
        H+=2*eta*r*r*np.outer(u,u)
    H+=np.array([[np.sum(comm(A)*L(p,q)) for p in eye] for q in eye])
    modes=[]
    for k in [(0,0,0),(.01,0,.01),(.1,.1,.1),(0,.5,0),(1,0,1),(3,5,7)]:
        R=np.array([(1j*d(k,p)+L(A,p)).ravel() for p in eye]).T
        D=H+R.conj().T@R+np.dot(k,k)*np.eye(24)
        ev=np.linalg.eigvalsh(D)
        if not np.dot(k,k):
            assert np.sum(abs(ev)<1.e-8)==3 and ev[3]>0 and ev[0]>-1.e-9
        else:
            assert ev[0]>=np.dot(k,k)/2-1.e-9
        modes.append(round(float(ev[0]),8))
    return modes
for data in [(1.,.1,4.),(2.,.2,20.),(.1,.03,.03)]:
    print(data,calc(*data))
print("PASS SU(3), curvature, 24-component Fourier Hessian and three rotation zeros")
