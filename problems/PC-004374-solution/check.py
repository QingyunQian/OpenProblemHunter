# SPDX-License-Identifier: Apache-2.0
"""Cross-check the reduced Fourier integral directly against outgoing modes."""
import numpy as np
from scipy.integrate import solve_ivp
u=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
A=np.column_stack((np.ones(4),-u))
assert np.allclose(A.T@A,np.diag([4,4/3,4/3,4/3]))
E=np.array([0.8,1.1,1.4])
scale=np.sqrt(2*E)
K=np.array([[.32,.1,.08],[.1,-.2,.05],[.08,.05,.1]])
H=np.array([[.22,-.12,.11],[-.12,.36,.07],[.11,.07,-.17]])
def J(t):
    return K*np.exp(-t*t)+H*np.exp(-1.3*(t-.8)**2)
def solve(T):
    # Each column starts with one negative-frequency mode in a real basis.
    y0=np.diag(np.exp(-1j*E*T)/scale)
    def rhs(t,U):
        x,v=U.reshape(2,3,3)
        return np.stack([v,J(t)@x-E[:,None]**2*x]).ravel()
    t=np.linspace(-T,T,2401)
    sol=solve_ivp(rhs,[-T,T],np.stack([y0,1j*E[:,None]*y0]).ravel(),
                  method="DOP853",rtol=1.e-12,atol=1.e-14,t_eval=t)
    assert sol.success
    x,v=sol.y.reshape(2,3,3,-1)
    F=np.einsum("ijt,jkt->ikt",J(t[:,None,None]).transpose(1,2,0),x)
    from scipy.integrate import simpson
    def R(z):
        return (1j*simpson(np.exp(1j*z[:,None,None]*t)*F,x=t,axis=2)/scale[:,None]).T
    beta=np.exp(1j*E[:,None]*T)*(E[:,None]*x[:,:,-1]+1j*v[:,:,-1])/scale[:,None]
    alpha=(np.exp(-1j*E[:,None]*T)*(E[:,None]*x[:,:,-1]-1j*v[:,:,-1])/scale[:,None]).conj()
    W=np.linalg.inv(alpha.conj().T)
    assert np.max(abs(R(E)-beta.T))<3.e-10
    assert np.max(abs(R(-E)-(np.eye(3)-alpha.conj().T)))<3.e-10
    assert np.max(abs(W@R(-E)-(W-np.eye(3))))<3.e-10
    pair=W@R(E)
    assert np.max(abs(pair-pair.T))<3.e-10
    return R(1j*.6*E),pair
r,p=solve(7.)
r2,p2=solve(9.)
assert np.max(abs(r-r2))+np.max(abs(p-p2))<1.e-9
print("null-profile identity and noncommuting finite-mode endpoint checks passed")
print("off-shell and normalized pair norms %.8f %.8f"%(np.linalg.norm(r),np.linalg.norm(p)))
