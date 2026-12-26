# SPDX-License-Identifier: Apache-2.0
import numpy as np
from itertools import product

# Off-diagonal loss and selective completeness
for X in [.57,.89,.995]:
    A=np.diag([1,X])/np.sqrt(1+X*X)
    B=A[::-1,::-1]
    assert np.allclose(A @ A+B @ B,np.eye(2))
    C=np.ones((2,2));Z=np.diag([1,-1])
    q=(1-X)**2/(2*(1+X*X))
    assert np.allclose(A @ C @ A+B @ C @ B,(1-q)*C+q*Z @ C @ Z)

def model(N,m=1.2,L=4.):
    a=L/(2*N)
    k=(np.arange(N)-N/2+.5)*2*np.pi/L
    w=np.arccos(np.cos(k*a)*np.cos(m*a))
    sy=np.array([[0,-1j],[1j,0]])
    cm=np.cos(a*m)*np.eye(2)-1j*np.sin(a*m)*sy
    U=np.exp(-1j*k[:,None,None]*a*np.array([1,-1])[:,None])*cm
    Q=(U.conj().transpose(0,2,1)-U)/(2j*np.sin(w)[:,None,None])
    assert np.allclose(Q @ Q,np.eye(2))
    return a,w/a,U,Q

N=8
a,E,U,Q=model(N)
F=np.kron(np.fft.fft(np.eye(N))/np.sqrt(N),np.eye(2))
block=lambda arr: np.einsum('ij,iab->iajb',np.eye(N),arr).reshape(2*N,2*N)
unitary=F.conj().T @ block(U) @ F
ham=F.conj().T @ block(E[:,None,None]*Q) @ F
vacuum=F.conj().T @ block((np.eye(2)-Q)/2) @ F
assert np.allclose(vacuum.diagonal(),.5)
print("finite vacuum test")
X=.89
s=2*X/(1+X*X)
C=vacuum.copy()
for n in range(1,21):
    C=unitary @ C @ unitary.conj().T
    C=s*s*C+(1-s*s)*np.diag(C.diagonal())
    assert np.allclose(C,s**(2*n)*vacuum+(1-s**(2*n))*np.eye(2*N)/2)
    assert abs(np.trace(ham @ (C-vacuum)).real-(1-s**(2*n))*E.sum())<1e-10
print("all 20 steps passed")
print("N, power of a in 1-X, total energy after t=1, lowest four momenta, flip union bound")
for n in (16,64,256,1024,4096):
    a,E,U,Q=model(n)
    for beta in (.5,1.,1.5):
        X=1-a**beta
        q=(1-X)**2/(2*(1+X*X))
        f=-np.expm1(2*round(1/a)*np.log1p(-2*q))
        print(n,beta,*(f"{x:.8g}" for x in
              (f*sum(E),f*sum(E[n//2-2:n//2+2]),2*n*round(1/a)*q)))
