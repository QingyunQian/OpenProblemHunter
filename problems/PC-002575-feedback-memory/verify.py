# SPDX-License-Identifier: Apache-2.0
"""Count-parity feedback, Gaussian memory cutoff and continuous-record Kraus checks."""
import math
import numpy as np
from scipy.sparse import csr_matrix as sp, kron, bmat, identity
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import quad

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
sm=np.array([[0.,0.],[1.,0.]])
I=np.eye(2)
T=3.5
omega=.89
g=.72
gamma=1.6
click=.90
alpha=gamma/2+1j*omega
def jump(a):
    return kron(a.conjugate(),a,format="csr")
def pair(a):
    E=identity(a.shape[0])
    return kron(E,a,format="csr")+kron(a.conjugate(),E,format="csr")
def run(L,policy=True,markov=False,calibrate=False):
    # State order is qubit, reference, mode. Ground has Z=-1.
    d=L+1
    D=4*d
    mode=np.diag(np.sqrt(np.arange(1,d)),1)
    num=np.diag(np.arange(d))
    def system(B):
        return np.kron(B,np.eye(2*d))
    Hmem=np.kron(np.eye(4),omega*num)+g*np.kron(np.kron(Z,I),mode+mode.T)
    damp=sp(np.kron(np.eye(4),np.sqrt(gamma)*mode))
    C=sp(system(np.sqrt(0. if calibrate else click)*sm))
    jumps=[damp]
    if markov:
        assert L==0
        jumps.append(sp(system(np.sqrt(2*g*g*(1/alpha).real)*Z)))
    jumpsum=sum(jump(a) for a in jumps)
    drift=-.5*sum(a.getH()@a for a in jumps+[C])
    def sector(bit):
        B=.5*Z+(-1.25*Y if bit and policy else 1.85*X)
        if calibrate:
            B=0*X
        H=sp(Hmem+system(B))
        return pair(-1j*H+drift)+jumpsum
    generator=bmat([[sector(0),jump(C)],[jump(C),sector(1)]],format="csr")
    psi=np.kron(np.array([1,0,0,1])/np.sqrt(2),np.eye(d)[0])
    rho=np.outer(psi,psi)
    initial=np.r_[rho.ravel(order="F"),np.zeros(D**2)]
    out=expm_multiply(T*generator,initial)
    blocks=[]
    for col in np.split(out,2):
        state=col.reshape((D,D),order="F")
        assert np.linalg.norm(state-state.conj().T)<5e-12
        assert np.linalg.eigvalsh(state).min()>-1e-11
        blocks.append(np.trace(state.reshape(4,d,4,d),axis1=1,axis2=3))
    assert abs(np.trace(sum(blocks))-1.)<5.e-12
    return np.array(blocks)

def dist(A,B):
    return sum(np.linalg.svd(block,compute_uv=False).sum() for block in A-B)
def bound(L):
    pref=2*g*np.sqrt(L+1)/math.sqrt(math.factorial(L))
    v=lambda t:-2*g*np.expm1(-gamma*t/2)/gamma
    return pref*quad(lambda t:v(t)**L,0,T,epsabs=1e-14)[0]

def homodyne():
    # Exact integration of the proposed one-step polynomial Kraus products.
    L=3
    d=2*(L+1)
    mode=np.diag(np.sqrt(np.arange(1,L+1)),1)
    A=[np.kron(.43*Z,np.eye(L+1)),np.kron(I,np.sqrt(gamma)*mode)]
    H=np.kron(.5*Z+1.85*X,np.eye(L+1))+np.kron(I,np.diag(omega*np.arange(L+1)))+g*np.kron(Z,mode+mode.T)
    E=np.eye(d)
    B=-1j*H-.5*sum(j.conj().T@j for j in A)
    h=.08
    w,V=np.linalg.eigh(E+h*h*B.conj().T@B)
    R=(V/np.sqrt(w))@V.conj().T
    xi,weight=np.polynomial.hermite.hermgauss(3)
    check=0
    for a,u in zip(xi,weight):
        for b,v in zip(xi,weight):
            K=(E+h*B+np.sqrt(2*h)*(a*A[0]+b*A[1]))@R
            check+=u*v/np.pi*(K.conj().T@K)
    assert np.linalg.norm(check-E)<1.e-12
    print("quadrature TP defect < 1e-12")

if __name__=="__main__":
    homodyne()
    oracle=np.exp(-4*g*g*(T/alpha+np.expm1(-alpha*T)/alpha**2).real)
    coh=2*run(16,calibrate=True)[0,0,3]
    assert abs(coh-oracle)<1.e-11
    print("unmonitored coherence %.10f exact %.10f"%(coh.real,oracle))
    base=run(20)
    print("L cq-error-vs-20 cutoff-bound odd-probability")
    for L in (0,1,2,4,6,8,10,12,14,16):
        a=run(L)
        err=dist(a,base)
        print("%d %.7g %.7g %.10f"%(L,err,bound(L),np.trace(a[1]).real))
        assert err <= bound(L)+bound(20)+1.e-11
    print("reference bound %.8g"%bound(20))
    for name,a in [("feedback",base),("constant",run(20,False)),("fixed dissipator",run(0,markov=True))]:
        p=np.trace(a[1]).real
        z=np.trace(sum(a)@np.kron(Z,I)).real
        print(name,"P(odd) %.9f Z %.9f cq-distance %.9f"%(p,z,dist(a,base)))
    print("OK")
