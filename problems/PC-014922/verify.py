"""Rates in meV, times in ps. No photon-click records accepted."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from scipy.special import gammaln
def ann(n):
    return sp.diags(np.sqrt(np.arange(1,n)),1,format="csr")
def run(N,M,eta=.85,k=.01,h=.105,g=.030,delta=0.,K=0.,alpha=1.5):
    I=sp.eye(N*M)
    a=sp.kron(ann(N),sp.eye(M),format="csr")
    b=sp.kron(sp.eye(N),ann(M),format="csr")
    n=a.T@a
    V=g*b.T@(a@a-alpha**2*I)
    H=V+V.T+delta*n+K*n@(n-I)
    G=-1j*H-(k*n+h*b.T@b)*.5
    L=(sp.kron(G,I)+sp.kron(I,G.conj())+
       k*(1-eta)*sp.kron(a,a)+h*sp.kron(b,b)).tocsr()
    rho=np.zeros((N*M)**2,complex)
    rho[0]=1.
    j=np.arange(N)
    cat=(1+(-1.)**j)*np.exp(np.log(alpha)*j-gammaln(j+1)/2)
    cat/=np.linalg.norm(cat)
    c=ann(N).toarray()
    W=expm(1j*np.pi/(2*alpha)*(c+c.T))@np.diag((-1.)**j)
    R=expm_multiply(L,rho,start=0.,stop=60/.658212,num=5)
    print('N M eta k h g delta K',N,M,eta,k,h,g,delta,K)
    for t,z in zip([15,30,45,60],R[1:]):
        P=z.reshape(N*M,N*M).trace().real
        Z=z.reshape(N,M,N,M)/P
        A=np.trace(Z,axis1=1,axis2=3)
        B=np.trace(Z,axis1=0,axis2=2)
        if not (0<P<1+1.e-8 and np.linalg.eigvalsh(A)[0]>-1.e-9):
            raise ArithmeticError
        if not eta and abs(1-P)>1.e-8: raise ArithmeticError
        print(t,*(f'{x.real:.6f}' for x in [P,cat@A@cat,np.trace(W@A),j@A.diagonal(),A[-1,-1],B[-1,-1]]))
print('ps success fidelity displaced-parity n top-photon top-matter')
for n,m in [(14,6),(18,8)]:
    run(n,m)
run(16,7,eta=0.)
run(16,7,k=.005)
run(16,7,h=.21)
run(16,7,g=.015)
run(16,7,delta=-.008,K=.002)

# Repeat the main result with larger cutoffs. Judge the same interference
# fringe through an independent pure loss channel of transmissivity u.
from scipy.special import comb
def readout(N,M,u,eta,kappa=.010,g=.030,t=None):
    if t is None:t=45 if eta else 30
    print("ODE k,g,t",kappa,g,t)
    def big(d): return sp.eye(d)
    a=sp.kron(ann(N),big(M),format='csr')
    b=sp.kron(big(N),ann(M),format='csr')
    V=g*b.T@(a@a-2.25*big(N*M))
    G=-1j*(V+V.T)-kappa/2*a.T@a-.0525*b.T@b
    def apply(t,y):
        Y=y.reshape(N*M,N*M)
        z=G@Y+(G.conj()@Y.T).T
        for op,rate in [(a,kappa*(1-eta)),(b,.105)]:
            z+=rate*(op@(op@Y).T).T
        return z.ravel()
    from scipy.integrate import solve_ivp
    r=np.zeros((N*M)**2,complex)
    r[0]=1
    out=solve_ivp(apply,(0,t/.658212),r,method='DOP853',atol=1.e-11,rtol=1.e-8,t_eval=[t/.658212])
    if not out.success: raise ArithmeticError
    R=np.trace(out.y[:,-1].reshape(N,M,N,M),axis1=1,axis2=3)
    P=R.trace().real
    R/=P
    j=np.arange(N)
    cat=(1+(-1.)**j)*np.exp(np.log(1.5)*j-gammaln(j+1)/2)
    cat/=np.linalg.norm(cat)
    A=np.zeros_like(R)
    for k in range(N):
        l=j[k:]
        v=np.sqrt(comb(l,k)*(1-u)**k*u**(l-k))
        A[:N-k,:N-k]+=np.outer(v,v)*R[k:,k:]
    if abs(A.trace()-1)>1.e-8: raise ArithmeticError
    c=ann(N).toarray()
    W=expm(1j*np.pi/(3*np.sqrt(u))*(c+c.T))@np.diag((-1.)**j)
    print('ODE',N,M,'eta',eta,'u',u,'p,F,observed parity',*(f'{x.real:.6f}' for x in [P,cat@R@cat,np.trace(W@A)]))
readout(20,9,.80,.85)
readout(18,8,.80,0.)

for g,t in [(.030,45),(.035,32),(.040,30)]:
    for N,M in [(18,8),(20,9)]:readout(N,M,.8,.85,.020,g,t)
