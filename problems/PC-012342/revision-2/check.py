"""Dense spin checks, plus a free-chain lower bound check. CPU, NumPy, SciPy."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import expit,xlogy
X=np.array([[0,1],[1,0]],complex)
Y=1j*np.array([[0,-1],[1,0]],complex)
Z=np.diag([1.,-1.])
Id=np.eye(2)
def op(*factors):
    from functools import reduce
    return reduce(np.kron,factors)
def S(vals):
    t=np.clip(vals,0,1)
    return -xlogy(t,t).sum()
def h(t):return S(t)+S(1-t)
def entropy(r):return S(np.linalg.eigvalsh(r))
for L in [2,3,4]:
    R=3
    N=L+R
    def single(i,p):return op(*([Id]*i+[p]+[Id]*(N-i-1)))
    x,y,z=([single(i,p) for i in range(N)] for p in (X,Y,Z))
    c=[op(*([Z]*i+[p]+[Id]*(N-i-1))) for i in range(L) for p in (X,Y)]
    H=sum(.39*x[i]@x[i+1]+.21*y[i]@y[i+1] for i in range(L-1))
    H+=sum(.13*z[i] for i in range(L))
    H+=.63*z[L-1]@x[L]+.42*x[L-1]@y[L+1]
    H+=sum(.4*z[i]@z[i+1]+.36*y[i]@x[i+1] for i in range(L,N-1))
    H+=sum(.17*x[i]+.49*z[i] for i in range(L,N))
    e,u=eigh(H)
    delta=e[:,None]-e[None,:]
    for beta in [.3,2,12]:
        p=np.exp(-beta*(e-e[0]))
        p/=p.sum()
        rho=(u*p)@u.conj().T
        sr=(u*np.sqrt(p))@u.conj().T
        red=rho.reshape(2**L,2**R,2**L,2**R)
        mi=entropy(red.trace(axis1=1,axis2=3))+entropy(red.trace(axis1=0,axis2=2))-S(p)
        V=np.stack([(u.conj().T@v@u).ravel() for v in c],axis=1)
        V*=np.sqrt((p[:,None]+p[None,:])/2).reshape(-1,1)
        assert np.allclose(V.conj().T@V,np.eye(2*L))
        def compress(f):return V.conj().T@(f.reshape(-1,1)*V)
        T=delta.reshape(-1,1)*V
        leak=np.linalg.svd(T-V@(V.conj().T@T),compute_uv=False)
        assert sum(leak>1e-10)<=2
        f=expit(beta*delta)
        k=.5/np.cosh(.5*beta*delta)
        C=np.block([[compress(f),1j*compress(k)],[-1j*compress(k),compress(1-f)]])
        B=np.stack([(v@sr).ravel() for v in c]+[1j*(sr@v).ravel() for v in c],axis=1)
        assert np.max(np.abs(C-B.conj().T@B/2))<2e-12
        t=np.linalg.eigvalsh(C)
        assert mi<h(t)+1e-10
        # Direct partial trace of the canonical purification.
        a=2**L
        W=sr.reshape(a,2**R,a,2**R).transpose(0,2,1,3).reshape(a*a,-1)
        D=W@W.conj().T
        doubled=entropy(D)
        if L==2:
            zL=op(*([Z]*L))
            uL=(np.eye(a)+1j*zL)/np.sqrt(2)
            Vrot=np.kron(uL,np.eye(a))
            rot=Vrot@D@Vrot.conj().T
            local=[q[::2**R,::2**R] for q in c]
            ops=[np.kron(q,np.eye(a)) for q in local]+[np.kron(zL,q.T) for q in local]
            G=np.array([[np.trace(rot@j@k)/2 for k in ops] for j in ops])
            assert np.max(abs(G-C))<2e-12
        assert doubled<=.5*h(t)+1e-9 and mi<=2*doubled+1e-9
        print("L beta MI doubled_entropy Gaussian_cap residual_rank",L,beta,*[round(q,7) for q in [mi,doubled,.5*h(t)]],sum(leak>1e-10))
for L in [16,32,64,128,256]:
    n=2*L+1
    j=np.arange(1,n)
    U=np.sqrt(2/n)*np.sin(np.pi*np.outer(j,j)/n)
    e=-2*np.cos(np.pi*j/n)
    t=expit(-n*n*e)
    C=(U*t)@U.T
    mi=2*h(np.linalg.eigvalsh(C[:L,:L]))-h(t)
    lower=4*np.linalg.norm(C[:L,L:])**2
    assert mi+1e-10>=lower
    for d in range(1,L//4+1,2):
        i=np.arange(L-d,L)
        assert min(abs(C[i,i+d]))>=1/(2*np.pi*d)
    print("XX half_length beta MI cross_lower",L,n*n,round(mi,7),round(lower,7))
