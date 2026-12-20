"""Independent small-slab solves and odd-sector lifetime. Python 3, NumPy, SciPy."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from math import acosh, sinh, tanh, exp, log, sqrt, pi

def S(L,mu,k=1):
    if mu==0: return L/(2*k)
    t=acosh(1+mu/(2*k))
    return tanh(t*L)/(2*k*sinh(t))

def lap(n,periodic):
    d=2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
    if periodic:
        d[0,-1]-=1
        d[-1,0]-=1
    return sparse.csr_matrix(d)
def slab(L,mu):
    d=lap(L,True)
    K=sparse.kronsum(lap(2*L-1,False),sparse.kronsum(d,d))
    source=np.zeros(K.shape[0])
    source[L-1]=1
    v=spsolve(K+mu*sparse.eye(len(source)),source)
    return v[L-1::2*L-1].reshape(L,L)
def moment(L,mu,slab_mode):
    a=2*pi*np.arange(L)/L if slab_mode else pi*(np.arange(L)+.5)/L
    b=pi*(np.arange(L)+.5)/L
    x=4*np.sin(a/2)**2
    y=4*np.sin(b/2)**2
    return np.mean(1/(mu+x[:,None,None]+x[None,:,None]+y[None,None,:]))

def test_slab():
    for L in [3,4,5,7,9]:
        for mu in [0,.01,.3,1.]:
            a=slab(L,mu)
            assert abs(a.sum()-S(L,mu))<1e-11
            assert abs(a[0,0]-moment(L,mu,True))<1e-12
            assert a.min()>0 and a.max()==a[0,0]
    print("20 resolvent solves, sheet sum and diagonal checks passed")
    for mu in [0,.01,.1]:
        print("mu",mu,"S(L)"," ".join("%.7f"%S(L,mu) for L in [4,8,16,32,64,128]))
        prev=0
        for R in [1,2,4,8,16,32,64]:
            cur=moment(R,mu,False)
            assert cur>=prev-1e-12
            prev=cur
            assert moment(4*R,mu,True)>=cur-1e-12 if R<=16 else True

def sector(L,mu):
    # Fourier character of horizontal logical winding. Vertices carry anyons.
    J,g,beta=.13,.52,1.2
    n=L*L
    G=slab(L,mu)
    kernel=np.array([[G[(a//L-b//L)%L,(a-b)%L] for b in range(n)] for a in range(n)])
    masks=[x for x in range(1<<n) if x.bit_count()%2==0]
    ids={x:j for j,x in enumerate(masks)}
    signs=np.array([[1-2*((x>>j)&1) for j in range(n)] for x in masks])
    energy=-J*signs.sum(axis=1)-g*g/2*((signs@kernel)*signs).sum(axis=1)
    rates=np.zeros((len(ids),len(ids)))
    events=[]
    for x in range(L):
        for y in range(L):
            i=x*L+y
            for j,s in [(((x+1)%L)*L+y,(-1 if x==L-1 else 1)),(x*L+(y+1)%L,1)]:
                events.append(((1<<i)^(1<<j),s))
    for e in masks:
        i=ids[e]
        for mask,s in events:
            j=ids[mask^e]
            rate=exp(-beta*max(0.,energy[j]-energy[i]))
            rates[i,i]+=rate
            rates[i,j]-=s*rate
    u=np.exp(-beta*energy/2)
    sym=rates*u[:,None]/u[None,:]
    assert np.max(abs(sym-sym.T))<1e-11
    tau=1/np.linalg.eigvalsh(sym)[0]
    B=4*J+4*g*g*S(L,mu)
    delta=B-4*g*g*(G[0,0]+G[0,1])
    assert abs(rates[0,0]-2*n*exp(-beta*delta))<1e-11
    lo=exp(beta*delta)/(2*n)
    hi=exp(beta*B)/2
    assert lo<=tau<=hi
    print("odd sector L=%d mu=%.3f  %.8f <= %.8f <= %.8f"%(L,mu,lo,tau,hi))
if __name__=="__main__":
    test_slab()
    for mu in [0,.05,.5,1]:
        sector(3,mu)
