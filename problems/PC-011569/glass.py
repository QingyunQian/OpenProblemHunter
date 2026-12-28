"""3D inherent structures, independent soft spots and first-shell test."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.linalg import eigh

def test(N,seed):
    rng=np.random.default_rng(seed)
    diam=np.where(np.arange(N)<N//2,1.,1.4)
    L=(np.pi*np.sum(diam**3)/(6*.88))**(1/3)
    def pairs(X):
        x=X.reshape(-1,3)%L
        i,j=cKDTree(x,boxsize=L).query_pairs(1.4,output_type='ndarray').T
        d=x[i]-x[j];d-=L*np.rint(d/L)
        r=np.linalg.norm(d,axis=1)
        s=(diam[i]+diam[j])/2
        k=r<s
        return i[k],j[k],r[k],s[k],d[k]/r[k,None]
    def fun(X):
        i,j,r,s,v=pairs(X)
        u=r/s-1
        g=u[:,None]*v/s[:,None]
        return .5*u@u,np.stack([np.bincount(i,a,N)-np.bincount(j,a,N) for a in g.T],axis=1).ravel()
    m=minimize(fun,rng.uniform(0,L,3*N),jac=True,method='L-BFGS-B',
               options=dict(gtol=1.e-9,ftol=1.e-15,maxiter=6000))
    x=m.x.reshape(-1,3)%L
    i,j,r,s,v=pairs(x)
    curv=(r/s-1)/(r*s)
    H=np.zeros((3*N,3*N))
    for a in range(3):
        for b in range(3):
            M=v[:,a]*v[:,b]*(s**-2-curv)+(a==b)*curv
            for y,z,coef in [(i,i,1),(i,j,-1),(j,i,-1),(j,j,1)]:
                np.add.at(H,(3*y+a,3*z+b),coef*M)
    d,V=eigh(H,driver='evd')
    print(N,seed,"L,maxforce,lambda4",L,max(abs(m.jac)),d[3],flush=True)
    if max(abs(m.jac))>1.e-6 or max(abs(d[:3]))>1.e-8 or d[3]<1.e-8:
        print('unresolved minimum');return
    d,V=d[3:],V[:,3:]
    w=(V.reshape(N,3,-1)**2).sum(1)
    pr=1/(N*(w*w).sum(0))
    # soft spots from summed intensity of 5 most localized of 30 softest modes
    modes=np.argsort(pr[:30])[:5]
    score=w[:,modes].sum(1)
    S=np.argsort(-score)[:N//20]
    mask=np.ones(N,bool);mask[S]=False
    ctrl=np.where(mask)[0]
    def compare(A):
        return tuple(np.median(A[sites]) for sites in [S,ctrl])
    W=w/d**2
    W/=W.sum(axis=1)[:,None]
    eff=1/(W**2).sum(1)
    U=[]
    for i in range(3):
        for f in [np.sin,np.cos]:
            y=f(2*np.pi*x[:,i]/L)
            for a in range(3):
                if a!=i:U.append(np.outer(y-y.mean(),np.eye(3)[a]).ravel())
    Y=np.stack(U,axis=1)
    Q=np.linalg.qr(Y)[0]
    acoustic=((Q.T@V)**2).sum(0)
    A=V.T@Y
    omega=np.sqrt(d[np.searchsorted(np.cumsum((A**2).sum(1)),.5*(A**2).sum())])
    print("PR",pr[modes],"median eff soft,other",compare(eff),"overlap",compare(W@acoustic))
    def power(coef):
        y=V@(coef[:,None]*A)
        P=((y-Q@(Q.T@y)).reshape(N,3,-1)**2).sum((1,2))
        control=np.mean([P[mask&(diam==diam[i])].mean() for i in S])
        return P[S].mean()/control
    print("omega,power ratios",omega,power(d),power(np.sin(np.sqrt(d)*2*np.pi/omega)/np.sqrt(d)),flush=True)

for N in (256,512):
    for seed in (7,8,9):test(N,seed)
