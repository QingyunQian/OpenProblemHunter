"""Fixed-charge rotor and dipolar kernel checks. Dimensionless U=1."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
from itertools import product
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.special import zeta
from math import acosh, pi, exp, cosh

def table(n,m):
    # Open chain. The diameter link only probes coherence and is not in H.
    xs=np.array([a for a in product(range(-m,m+1),repeat=n) if sum(a)==0],dtype=int)
    labels={tuple(x):i for i,x in enumerate(xs)}
    def hop(i,j):
        new=xs.copy()
        new[:,i]+=1
        new[:,j]-=1
        cols=np.flatnonzero((new[:,i]<=m)&(new[:,j]>=-m))
        rows=[labels[tuple(y)] for y in new[cols]]
        S=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(xs),)*2).tocsr()
        return (S+S.T)*.5
    C=np.eye(n)
    for i in range(n):
        for j in range(i):
            C[i,j]=C[j,i]=.08/abs(i-j)**3
    q=np.einsum('ij,ij->i',xs@C,xs)*.5
    B=sum(hop(i,i+1) for i in range(n-1))
    G=hop(0,n-1)
    d=.16*zeta(3,1)
    c=1-d-d*d/(1-d)
    print('sites',n,'cutoff',m,'dimension',len(xs),'J, nearest mean, end to end, mean variance, ground energy')
    vals=[]
    for J in (.01,.05,.1,.25,.5,1.,2.):
        H=diags(q)-J*B
        # Use a reproducible nonsymmetric start.
        v=np.cos(np.arange(len(xs))*.12983)+.1
        w,P=eigsh(H,k=1,which='SA',tol=1e-12,v0=v)
        assert np.linalg.norm(H@P-P*w)<1.e-8
        p=P[:,0]
        end=p@(G@p)
        theta=4*J/c
        if theta<1:
            assert end<=theta**(n-1)/(1-theta)+1.e-10
        ans=(J,p@(B@p)/(n-1),end,p**2@(xs**2).mean(axis=1),w[0])
        vals.append(ans)
        print(' '.join('%.9f'%y for y in ans))
    return np.array(vals)

def thermal():
    n,m,J=4,4,.25
    x=np.array([t for t in product(range(-m,m+1),repeat=n) if sum(t)==0])
    def op(i,j):
        t=np.eye(n,dtype=int)
        z=x[:,None,:]-x[None,:,:]
        return .5*((z==(t[i]-t[j])).all(2)*1.+(z==(t[j]-t[i])).all(2))
    H=-J*sum(op(i,i+1) for i in range(n-1))
    H+=np.diag(.5*np.sum(x*x,axis=1)+.08*sum(x[:,i]*x[:,j]/(i-j)**3 for i in range(n) for j in range(i)))
    w,P=np.linalg.eigh(H)
    A=(P.T@op(0,n-1)@P).diagonal()
    print('thermal four sites J=.25 cutoff=4, T, coherence, rotation bound')
    for T in (.025,.1,.25,.5,1,2):
        p=np.exp(-(w-w.min())/T)
        g=p@A/p.sum()
        t=np.arcsinh(T/J)
        bound=exp(-(n-1)*(t-J/T*(cosh(t)-1)))
        assert 0<g<bound
        print('%.3f %.9f %.9f'%(T,g,bound))

def kernel():
    # Image sum for x^-3 on a 2D torus. The kernel across a vertical
    # reflection has normal coordinate i+j+1 and transverse difference y-y'.
    for L in (4,6,8,10):
        pts=np.array(list(product(range(L//2),range(L))))
        dx=1+pts[:,0,None]+pts[None,:,0]
        dy=pts[:,1,None]-pts[None,:,1]
        # Parallel decomposition into pairs of normal distances.
        A=np.zeros(dx.shape,float)
        for i in range(14):
            for j in range(-14,15):
                for t in (dx+i*L,L-dx+i*L):
                    A+=(t.astype(float)**2+(dy+j*L).astype(float)**2)**(-1.5)
        w=np.linalg.eigvalsh(A)
        print('cross kernel L',L,'truncated minimum %.10f'%w[0])
        assert w[0]>-1e-7
    print('infrared L, nonzero-mode average, order lower bound for J=1 and U+d=1.25')
    for L in (8,16,32,64,128,256,512,1024,2048):
        x=4*np.sin(np.arange(L)*pi/L)**2
        s=x[:,None]+x[None,:]
        s[0,0]=np.inf
        I=np.mean(1/np.sqrt(s))
        print(L,'%.9f %.9f'%(I,1-np.sqrt(1.25/2)*I))
        assert I<=1.
if __name__=='__main__':
    kernel()
    thermal()
    for n,m in [(4,4),(6,3)]:
        a=table(n,m)
        b=table(n,m+1)
        print('cutoff check, maximum change through J=.5',
              ' '.join('%.9f'%x for x in np.max(abs(a[:5,1:]-b[:5,1:]),axis=0)))
