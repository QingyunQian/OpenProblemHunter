"""Two-component R-matrix benchmark for a frozen molecular model, atomic units."""
import numpy as np
from math import factorial, sqrt, pi
ev=27.211386
def legs(l,m,x):
    if m>l:return np.zeros_like(x)
    p=(-1)**m*sqrt(factorial(2*m))/(2**m*factorial(m))*(1-x*x)**(m/2)
    # Convert to the Condon-Shortley associated Legendre seed.
    p=p*sqrt(factorial(2*m))
    if l>m:
        a,b=p,(2*m+1)*x*p
        for k in range(m+2,l+1):
            a,b=b,((2*k-1)*x*b-(k+m-1)*a)/(k-m)
        p=b
    return p*sqrt((2*l+1)*factorial(l-m)/(2*factorial(l+m)))
def spin(k,m,x):
    l=k if k>0 else -k-1
    a=sqrt((l+m+.5)/(2*l+1))
    b=sqrt((l-m+.5)/(2*l+1))
    if k>0:a,b=-b,a
    return np.array([a*legs(l,int(m-.5),x),b*legs(l,int(m+.5),x)])
def make(m=0.5,L=2,N=600,rmax=18,H=1.,scale=1.,rel=1,free=False):
    ks=np.array([k for l in range(L+1) for k in (-l-1,l) if abs(k)>m])
    ls=np.where(ks>0,ks,-ks-1)
    x,w=np.polynomial.legendre.leggauss(60)
    def mat(sign):
        U=np.array([spin(sign*k,m,x) for k in ks])
        Q=np.einsum('iax,jax,x->xij',U,U,w)
        assert np.max(abs(Q.sum(axis=0)-np.eye(len(ks))))<1e-12
        return Q
    U,W=mat(1),mat(-1)
    I=np.eye(len(ks))
    r=rmax*(np.arange(N+1)/N)**2
    dr=np.diff(r)
    mass=.5*(dr[1:]+dr[:-1])
    def V(y):
        if free:return np.zeros((len(y),len(x)))
        R=2.409
        h=np.sqrt(y[:,None]**2+R**2-2*R*y[:,None]*x)
        u=y/(scale*.8853/17**(1/3))
        v=-(1+16*(.35*np.exp(-.3*u)+.55*np.exp(-1.2*u)+.1*np.exp(-6*u)))/y
        return v[:,None]-H*np.exp(-2*h)*(1+1/h)
    def project(v,U):
        return np.einsum('rx,xij->rij',v,U)
    z=r[1:-1]
    B=project(V(z),U)+(ls*(ls+1)*I)[None]/(2*z[:,None,None]**2)
    D=.5*(1/dr[1:]+1/dr[:-1])
    B+=D[:,None,None]*I/mass[:,None,None]
    C=-.5*I/dr[:,None,None]
    y=.5*(r[:-1]+r[1:])
    A=project(1/(2-rel*V(y)/137.035999**2)-.5,W)*dr[:,None,None]
    left=-1/dr[:,None]+.5*ks/y[:,None]
    right=1/dr[:,None]+.5*ks/y[:,None]
    B+=( (A*left[:,:,None]*left[:,None,:])[1:]+(A*right[:,:,None]*right[:,None,:])[:-1])/mass[:,None,None]
    C=(C+A*left[:,:,None]*right[:,None,:])[1:-1]/np.sqrt(mass[:-1]*mass[1:])[:,None,None]
    Z=project((z[:,None]*x),U)
    return B,C,Z,z,ks,mass

def solve(D,C,b,cut=0):
    # Condense up to 'cut' from the left and the rest from the right.
    n=len(D)
    if cut<0:cut=n-1
    D=D.copy()
    b=b.copy()
    for i in range(cut):
        t=np.linalg.solve(D[i],C[i]).T
        D[i+1]-=t@C[i]
        b[i+1]-=t@b[i]
    for i in range(n-1,cut,-1):
        t=np.linalg.solve(D[i],C[i-1].T).T
        D[i-1]-=t@C[i-1].T
        b[i-1]-=t@b[i]
    b[cut]=np.linalg.solve(D[cut],b[cut])
    for i in range(cut-1,-1,-1):
        b[i]=np.linalg.solve(D[i],b[i]-C[i]@b[i+1])
    for i in range(cut+1,n):
        b[i]=np.linalg.solve(D[i],b[i]-C[i-1].T@b[i-1])
    return b
def mv(D,C,x):
    z=D@x
    z[:-1]+=C@x[1:]
    z[1:]+=C.transpose(0,2,1)@x[:-1]
    return z
def core(m=.5,L=2,N=600,H=1.,scale=1.,rel=1,rmax=18):
    B,C,Z,r,k,w=make(m,L,N,rmax=rmax,H=H,scale=scale,rel=rel)
    idx=[i for i,a in enumerate(k) if a in (-2,1)]
    q=(r**2*np.exp(-6*r)*np.sqrt(w))[:,None,None]*np.eye(len(k))[:,idx]
    def ortho(q):
        return np.linalg.qr(q.reshape(-1,q.shape[-1]))[0].reshape(q.shape)
    q=ortho(q)
    # Block subspace iteration, common shift tracks the mean.
    for step in range(10):
        z=mv(B,C,q)
        Hq=np.einsum('nai,naj->ij',q,z)
        e,R=np.linalg.eigh(Hq)
        q=q@R
        diff=np.linalg.norm(mv(B,C,q)-q*e)
        if diff<1.e-8: break
        D=B-(np.mean(e)+.005)*np.eye(len(k))
        q=ortho(solve(D,C,q,np.searchsorted(r,4.)))
    return e,q,diff,(B,C,Z,r,k,w)
if __name__=='__main__':
    for L,N,H,scale,rel in [(2,300,1.,1.,1),(3,600,1.,1.,1),(3,1200,1.,1.,1),(2,600,0.,1.,1),(2,600,1.,1.,0)]:
        e,q,res,_=core(.5,L,N,H,scale,rel)
        f,_,res2,_=core(1.5,L,N,H,scale,rel)
        print(L,N,H,scale,rel,e,f,res,res2,"centroid gap",ev*((e[1]+f[0])/2-e[0]),"MFS",ev*(f[0]-e[1]))
def continuum(L,N,rmax,m):
    e,q,res,(B,C,Z,r,k,w)=core(m,L,N,rmax=rmax)
    assert res<.00001
    d=Z@q
    D=np.eye(len(k))
    cap=3*np.maximum((r-rmax/2)/(rmax/2),0)**4
    A=B-(2+1j*cap)[:,None,None]*D
    def atcut(cut):
        return solve(A,C,d.astype(complex),np.searchsorted(r,cut))
    y=atcut(4.)
    assert np.linalg.norm(y-atcut(12.))<1e-8*np.linalg.norm(y)
    spec=np.sum(d*y,axis=(0,1)).imag/pi
    diss=np.sum(cap[:,None,None]*abs(y)**2,axis=(0,1))/pi
    assert np.max(abs(spec-diss))<1.e-9 and spec.min()>0
    print("response",L,N,rmax,m,"strength",spec,"gap tests",e)
    return spec

def timecheck():
    # A normalized, outgoing spinor crossing the R boundary.
    B,C,Z,r,k,w=make(.5,3,300)
    x=np.zeros((len(r),len(k),1),complex)
    x[:,1,0]=np.exp(2j*r-(r-3.85)**2/.5)*np.sqrt(w)
    x/=np.linalg.norm(x)
    i=np.searchsorted(r,4.)
    before=np.linalg.norm(x[:i])**2
    I=np.eye(len(k))
    dt=.0125
    for j in range(20):
        D=B+.03*np.cos(10*(j+.5)*dt)*Z
        rhs=-mv(D,C,x)-2j*x/dt
        y=solve(D-2j*I/dt,C,rhs,i)
        if j==0:
            assert np.linalg.norm(y-solve(D-2j*I/dt,C,rhs,-1))<1e-10
        mid=.5*(x+y)
        flow=2*dt*np.vdot(mid[i-1],C[i-1]@mid[i]).imag
        assert abs(np.linalg.norm(y[:i])**2-np.linalg.norm(x[:i])**2-flow)<1.e-11
        x=y
    print("CN inner probabilities",before,np.linalg.norm(x[:i])**2,"norm",np.linalg.norm(x))
    assert abs(np.linalg.norm(x)-1)<1e-10 and np.linalg.norm(x[:i])**2<.5*before
if __name__=='__main__':
    timecheck()
    for m in (.5,1.5):
        for L,N,rmax in ((3,1200,80.),(3,2400,80.),(4,2700,100.)):
            continuum(L,N,rmax,m)
    for scale in (.95,1.05):
        a,_,err,_=core(.5,3,600,scale=scale)
        b,_,err2,_=core(1.5,3,600,scale=scale)
        assert max(err,err2)<1e-5
        print("screening multiplier",scale,"centroid gap",ev*((a[1]+b[0])/2-a[0]))

def freecheck(N):
    B,C,Z,r,k,w=make(L=0,N=N,rmax=90,rel=0,free=True)
    cap=3*np.maximum((r-45)/45,0)**4
    b=(r*np.exp(-r)*np.sqrt(w))[:,None,None]
    y=solve(B-(2+1j*cap)[:,None,None],C,b.astype(complex),np.searchsorted(r,4.))
    computed=np.vdot(b,y).imag/pi
    exact=16/(pi*625)
    print('free half-line',N,computed,exact,computed/exact-1)
    return abs(computed/exact-1)
if __name__=='__main__':
    diffs=[freecheck(N) for N in (900,1800,3600)]
    assert diffs[2]<diffs[0] and diffs[2]<.0003
