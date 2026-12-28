"""Correlated radial two-electron R-matrix benchmark, NumPy, atomic units."""
import numpy as np
from math import pi,sqrt

def channel(l,h,N):
    r=np.arange(1,N+1)*h
    E=(-146882.84+31933.128*l)/219474.63
    def pot(b):
        if l==0: return -2*(1-np.exp(-b*r))/r
        return -2/r-b*np.exp(-r)+1/r**2
    lo,hi=-1. if l else .1,3.
    for _ in range(46):
        b=(lo+hi)/2
        u=0.
        for y in 1/h**2+pot(b)-E:
            u=y if u==0 else y-.25/h**4/u
            if u<0:break
        if u<0:hi=b
        else:lo=b
    D=1/h**2+pot(b)
    H=np.diag(D)-.5/h**2*(np.eye(N,k=1)+np.eye(N,k=-1))
    es,Q=np.linalg.eigh(H)
    assert abs(es[0]-E)<1.e-9
    return D,es,Q,b
def ground(Hs,Hp,h,J):
    n=len(Hs)
    r=h*np.arange(1,n+1)
    a=np.maximum(r[:,None],r)
    x=np.minimum(r[:,None],r)/a
    U=J/a
    W=U*x/sqrt(3)
    V=U*(1+.4*x*x)
    def apply(q):
        s,p=q
        S=Hs@s
        P=Hp@p
        return np.array([S+S.T+U*s+W*p,P+P.T+V*p+W*s])
    q=np.outer(r*np.exp(-r),r*np.exp(-r))
    q=np.array([q,np.zeros_like(q)])
    q/=np.linalg.norm(q)
    B=[]
    a=[]
    off=[]
    for j in range(260):
        z=apply(q)
        if j:z-=off[-1]*B[-1]
        a.append((z*q).sum())
        z-=a[-1]*q
        B.append(q)
        if j%20==19:
            D=np.diag(a)+np.diag(off,k=1)+np.diag(off,k=-1)
            es,Q=np.linalg.eigh(D)
            vec=sum(u*c for u,c in zip(B,Q[:,0]))
            vec/=np.linalg.norm(vec)
            res=np.linalg.norm(apply(vec)-es[0]*vec)
            if res<2e-9:break
        off.append(np.linalg.norm(z))
        q=z/off[-1]
    assert res<1e-6
    return es[0],vec

def surface(D,h,dt,b):
    n=len(D)
    # Interior and exterior independent eliminations to common trace b.
    off=-.25j*dt/h**2
    diag=1+.5j*dt*D
    order=list(range(b))+list(range(n-1,b,-1))
    links=[(j,j+1 if j<b else j-1) for j in order]
    for j,l in links:
        diag[l]-=off**2/diag[j]
    inv=1/diag
    mult=off*inv
    def propagate(a):
        src=a.copy()
        for j,l in links: src[l]-=mult[j]*src[j]
        src*=inv[:,None]
        for j,l in reversed(links): src[j]-=mult[j]*src[l]
        return 2*src-a
    return propagate

def run(h=.4,dt=.2,R=120.,cut=10.,J=1.,omega=2.):
    n=round(R/h)-1
    b=round(cut/h)-1
    r=h*np.arange(1,n+1)
    Ds,Es,Us,bs=channel(0,h,n)
    Dp,Ep,Up,bp=channel(1,h,n)
    ps,pp=surface(Ds,h,dt,b),surface(Dp,h,dt,b)
    m=round(24/h)
    T=-.5/h**2*(np.eye(m,k=1)+np.eye(m,k=-1))
    e,(s,p)=ground(T+np.diag(Ds[:m]),T+np.diag(Dp[:m]),h,J)
    print("mesh",h,dt,R,cut,"J",J,"omega",omega,"core",bs,bp,"Eg",e,"pp",np.sum(p**2),flush=True)
    dip=r[:m]*s/sqrt(3)+r[:m,None]*p/3
    ma=np.maximum(r[:,None],r)
    V=J/ma
    W=V*np.minimum(r[:,None],r)/(3*ma)
    a=np.exp(-.5j*dt*V)*np.cos(.5*dt*W)
    c=-1j*np.exp(-.5j*dt*V)*np.sin(.5*dt*W)
    def mix(q):return a*q+c*q.T
    # Test seam independence separately on arbitrary data
    alt=surface(Ds,h,dt,round(16/h)-1)
    assert np.max(abs(alt(c)-ps(c)))<1.e-11
    x=np.zeros((n,n),complex)
    pulse=20.
    fin=60.
    def src(t):
        return -.5j*dt*np.sin(pi*t/pulse)**2*np.exp(-1j*(omega+e)*t)*dip
    for j in range(round(fin/dt)):
        if j*dt<pulse: x[:m,:m]+=src(j*dt)
        x=mix(pp(ps(mix(x)).T).T)
        if (j+1)*dt<pulse: x[:m,:m]+=src((j+1)*dt)
        if j+1==round(pulse/dt):norm=np.linalg.norm(x)
        if j+1 in (round(40/dt),round(50/dt),round(fin/dt)):
            assert abs(np.linalg.norm(x)-norm)<1.e-8
            # Outgoing diagnostic with both ionic energies positive
            Z=Us[:,Es>0].T@x@Up[:,Ep>0]
            en=Es[Es>0,None]+Ep[None,Ep>0]
            q=Es[Es>0,None]/en
            fac=2*(2*pi/137.036)*omega/(3*pulse/8)*28.00285
            total=fac*np.sum(abs(Z)**2)
            sharing=fac*np.sum(abs(Z[(q>.25)&(q<.75)])**2)
            gated=[fac*np.sum(abs(x[r>m0,:][:,r>m0])**2) for m0 in (12,18,24)]
            edge=fac*(np.sum(abs(x[-12:,:])**2)+np.sum(abs(x[:,-12:])**2))
            print("t",round((j+1)*dt),"totDI",total,"mid",sharing,"gates",gated,"edge",edge,flush=True)
    return total,sharing
if __name__=='__main__':
    run()
    run(.4,.1,120.,14.)
    run(.30,.1,132.,12.)
    run(.25,.1,130.,14.)
    run(.4,.2,120.,10.,J=0.)
