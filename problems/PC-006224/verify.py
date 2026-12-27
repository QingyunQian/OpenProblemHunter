import numpy as np
from numpy import pi
from scipy.constants import c,hbar,k
from scipy.special import roots_legendre
from scipy.linalg import solve
from scipy.integrate import cumulative_trapezoid

V=4*pi/3*1.e-21
mass=V*(19300+2200)/2
cap=V*(19300*129+2200*730)/2
wa=k*600/hbar
I=np.eye(3)
R=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
from scipy.fft import ifftn,fftfreq
def kernel(L):
    # directed bonds have centres at site + ei/2
    f=2*pi*fftfreq(L)
    k=np.array(np.meshgrid(f,f,f,indexing='ij',sparse=False))
    a=2*np.sin(k/2)
    Q=np.sum(a*a,axis=0)
    Q[0,0,0]=1
    G={}
    for i in range(3):
        for j in range(3):
            C=a[i]*a[j]/Q*np.exp(.5j*(k[i]-k[j]))
            C[0,0,0]=(i==j)/3
            G[i,j]=ifftn(C).real
    return G
L=72
B0=kernel(L)
def geom(n,angles,offset=.25):
    a=np.arange(-n-1,n+1)+.5
    X0=np.array(np.meshgrid(a,a,a)).reshape(3,-1).T-[0,0,offset]
    X0=np.array([X0+e*.5 for e in I]).reshape(-1,3)
    U=np.repeat(I,len(X0)//3,axis=0)
    keep=(X0[:,0]>0)&(X0[:,1]>=0)&(np.sum(X0**2,axis=1)<n*n)
    X=X0[keep]
    U=U[keep]
    step=(3*V/(4*len(X)))**(1/3)
    blocks=[]
    mu,mw=roots_legendre(angles)
    mu=np.repeat(mu,2)
    mw=np.repeat(mw/4,2)
    phi=np.tile([0.,pi/4],angles)
    ct,st=np.cos(phi),np.sin(phi)
    sn=np.sqrt(1-mu**2)
    view=np.stack([ct*sn,st*sn,mu])
    pol=np.stack([np.stack([-st,ct,0*st]),np.stack([ct*mu,st*mu,-sn])])
    for l in range(4):
        B=np.linalg.matrix_power(R,l)
        Y=X@B.T
        V0=U@B.T
        d=X[:,None,:]-Y
        r=np.linalg.norm(d,axis=-1)
        r[r==0]=1.
        outer=np.sum(d*U[:,None,:],axis=2)*np.sum(d*V0,axis=2)/r**2
        es=np.zeros_like(r)
        for i,j in B0:
            ix=np.flatnonzero(U[:,i])
            iy=np.flatnonzero(V0[:,j])
            D=d[np.ix_(ix,iy)]-(I[i]-I[j])/2
            es[np.ix_(ix,iy)]=B0[i,j][tuple(np.rint(D).astype(int).transpose(2,0,1))]*V0[iy,j]
        blocks.append((r,outer,U@V0.T,Y@view,(V0@pol).transpose(1,0,2),es))
    def calc(w):
        t=w*step/c
        au=-(1.37e16)**2/(w*(w+4.1e13j))
        de=1.7/(1-(w/1.5e14)**2-.8j*w/1.5e14)
        chi=np.where(X[:,2]>0,au,de)
        loss=-np.imag(1/chi)
        u=t*(3/(4*pi))**(1/3)
        diag=1/chi-u*u/3-1j*t**3/(6*pi)
        G=[];E=[]
        for l,(r,outer,B,proj,F,es) in enumerate(blocks):
            p=r*t
            b=np.exp(1j*p)
            T=((b*(p*p+1j*p-1)+1)*B+(b*(3-3j*p-p*p)-3)*outer)/(4*pi*r**3)
            if l==0:
                np.fill_diagonal(T,0.)
            G.append(T-es)
            E.append((np.exp(-1j*t*proj)[:,None,:]*F).reshape(len(diag),-1))
        out=np.zeros((2,2,len(mu)))
        for m in range(4):
            D=-sum((1j)**(m*l)*G[l] for l in range(4))
            D.flat[::len(D)+1]+=diag
            src=sum((-1j)**(m*l)*E[l] for l in range(4))/2
            J=solve(D,src,check_finite=False)
            out[0]+=(loss@abs(J)**2).reshape(2,-1)
            out[1]+=np.sum(np.conj(src)*J,axis=0).imag.reshape(2,-1)
        absn,ext=out.mean(axis=1)*t*step**2
        return np.array([mw@absn,(mw*mu)@absn,mw@ext])
    return calc
def thermal(n,nw,angles=4,offset=.25,cut=24,Nt=501):
    calc=geom(n,angles,offset)
    x,dx=roots_legendre(nw)
    x=(x+1)*cut/2
    C0,C1,Ce=np.array([calc(w*wa) for w in x]).T
    W=cut/2*dx*hbar*wa**4*x**3/(pi*pi*c*c)
    T=np.linspace(600.,300.3,Nt)
    nb=1/np.expm1(2*x)
    Wt=W*(1/np.expm1(x*600/T[:,None])-nb)
    P=Wt@C0
    F=-(Wt@C1)/c
    drag=2/c**2*np.dot(W*2*x*nb*(nb+1),Ce)
    time=cumulative_trapezoid(-cap/P,T,initial=0.)
    vel=cumulative_trapezoid(-cap*F/P/mass,T,initial=0.)
    print(n,nw,angles,offset,cut,Nt,'P F',P[0],F[0],'max eta',max(abs(C1/C0)),
          'min scattering fraction',np.min((Ce-C0)/Ce),flush=True)
    print('time,v,drag bound time',time[[int(.90*(Nt-1)),int(.99*(Nt-1)),Nt-1]],vel[[int(.90*(Nt-1)),int(.99*(Nt-1)),Nt-1]],mass/drag,flush=True)
for n in (3,4,5,6):
    thermal(n,32)
thermal(5,56,6,.25,30,2001)
thermal(5,40,6,-.25,24,2001)
thermal(7,36,4,.25,24,2001)
