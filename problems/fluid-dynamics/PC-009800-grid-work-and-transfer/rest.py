"""Moving superflow through a periodic row of Gaussian obstacles."""
import sys
import numpy as np
from scipy.fft import fft2,ifft2,fftfreq
from scipy.special import j0
from pathlib import Path
L=64.
def setup(n,count,w,peak):
    grid=np.arange(n)*L/n
    x=grid[:,None]; y=grid[None,:]
    k=2*np.pi*fftfreq(n,L/n)
    kx=k[:,None]; ky=k[None,:]
    k2=kx**2+ky**2
    d=L/count
    V=peak*np.exp(-2*((x-L/2)**2+((y%d)-d/2)**2)/w**2)
    return x,kx,ky,k2,V

def simulate(n,dt,gamma,count,w,wind,peak,tend,seed,off=1e4,amp=0.):
    x,kx,ky,k2,V=setup(n,count,w,peak)
    a=V-1
    # Exact nonlinear step solves dpsi/dt = -(gamma+i)(a+|psi|^2)psi.
    def op(t,g):
        fac=np.exp(-g*a*t)
        b=np.divide(1-fac**2,a,out=np.full_like(a,2*g*t),where=a!=0)
        phase=np.exp(-(g+1j)*a*t)
        def step(psi):
            return psi*phase*np.exp(-(.5+.5j/g)*np.log1p(b*abs(psi)**2))
        return step
    # Grid ground state in the co-moving frame.
    y=np.sqrt(np.maximum(-a,.001))
    G=np.exp(-k2*.04/2)
    F=np.exp(-a*.04)
    b=np.divide(1-F**2,a,out=np.full_like(a,.08),where=a!=0)
    for _ in range(600):
        y=ifft2(G*fft2(y)).real
        y=y*F/np.sqrt(1+b*y*y)
    g=np.random.default_rng(seed)
    psi=y*np.exp(1j*(x*(2*np.pi*wind/L)+.002*g.normal(size=y.shape)))
    op1=op(dt/2,gamma);op2=op(dt,gamma)
    kinetic=np.exp(-(gamma+1j)*k2*dt/2)
    stride=round(.2/dt)
    assert abs(stride*dt-.2)<1e-8
    for i in range(round(tend/.2)+1):
        yield i*.2,psi
        if i==round(tend/.2):return
        if amp and i>=250 and i%25==0:
            psi=psi*np.exp(-1j*amp*np.cos(11*2*np.pi*x.T/L))
            yield i*.2,psi
        if i==round(off/.2):
            a=np.full_like(a,-1.)
            op1=op(dt/2,gamma);op2=op(dt,gamma)
        u=op1(psi)
        for j in range(stride):
            u=ifft2(kinetic*fft2(u))
            if j+1<stride:u=op2(u)
        psi=op1(u)
cases=[
    (128,.04,.0009,1,np.sqrt(8),8,10.,80,510),
    (128,.04,.009,1,np.sqrt(8),8,10.,80,510),
    (128,.04,.03,1,np.sqrt(8),8,10.,80,510),
    (128,.04,.0009,2,np.sqrt(8),8,10.,80,510),
    (128,.04,.0009,1,np.sqrt(8),4,10.,80,510),
    (160,.02,.0009,1,np.sqrt(8),8,10.,80,510),
    (128,.02,.0009,1,np.sqrt(8),8,10.,80,510),
    (128,.04,.0009,1,np.sqrt(8),8,10.,80,510,50),
    (128,.04,.009,1,np.sqrt(8),8,10.,80,510,50),
    (128,.04,.0009,1,np.sqrt(8),8,10.,80,510,50,.15),
    (128,.04,.009,1,np.sqrt(8),8,10.,80,510,50,.15),
]
def clusters(u,V):
    a,b=[np.angle(np.roll(u,-1,axis=j)*u.conj()) for j in (0,1)]
    w=np.rint((a+np.roll(b,-1,axis=0)-np.roll(a,-1,axis=1)-b)/(2*np.pi))
    w[V+np.roll(V,-1,axis=0)+np.roll(V,-1,axis=1)+np.roll(np.roll(V,-1,axis=0),-1,axis=1)>1]=0
    x=np.array(np.nonzero(w)).T
    N=len(x);p=w[w!=0]
    if N<2:return N,0,0,0.
    D=np.abs(x[:,None]-x[None,:])*L/len(u)
    D=np.linalg.norm(np.minimum(L-D,D),axis=2)
    np.fill_diagonal(D,np.inf)
    r=np.arange(N);ds=[]
    while len(r)>1:
        other=D.argmin(axis=1)
        h=other[other]==np.arange(len(r))
        h&=p!=p[other]
        if not h.any():break
        ds.extend(D[h,other[h]]);r=r[~h];p=p[~h];D=D[~h][:,~h]
    if len(r):
        opp=np.where(p[:,None]!=p[None,:],D,np.inf).min(axis=1)
        Nc=((D<opp[:,None])&(D<opp[None,:])).any(axis=1).sum()
    else:Nc=0
    return N,Nc,len(ds),np.sum(j0(np.array(ds)*np.pi/np.sqrt(8)))
def diag(args,eps=.06,low=.8,high=1.4):
    n,dt,g,count,w,wind,peak,tend,seed=args[:9]
    x,kx,ky,k2,V=setup(n,count,w,peak)
    K=np.array(np.broadcast_arrays(kx,ky))
    H=K.copy()
    H[0,n//2,:]=0;H[1,:,n//2]=0
    h=(H**2).sum(0)
    k=np.sqrt(k2)
    z=k==0
    lm=(k<low)&~z;bm=(k>=low)&(k<high);hm=k>=high
    def pref(l,r,ex):
        mask=(k>=l)&(k<r)
        return mask/(np.sum(k[mask]**(-ex-1))*2*np.pi/L**2)
    masks=np.array([pref(.25,.65,5/3),pref(.8,1.4,5/3),pref(2.5,4,3),pref(.8,1.4,3)])
    dx2=L**2/n**2
    def scan(y):
        demod=np.exp(-1j*x*(2*np.pi*wind/L))
        u=y.astype(complex)*demod;rho=abs(u)**2;d=np.sqrt(rho+eps**2)
        f=fft2(u);du=ifft2(1j*K*f)
        q=(u.conj()*du).imag/d
        v=q/d
        Q=fft2(q)
        C=H*((H*Q).sum(axis=0)/np.where(h==0,1,h))
        I=Q-C
        E=.5*(abs(I)**2).sum(axis=0)*(L/n**2)**2
        B=I*bm
        b=ifft2(B).real
        A=0.
        for j in (0,1):
            A+=v[j]*ifft2(1j*H[j]*B).real+ifft2(1j*H[j]*fft2(v[j]*b)).real
        F=.5*fft2(A).conj()*(L/n**2)**2
        T=(I*F).real.sum(0)
        assert abs(T[bm].sum())<1.e-8
        def work(a):
            da=ifft2(1j*K*fft2(a))
            dq=((a.conj()*du+u.conj()*da).imag/d-q*((u.conj()*a).real/d**2))
            return np.sum(dq*b)*dx2
        kin=demod*ifft2(.5*k2*fft2(y));pot=V*u;bulk=(rho-1)*u
        Y,X,Z,M=[work(t) for t in [-1j*kin,-1j*pot,-1j*bulk,-g*(kin+pot+bulk)]]
        zero=T[z].sum();lo=T[lm].sum();hi=T[hm].sum();comp=(C*F).real.sum()
        N,Nc,Nd,J=clusters(u,V)
        exact=(u.conj()*du).imag/np.maximum(np.sqrt(rho),1e-30)
        Q0=fft2(exact)
        I0=Q0-H*((H*Q0).sum(axis=0)/np.where(h==0,1,h))
        E0=.5*(abs(I0)**2).sum(axis=0)*(L/n**2)**2
        return np.array([E[bm].sum(),X,zero,lo,hi,comp,Y-zero-lo-hi-comp,Z,M,Y+X+Z+M,E[lm].sum(),
                         N,Nc,Nd,J,*((masks*E).sum((1,2))),rho.mean(),*((masks*E0).sum((1,2))),E0[bm].sum(),rho.mean()*Nc,rho.mean()*N])
    return scan

def generate(i,eps=.06,lo=.8,hi=1.4):
    args=cases[i]
    if i>=7:
        parts=list(args[:9])
        parts[6]=0.
        scan=diag(parts,eps,lo,hi)
        start=50
    else:
        scan=diag(args,eps,lo,hi)
        start=20
    data=[]
    for t,y in simulate(*args):
        if t>=start:
            data.append(scan(y))
    return np.array(data)
def report(o):
    steps=np.ones(len(o)-1)
    if len(o)==157:
        steps[::26]=0.
    v=np.average((o[:-1]+o[1:])/2,axis=0,weights=steps)
    a,b=o[-1,0]-o[0,0],v[1:10]*.2*steps.sum()
    pulse=np.diff(o[:,0])[steps==0].sum()
    b[0]+=pulse
    b[-1]+=pulse
    print('delta_B, V,0,L,H,C,R,P,G,total,defect',np.round(np.r_[a,b,a-b[-1]],5))
    print('N Nc Nd J dL mean_density',np.round(np.r_[v[11:15],o[-1,10]-o[0,10],v[19]],4))
    print('exact IR B UV B3 match_C match_N, relative soft B error',np.round(np.r_[v[20:24],np.pi*.8249**2*v[25:27],v[16]/v[21]-1],5))
    print('delta unregularized',round(o[-1,24]-o[0,24],5),flush=True)
    print('B/IR, IR/match_C, IR/(UV*fraction with density weight), pair proxy change',
          np.round([v[21]/v[20],
                    v[20]/(np.pi*.8249**2*v[25]) if v[25] else np.nan,
                    v[20]*v[26]/(v[22]*v[25]) if v[25] else np.nan,
                    -v[14]/v[11]],4))
    print('balance outside earlier tolerance',abs(a-b[-1])>=max(.05,.08*abs(a)))
    return a,b
trials=[(i,.06,.8,1.4) for i in range(9)]+[(0,.03,.8,1.4),(0,.10,.8,1.4),(0,.06,.9,1.3),(1,.06,.9,1.3),(9,.06,.8,1.4),(10,.06,.8,1.4)]
def run():
    path=Path(__file__).with_name('rest.npz')
    if '--generate' in sys.argv:
        raw={}
        for j,t in enumerate(trials):
            print('generating',j,flush=True)
            raw[str(j)]=generate(*t)
            report(raw[str(j)])
        np.savez_compressed(path,**raw)
    with np.load(path,allow_pickle=False) as f:
        for j,t in enumerate(trials):
            o=f[str(j)]
            print('case, epsilon, limits',t,'wind/damping',cases[t[0]][5],cases[t[0]][2])
            assert np.isfinite(o).all()
            assert np.max(abs(o[:,1:9].sum(1)-o[:,9]))<1.e-10
            if t[0]<7:
                print('20..80')
                report(o)
            print('50..80')
            report(o[-151:] if t[0]<9 else o)
        # Pre-intervention energies must coincide (including at the first impulse).
        for base,off,pulse in [(0,7,13),(1,8,14)]:
            for idx in [off,pulse]:
                assert abs(f[str(base)][150,0]-f[str(idx)][0,0])<1.e-7
        # Check the angular Fourier normalization for a smooth model core.
        # chi'=a exp(-a r) gives transform a/sqrt(a^2+k^2).
        from scipy.integrate import quad
        lam=.8249
        for k in [.5,1.,5.,12.]:
            J=quad(lambda x:lam*np.exp(-lam*x)*j0(k*x),0,75,limit=500,epsabs=2.e-11,epsrel=2.e-11)[0]
            th=2*np.pi*np.arange(64)/64
            X,Y=-np.sin(th)*J/k,np.cos(th)*J/k
            power=np.pi*k*np.mean(X**2+Y**2)
            assert abs(power-np.pi*lam**2/(k*(k*k+lam**2)))<1.e-9
        print('isotropic transverse normalization checked')
        scan=diag(cases[0])
        for t,y in simulate(*cases[0]):
            if t>=20:break
        check=scan(y)
        assert np.max(abs(f['0'][0]-check))<2e-6
        print('first t=20 simulation checkpoint and identities passed')
if __name__=='__main__':run()
