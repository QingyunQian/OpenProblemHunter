import sys, time, json, math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize, linprog
from scipy.special import j0

def grid(n):
    i,j=np.indices((n,n))
    ok=(i+1)**2+(j+1)**2<=n*n
    return i[ok],j[ok]

def points(nf,nx,ny=2):
    f,x,y=np.meshgrid(np.linspace(360,440,nf),np.linspace(0,1,nx),np.linspace(1,0,ny),indexing="ij")
    return np.stack([f.ravel(),x.ravel(),y.ravel()],axis=1)

def H(z,r2):
    # receiver series in r^2
    b=z/288
    pref=1.
    coeff=[]
    for j in range(17):
        sm=0.j
        v=1
        for m in range(13):
            sm+=v/(j+m+1)
            v*=1j*b/(m+1)
        coeff.append(sm*pref)
        pref*=-(z/24/(j+1))**2
    return np.polynomial.polynomial.polyval(r2,coeff)

def kernel(n,pts,q=3,den=True,indices=None):
    i,j=grid(n) if indices is None else indices
    gx,gw=leggauss(q)
    gx=(gx+1)/2
    c=np.arange(n)
    out=np.zeros((len(pts),len(i)),complex)
    for f in np.unique(pts[:,0]):
        ix=np.where(pts[:,0]==f)[0]
        z=2*np.pi*f*0.9/(345*.133)
        d=np.sinc(z/(1152*np.pi)) if den else 1.
        sx,sy=pts[ix,1]*.15,pts[ix,2]/60
        X,ii=np.unique(sx,return_inverse=True)
        Y,jj=np.unique(sy,return_inverse=True)
        u=(c[None,:]+gx[:,None])/n
        cx=np.cos(z*X[:,None,None]*u)
        cy=np.cos(z*Y[:,None,None]*u)
        block=np.zeros((len(ix),len(i)),complex)
        for a in range(q):
            for b in range(q):
                r2=u[a,i]**2+u[b,j]**2
                e=z*gw[a]*gw[b]/(np.pi*n*n*d)*H(z,r2)*np.exp(1j*z*r2)
                block+=(cx[:,a][:,i][ii]*cy[:,b][:,j][jj])*e
        out[ix]=block
    return out

def top(a,m):
    u=np.zeros(len(a))
    u[np.argpartition(a,-m)[-m:]]=1
    return u

def solve_smooth(K,m,v,loops=12,tau=.05,show=False):
    D=K.shape[1]
    A=K*m
    p=np.full(len(K),1/len(K))
    lam=0.
    for t in range(loops):
        a=K@v
        B=np.ascontiguousarray((A*np.exp(-1j*np.angle(a))[:,None]).real)
        # exact dual for a box with mass m, with a Huber approximation of the positive part
        tau_t=tau*max(.08,1-1.5*t/loops)
        def fun(w):
            s=w[:-1].sum()
            if s<1e-7:return 50.,np.full_like(w,-10)
            weights=w[:-1]/s
            l=w[-1]
            y=weights@B-l
            v=np.clip(.5+y/tau_t,0.,1.)
            g=B@v/m
            val=l+(y@v-tau_t*.5*(v@(v-1)))/m
            return val+(s-1)**2/2,np.r_[(g-weights@g)/s+s-1,1-v.sum()/m]
        if t==0:lam=np.partition(p@B,-m)[-m]
        opt=minimize(fun,np.r_[p,lam],jac=True,bounds=[(0,None)]*len(p)+[(None,None)],method="L-BFGS-B",options=dict(ftol=2e-11,gtol=1.e-6,maxiter=85,maxcor=16))
        p=opt.x[:-1]/opt.x[:-1].sum()
        lam=opt.x[-1]
        val=p@B
        v=np.clip(.5+(val-lam)/tau_t,0.,1.)
        if show:print(t,round(opt.fun**2,5),round(min(abs(K@v))**2,5),round(min(abs(K@top(val,m)))**2,5),opt.nit,np.round(p[p>1e-6],3),np.flatnonzero(p>1e-6),flush=True)
    return v,p,val

def discover(n):
    pts=points(6,11,1)
    K=kernel(n,pts,2)
    i,j=grid(n)
    m=n*n//4
    rng=np.random.default_rng(177)
    z=2*np.pi*400*.9/(345*.133)
    tm=time.monotonic()
    for t in range(60):
        if t<24:
            phase=z*((i+.5)**2*(t//8)*.25+(j+.5)**2)/n**2+2*np.pi*(t%8)/8
            v=top(np.cos(phase),m)
        elif t<47:
            phase=pts[:,0]*rng.uniform(-.1,.1)+pts[:,1]**2*rng.uniform(-5,5)+rng.uniform(0,2*np.pi)
            v=top((np.exp(1j*phase)@K).real,m)
        else:
            v=top((np.exp(1j*rng.uniform(0,2*np.pi,len(pts)))@K).real,m)
        v,p,val=solve_smooth(K,m,v,loops=16,tau=.22)
        a=K@v
        print(t,'trial',round(min(abs(a))**2,6),round(min(abs(K@top(val,m)))**2,6),np.round(np.angle(a.reshape(6,-1)[[0,-1]][:,[0,5,-1]]).ravel(),2),round(time.monotonic()-tm,2),flush=True)
        np.savez('s%d_%d.npz'%(n,t),v=v,p=p,val=val)
if __name__=='__main__':discover(int(sys.argv[1]))
