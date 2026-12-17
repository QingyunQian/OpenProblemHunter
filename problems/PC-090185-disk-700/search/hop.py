import numpy as np
from scipy.optimize import minimize
from ctypes import c_double, c_int, CDLL
from pathlib import Path
import sys,time
E = CDLL('./force.so').eval2
D = np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
E.argtypes = [c_int,D,D,D,D]
E.restype = c_double

def relax(p,b,steps=320):
    n=len(p)
    x,y=p.T.copy()
    a=np.empty_like(x)
    c=np.empty_like(x)
    t=np.arctan2(y[:b],x[:b])
    v=np.hstack((t,x[b:],y[b:]))
    w=(np.maximum(1-x[b:]**2-y[b:]**2,0.09))**.38
    # Inverse square root of a regularized boundary Laplacian.
    freq=np.arange(b//2+1)
    pre=.115/np.sqrt(.018+np.sin(np.pi*freq/b)**2)
    def tr(z):
        m=np.fft.irfft(pre*np.fft.rfft(z[:b]),n=b)
        return np.concatenate((m,z[b:n]*w,z[n:]*w))
    def fun(z):
        q=v+tr(z)
        x[:b]=np.cos(q[:b]);y[:b]=np.sin(q[:b])
        x[b:]=q[b:n];y[b:]=q[n:]
        e=E(n,x,y,a,c)
        s=np.maximum(0,x[b:]**2+y[b:]**2-.962)
        e+=1e5*(s@s)
        a[b:]+=4e5*s*x[b:];c[b:]+=4e5*s*y[b:]
        return e,tr(np.concatenate((x[:b]*c[:b]-y[:b]*a[:b],a[b:],c[b:])))
    res=minimize(fun,np.zeros_like(v),method='L-BFGS-B',jac=True,
            options={'maxiter':steps,'ftol':2e-15,'maxcor':18,'gtol':1e-9})
    e,g=fun(res.x)
    return np.array([x,y]).T,e,np.linalg.norm(g),res.nfev


def move(p,b,rng):
    p=p.copy()
    x=p[b:,0]+1j*p[b:,1]
    r=rng.uniform
    rot=lambda: np.exp(2j*np.pi*r())
    if r()<.24:
        # Vary the sizes of the two outer interior rings.
        rho=abs(x);i=rng.integers(0,3)
        R=[.91,.815,.716][i]
        upper=np.where(rho>R)[0]
        lower=np.where(rho<R)[0]
        if r()<.5:
            pool=upper[np.argsort(rho[upper])[:40]]
            rr=R-.037
        else:
            pool=lower[np.argsort(rho[lower])[-40:]]
            rr=R+.037
        x[rng.choice(pool)]=rr*rot()
    elif r()<.36:
        # Target a core dislocation.
        center=r(0,.76)*rot()
        k=rng.integers(2,11)
        selected=np.argsort(abs(x-center))[:k]
        m=x[selected].mean()
        x[selected]=m+(x[selected]-m)*rot()
    elif r()<.64:
        R=r(.13,.85)
        idx=abs(x)<R
        x[idx]*=rot()
    else:
        center=r(0,.76)*rot()
        R=r(.10,.37)
        idx=abs(x-center)<R
        x[idx]+=r(.016,.064)*(rng.normal(size=idx.sum())+1j*rng.normal(size=idx.sum()))
    x*=np.minimum(1,.957/(abs(x)+1e-13))
    p[b:]=np.array([x.real,x.imag]).T
    return p

if __name__=='__main__':
    seed,b,trials,src=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
    rng=np.random.default_rng(seed)
    p=np.loadtxt(src)
    start=time.time()
    p,low,grad,num=relax(p,b,1300)
    record=low
    print("start",seed,low,grad,num,flush=True)
    for j in range(trials):
        q,e,g,m=relax(move(p,b,rng),b,240)
        if e<record+.25:
            q,e,g,m=relax(q,b,650)
        if e < record-1e-7:
            record=e
            print("record",seed,j,record,g,round(time.time()-start,1),flush=True)
            np.savetxt("best%d.txt"%seed,q,fmt='%.17g')
        T=[.05,.12,.22,.37][seed%4]
        if e<record+.85 and e-low < -T*np.log(rng.uniform()):
            p=q;low=e
        if j%50==9:
            print("tick",j,low,round(time.time()-start,1),flush=True)
        if record<179373.68794:break
