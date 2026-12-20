import ctypes as C
import numpy as np
from scipy.fft import dst,dct,idct
step=C.CDLL('./chain.so').evolve
step.argtypes=[C.c_int,C.c_void_p,C.c_double,C.c_int,C.c_int,C.c_void_p]
step.restype=None
def modes(x):
    return dst(x[...,1:-1],type=1,norm='ortho')
def H(z):
    r=np.diff(z[...,0,:])
    return .5*(z[...,1,:]**2).sum(-1)+(.5*r*r+.25*r**4).sum(-1)
def setup(n,g,seed):
    m=n//10
    phase=np.random.default_rng(seed).uniform(0,2*np.pi,m)
    w=2*np.sin(np.arange(1,n+1)*np.pi/(2*(n+1)))
    v=np.zeros((2,n+2))
    v[0,1:1+m]=np.cos(phase)/w[:m]
    v[1,1:1+m]=np.sin(phase)
    v[:,1:-1]=modes(v)
    a=m*.5;b=H(v)-a
    v*=np.sqrt(2*g*n/(a+np.sqrt(a*a+4*b*g*n)))
    assert abs(H(v)/(n*g)-1)<1e-12
    return v,w
def frames(n,g,seed,cut,stride=8,refine=1,chunk=128):
    v,w=setup(n,g,seed)
    dt=.16/(1+g)**.25
    yield 0,dt,v[None].copy(),w
    for j in range(1,cut+1,chunk):
        z=np.empty((min(chunk,cut+1-j),2,n+2))
        step(n,v.ctypes.data,dt/(stride*refine),stride*refine,len(z),z.ctypes.data)
        yield j,dt,z,w
def ind(b):
    h=b[...,b.shape[-1]//2:]
    a=h.sum(-1)
    x=h/a[...,None]
    return np.exp(-(x*np.log(x)).sum(-1))/h.shape[-1]*2*a/b.sum(-1)
def simulate(n,g,seed,stop,refine=1):
    sums=[];idx=[];prev=np.zeros(n);err=0;start=None
    for j,dt,z,w in frames(n,g,seed,stop,refine=refine):
        err=max(err,np.max(np.abs(H(z)/(g*n)-1)))
        q,p=modes(z).transpose(1,0,2)
        e=((q*w)**2+p*p)/2
        b=np.cumsum(e,axis=0)+prev
        prev=b[-1].copy()
        s=np.arange(j,j+len(z))
        pick=s%3==0
        sums.append(b[pick]-.5*(e[pick]+(start if j else e[0])))
        idx.append(s[pick])
        if not j:start=e[0].copy()
    b=np.concatenate(sums)
    ix=np.arange(1,(len(b)-1)//3+1)
    return dt*9*ix,ind(b[3*ix]-b[2*ix]),err
if __name__=='__main__':
    for g in [.2,.5,1.,2.,5.,10.,30.,100.]:
        t,y,err=simulate(510,g,440,40000)
        print(g,err, t[y>=.9][:1], list(np.round(y[[19,49,99,249,499,999,2499,3999]],4)),flush=True)
