# SPDX-License-Identifier: Apache-2.0
"""Secular Ramsey and static profiles, all magnetization sectors, no bath averaging in time."""
from host import np,cf,ff,frame,levels,lattice,cluster,zz,tensor
from scipy.linalg import eigh
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

def conditional(r,axis=1,s=1):
    e=frame(axis)[2]
    M=np.array([levels(j,s,axis)[-1] for j in (0,1)])
    proj=(e-3*(r@e)[:,None]*r/np.sum(r*r,1)[:,None])/np.linalg.norm(r,axis=1)[:,None]**3
    return cf*M@proj.T

def bonds(r,axis):
    t=frame(axis)[2]
    d=r[:,None,:]-r[None,:,:]
    u=(d*d).sum(axis=2)
    np.fill_diagonal(u,np.inf)
    with np.errstate(invalid="ignore"):
        v=ff*(1-3*(d@t)**2/u)/u**1.5
    return v

def moments(a,D):
    m2=a@a/4
    stat4=3*m2**2-np.sum(a**4)/8
    motion=np.sum(D**2*(a[:,None]-a[None,:])**2)/64
    return m2,stat4,motion

def binning(x,y,step=.25,reach=20000):
    N=int(reach/step)
    a=x/step+N
    valid=(a>=0)&(a<2*N)
    a=a[valid];y=y[valid]
    i=a.astype('i')
    return (np.bincount(i,weights=y*(1-a+i),minlength=2*N+1)
            +np.bincount(i+1,weights=y*(a-i),minlength=2*N+1))

def exact(n,axis=1,s=1,step=.25):
    r=cluster(n);n=abs(n)
    A=conditional(r,axis,s)
    D=bonds(r,axis)
    delta=A[1]-A[0]
    bits=np.arange(2**n)
    frozen=np.zeros(2*int(20000/step)+1)
    dynamic=frozen.copy()
    tests=np.zeros(3)
    for k in range(n+1):
        states=bits[np.bitwise_count(bits)==k]
        z=((states[:,None]>>np.arange(n))&1)-.5
        diag=z@A.T
        frozen+=binning(diag[:,1]-diag[:,0],np.full(len(z),1./2**n),step)
        H=np.diag(.5*np.sum((z@D)*z,axis=1))
        for i in range(n):
            for j in range(i):
                u=np.flatnonzero(z[:,i]>z[:,j])
                w=np.searchsorted(states,states[u]^(1<<i)^(1<<j))
                H[u,w]=H[w,u]=-D[i,j]/4
        g,U=eigh(H+np.diag(diag[:,0]),driver="evd",check_finite=False)
        e,V=eigh(H+np.diag(diag[:,1]),driver="evd",check_finite=False)
        for j in range(0,len(e),256):
            weight=((V[:,j:j+256].T@U)**2/2**n).ravel()
            shift=(e[j:j+256,None]-g).ravel()
            dynamic+=binning(shift,weight,step)
            tests+=weight.sum(),weight@(shift**2),weight@(shift**4)
    m2,m4,d4=moments(delta,D)
    assert np.max(abs(tests/np.array([1,m2,m4+d4])-1))<2e-9
    assert dynamic.sum()>.999 and abs(frozen.sum()-1)<1e-10
    return frozen,dynamic

def report(y,step=.25):
    # The caller compares the outermost half-height width, even for split profiles.
    idx=(np.arange(len(y))-len(y)//2)*step
    coh=np.fft.rfft(np.fft.ifftshift(y))
    ts=[.05,.1,.2,.4,.8,1.6]
    C=np.array([y@np.exp(-2j*np.pi*t*.001*idx) for t in ts])
    out=[]
    for width in (200,500,1000):
        smooth=fftconvolve(y,np.exp(-.5*(idx/width)**2),mode="same")
        v=smooth-.5*smooth.max()
        i,j=np.flatnonzero(v>=0)[[0,-1]]
        a=idx[i]-step*v[i]/(v[i]-v[i-1])
        b=idx[j]+step*v[j]/(v[j]-v[j+1])
        out.extend([b-a,np.count_nonzero(np.diff((v>=0).astype(int))==1)])
    return np.r_[1-y.sum(),C.real,out]

def dump(prefix,data,step=.25):
    m=report(data,step)
    print(prefix,"lost=%.3g"%m[0],"C",*["%.6f"%x for x in m[1:7]],"W",*["%.2f/%d"%tuple(z) for z in m[7:].reshape(-1,2)],flush=True)
    return m

if __name__=="__main__":
    for n,axis in [(10,0),(10,1),(14,1),(-14,1),(14,0)]:
        a,b=exact(n,axis)
        dump(f"frozen {n} {axis}",a)
        dump(f"dynamic {n} {axis}",b)
        np.savez("ed%d_%d.npz"%(n,axis),static=a,dynamic=b)
