# SPDX-License-Identifier: Apache-2.0
import ctypes as ct
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from moments import second
from disk import checks,area
from scipy.stats import t as student
def solve(inputs,U,m,L,tol):
    dll=ct.CDLL(str(Path(__file__).resolve().with_name("work.so")))
    args=dll.integrate
    args.restype=None
    args.argtypes=[ct.c_int]+[ct.c_double]*4+[ct.c_void_p]*2
    z=np.ascontiguousarray(inputs,dtype=np.float64)
    assert z.shape==(len(z),8)
    out=np.zeros((len(inputs),7))
    args(len(z),U,m,L,tol,z.ctypes.data,out.ctypes.data)
    return out

def sample(n,U,m,seed):
    rng=np.random.default_rng(seed)
    q=rng.uniform(-1,1,n)
    ph,th=rng.uniform(0,2*np.pi,(2,n))
    a=np.sqrt(1-q*q)
    r=np.column_stack((a,0*a,q))
    v=np.column_stack((q*np.cos(ph),np.sin(ph),-a*np.cos(ph)))
    centers=[]
    for s in [-.5,.5]:
        t=s*q/U
        for _ in range(10):
            t=s*(q*np.cos(t)+v[:,2]*np.sin(t))/U
        centers.append(s*(r[:,:2]*np.cos(t[:,None])+v[:,:2]*np.sin(t[:,None])))
    b2=1+2/U**2
    ell=(.5+m)/U**2
    cap=.36
    width=np.log1p((cap/ell)**2)
    a=rng.random(n)
    p=rng.random(n)
    b=np.sqrt(b2*p)
    center=np.zeros_like(centers[0])
    for j in range(2):
        use=(a>=.4+.3*j)&(a<.4+.3*(j+1))
        center[use]=centers[j][use]
        b[use]=ell*np.sqrt(np.expm1(p[use]*width))
    xy=center+b[:,None]*np.column_stack((np.cos(th),np.sin(th)))
    density=np.full(n,.4/b2)
    for c in centers:
        s2=((xy-c)**2).sum(axis=1)
        density+=.3*(s2<=cap**2)/(width*(s2+ell**2))
    weights=1/(density*b2)
    assert np.max((xy*xy).sum(axis=1))<=b2
    return np.column_stack((r,v,xy)),weights

from scipy.integrate import quad
from scipy.stats import qmc

def close(x,U,m):
    # Inner approximation for positive, negative retained tails separately.
    c=2*m/U
    D=c*U**2/(.5+m)
    B2=1+2/U**2
    def raw(e,sgn):
        if e>=.5 and sgn<0:return 0.
        low=2*e/(1+np.sqrt(1+2*sgn*e))
        if D<=low:return 0.
        # t=1/K. Clamp exactly the angular retention fraction.
        t0=1/D
        t1=1/low
        p=1/(1+np.sqrt(1+2*sgn*e))
        def fun(t):
            return t*min(1.,max(0.,.5+sgn/(4*t)-e*t/2))
        return 4*c*c/B2*quad(fun,t0,t1,points=[p] if t0<p<t1 else [],epsabs=1e-12)[0]
    loss=raw(.5,1)
    if c*x>=.5:return 0.,0.,loss
    return (raw(c*x,1)-loss)/(1-loss),raw(c*x,-1)/(1-loss),loss

def straight(U,p,seed):
    # Integrate out the circular phase. Mix a uniform disk and two close disks.
    q,a,u,z=qmc.Sobol(4,scramble=True,seed=seed).random_base2(p).T
    b2=1+2/U**2
    r=np.sqrt(1-q*q)
    cap=.36
    w=np.log1p((cap/1.e-5)**2)
    rad=np.where(a<.4,np.sqrt(b2*u),1.e-5*np.sqrt(np.expm1(w*u)))
    bx=rad*np.cos(2*np.pi*z)+np.select((a<.4,a<.7),(0.,-.5*r),default=.5*r)
    by=rad*np.sin(2*np.pi*z)
    s=(bx-.5*r)**2+by**2
    t=(bx+.5*r)**2+by**2
    weight=1/(.4+b2*.3/w*((s<=cap**2)/(s+1.e-10)+(t<=cap**2)/(t+1.e-10)))
    fx=(bx-.5*r)/s-(bx+.5*r)/t
    fy=by*(1/s-1/t)
    amp=np.hypot(q*fx,fy)
    return [np.mean(weight*(2/np.pi)*np.arccos(np.minimum(t/amp,1.))) for t in grid]

def calc(z,U,m,L,tol):
    y=solve(z,U,m,L,tol)
    bad=(abs(y[:,3])>3e-8)|(abs(y[:,0]-y[:,1])/(1+abs(y[:,0]))>4.e-5)
    if np.any(bad):
        y[bad]=solve(z[bad],U,m,L,tol*.003)
    assert np.all(np.isfinite(y)) and y[:,-1].min()==1. and y[:,2].min()>0.
    c=2*m/U
    good=y[:,0]*c<.5
    assert np.array_equal(good,y[:,1]*c<.5)
    return y,good

def pm(x):
    return "-" if np.isnan(x) else "%.6g"%x
def group(U,m,n,seed):
    c=2*m/U
    z,w=sample(n,U,m,seed)
    y,good=calc(z,U,m,48.,2.e-10)
    assert abs(w.mean()-1)<6*w.std()/np.sqrt(n)
    W=w*good
    x=y[:,0]
    ax=abs(x)
    def estimate(ind,q=W):
        a=np.mean(q*ind)/q.mean()
        se=np.std(q*(ind-a),ddof=1)/(q.mean()*np.sqrt(len(q)))
        return a,se
    loss,se=estimate(~good,w)
    print("\nU,m,N",U,m,n,flush=True)
    print("mean w, Neff, raw rejected, weighted disruption, SE, close model",
          pm(w.mean()),round(W.sum()**2/(W @ W)),sum(~good),pm(loss),pm(se),pm(close(1.,U,m)[2]))
    print("max scaled work check and energy drift, minimum outgoing speed^2, min separation",
          pm(np.max(abs(x-y[:,1])/(1+ax))),pm(abs(y[:,3]).max()),pm(y[:,2].min()),pm(y[:,4].min()))
    print("energy check above 1e-6: count and total probability", int((abs(y[:,3])>1e-6).sum()), pm(estimate(abs(y[:,3])>1e-6,w)[0]))
    nu=2.29
    mean=np.average(x,weights=W)
    sd=np.sqrt(np.average((x-mean)**2,weights=W))
    order=np.argsort(ax)
    cum=np.cumsum(W[order])/W.sum()
    median=ax[order[np.searchsorted(cum,.5)]]
    a1=sd*np.sqrt((nu-2)/nu)
    a2=median/student.ppf(.75,nu)
    def ks(a):
        cdf=2*student.cdf(ax[order]/a,nu)-1
        return max(np.max(abs(cum-cdf)),np.max(abs(cum-W[order]/W.sum()-cdf)))
    print("mean, sd, median absolute, t scale variance / median, folded KS variance / median",
          *(pm(v) for v in (mean,sd,median,a1,a2,ks(a1),ks(a2))))
    m2,err2=estimate(x*x)
    expected=second(U,m,close(1.,U,m)[2])
    print("raw moment X^2, SE, matched, log, outer constant, inner correction",
          *("%.7g"%v for v in (m2,err2,*expected)))
    straightset=np.array([straight(U,17,seed+j+100) for j in range(8)])
    print("x     direct SE    straight sd_scrambles    close t_var t_med    plus minus")
    for j,p in enumerate(grid):
        if p*c>=.5:continue
        both=estimate(ax>p)
        val=[*both,straightset[:,j].mean(),straightset[:,j].std(ddof=1),sum(close(p,U,m)[:2]) if p>=4 else np.nan,
             2*student.sf(p/a1,nu),2*student.sf(p/a2,nu),estimate(x>p)[0],estimate(x<-p)[0]]
        print("%g"%p," ".join(map(pm,val)),flush=True)
    # Exact impact disk integration at three noncentral thresholds.
    for t in [2,4,16]:
        idx=np.searchsorted(grid,t)
        direct=area(t,144,1+2/U**2)
        scramble=straightset[:,idx]
        print("straight area",t,pm(direct),"scramble discrepancy",pm(scramble.mean()-direct))
        assert abs(scramble.mean()-direct)<6*scramble.std(ddof=1)
    if m>.001:
        for e in [.10,.25,.40]:
            q=e/c
            print("threshold",e,"direct positive with SE, negative with SE, inner +,-",
                  *[pm(t) for t in (*estimate(x>q),*estimate(x<-q),*close(q,U,m)[:2])])
    # Change the starting distance and time tolerance separately.
    n0=min(n,12000)
    print("sensitivity on",n0,"trials: L, tol, delta survivor fraction and signed changes in two-sided tails at 1,16,128")
    for L,tol in [(48.,1.e-11),(120.,2.e-10)]:
        alt,g2=calc(z[:n0],U,m,L,tol)
        wa=w[:n0]*g2
        wb=W[:n0]
        def shifts(t):
            return np.average(abs(alt[:,0])>t,weights=wa)-np.average(ax[:n0]>t,weights=wb)
        print(L,tol,*[pm(v) for v in ((wa-wb).sum()/w[:n0].sum(),*[shifts(t) for t in (1,16,128)])])

grid=np.array([.5,1,2,4,8,16,32,64,128,256,512,1024,2048,4096])
if __name__=="__main__":
    for k,(u,m) in enumerate([(10.,.0001),(25.,.0001),(50.,.008),(100.,.0001),(100.,1./98.)]):
        group(u,m,200000,1026061+k)

    checks()
