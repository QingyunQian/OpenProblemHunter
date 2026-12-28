# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import gamma
from functools import lru_cache
from numpy import sqrt, pi, exp
# Units E=kBT*x, time=hbar/kBT. beta is the vdW length.
temp=.02
abar=(pi*2**(-1.5)/(gamma(1.25)*gamma(.5)))**2
times=np.array([0., 10., 40., 160., 640., 2560.])
M=640

@lru_cache(None)
def nodes(n):
    return np.polynomial.legendre.leggauss(n)

def grid(e,order,l,r,cap):
    # Dyadic panels on both sides of every molecular pole. These do
    # not assume any minimum realizable Gaussian coupling.
    delta=2.**np.arange(-32,1)
    ends=np.unique(np.clip(np.r_[l,r,e,(e[:,None]+delta).ravel(),
        (e[:,None]-delta).ravel(),np.linspace(l,r,cap)],l,r))
    x,w=nodes(order)
    mid=(ends[1:]+ends[:-1])*.5
    hw=np.diff(ends)/2
    z=(mid[:,None]+hw[:,None]*x).ravel()
    y=(hw[:,None]*w).ravel()
    keep=(np.min(abs(z[:,None]-e),axis=1)>0)&(y>0)
    return z[keep],y[keep]

def phase(x,e,res):
    K=-(1/(x[:,None]-e))@res
    A=abar*sqrt(temp*x)
    G=(1/3-abar**2)*temp*x
    z=(1+G*K)+1j*A*K
    # Include phase windings analytically in integrations by parts below.
    return 2*np.angle(z),z/z.conj()

def mb(x):
    return 2*sqrt(x/pi)*exp(-x)

def envelope(x,l,r):
    y=pi*(x-l)/(r-l)
    f=sqrt(8/(3*(r-l)))*np.sin(y)**2
    df=sqrt(8/(3*(r-l)))*pi/(r-l)*np.sin(2*y)
    return f,df

def one(e,res,n=10,half=1.2,refine=1):
    x,w=grid(e,n,0.,40.,100*refine)
    phi,_=phase(x,e,res)
    th=2*pi*sum(mb(e[res>0]))-w@(mb(x)*(1/(2*x)-1)*phi)+mb(40.)*phase(
        np.array([40.]),e,res)[0][0]
    # Coordinate v0=hbar k_thermal/m, so v/v0=sqrt(x).
    l,r=1.4-half,1.4+half
    x,w=grid(e,n,l,r,900*refine)
    phi,S=phase(x,e,res)
    f,df=envelope(x,l,r)
    v=sqrt(x)
    inds=e[(e>l)&(e<r)&(res>0)]
    fp=envelope(inds,l,r)[0]
    centroid=(2*pi*sum(sqrt(inds)*fp**2)-
           w@((.5*f**2/v+2*v*f*df)*phi))/(w@(f*f*v))
    assert abs(w@(f*f)-1)<1e-10
    # Free flight backpropagated to x_coordinate=0 in the asymptotic channel.
    z=exp(-1j*times[:,None]*x)*(w*f*S)
    current=((z@sqrt(v))*(z@(1/sqrt(v))).conj()).real/(2*pi)
    return np.r_[th,centroid,current]

def sample():
    rng=np.random.default_rng(3996)
    spectra=[]
    for _ in range(M):
        e=.4*np.arange(1,7)+rng.uniform(-.16,.16,6)
        z=rng.normal(size=6)**2
        rank=rng.permutation(6)
        spectra.append((e,z,rank))
    return spectra

def report():
    cases=[(6,1.),(3,.25),(3,1/64),(1,1/64),(5,1/64)]
    data=[]
    testdelta=[]
    print("a_bar",abar,"number of paired spectra",M)
    for m,r in cases:
        trials=[]
        for j,(e,z,rank) in enumerate(sample()):
            factor=np.where(rank<m,1.,r)
            res=.024*z*factor/factor.mean()
            trial=one(e,res)
            if j<10:
                testdelta.append(abs(trial-one(e,res,n=16,refine=2)))
            trials.append(trial)
        y=np.array(trials)
        data.append(y)
        print("strong, ratio",m,r)
        for i in range(2):
            print(("thermal","centroid")[i],"mean sd q10 q50 q90",
                np.r_[y[:,i].mean(),y[:,i].std(ddof=1),np.quantile(y[:,i],[.1,.5,.9])])
        print("mean flux",y[:,2:].mean(axis=0))
        print("mean flux SE",y[:,2:].std(axis=0,ddof=1)/sqrt(M))
        d=y-data[0]
        print("paired differences",d.mean(axis=0))
        print("paired SE",d.std(axis=0,ddof=1)/sqrt(M))
    print("max absolute quadrature change across 50 checks",np.max(testdelta,axis=0))
    for half in (1.2,.8):
        print("free flux",one(sample()[0][0],np.zeros(6),half=half)[2:])
        for m,r in cases[:3]:
            a=[]
            for e,z,rank in sample()[:96]:
                factor=np.where(rank<m,1.,r)
                a.append(one(e,.024*z*factor/factor.mean(),half=half))
            print("halfwidth",half,m,r,"mean centroid and flux",np.mean(a,axis=0)[1:])
if __name__=="__main__":
    np.set_printoptions(precision=7)
    report()
