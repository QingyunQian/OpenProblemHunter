"""Finite-entropy transport and first-swing criterion. SPDX-License-Identifier: Apache-2.0"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq,minimize_scalar
from scipy.constants import atomic_mass,hbar
from math import cos,sin,sqrt,pi
d=532.25e-9
m=86.91*atomic_mass
Er=(pi*hbar/d)**2/(2*m)
from functools import lru_cache
v0=Er*d/hbar*1.e6
c=np.array([[2676.532,3136.499],[2827.519,3242.492],[2947.52,3305.493],[3041.507,3348.484],[3148.469,3400.513],[3205.533,3432.53],[3239.487,3453.509]])
S=6+(c[:,0]-2540)*8/1403
v=(3560.-c[:,1])*400/769
def band(s,p):
    H=(np.arange(-8,9)*2+p/pi)**2+s/2
    e,g=eigh_tridiagonal(H,np.repeat(-s/4,16),select='i',select_range=(0,0))
    return e[0],g[:,0]
def phase(s):
    t=np.arange(64)*2*pi/64
    return np.array([band(s,p)[0] for p in t])@np.cos(t)/-len(t)
def U(s,K=32):
    ts=np.arange(K)*2*pi/K-pi
    X=np.array([band(s,p)[1] for p in ts]).T.ravel()
    w=np.fft.fft(np.pad(X,(0,len(X))))
    return np.sum(abs(w)**4)/np.sum(abs(w)**2)**2 *len(w)/K
@lru_cache(None)
def params(s):
    t=phase(s); ratio=U(s)**3/t
    return t,ratio
km=34.8/params(13.8)[1]
print('v0',v0,'calibration',km,'data',S,v)
def theory(s):
    J,u=params(s)
    r=km*u/34.8
    p=sqrt(max(0,2*(1-r)))
    if p==0:return [0,0,0,0,0]
    return np.array([p,km*u,2*J*v0*sin(p), v0*(band(s,p+1.e-5)[0]-band(s,p-1.e-5)[0])/2e-5, v0*(band(s,p)[0]-band(s,0)[0])/p])
from scipy.optimize import root
from scipy.constants import k as kb
Er_nK=Er/kb*1e9

from scipy.interpolate import CubicSpline
def site(U,S,z=6,N=10,density=1.):
    n=np.arange(N+1)
    b=np.sqrt(n[1:])
    def calc(v):
        g,mu,logT=v
        T=np.exp(logT)
        e,h=eigh_tridiagonal(n*(U*(n-1)/2-mu),-b*g*z)
        w=np.exp((e[0]-e)/T)
        w/=w.sum()
        psi=b@((h[1:]*h[:-1])@w)
        count=n@((h*h)@w)
        return np.array([psi-g,count-density,-w@np.log(np.maximum(w,1.e-220))-S]),g*g,w@e+g*g*z+mu*density,T
    for g0 in [.8,.6,.45,.3,.95,.15]:
        sol=root(lambda a:calc(a)[0],[g0,.7*U-z*.83,np.log(.85*z+.1*U)],tol=1.e-10)
        r,psi,e,t=calc(sol.x)
        if max(abs(r))<1.e-8 and psi>1.e-6:return psi,e,t
    raise ValueError((U,S,z))
def crit(s,S0,N=10):
    J,u=params(s)
    U=u*km
    a,e0,t=site(U,S0,6,N)
    def flux(p):return sin(p)*site(U,S0,4+2*cos(p),N)[0]
    res=minimize_scalar(lambda p:-flux(p),bounds=(.002,1.5707),method='bounded',options={'xatol':1.e-6})
    p=res.x
    b,e1,t1=site(U,S0,4+2*cos(p),N)
    return np.array([(e1-e0)*v0*J/p,2*J*v0*b*sin(p),p,Er_nK*J*t,a,b,t1*J*Er_nK])
stars=np.array([.55,.58,.61,.64,.67,.70,.73])
g=np.array([[crit(s,A) for s in S] for A in stars])
G=CubicSpline(stars,g,axis=0)
for i,y in enumerate(g):print(stars[i],np.round(y[:,0],1))
q=minimize_scalar(lambda x:np.mean((G(x)[:,0]-v)**2),bounds=(.56,.72),method='bounded').x
z=np.array([minimize_scalar(lambda x:np.sum(np.delete(G(x)[:,0]-v,i)**2),bounds=(.56,.72),method='bounded').x for i in range(7)])
print('s,loo,loo vel',q,z,[G(w)[i,0] for i,w in enumerate(z)])
print('details',np.round(G(q),4))

def rms(y):return np.mean(np.square(y))**.5
def metrics(name,y):
    slope,intercept=np.polyfit(S,y,1)
    print(name,'linear intercept',-intercept/slope,'rms',rms(y-v),'max error',np.max(abs(y-v)))
def shift(name,y):
    d=[brentq(lambda u:theory(u)[3]-yi,8.5,13.799)-s for s,yi in zip(S,y)]
    print(name,'equivalent displacements',np.round(d,3),'mean,sd',np.mean(d),np.std(d))
    return d
r=np.array([crit(s,q) for s in S])
r2=np.array([crit(s,q,14) for s in S])
print('interpolation error',np.max(abs(G(q)-r)),'cutoff',np.max(abs(r-r2)))
base=np.array([theory(s) for s in S])
metrics('data',v)
metrics('band group',base[:,3])
metrics('band moving',base[:,4])
metrics('adiabatic group',r[:,1])
metrics('start',r[:,0])
metrics('leave-one-out',np.array([G(zz)[j,0] for j,zz in enumerate(z)]))
metrics('shifted',np.array([theory(s+3.5)[3] for s in S]))
shift('data',v)
shift('start',r[:,0])
print('prediction after fitting only shallowest',G(brentq(lambda w:G(w)[0,0]-v[0],.56,.72))[:,0])
print('velocities at entropy ±0.05',G(q-.05)[:,0],G(q+.05)[:,0])
# Time to the first critical turning point and maximum spatial lag.
def orbit(s,r,omega,N=36):
    J,u=params(s)
    U=u*km
    e0=site(U,q)[1]
    p=r[2]
    scale=r[0]*1.e-6
    C=scale*hbar/d
    a,w=np.polynomial.legendre.leggauss(N)
    angle=(a+1)*pi*.25
    ps=p*np.sin(angle)**2
    dp=p*np.sin(2*angle)*pi*.25
    term=np.array([C*b-J*Er*(site(U,q,4+2*cos(b))[1]-e0) for b in ps])
    assert term.min()>0
    delta=np.sqrt(2*term/m)/omega
    t=np.sum(w*dp*hbar/(d*m*omega**2*delta))
    return [t*1.e3,np.max(delta)*1.e6,100.e3/r[0],scale*t*1.e6]
for s,rr in zip(S,r):
    print('motion at critical speed',s,np.round(orbit(s,rr,2*pi*38),4))
for s in [10.3,10.55,10.8,11.0]:
    try:print('outside fit range',s,crit(s,q))
    except ValueError:print('bound of superfluid branch',s)

from scipy.integrate import solve_ivp
def controls(s,rr):
    J,u=params(s);j=J*v0
    uu=km*u
    pc=rr[2]
    pts=np.linspace(0,pc,47)
    def response(p):
        zz=4+2*cos(p)
        psi,e,t=site(uu,q,zz)
        dn=.002
        epp=sum(site(uu,q,zz,density=1.+d0)[1]-e for d0 in [-dn,dn])/dn**2
        return 2*j*sin(p)*psi,epp
    f,comp=np.array([response(p) for p in pts]).T
    assert comp.min()>0
    vv=CubicSpline(pts,f)
    assert (np.diff(f)>0).all()
    assert abs(vv.integrate(0,pc)/pc-rr[0])<1.e-4
    assert abs(uu-km*U(s,64)**3/J)<1.e-5
    a=m*(2*pi*38)**2*d/hbar*1.e-6
    def launch(tr):
        def gap(v,log=False):
            def eq(t,w):
                p,r,u=w
                return r,a*(v*t/tr-vv(p)),p/tr
            sol=solve_ivp(eq,[0,tr],[0.,0.,0.],rtol=1.e-8,atol=1.e-10)
            if log:
                assert sol.y[0,-1]<pc and sol.y[1].min()>-1.e-9
            return v*(pc-sol.y[2,-1])-rr[0]*pc
        y=brentq(gap,rr[0],1.45*rr[0])
        gap(y,True)
        return y
    return np.array([min(comp),launch(.005),launch(.010),launch(.020)])
for s,rr in zip(S,r):
    print('density curvature lower sample, ramp predictions',s,np.round(controls(s,rr),4))
assert rms(r[:,0]-v)<4.2 and np.max(abs(r-r2))<1.e-3
