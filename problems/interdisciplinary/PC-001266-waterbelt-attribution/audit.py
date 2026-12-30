"""PC-1266. Ice-margin continuation, harmonic seasonal solution and independent thermal matrices."""
import numpy as np
from scipy.optimize import brentq
from itertools import product
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

B,D,A=2.,4.,194.
g0,g1,g2=4.4,2.2,2.2
Ge=1/(1/g0+1/g1+1/g2)
Bo=B+D
Bi=B+D+Ge
C=np.array([.35,1.9,1.9])*1.e6
Co=2.05e8
omega=2*np.pi/(360*86400)
M=np.array([[Bo+g0,-g0,0],[-g0,g0+g1,-g1],[0,-g1,g1+g2]])
gain=np.linalg.inv(M+1j*omega*np.diag(C))[0,0]
daily=np.linalg.inv(M+1j*360*omega*np.diag(C))[0,0]
@lru_cache(None)
def nodes(n):
    g,w=leggauss(n)
    return (g+1)/2,w/2

def model(y,j,o,m,c,n=96,dryedge=.388,heat=30.,full=False):
    y=np.asarray(y)
    g,w=nodes(n)
    ao=.26+.032*m+.018*c*(.5-y)
    def albedo(x):
        bare=1/((1+np.exp((x-dryedge)/.052))*(1+np.exp((.075-x)/.019)))
        return .64-.086*m-(.212-.056*m)*bare*j
    u=y[...,None]*g
    v=y[...,None]+(1-y[...,None])*g
    def S(x): return 1285/4*(1.24-.72*x*x)
    amp=o*heat*np.exp(-.5*((y-.19)/.115)**2)
    ho=amp[...,None]*np.exp(5*(u*u-y[...,None]**2))
    hi=amp[...,None]*np.exp(-(v-y[...,None])/.094)
    hbar=y*(ho@w)+(1-y)*(hi@w)
    so=S(y)*(1-ao)+amp-hbar
    si=S(y)*(1-albedo(y))+amp-hbar
    ref=(so/Bo+si/Bi)/(1/Bo+1/Bi)
    Ro=S(u)*(1-ao[...,None])+ho-hbar[...,None]
    Ri=S(v)*(1-albedo(v))+hi-hbar[...,None]
    To=(Ro-ref[...,None])/Bo
    Ti=(Ri-ref[...,None])/Bi
    mean=(To@w)*y+(Ti@w)*(1-y)
    F=A-ref-D*mean-Ge*(1-y)*(Ti@w)
    if not full:return F
    coldmax=Ti+(30*v*abs(gain)+75*(1-v*v)*abs(daily))*(1-albedo(v))
    warmmin=To-(30*u/abs(Bo+1j*omega*Co)+75*(1-u*u)/abs(Bo+360j*omega*Co))*(1-ao[...,None])
    budget=(Ro@w)*y+(Ri@w)*(1-y)+F-A-B*mean
    assert np.max(abs(budget))<1.e-9
    return F,To,Ti,Ro,Ri,coldmax,warmmin

def diagram(flags,n=96,samples=1001,**kw):
    def f(y):return model(y,*flags,n=n,**kw)
    def grad(y):return f(np.asarray(y)+1.e-18j).imag/1.e-18
    x=np.linspace(0,1,samples)
    d=grad(x)
    iz=np.flatnonzero(d[:-1]*d[1:]<0)
    t=np.array([brentq(grad,x[j],x[j+1],xtol=1.e-13) for j in iz])
    cand=np.r_[0.,.5,1.,t]
    lo=cand[cand<=.5]
    hi=cand[cand>=.5]
    yc=lo[np.argmin(f(lo))]
    low=f(yc)
    entry=np.min(f(hi))
    exit=np.max(f(lo[lo>=yc]))
    W=max(0.,entry-low)
    H=max(0.,exit-entry) if W>1.e-7 else 0.
    return np.array([low,entry,exit,W,H,yc]),t

def independent(y,flags):
    n=24
    w=nodes(n)[1]
    z=np.r_[w*y,w*(1-y)]
    F,To,Ti,Ro,Ri,*_=model(y,*flags,n=n,full=True)
    # Coupled (ocean, surface, upper, lower) thermal matrix, global mean + basal compensation.
    Q=np.zeros((4*n,4*n))
    Q[:n,:n]=Bo*np.eye(n)
    Q[n:,n:]=np.kron(M,np.eye(n))
    Q[:2*n,:2*n]-=D*z[None,:]
    Q[:2*n,3*n:]-=g2*z[None,n:]
    R=np.r_[Ro+F-A,Ri+F-A,np.zeros(2*n)]
    state=np.linalg.solve(Q,R)
    cap=np.repeat(np.r_[Co,C],n)
    assert np.linalg.eigvals(-Q/cap[:,None]).real.max()<0
    return np.max(abs(state[:2*n]-np.r_[To,Ti]))


f=(1,1,1,1)
a,t=diagram(f,144,2001)
print("turns",t)
for n in [96,144]:
 y=np.linspace(.1,.86,761)
 F,To,Ti,Ro,Ri,cold,warm=model(y,*f,n=n,full=True)
 edge=-Ti[:,0]/(cold[:,0]-Ti[:,0])
 threshold=np.min(-Ti/(cold-Ti),axis=1)
 print(n,"first threshold at poleward node over y",edge.min(),y[edge.argmin()],edge.max())
 for b in [1,1.5,2,3.4]:
    print(b,"exceeding, sampled y values",sum(threshold<=b),len(y))
 for u in t:
    _,_,T,_,_,U,_=model(float(u),*f,n=n,full=True)
    print("fold y, first-node threshold",u,-T[0]/(U[0]-T[0]))
