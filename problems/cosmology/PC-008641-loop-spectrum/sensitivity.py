"""Radiation/matter VOS toy cosmology in seconds. NumPy and SciPy."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import zeta
from scipy.optimize import brentq
from functools import lru_cache
from math import sqrt,pi
te,t0=1.6e12,4.35e17
H0=2/(3*t0)
def a(t):return (te/t0)**(2/3)*np.where(t>te,(t/te)**(2/3),np.sqrt(t/te))
def k(v):
    return 2*sqrt(2)/pi*(1-v*v)*(1+2*sqrt(2)*v**3)*(1-8*v**6)/(1+8*v**6)
ex=1/3
gs=.1
heavy=(.3,.2)
facP=1.
def scale(p):
    c=.23*p**ex
    v=brentq(lambda v:k(v)*(1-v*v)-c*v*v,.02,1/sqrt(2))
    return k(v)/v,v
@lru_cache(None)
def network(p,multi,eta):
    probs=np.array([p,*heavy] if multi else [p])
    g=1.e-11*np.array([1,1/gs,sqrt(1+1/gs**2)] if multi else [1])
    C=.23*probs**ex
    cross=facP*np.array([[0,.1,.05],[.1,0,.2],[.05,.2,0]]) if multi else np.zeros((1,1))
    def loss(x,v):
        return C*v+eta*x*((cross*np.hypot(v[:,None],v[None,:]))@(1/x))
    def ode(h):
        def f(z,y):
            x,v=y.reshape(2,-1)
            return np.r_[x*(h*(1+v*v)-1)+loss(x,v)/2,
                          (1-v*v)*(k(v)/x-2*h*v)]
        return f
    x,v=np.array([scale(w) for w in probs]).T
    start=np.r_[x,v]
    if eta:
        r=solve_ivp(ode(.5),(-600,0),start,method='Radau',rtol=1.e-9,atol=1.e-12)
        assert r.success
        start=r.y[:,-1]
    assert max(abs(ode(.5)(0,start)))<1.e-8
    s=solve_ivp(ode(2/3),(0,np.log(t0/te)),start,method='Radau',dense_output=True,rtol=1.e-9,atol=1.e-12)
    assert s.success
    l=np.linspace(0,np.log(t0/te),2049)
    table=[]
    for y in s.sol(l).T:
        x,v=y.reshape(2,-1)
        assert min(x)>0 and min(v)>0 and max(v)<1
        table.append(loss(x,v)/x**3)
    return g,start[:len(g)],l,np.array(table).T

def spectrum(p,multi=False,eta=0,shrink=False,n=4001,J=24,tail=False):
    g,x,l,tab=network(p,multi,eta)
    logt=np.linspace(np.log(1.e-5),np.log(t0),n)
    t=np.exp(logt)
    b=a(t)
    j=np.arange(1,J+1)[:,None]
    wt=j**(-4/3)
    wt=50*wt/(zeta(4/3,1) if tail else wt.sum())
    def omega(f):
        tot=0.
        rem=0.
        for u,r,B in zip(g,x,tab):
            alpha=.1*r/scale(1.)[0] if shrink else .1
            for start in range(0,J,32):
                sl=slice(start,start+32)
                length=2*j[sl]*b/f
                tb=(length+50*u*t)/(alpha+50*u)
                i=np.interp(np.log(tb/te),l,B)
                density=(tb<=t)*i*(a(tb)/b)**3/((alpha+50*u)*alpha*tb**4)
                integrand=np.sum(wt[sl]*length*density,axis=0)*b**4*t
                tot+=u*u*np.trapezoid(integrand,logt)
            if tail:
                # Majorant for all omitted j, with the same time quadrature.
                K=alpha+50*u
                c1=K**2*(f/2)*(3/4)*J**(-4/3)
                c2=sqrt(te)*K**2.5*(f/2)**1.5*(6/11)*J**(-11/6)
                rem+=u*u*max(B)*wt[0,0]*np.trapezoid((c1+c2/np.sqrt(b))*t,logt)/(alpha*K*t0**2)
        fac=8*pi/(3*H0**2)
        return (fac*tot,fac*(tot+rem)) if tail else fac*tot
    return np.array([omega(f*1e-9) for f in [1,3,10,30,100]])

base=spectrum(1.)
for ex in [1/3,1/2]:
    gs=.1
    heavy=(.3,.2)
    facP=1
    network.cache_clear()
    for p in [.001,.007]:
        for tag,mm,e,ss in [('F',False,0,False),('Size',False,0,True),('Multi',True,0,False),('Cross',True,.1,False)]:
            y=spectrum(p,mm,e,ss)/base
            z=spectrum(p,mm,e,ss,n=8001)/spectrum(1.,n=8001)
            assert max(abs(z/y-1))<.01
            print('law',ex,p,tag,1/(p*y.min()),1/(p*y.max()),sqrt(y.max()/y.min()),flush=True)
    for gs,heavy,eta,facP in [(.1,(.3,.2),0,1),(.04,(.3,.2),0,1),(.3,(.3,.2),0,1),(.5,(.3,.2),0,1),(.1,(1,1),0,1),(.1,(.1,.1),0,1),(.1,(.3,.2),.1,1),(.1,(.3,.2),.2,1),(.1,(.3,.2),.1,.5),(.1,(.3,.2),.1,1.5)]:
        network.cache_clear()
        y=spectrum(.007,True,eta)/base
        assert (y>0).all()
        print('scan',ex,gs,*heavy,eta,facP,y.min(),y.max(),sqrt(y.max()/y.min()),int(y.min()<1/.007<y.max()),flush=True)
