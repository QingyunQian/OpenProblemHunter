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
def scale(p):
    c=.23*p**(1/3)
    v=brentq(lambda v:k(v)*(1-v*v)-c*v*v,.02,1/sqrt(2))
    return k(v)/v,v
@lru_cache(None)
def network(p,multi,eta):
    probs=np.array([p,.30,.20] if multi else [p])
    g=1.e-11*np.array([1,10,sqrt(101)] if multi else [1])
    C=.23*probs**(1/3)
    cross=np.array([[0,.1,.05],[.1,0,.2],[.05,.2,0]]) if multi else np.zeros((1,1))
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
np.set_printoptions(precision=6)
base=spectrum(1.)
print("gauge",base)
print("p scenario enhancement, min/max template-over-model")
for p in [.001,.002,.003,.004,.005,.006,.007]:
    for tag,m,e,s in [('F',False,0,False),('size',False,0,True),('multi',True,0,False),('cross',True,.1,False)]:
        y=spectrum(p,m,e,s)/base
        print(p,tag,y,1/(p*y.max()),1/(p*y.min()))
        if p in [.001,.007]:
            z=spectrum(p,m,e,s,8001)/spectrum(1.,n=8001)
            h=spectrum(p,m,e,s,4001,96)/spectrum(1.,J=96)
            print('grid/harmonic fractional changes',max(abs(z/y-1)),max(abs(h/y-1)))
            assert max(abs(z/y-1))<.01
print("scaling factors",[(p,scale(p)) for p in [1.,.007,.001]])
print('Infinite cusp spectrum on the time grid, enhancement lower and upper')
J0=512
ref=spectrum(1.,J=J0,tail=True)
print('base bracket',ref.T)
for p in [.001,.007]:
    for tag,m,e,s in [('F',False,0,False),('size',False,0,True),('multi',True,0,False),('cross',True,.1,False)]:
        y=spectrum(p,m,e,s,J=J0,tail=True)
        low=y[:,0]/ref[:,1]
        high=y[:,1]/ref[:,0]
        assert min(low)>0 and min(high-low)>0
        print(p,tag,low,high,'best possible uniform multiplier error at least',sqrt(max(1.,max(low)/min(high))))
        if tag=='multi' and p==.007:
            assert low[0]>1/p>high[-1]
        if tag=='F':
            x,v=scale(p)
            X,V=scale(1.)
            Q=p**(1/3)*(v/V)*(X/x)**3
            assert max(abs(spectrum(p)/base/Q-1))<1.e-10
            print('radiation birth analytic ratio',Q)

# Check the large-cutoff shape statement on a shifted refinement.
fine=spectrum(1.,n=8002,J=J0,tail=True)
for eta in [0.,.1]:
    refined=spectrum(.007,True,eta,n=8002,J=J0,tail=True)
    lo,hi=refined[:,0]/fine[:,1],refined[:,1]/fine[:,0]
    print('refined at p=.007',eta,lo,hi,'minimax lower',sqrt(max(lo)/min(hi)))
    assert sqrt(max(lo)/min(hi))>2.2
    if eta==0: assert lo[0]>1/.007>hi[-1]
