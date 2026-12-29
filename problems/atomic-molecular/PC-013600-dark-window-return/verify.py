"""Dark-window and continuous-light loss tests. SPDX-License-Identifier: Apache-2.0"""
from math import pi,sqrt,exp
import numpy as np
from scipy.special import spherical_jn,spherical_yn,hankel1,h1vp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar,brentq
from scipy.constants import hbar,k as kb,atomic_mass

# unit() returns 1e-10 cm^3/s. Box data use 1e-11. T in microkelvin.
mu=63.0*atomic_mass/2
E6=11.4
def unit(T):return 1.e16*sqrt(2*pi)*hbar**2/(mu**1.5*sqrt(kb*T*1.e-6))

def amplitudes(temp=5.8,n=80,L=7,x0=.11,xf=18.):
    u,w=np.polynomial.legendre.leggauss(n)
    t=(u+1)*2.25
    a=t*t
    prob=w*4.5*t*np.exp(-a)
    l=np.arange(L+1)[:,None]
    k=np.sqrt(a*temp/E6)[None,:]
    nu=(2*l+1)/4
    z=.5/x0**2
    scale=sqrt(pi*x0)/2*np.exp(1j*pi*(nu/2+.25))
    g=scale*hankel1(nu,z)
    gp=.5*g/x0-scale*h1vp(nu,z)/x0**3
    def ode(x,y):
        q,p=y.reshape(2,L+1,n)
        return np.stack([p,(l*(l+1)/x**2-1/x**6-k*k)*q]).ravel()
    y0=np.stack((g+0*k,gp+0*k)).ravel()
    sol=solve_ivp(ode,(x0,xf),y0,method='DOP853',t_eval=[xf],rtol=2e-10,atol=2e-11)
    assert sol.success
    q,p=sol.y[:,-1].reshape(2,L+1,n)
    def free(d):return spherical_jn(l,k*xf,d)+1j*spherical_yn(l,k*xf,d)
    h=np.sqrt(k)*xf*free(False)
    hp=h/xf+np.sqrt(k)*xf*k*free(True)
    A=(q*hp-p*h)/(2j)
    D=(p*h.conj()-q*hp.conj())/(2j)
    assert abs(prob.sum()-1)<1.e-7
    assert np.max(abs(1-abs(D/A)**2-1/abs(A)**2))<2.e-6
    return prob,1/abs(A[1])**2,a

# Bause et al. Fig. 4(c), date-independent plot coordinates (Poppler).
x=np.array([154.817094,200.6335,207.586625,211.668656,214.567094,216.817094,218.656937,220.211625,221.559281,222.746781])
up=np.array([74.445094,75.7615,74.824,79.91775,79.007594,76.29275,77.304469,80.507594,93.671656,93.066188])
lo=np.array([69.089625,63.195094,64.101344,66.273219,71.437281,61.816188,67.60525,74.484156,77.909938,75.449])
I=10**((x-158.422562)/((228.250687-158.422562)/3))
b=((up+lo)*.5-23.499781)/30.460938
err=(up-lo)*.5/30.460938
def fit(v):
    B=(b*v/err**2).sum()/((v/err)**2).sum()
    return B,(((b-B*v)/err)**2).sum()
def survival(T,n):
    # homogeneous cylinder, neglect fields on the complex
    tt=np.linspace(0,.008,n*100+1)
    u,w=np.polynomial.legendre.leggauss(n)
    sigma=sqrt(kb*T*1.e-6/(126*atomic_mass))
    s=u[:,None]*8
    vz=s*sigma
    z=vz*tt-4.905*tt**2
    top=np.where(vz<0,0,np.where(vz>=9.81*tt,z,vz**2/19.62))
    vertical=np.sum((8*w[:,None]*np.exp(-s*s*.5)/sqrt(2*pi))*np.maximum(0,1-(top-np.minimum(z,0))/75e-6),axis=0)
    s=(u[:,None]+1)*4
    r=np.minimum(1,s*sigma*tt/(2*60e-6))
    disk=2/pi*(np.arccos(r)-r*np.sqrt(1-r**2))
    radial=np.sum(4*w[:,None]*s*np.exp(-s*s*.5)*disk,axis=0)
    G=vertical*radial
    assert abs(G[0]-1)<1.e-8
    assert np.all(np.diff(G)<1.e-8)
    a,tweight=np.polynomial.legendre.leggauss(2*n)
    a=(a+1)*16
    def loss(u,g,wall=True):
        h=u+g
        if not wall:return g/h
        z=np.interp(a/h[...,None],tt,G,right=0)
        return 1-u/h*(z*(tweight*16*np.exp(-a))).sum(axis=-1)
    return loss
def model(T=.5,n=84,verbose=False):
    loss=survival(T,n)
    a,P,t=amplitudes(temp=T,n=2*n,L=1,x0=.085,xf=26)
    W=a*P/(a@P)
    g=452*I
    tau=18.e-6
    print('T n, thermal p capture, N at kBT, thermal mean visits, thermal capture coefficient (1e-11)',T,n,a@P,1/np.interp(1,t,P),W@(1/P),60*unit(T)*(a@P))
    def ret(d,gamma=452,wall=True):return W@loss(P[:,None]/tau,gamma*I+d,wall)
    def single(t,d=0):return loss(1/t,g+d)
    def show(label,v):
        B,val=fit(v)
        print(label,'off/first/last, fitted amplitude, cost',v[0],v[1],v[-1],B,val)
    if verbose:
        show('one',single(tau))
        show('270',single(270*tau))
        show('flat',np.ones_like(g))
        show('renewal no wall',ret(0,wall=False))
        show('ms',single(.0026))
        show('direct + extra',single(tau,8/tau))
    show('renewal',ret(0))
    for f in (lambda x:ret(x),lambda x:single(tau,x),lambda x:single(x)):
        res=minimize_scalar(lambda q:fit(f(np.exp(q)))[1],bounds=(-14,20),method='bounded')
        q=np.exp(res.x)
        print('fit parameter',q,'C, cost',fit(f(q)))
        if verbose:
            u=brentq(lambda s:fit(f(np.exp(s)))[1]-res.fun-9,-20,res.x)
            print('cost+9 low',np.exp(u))
    if verbose:
        for a0,a1 in ((.001,100.),(452.,1.e6)):
            res=minimize_scalar(lambda q:fit(ret(0,np.exp(q)))[1],bounds=(np.log(a0),np.log(a1)),method='bounded')
            print('fitted photo rate',np.exp(res.x))
            show('photo rate only',ret(0,np.exp(res.x)))
        show('renewal plus extra',ret(12000))
        show('renewal + optical',ret(0,452*40))
        for m in [0.5,1]:
            II=I[0]+m*(I-I[0])
            L=lambda d:W@loss(P[:,None]/tau,452*II+d)
            print('intensity scale',m,fit(L(0)),fit(L(12000)))
        for q in [2,10,40]:
            print('increase only 866 light',q,fit(ret(452*I[0]*(q-1))))
        print('rate, scaled x 1e-11, measured and fitted',np.column_stack([I,b,err,fit(ret(12000))[0]*ret(12000)]))
        for z in (0,452*.45,452*.95):
            print('off extra gamma replace',z,W@loss(P/tau,z+np.zeros_like(P)))
    if T==.5:
        assert .448<ret(0)[0]<.451 and fit(ret(0))[1]>80
        assert fit(ret(12000))[1]<7 and fit(single(tau))[1]>300
    return fit(ret(0))[1]
print('I, data, errors',I,b,err)
def chopped():
    # Duration, residual loss and exposure in microseconds
    for fn,D,tau in [(5,.5,6),(5,.25,6),(1,.33,12.9),(1,.33,19),(8,.33,12.9)]:
        L=1000/fn*(1-D)
        def recovered(u,extra):
            h=u+extra
            return (1-D)*u/h*(1+np.expm1(-h*L)/(h*L))
        eta=recovered(1/tau,0)
        print('chopped (kHz, duty, visit in us), L, return, gain at w=.2, min mean, exp mean at 90 percent loss, dark rate for 90 percent loss')
        print(fn,D,tau,L,eta,1/(1-.8*eta)-1,L*(1-.1/(1-D)),brentq(lambda x:recovered(1/x,0)-.1,1.,1.e5),1.e6*brentq(lambda x:recovered(1/tau,x)-.1,0.,10.))
    print('weak continuous 90 pct deterministic and exp minimum s',np.log(10)/(.7*452),9/(.7*452))
chopped()
model(n=64)
model(n=104,verbose=True)
model(T=.3,n=80)
model(T=1.,n=80)
