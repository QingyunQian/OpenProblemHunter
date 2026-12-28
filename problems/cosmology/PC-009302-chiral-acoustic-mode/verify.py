"""Conformal radiation and one helicity sector. Python with NumPy."""
import numpy as np
from math import pi
K=.04
sig=1.
m=.06
seed=.005
nu=.065
dif=.04
def run(n,eps,step,end=520):
    z=np.arange(n)*2*pi/n
    a=np.fft.fftfreq(n,1/n).round()
    def mean(x):return np.mean(x,axis=-1)
    def grad(x):return np.fft.ifft(1j*a*np.fft.fft(x))
    def clean(x):
        f=np.fft.fft(x)
        f[:,abs(a)>n//3]=0
        f[0,(a+1)%4!=0]=0
        f[1:,a%4!=0]=0
        return np.fft.ifft(f)
    def primitive(x):
        b=x[0]
        e,s,q=x[1:].real
        v=3*s/(2*e+np.sqrt(4*e**2-3*s*s))
        w=e-s*v
        return b,w**.25,v,q*np.sqrt(1-v*v)/w**.75
    def rhs(x):
        b,T,v,u=primitive(x)
        e,s,q=x[1:].real
        J=1j*grad(b)
        E=(K*J/T-u*b)/sig-1j*v*b
        flux=np.stack((-1j*E,-s,-s*v-T**4/3+nu*grad(v).real,
                       -q*v+dif*T*T*grad(u).real))
        y=grad(flux)
        y[1]+=(J.conj()*E).real
        y[2]+=(J.conj()*b).imag
        y[3]+=(E.conj()*b).real/K
        return clean(y)
    def invariants(x):
        b=x[0]
        f=abs(np.fft.fft(b)/n)**2
        return np.array([mean(x[1].real)+mean(abs(b)**2)/2,
            mean(x[3].real)-.5*np.sum(f[a!=0]/a[a!=0])/K])
    T=1+eps*np.cos(4*z)
    x=np.stack((seed*np.exp(-1j*z),T**4,0*T,T**3*m)).astype(complex)
    c=invariants(x)
    rate=mean(rhs(x)[0]/x[0]).real
    assert abs(rate-(m-K/(1-eps**2)**.5)/sig)<2.e-11
    high=0
    for i in range(round(end/step)):
        h=step
        k1=rhs(x)
        k2=rhs(x+h*k1/2)
        k3=rhs(x+h*k2/2)
        x=clean(x+h*(k1+2*k2+2*k3+rhs(x+h*k3))/6)
        if i%40==0:
            high=max(high,abs(primitive(x)[2]).max())
    b,T,v,u=primitive(x)
    assert np.isfinite(abs(b)).all()
    err=max(abs(c-invariants(x)))
    y=2*K*(c[1]-K)
    for _ in range(12):y=2*K*(c[1]-K*np.sqrt(c[0]-y/2))
    print(n,eps,step,'rate, peak v, T std, u, rms B, predicted B, inv err',
          rate,high,np.std(T),mean(u),np.sqrt(mean(abs(b)**2)),np.sqrt(y),err,flush=True)
    assert err<2e-6 and abs(mean(abs(b)**2)-y)<2e-7 and np.std(T)<5e-5
for par in [(36,0,.0575),(36,.02,.0575),(36,.05,.0575),(60,.05,.02875)]:run(*par)
