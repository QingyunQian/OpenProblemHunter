# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.fft import dct
from scipy.integrate import solve_ivp

gamma=.60
omega=1.18
def weights(s,sig):
    x=np.sqrt(1+gamma*s)
    r=np.exp(-.25*sig**2*(x-omega)**2)
    l=np.exp(-.25*sig**2*(x+omega)**2)
    return r*r+l*l,2*r*l
def energy(n,p,sig):
    z=np.exp(1j*p*(np.arange(n)-(n-1)/2))
    q=dct(z,type=2,norm='ortho')
    f,h=weights(4*np.sin(np.pi*np.arange(n)/(2*n))**2,sig)
    return np.sum(f*abs(q)**2+h*(q*q).real)/n
def direct(n,p,sig):
    ph=p*(np.arange(n)-(n-1)/2)
    def F(t,y):
        x,v=np.split(y,2)
        s=np.r_[0.,np.diff(x),0.]
        return np.r_[v,-x+gamma*np.diff(s)+np.exp(-(t/sig)**2)*np.cos(ph-omega*t)]
    sol=solve_ivp(F,[-9*sig,9*sig],np.zeros(2*n),method="DOP853",rtol=1.e-11,atol=1.e-13)
    assert sol.success
    x,v=np.split(sol.y[:,-1],2)
    return (x @ x+v @ v+gamma*np.diff(x) @ np.diff(x))*4/(np.pi*sig*sig*n)
for sig in (.8,6.):
    p=np.pi/40
    ref=sum(weights(0.,sig))
    f,h=weights(4*np.sin(p/2)**2,sig)
    print("sigma, reference, bulk %, carrier %, weak spatial %",sig,ref,
          100*(f-ref)/ref,-100*weights(0.,sig)[1]/ref,100*(f-weights(0.,sig)[0])/ref)
    for n in (1,6,11,21,31,41,61,81,161,401,1601,16001):
        y=energy(n,p,sig)
        assert abs(energy(n,0,sig)-ref)<1.e-10
        if n in (1,11,41):
            z=direct(n,p,sig)
            assert abs(y-z)<2.e-9
        approx=f+h*np.sin(n*p)/(n*np.sin(p))
        print(n,f"{(n-1)/80:.4f} {100*(y-ref)/ref:.7f} {100*(approx-ref)/ref:.7f}")
    for scale in (1,2,4,8):
        pp=p/scale
        bulk=weights(4*np.sin(pp/2)**2,sig)[0]
        print("p/pi",pp/np.pi,"dispersion part/p^2",(bulk-weights(0.,sig)[0])/pp**2)
