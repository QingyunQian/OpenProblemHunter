"""All lengths in nm. Charged stripe in linear electrolyte."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
pi=np.pi
beta=1/(1.380649e-23*298.)
E=1.602176634e-19
eps=8.8541878128e-12*78.4
z=.65
k=1.
sigma=.003
bulk=beta*E*sigma*1.e-9/(eps*k)*np.exp(-z*k)
print("uniform shift kBT",round(bulk,8))
def center(H,r):
    def f(p):
        q=np.hypot(k,p)
        return k*np.exp(-z*(q-k))/(q+r*p)
    v=quad(lambda p: H*np.sinc(H*p/pi)*f(p),0,1,epsabs=1e-12,limit=1000)[0]
    w=quad(lambda p:f(p)/p,1,np.inf,weight="sin",wvar=H,epsabs=1e-12,limlst=150)[0]
    return 2*(v+w)/pi
for e in [0.,4.,20.]:
    r=e/78.4
    print("eps_s",e)
    for tol in [.1,.01,.001]:
        h=brentq(lambda h:1-center(h,r)-tol,.03,300)
        print("tol width residual",tol,round(2*h,6),"%.2g"%abs(1-center(h,r)-tol))
    for H in [1.,5.,25.,100.]:
        F=center(H,r)
        print("H F H*error pred","%.6g %.7g %.7g %.7g"%(H,F,H*(1-F),2*r/pi))
    if abs(100*(1-center(100,r))-2*r/pi)>.0002:raise ValueError("tail")
