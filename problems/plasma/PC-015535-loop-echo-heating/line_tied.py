"""Units T=1, telegraph variance 1. d=exp(-x), x=eta*k^2*T."""
from math import exp,expm1
import numpy as np
from scipy.integrate import quad
tau=20.
# U(t)=1/2 integral_[0,2] f(t-s) ds
def cov(lag):
    return quad(lambda u:(2-abs(u))*exp(-abs(lag+u)/tau)/4,-2,2,
                points=[-lag,0],epsabs=1.e-13)[0]
a,b,c=[cov(i) for i in range(3)]
assert abs(cov(3)-c*exp(-1/tau))<1e-12
cf=quad(lambda u:(1-abs(u))*exp(-abs(u)/tau),-1,1,points=[0])[0]
print('driver variance, integral correlation time',a,tau/a)
print('limits of F+/x and F-',cf/2,2*tau)
for x in [.1,.01,.001,.0001,.00001,.000001]:
    d=exp(-x)
    rows=[]
    for s in [1,-1]:
        z=-s*d
        F=a+2*z*b+2*z*z*c/(1-z*exp(-1/tau))
        # independent direct covariance sum over echoes
        direct=a+2*z*b+2*sum(z**i*c*exp(-(i-2)/tau) for i in range(2,1100))
        assert abs(direct-F)<1e-11
        assert F>0
        rows.append(F)
    print('x',x,'F+/x F-',rows[0]/x,rows[1],'stored variance ratios F/x',np.array(rows)/x)
assert abs(rows[0]/x-cf/2)<1e-5 and abs(rows[1]-2*tau)<.001
