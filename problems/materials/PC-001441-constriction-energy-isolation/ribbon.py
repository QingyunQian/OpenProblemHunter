"""Constriction energies, fixed absolute core width and zero applied stress."""
from scipy.integrate import quad
from scipy.optimize import brentq
from math import sqrt,log,exp,expm1
kt=8.617333262e-5*300
def J(c):
    end=-log(c) if c else 75.
    def f(u):
        v=u+expm1(-u) if u>1e-4 else u*u*(.5-u/6+u*u/24)
        return sqrt(v)*exp(-u)
    return quad(f,0,end,epsabs=1.e-13,epsrel=1.e-12)[0]
def ratio(c):
    return 1.25*J(.8*c)/J(c)
for c in [0.,.05,.1,.2,.25,.3,.4,.5]:
    r=ratio(c)
    print('core %.2f multiplier %.7f H rates / reference for 1.7,2.0 eV'% (c,r), *(format(exp(-e*(r-1)/kt),'.5g') for e in (1.7,2.)))
for t in [3.5,4.2]:
    for e in [2.,1.7]:
        x=brentq(lambda c:ratio(c)-t/e,0,.9)
        print('target %.1f from %.1f needs c=%.7f. activation rate ratio %.4g'%(t,e,x,exp(-(t-e)/kt)))
        assert abs(e*ratio(x)-t)<1.e-9
print('J(0)',J(0))
