"""One-loop point-spinor test and the radial tail test, in units alpha/pi."""
import numpy as np
from scipy.integrate import quad
import sympy as s

z,v,u,r,n = s.symbols('z v u r n', positive=True)
g=(z**2+4*v*(1+2*z))/(1+z)**4
assert s.cancel(g-4*v/(1+z)**2-(1-4*v)*z**2/(1+z)**4)==0
print('g(0), g-prime(0)',g.subs(z,0),g.diff(z).subs(z,0))
b=u*(1-u)
K=4*b+(1-4*b)/3
c=s.integrate(K+8*b*s.log(u),(u,0,1)) # symmetry u <-> 1-u
print('finite photon part',c,'total',c-s.Rational(5,18))
assert c==-s.Rational(1,3)
print('radial combination 6p+s for potential r^-n:',
      s.simplify((4*(n*(n+1)-2*n)-(n*(n+1)+n))))
# Direct integration after removing only the exact Coulomb integral.
def residual(t):
    def inner(u):
        v=u*(1-u)
        a=t*np.sqrt(v)
        def diff(z):
            return (-4*v*z*(2+z)/(1+z)**2+
                    (1-4*v)*z*z/(1+z)**4)/(z*z+a*a)
        return sum(quad(diff,l,h,epsabs=1e-10,limit=160)[0]
                   for l,h in [(0,a),(a,1),(1,np.inf)])
    ph=quad(inner,0,1,epsabs=1.e-9)[0]
    el=quad(lambda u: (-5/6)*(1-2*u)**2/(1+t*t*u*(1-u)),0,1)[0]
    # Integrated x factor for the matter graph is int_0^1 (x-2)(1-x) dx.
    return ph+el,ph+el-(4/3)*np.log(t)
print('Q/M   minus pole    minus pole and log')
for t in [1.e-2,1.e-3,1.e-4,1.e-5]:
    d,e=residual(t)
    print('%.0e   % .8f    % .8f'%(t,d,e))
assert abs(e+11/18)<1.e-4
