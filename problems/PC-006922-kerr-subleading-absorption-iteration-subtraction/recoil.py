import sympy as s
p,c=s.symbols("p c",positive=True)
g=s.sqrt(1+p*p)
a=4*(1+3*c**2);b=8+9*c**2
def d(n):
    return (n+(n-1)/p**2)*s.sqrt(s.pi)*s.gamma(s.Rational(n,2))/s.gamma(s.Rational(n+1,2))
m=-2*c*g/5*(a*d(8)+p*p*b*d(10))
h=-2*c/(5*p)*(a*d(6)+(a+b)*p**2*d(8)+b*p**4*d(10))
M=-256*c*g/(1575*p**2)*(160*g**4-104*g**2+7+9*c**2*(20*g**4+2*g**2-1))
H=-64*c/(1575*p**3)*(2*(320*g**6-240*g**4+24*g**2+1)+9*c**2*(4*g**2+1)*(20*g**4-5*g**2-1))
assert s.simplify(m-M)==s.simplify(h-H)==0
print('mass and spin polynomial residuals zero')
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
def moment(p,n,eta):
    # u=b/r, integrate to the positive turning point near one
    U=brentq(lambda x:p*p*(1-x*x)+2*eta*x*(1+p*p*x*x),.7,1.3,xtol=1e-15)
    def f(t):
        x=U*np.sin(t)
        return 2*p*x**(n-2)*np.sqrt(U*(1+np.sin(t))/(p*p*(U+x)-2*eta*(1+p*p*(U*U+U*x+x*x))))
    return quad(f,0,np.pi/2,epsabs=1e-12,epsrel=1e-12)[0]
for P in [.4,1.,2.,5.]:
    for n in [6,8,10]:
        t=1e-5
        exact=float(d(n).subs(p,P))
        z=[(moment(P,n,u)-moment(P,n,-u))/(2*u) for u in [t,t/2]]
        err=abs((4*z[1]-z[0])/3/exact-1)
        assert err<1e-7
        print(P,n,exact,err)
