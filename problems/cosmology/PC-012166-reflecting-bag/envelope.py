"""Sign checks without the velocity grid and a second integration."""
from math import exp, sqrt, acosh, cosh, sinh
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import brentq
def h(y):
    if y<=1:return 4*y*y
    return 4*(y/(y+sqrt(y*y-1)))**2
def envelope():
    # Upper step function for the kernel. The last interval extends to infinity.
    b=np.r_[np.linspace(0,1,401),np.linspace(1,6,1001)[1:]]
    H=np.array([max(h(x),h(y)) for x,y in zip(b,b[1:])]+[h(b[-1])])
    # F(w) <= (w/z) F(z) when w >= z.
    z=.03
    bound=0.
    while z<4.:
        e=np.exp(-z*b)
        bound=max(bound,1.005*float(H@np.r_[e[:-1]-e[1:],e[-1]]))
        z*=1.005
    print('z small/middle/large upper',h(2)+8*.03,bound,8/16)
    assert max(h(2)+8*.03,bound,8/16)<1.55
envelope()
def check(t,g):
    d=g+sqrt(g*g-1)
    z=20/(t*d)
    first=quad(lambda y:z*h(y)*exp(-z*y),0,1,epsabs=1e-12)[0]
    second=quad(lambda w:z*h(cosh(w))*exp(-z*cosh(w))*sinh(w),0,16,epsabs=2e-12)[0]
    return (10*t)**2*(first+second)/(1+1/d**2)
for t,pairs in [(.095,[(50,150),(300,2000)]),(.11,[(25,100)])]:
    for lo,hi in pairs:
        print(t,lo,hi,check(t,lo),check(t,hi),brentq(lambda u:check(t,u)-1,lo,hi))
# Integrate using a rapidity coordinate in the transmitted tail.
x,w=roots_legendre(180)
u=(1+x)*7.
w=w*7*np.sinh(u)*(1+np.exp(-2*u))**2
c=np.cosh(u)
def alt(t,g):
    g=max(1.,g)
    d=g+sqrt((g-1)*(g+1))
    z=20/(t*d)
    return (10*t)**2/(1+1/d**2)*(8/z**2*(1-exp(-z)*(1+z+z*z/2))+z*float(w@np.exp(-z*c)))
for t in [.08,.095,.11]:
    def rhs(r,y):
        return [1.-alt(t,y[0])-2*y[0]/r]
    # Use a nonstiff method up to the first collision or first 99% crossing.
    def hit(r,y):
        return y[0]-.99*root
    hit.terminal=True
    root=(1.e8 if t==.08 else brentq(lambda g:check(t,g)-1,20,150))
    sol=solve_ivp(rhs,(3.,1.e5),[1.],method='DOP853',rtol=1.e-10,atol=1.e-11,dense_output=True,events=hit)
    assert sol.success
    print('independent', t,sol.sol(1000.)[0],sol.sol(1.e4)[0],sol.t[-1],sol.y[0,-1])
