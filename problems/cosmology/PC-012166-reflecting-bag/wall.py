"""MB bag interface with a scalar mass step. All scales in units of T_*."""
from math import exp,sqrt
import numpy as np
from scipy.special import roots_legendre,gammainc
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import solve_ivp,quad

m=20.
class Drag:
    def __init__(self,T,n):
        self.T=T
        x,w=roots_legendre(n)
        self.t=4*(1+x)
        self.w=w*4
    def __call__(self,G):
        g=max(float(G),1.)
        d=g+sqrt((g-1)*(g+1))
        z=m/(self.T*d)
        # reflected integral, with u = normal momentum/(T*d)
        val=4*gammainc(3,z)
        if z<55:
            t=self.t
            u=z+t*t
            # transmission plus above-barrier reflection
            val+=np.dot(self.w,4*t*u*u*np.exp(-u)*(z/(u+t*np.sqrt(2*z+t*t)))**2)
        return (self.T**4/4)*(d/g)*(d*d)*val
    def check(self,G):
        d=G+sqrt(G*G-1)
        z=m/(self.T*d)
        def f(u):
            if u<=z:return 2*u*u*exp(-u)
            w=sqrt((u-z)*(u+z))
            return 2*u*u*(u-w)/(u+w)*exp(-u)
        v=quad(f,0.,min(100.,z),epsabs=1e-14)[0]
        if z<100:v+=quad(f,z,100.,epsabs=1e-15,epsrel=5e-11)[0]
        return self.T**4*d**3/(4*G)*v
def grid(T,N,write):
    P=Drag(T,N)
    peak=minimize_scalar(lambda u:-P(u),bounds=(1.,1000.),method='bounded',options={'xatol':1.e-8})
    assert peak.success
    g=peak.x
    roots=[]
    if P(g)>1:
        roots.append(brentq(lambda u:P(u)-1,1.,g))
        if T*m<2:roots.append(brentq(lambda u:P(u)-1,g,1.e5))
    if write:
        print('T peak_gamma peak_P asymptotic roots',T,g,P(g),(T*m)**2/4,roots)
        print('quad max error',max(abs(P(u)-P.check(u)) for u in [1.,10.,33.,50.,75.,100.,180.,350.,1200.]))
    def rhs(r,y):
        return [1-P(y[0])-2*y[0]/r]
    delta=1e-9 if write else 1.e-7
    sol=solve_ivp(rhs,(3.,1e6),[1.],rtol=delta,atol=delta/10,method='Radau',dense_output=True)
    assert sol.success
    if roots:
        R99=brentq(lambda r:sol.sol(r)[0]-.99*roots[0],3.,1.e6)
        if write:print('R99',R99)
    out=[]
    for r in [3.,100.,300.,1000.,3000.,10000.,100000.,1000000.]:
        h=sol.sol(r)[0]
        out.append(h)
        if write:
            print('%.0f %.10g %.10g %.9g %.9g'%(r,h,sqrt(max(0,1-h**-2)),P(h),r/h*rhs(r,[h])[0]))
    return np.array(out)
if __name__=='__main__':
    for T in [.08,.095,.11]:
        a=grid(T,96,True)
        b=grid(T,48,False)
        print('maximum relative change',max(abs(a/b-1)))
        assert max(abs(a/b-1))<1.e-5
