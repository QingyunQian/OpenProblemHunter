"""Emergence, no surface forcing. Dimensionless lengths in the reference units."""
from math import exp,tanh,sqrt,log,erf,pi,hypot
from scipy.optimize import brentq
from scipy.integrate import quad
import numpy as np

def integrate(fun,l=0.,r=15.):
    return quad(fun,l,r,epsabs=2.e-12,epsrel=2.e-12)[0]
def mask(y,w=.5):
    return (1+tanh((w-y)/.1))*(1+tanh((w+y)/.1))/4

for sig in (2.,1.):
    def g(y):
        return exp(-((y-.8)/sig)**2)-exp(-((y+.8)/sig)**2)
    P=integrate(g)
    assert abs(P-sig*sqrt(pi)*erf(.8/sig))<1.e-12
    def part(w=.5):
        return integrate(lambda y:g(y)*mask(y,w))/P
    p=part()
    print('sigma_y, positive flux per axial factor, mask fraction, fraction at .38',
          sig,P,p,.38*p)
    print('mask half-width for 6% at .38',
          brentq(lambda w: .38*part(w)-.06,.1,2.))
    for goal in (.06,.30):
        h=brentq(lambda y:integrate(g,r=y)/P-goal,0.,5.)
        def bz(y):
            r=hypot(h,y)
            return y*g(r)/r
        wr=integrate(lambda y:mask(y)*(g(y)-bz(y)))/(P*goal)
        left=integrate(bz)
        assert abs(left/P-1+goal)<1.e-9
        print('radial tube, loss h strip_share',goal,h,wr)
    if p>.06: print('strip h/H needed for .06',sqrt(-log(1-.06/p)))
    else: print('strip alone cannot reach .06')
    for w in (.25,.5,.75,1.0):
        pp=part(w)
        print('w, available, at h/H=.7, at h/H=1',w,pp,
              pp*(1-exp(-.49)),pp*(1-exp(-1.)))
print('h/H at 30 and 38 percent local decrease',sqrt(-log(.7)),sqrt(-log(.62)))
# Differential residual of the axial-envelope field and a photospheric flux check.
def state(X):
    x,y,z,t=X
    s=z-t
    d=exp(-s*s)
    I=integrate(lambda r:g(r)*mask(r),abs(y))
    b=np.array([1.5*exp(-s*s-y*y),-2*s*d*I*exp(-x*x),
                exp(-x*x)*g(y)*(1-mask(y)*(1-d))])
    v=b+np.array([0.,0.,1.])
    return np.r_[b,v]
for X in [np.array([x,y,z,.61]) for x,y,z in
          [(.4,.43,0.),(.1,-.6,.2),(.3,0.,.45),(.5,.2,-.1)]]:
    b=state(X)[:3]
    v=state(X)[3:]
    eps=1.e-5
    J=np.column_stack([(state(X+e)-state(X-e))/(2*eps) for e in eps*np.eye(4)])
    Db,Dv=J[:3,:3],J[3:,:3]
    ind=J[:3,3]+Db@v-Dv@b
    mom=J[3:,3]+Dv@v-Db@b
    res=max(abs(Db.trace()),np.linalg.norm(ind),np.linalg.norm(mom))
    print('incompressible ideal MHD residual',res)
    assert res<2.e-8
print('PASS')
