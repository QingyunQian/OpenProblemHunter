"""Reproduce the finite-density shape tests with only the Python standard library."""
from math import sqrt

def bisect(f,lo,hi):
    assert f(lo)*f(hi)<0
    for _ in range(80):
        m=(lo+hi)/2
        if f(m)==0:
            return m
        if f(lo)*f(m)<0:
            hi=m
        else:
            lo=m
    return (lo+hi)/2

def shape(p,a,x):
    u=a/x**2
    v=(1+a)/x**p
    den=1+u-v
    w=(2*u-p*v)/den
    return 1/(3-w), (-4*u+p*p*v+(p-2)**2*u*v)/den**2

def amp(p,cross):
    a=p/(2*cross**(p-2)-p)
    assert a>0
    return a

from math import log,exp,asinh
def peak(p,a):
 return bisect(lambda x:shape(p,a,x)[1],1.001,20)
def pressure(p,a,x=2.56):
 return 1+(2*a*(x*x-1)-4*(1+a)*(1-x**(4-p))/(p-4))/(x**4-1)
for p in [6,7,8,10,12,16]:
 # solve 4u = p^2 v +(p-2)^2 u v. Smallest positive root.
 def q(a):return shape(p,a,2)[1]
 a=bisect(q,0,3.) if p>6 else 3.
 print("two-colour",p,a,peak(p,a),shape(p,a,2.)[0],pressure(p,a),.84/pressure(p,a))
for xc,xp,h in ((1.286,1.52,.55),(1.292,1.56,.57)):
 p=bisect(lambda p:shape(p,amp(p,xc),xp)[1],8,40)
 a=amp(p,xc)
 # pressure gap contribution is a/2*x^2. omega=1, unit DOS in reduced units.
 gap=sqrt((1+a/2)**2-1)
 coupling=1/asinh(1/gap)
 assert abs(sqrt(1+gap**2)-1-a/2)<1.e-12
 print("from isospin",p,a,"gap, coupling",gap,coupling,"predicted vs measured peak",shape(p,a,xp)[0],h)
 print("transferred peak position and pressure ratio",peak(p,a),pressure(p,a))
for Nc in (2,3):
 print("one-loop log scale threshold",Nc,8*3.141592653589793**2/(((11*Nc-4)/3)*.5**2))
