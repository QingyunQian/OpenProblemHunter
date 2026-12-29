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

print("LO crossing",3**.25)
# Brandt et al., Eq. (4.8). Chemical potentials divided by m_pi/2.
for xc,xp,h in ((2*.643,2*.76,.55),(2*.646,2*.78,.57)):
    assert xc<3**.25 and xp<2
    p=bisect(lambda p:shape(p,amp(p,xc),xp)[1],8,40)
    a=amp(p,xc)
    pred,slope=shape(p,a,xp)
    assert abs(shape(p,a,xc)[0]-1/3)<1e-12 and abs(slope)<1e-12
    print("isospin",xc,xp,h,"p=%.6f a=%.6f predicted_C=%.6f w_obs=%.6f"%
         (p,a,pred,3-1/h))
# QC2D. Iida and Itou, discussion of Fig. 3.
x=2*1.28
for a in (3.,):
    print("QC2D", "peak, slope",shape(6,a,2.))
    pressure=(x**4-1+2*a*(x*x-1)+2*(1+a)*(x**-2-1))/x**4
    print("endpoint P/P_SB at unit normalization %.6f, required normalization %.6f"%
          (pressure,.84/pressure))
    assert pressure>1
# Purely nonsinglet example. P/(A L^4) = x^4 + h*x^4/(1+x^2).
h=.04
def C(x):
    t=x*x
    return (1+h*(1+t/2)/(1+t)**2)/(3+h*(6+3*t+t*t)/(2*(1+t)**3))
for x in (.1,1,10):
    print("nonsinglet example x,C",x,C(x))
    assert 1/3<C(x)<1
print("PASS")
