from math import log,expm1
from scipy.optimize import brentq
def integral(a,b,p):
    s=p-.5
    return a**s*expm1(s*log(b/a))/s if s else log(b/a)
def norm(a,b,p):
    return integral(a,b,p)/integral(a,b,0)
a,b=.88,2.05
c,d=1.,3.9
for x,y in [(6.5,1.9),(5.2,2.9),(7.8,.9)]:
    p=brentq(lambda s:norm(c,d,s)/norm(a,b,s)-x/y,0,12)
    A=x*norm(a,b,p)
    z=integral(b,d,0)/(integral(c,d,0)/y-integral(a,b,0)/x)
    print('inputs',x,y,'max tail harmonic mean',z,'least decline',p,'amplitude',A,'at 3.9',A/d**p)
    assert abs(A/norm(c,d,p)-y)<1e-8

for s in (.5,1,1.5,2,2.5,3):
    print("p",s,"max ratio",norm(c,d,s)/norm(a,b,s))
from math import sqrt, atan2, pi, sin
from scipy.integrate import quad
# Swann et al., arXiv 2105.06749, App. B, Table V, Ar column
def cross(E,L):
    k=sqrt(4*E/27.211386)
    phase=[atan2(k,-.506+.772*k*k),
           -2.16*k**3/(1+.439*k**2+.94*k**4),
           (3.46*k**4-5.78*k**5)/(1+11.7*k**6),0]
    return 4*pi*(.5291772109/k)**2*sum(i*sin(phase[i]-phase[i-1])**2 for i in range(1,L+1))
for L in [2,3]:
    for u,v in [(a,b),(c,d),(b,d)]:
        t=quad(lambda x:x**(-1.5)/cross(x,L),u,v,epsabs=1e-12)[0]
        alt=quad(lambda y:2/cross(y**(-2),L),v**(-.5),u**(-.5))[0]
        assert abs(t-alt)<1e-10
        print("channels",L,"E",u,v,"harmonic mean",integral(u,v,0)/t)
    print('points',[(e,cross(e,L)) for e in [0.01,.3,.88,1.,2.05,3.9]])
