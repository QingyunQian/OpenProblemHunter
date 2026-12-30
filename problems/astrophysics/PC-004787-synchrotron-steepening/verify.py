"""Slope, age, transport and polarization checks for PC-4787."""
from math import exp, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import beta, hyp1f1

# gamma_b=1, a=tau=1, dimensionless age u. The convolution
# uses age density u^d exp(-u) and the characteristic Jacobian.
def age(q,d,x,j):
    return (x**(-1-d-j)*beta(1+d+j,q-1)*
            hyp1f1(1+d+j,d+j+q,-1/x))

def n(q,d,x):
    return q+1+d-age(q,d,x,1)/age(q,d,x,0)

for q,d in [(1.5,0),(2,0),(2.2,0),(2.2,.45),(2.5,1)]:
    slopes=[]
    for x in np.geomspace(.01,1.e3,251):
        h=1.e-5
        slope=q-(np.log(age(q,d,x*exp(h),0))-np.log(age(q,d,x*exp(-h),0)))/(2*h)
        assert abs(slope-n(q,d,x))<1.e-7
        slopes.append(slope)
        if q>=2:
            assert q-1.e-8<=slope<=q+1+d+1.e-8
    print('q,d',q,d,'n range',np.round([min(slopes),max(slopes)],6),
          'high x*<u>',round(1.e3*age(q,d,1.e3,1)/age(q,d,1.e3,0),5),
          'limit',round((1+d)/(q+d),5))
    if q<2:
        assert min(slopes)<q-.01 and max(slopes)-min(slopes)>1
    for x in (.1,1,10):
        for j in (0,1):
            v=quad(lambda y:y**(d+j)*(1-y)**(q-2)*exp(-y/x),0,1,
                   epsabs=1.e-13,epsrel=1.e-10)[0]/x**(d+j+1)
            assert np.isclose(v,age(q,d,x,j),rtol=1.e-8,atol=1.e-12)

# Same target N, two strictly positive steady homogeneous realizations.
q,d=2.2,.45
for x in [.1,1.,10.,100.]:
    Z=age(q,d,x,0)
    c=(n(q,d,x)-2)*x
    h1=1.
    h2=20/Z-c
    assert h2>0
    print('x',x,'n',round(n(q,d,x),5),'normalized switch-off rates age,A,B',
          0,round(h1+c,5),round(h2+c,5))
# Exact bound on frequency-independent disorder hypothesis for n>=2.
for px,sx,po,so in [(10.,2.,4.,1.),(11.,2.,5.,1.)]:
    rho=13/9
    print('X/O, minimum ordering ratio, one-sided contrast in standard errors',
          round(px/po,4),round((px/po)/rho,4),
          round((px-rho*po)/sqrt(sx**2+rho**2*so**2),4))

from scipy.special import gammaincc
# At d=1 the pre-entry probability is exp(-u).
for x in (10.,100.,1.e4):
    q=2.2
    post=age(q,1,x,0)
    pre=age(q,0,x,0)
    both=quad(lambda y:(1-y)**(q-2)*gammaincc(2,y/x),0,1)[0]
    assert abs(x*(pre+post)-both)<1e-8
    print('x, scaled bright, scaled unresolved',x,x*post,both)
assert abs(both-1/(q-1))<1.e-7
