from math import pi,sin,cos
from scipy.integrate import quad
from scipy.special import sici
for x in (.5,.1,.02,.005,.001):
    # u=x z. Twice the positive-half integral, with tail integrated analytically.
    a=2*quad(lambda u:-2*(sin(u/2)/u)**2,x,40,epsabs=1e-13,epsrel=1e-13)[0]
    a+=2*((cos(40)-1)/40-(pi/2-sici(40)[0]))
    b=2*((cos(x)-1)/x-(pi/2-sici(x)[0]))
    assert abs(a-b)<1e-10 and abs(a+pi)<=x+1.e-11
    fixed=2*quad(lambda t:-2*sin(x*t/2)**2/(x*t*t),1,10)[0]
    assert abs(fixed)<=9*x+1.e-11
    print(x,a,fixed)
