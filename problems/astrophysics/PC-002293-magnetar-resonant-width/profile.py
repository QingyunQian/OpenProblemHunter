from math import exp,log,expm1,sqrt,sinh,cosh
from scipy.optimize import brentq
from scipy.special import zeta
def phi(x):return x/(-expm1(-x))
def curv(x):return phi(x)*(1-x/expm1(x))
def depth(x,h):return .5*log(expm1(x*exp(h))*expm1(x*exp(-h)))-log(expm1(x))
def cv(a):
    m=(a+1)*zeta(a+2)/zeta(a+1)
    return m,sqrt((a+1)*(a+2)*zeta(a+3)/zeta(a+1)-m*m)/m
h=.1
for E,T,width in [(13.2,3.8,1.3),(12.9,3.6,1.6),(13.5,4.,1.)]:
    x=E/T
    a=phi(x)
    K=(E/width)**2
    D=K*((exp(h)-1)**2+(exp(-h)-1)**2)/4
    print("E,T,sigma",E,T,width,"peak p",3*a-2,"K model & Gaussian",curv(x),K)
    print("depth model & Gaussian",depth(x,h),D,"max radial log sd",1/sqrt(9*(K-curv(x))))
    # Finite difference in log energy
    assert abs(2*depth(x,1e-4)/1e-8-curv(x))<1.e-6
    y=brentq(lambda t:cv(t)[0]-x,.1,50)
    print("mean match a, std(keV)",y,E*cv(y)[1])
    print("maximum temperature from depth necessary bound",E*(cosh(h)-1)/D)
