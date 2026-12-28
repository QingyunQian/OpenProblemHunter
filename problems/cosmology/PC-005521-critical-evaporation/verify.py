"""Natural logarithms, grams. scipy and numpy. Conditional model."""
from math import exp, expm1, log, sqrt, pi, sinh
from scipy.special import ndtr,log_ndtr
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from functools import lru_cache

star=5e14
def case(T,s,q,g=.36):
    k=(q+1)/g
    M0=T*exp(-s*s+1/(1+k))
    b=16.
    norm=ndtr(b/s)-ndtr(-b/s)
    def density(x):
        if x>=b:return 0.
        a=(max(x,-b)+k*s*s)/s
        c=(b+k*s*s)/s
        return k*exp(k*x+.5*(k*s)**2+log_ndtr(-a))*(-expm1(log_ndtr(-c)-log_ndtr(-a)))/norm
    def I(f,a,d):
        if d<=a:return 0.
        return quad(f,a,d,epsabs=1.e-16,epsrel=2.e-10,limit=160)[0]
    x0=log(star/M0)
    def m(x):return exp(x)*(-expm1(-3*(x-x0)))**(1/3) if x>x0 else 0.
    def F(x):return density(x)*m(x)
    def X(y):return log((y**3+star**3)**(1/3)/M0)
    assert abs(I(density,-b-45/k,-b)+I(density,-b,b)-1)<2.e-9
    mean=exp(s*s/2)*k/(k+1)*(ndtr(b/s-s)-ndtr(-b/s-s))/norm
    assert abs(I(lambda x:exp(x)*density(x),-b-45/k,b)-mean)<1.e-8*mean
    z=I(F,x0,b)
    def evap(e):
        return I(lambda x:density(x)*exp(x-(3+e)*(x-x0)),x0,b)/(z*2.e-8)
    h=I(F,X(1.e23),X(1.e26))/z
    j=I(F,X(1.e24),X(1.e26))/z
    lo=I(F,x0,X(1.e17))/z
    mode=minimize_scalar(lambda x:-F(x)*(-expm1(-3*(x-x0))),bounds=(x0,b),method='bounded').x
    Ev=evap(.2)
    lens=h/.05
    assert 1.e17<=M0*m(mode)<=1.e22
    print(" ".join("%.6g"%v for v in (T,s,q,g,M0,M0*m(mode),M0*z,1-z/mean,lo,h,Ev,lens,1/max(Ev,lens),evap(.1),evap(.4),j/.05)))
print("target s q gamma M0 mode mean_surv lost low high E L fmax E1 E4 Lshift")
for T in [3.e17,1.e19,5.e21]:
    for s in [.4,1.4,2.1]:
        case(T,s,0.)
for q in [-.35,1.]:
    case(3.e17,1.4,q)
for g in [.33,.39]:
    case(3.e17,1.4,0.,g)
print("widths ln k",*[sqrt(s*s+pi*pi/2-4)/2 for s in [.4,1.4,2.1]])
