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
    import numpy as np
    from pathlib import Path
    def response(key):
        knots,vals=np.loadtxt(Path('PBHbounds')/(key+'.txt')).T
        assert np.all(np.diff(knots)>0) and min(vals)>0
        knots=knots*1.98847e33
        # Per unit log present mass
        def integrand(y):
            r=exp(y)
            x=X(r)
            return (r/M0)*density(x)*(r**3/(r**3+star**3))/z
        terms=[]
        alternate=[]
        for r,t,fr,ft in zip(knots[:-1],knots[1:],vals[:-1],vals[1:]):
            # Integrate on each published interval. No tails.
            u,v=log(r),log(t)
            slope=log(ft/fr)/(v-u)
            h=min(v,log(M0*m(b)))
            terms.append(I(lambda y:integrand(y)*exp(-slope*(y-u))/fr,u,h))
            alternate.append(I(lambda x:F(x)/z*(M0*m(x)/r)**(-slope)/fr,X(r),min(b,X(t))))
        assert abs(sum(terms)-sum(alternate))<1e-10*max(1,sum(terms))
        return sum(terms)
    vi,spi,hsc=[response(key) for key in ['Voyager','INTEGRAL','HSC']]
    tail=I(F,X(1e22),b)/z
    mode=minimize_scalar(lambda x:-F(x)*(-expm1(-3*(x-x0))),bounds=(x0,b),method='bounded').x
    assert 1.e17<=M0*m(mode)<=1.e22
    print('curve',*(format(v,'.7g') for v in (T,s,q,g,M0*m(mode),tail,vi,spi,hsc,1/max(1,vi,spi,hsc))))
def A(d):return exp(1)/2*(1-sqrt(1-1.5*d))
for th in [.45,.55]:
    print('amplitude',th,A(th),A(th+.01),quad(lambda u:A(th+.01*u)**2,0,1)[0])
print('T s q gamma mode tail22 Voyager INTEGRAL HSC fmax')
for T in [3.e17,1.e19,5.e21]:
    for s in [.4,1.4,2.1]:
        case(T,s,0.)
for q in [-.35,1.]:
    case(3.e17,1.4,q)
for g in [.33,.39]:
    case(3.e17,1.4,0.,g)
print("widths ln k",*[sqrt(s*s+pi*pi/2-4)/2 for s in [.4,1.4,2.1]])
