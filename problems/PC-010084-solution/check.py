# SPDX-License-Identifier: Apache-2.0
"""Check the limiting kernel by two unrelated integral representations.
All integrations here are diagnostic, never used to infer positivity.
"""
from math import exp, expm1, log, pi
from scipy.integrate import quad
from scipy.special import exp1, roots_laguerre
from numpy import euler_gamma

def integral(f, lo, hi):
    return quad(f,lo,hi,epsabs=3.e-12,epsrel=1.e-11,limit=300)[0]

def Ein(y):
    if y < 1.e-5:
        return y-y*y/4+y**3/18
    return float(euler_gamma)+log(y)+exp1(y)

def kernel(a,u,v,r2):
    return (min(u,v)/max(u,v))**a * exp(-2*a*Ein(min(u,v)*r2/4))

def direct(a,m,M,u,v,r2):
    # Difference covariance at physical separation r/M.
    # Work in units of log(s/M^2).  Both endpoints below -60 are negligible.
    b=(m/M)**2
    c,d=sorted((log(u),log(v)))
    single=integral(lambda h: exp(-b*exp(-h)),c,d)
    common=integral(lambda h: exp(-b*exp(-h))*(-expm1(-r2*exp(h)/4)),-60,c)
    return exp(-a*(single+2*common))

def mixture(a,u,v,r2):
    # Compound Poisson truncation and its generating function.
    rate=2*a*log(1.e9)
    z=integral(lambda x: exp(-min(u,v)*r2*exp(x)/4), -log(1.e9),0)
    prob=exp(-rate)
    total=prob
    for i in range(1,150):
        prob*=2*a*z/i
        total+=prob
    return total*(min(u,v)/max(u,v))**a

def heat(a,u,v,n):
    # Polar integration around 0 of heat-smoothed neutral kernel at distances 0,1,2.
    from scipy.special import i0e
    t=1/u+1/v
    x,w=roots_laguerre(n)
    def h(d):
        return sum(weight*exp(-d*d/(4*t)+d*(s/t)**.5)*i0e(d*(s/t)**.5)
                   *kernel(a,u,v,4*t*s) for s,weight in zip(x,w))
    return 6*h(0)-8*h(1)+2*h(2)

for a in (.1,.5,.63,.749):
    err1=err2=0.
    for u,v in [(.2,.8),(1.,1.),(3.,1.6),(7.,9.)]:
        for r2 in (0.,.1,1.,2.5,8.):
            exact=kernel(a,u,v,r2)
            err1=max(err1,abs(exact-direct(a,1.3,1.e6,u,v,r2)))
            err2=max(err2,abs(exact-mixture(a,u,v,r2)))
    assert err1<1.e-8 and err2<1.e-7
    q=heat(a,3.,1.6,256)
    assert q>0. and abs(q-heat(a,3.,1.6,128))<1.e-8
    print("beta^2/pi=%g  covariance error <1e-8  mixture error <1e-7  D*D=%.8f"%(8*a,q))
print("checks passed")
