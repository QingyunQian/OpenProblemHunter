from math import exp,log,sqrt
import numpy as np
from scipy.linalg import expm
q,r,e,d,l=.5,.15,.8,.0001,.9
t=1-r
z=1-2*l
a=.5*log((1+q)/(1-q))
for n in (0,.03,.04,.05,.10,.15):
    h=[(n+.5)*exp(i*2*a)-.5 for i in (1,-1)]
    G=lambda x:1/sqrt((1+h[0]*(1-x))*(1+h[1]*(1-x)))
    grad=lambda x:G(x)*sum(hh/(1+hh*(1-x)) for hh in h)/2
    P=1-(1-d)*G(1-r*e)
    F=t*(grad(r)-(1-d)*grad(r*(1-e)))/P
    y=t*z+r
    W=(G(y)-(1-d)*G(y-r*e))/P
    limit=1-G(y)/G(y-r*e)
    print(n,"herald, fidelity, parity, dark threshold",P,F,W,limit)
    # Independent Fock-space approximation including input odd numbers
    N=120
    b=np.diag(np.sqrt(np.arange(1,N)),1)
    U=expm(a*(b@b-b.T@b.T)/2)
    k=np.arange(N)
    weights=U**2@((n/(1+n))**k/(1+n))
    poly=lambda x:weights@(x**k)
    der=lambda x:weights@(k*x**np.maximum(k-1,0))
    assert max(abs(poly(y)-G(y)),abs(der(r)-grad(r)),abs(poly(1-r*e)-G(1-r*e)),abs(poly(y-r*e)-G(y-r*e)),abs(der(r*(1-e))-grad(r*(1-e))))<1.e-10
