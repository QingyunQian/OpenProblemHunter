# SPDX-License-Identifier: Apache-2.0
"""A matched second-moment prediction. No fitted Student parameters."""
import math
import numpy as np
from scipy.integrate import quad

def lost_integrand(k):
    if k<=math.sqrt(2)-1:return k
    if k>=1+math.sqrt(2):return -4./(3*k)
    upper=.5/k
    z=(upper**3-(.5*k-1.)**3)/6.
    return 4.*(z-1./3)/k

def recoil(D):
    a,b=math.sqrt(2.)-1.,math.sqrt(2.)+1.
    return quad(lost_integrand,0.,D,points=[t for t in (a,b) if t<D],epsabs=2e-13)[0]

def direct_correction(D):
    # Angular integration against t~Uniform[-1,1], followed by s->K.
    a,b=math.sqrt(2.)-1.,math.sqrt(2.)+1.
    def integrand(z):
        k=math.exp(z)
        cutoff=min(1.,max(-1.,(.5-.5*k*k)/k))
        y=0. if cutoff<=-1. else .5*quad(lambda t:(t+.5*k)**2,-1.,cutoff)[0]
        return 4.*(y-1./3)
    e=min(.1,D)
    return .5*e*e+quad(integrand,math.log(e),math.log(D),
        points=[math.log(t) for t in (a,b) if e<t<D],epsabs=1e-12)[0]

def outer(B2):
    integral=quad(lambda q:(1+q*q)*math.atanh((1-q*q)/(4*B2)),0.,1.)[0]
    C=4*math.log(2.)/3.-16./9.-integral
    # Independently integrate the spatial finite part over q.
    def f(q):
        d=1.-q*q
        return (1.+q*q)*(.5*math.log(d)-math.atanh(d/(4*B2)))-.5*d
    assert abs(quad(f,0.,1.,epsabs=2e-12)[0]-C)<1e-10
    return C

def second(U,m,loss):
    B2=1+2/U**2
    ell=(.5+m)/U**2
    D=(2*m/U)/ell
    c0=outer(B2)
    A=4.*math.log(1./ell)/3.
    H=recoil(D)
    assert abs(direct_correction(D)-H)<1.e-11
    return ((A+c0+H)/B2/(1-loss),A/B2,c0/B2,H/B2)
if __name__=="__main__":
    for U,m in [(10.,1e-4),(25.,1e-4),(50.,.008)]:
        print(U,m,second(U,m,0.))
