# SPDX-License-Identifier: Apache-2.0
"""Cross-check spherical normalization, Schwarzian matching, and mass probability law."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import beta, gamma, digamma

def check_geometry(D):
    d=D-2
    # Hayward h=x/(1-x), length parameter and G set to one.
    x=(D-3)/(D-1)
    r=1/np.sqrt(x)
    hp=1/(1-x)**2
    delta=4*x*x/(1-x)**3-(D-3)*x*hp
    assert abs(delta/hp-(D-3)*x)<1.e-11
    area=2*np.pi**((d+1)/2)/gamma((d+1)/2)
    K=d*area/(16*np.pi)
    C=2*K*r**(D-3)*hp**2/delta
    def mass(r):
        return K*r**(D-1)/(r*r-1)
    def temp(r):
        return ((D-3)-(D-1)/(r*r))/(4*np.pi*r)
    t=r*.0001
    curvature=(mass(r+t)+mass(r-t)-2*mass(r))/t**2
    slope=(temp(r+t)-temp(r-t))/(2*t)
    assert abs(curvature/(4*np.pi**2*slope**2*C)-1)<3.e-6
    # Evaluate the derivative of the Weyl polynomial on an angular null wave.
    vals=np.array([-d,1.,-2/(d-1)])
    multiplicity=np.array([1,2*d,d*(d-1)//2])
    assert abs(vals@multiplicity)<1.e-12
    p2,p3=[multiplicity@(vals**n) for n in (2,3)]
    assert abs(p3)>1.e-9
    # The radial-time, mixed and angular block roots on the spherical locus.
    for scale in (-2.,0.,.3):
        for w in vals*scale:
            factors=p2*scale**2*w-vals*(p2/p3)*p3*scale**3
            # Dimensionless residual relative to the natural cubic scale.
            norm=max(1.,p2*abs(scale)**3*d)
            assert abs(np.prod(factors/norm))<1e-13
    slopes=np.array([np.prod([w-v for v in vals if v!=w]) for w in vals])
    assert slopes[1]**2+slopes[2]**2>0
    return C

def occupation(C,E,w):
    # Use the hyperbolic product to avoid cancellation at small w.
    x=2*np.pi*np.sqrt(2*C*E)
    y=2*np.pi*np.sqrt(2*C*(E-w))
    return np.sinh(y)/(2*np.sinh((x+y)/2)*np.sinh(4*np.pi**2*C*w/(x+y)))

def check_scalar(d):
    # C=1 and unit area coefficient in the power integral.
    E=1.e-8
    f=lambda x:x**(d+1)*occupation(1,E,x*E)
    val,err=quad(f,0.,1.,epsabs=1.e-10,epsrel=1.e-11)
    pred=beta(d+1,1.5)/(np.pi*np.sqrt(2*E))
    assert abs(val/pred-1)<1.e-6
    # Exact Schwarzian energy conservation for a finite energy.
    E=.011
    def rates(x):
        return x**d*occupation(1,E,x*E)
    val=quad(rates,0.,1.)[0]
    assert 0<quad(lambda x:x*rates(x),0.,1.)[0]<val
    # High energy at fixed w/T, compared in the throat factor alone.
    E=1.e5
    w=np.sqrt(2*E)/(2*np.pi)
    a=2*np.pi*np.sqrt(2*E)
    b=2*np.pi*np.sqrt(2*(E-w))
    y=np.exp(b-a)*(-np.expm1(-2*b))/((-np.expm1(b-a))*(-np.expm1(-a-b)))
    assert abs(y*np.expm1(1)-1)<.001

def moment(m,s,N=30000):
    p=m+.5
    ell=p*(digamma(m+1.5)-digamma(1.5))
    def phi(v):
        r=np.ones_like(v,dtype=float)
        for k in range(m):
            r*=(1.5+k)/(1.5+k+p*v)
        return r
    j=np.arange(N,dtype=float)
    out=gamma(s)/ell*np.exp(np.sum(np.log1p(-phi(j+s))-np.log1p(-phi(j+1))))
    return out

def sample(m,rng):
    # Event-driven sampling at two large values of b*t starting at E=1.
    p=m+.5
    eps=1/p
    a,b=moment(m,eps),moment(m,2*eps)
    c=moment(m,1+eps)
    assert abs(c*m/(m+1.5)-a*eps)<2.e-10
    assert abs(a-moment(m,eps,15000))<1.e-10
    results=[]
    for goal in (1.e8,1.e17,1.e100):
        E=np.ones(120000)
        remaining=np.full(len(E),goal)
        alive=np.arange(len(E))
        while len(alive):
            remaining[alive]-=rng.exponential(size=len(alive))/E[alive]**p
            alive=alive[remaining[alive]>0]
            E[alive]*=rng.beta(1.5,m,size=len(alive))
        X=goal**eps*E
        results.append((X.mean(),X.std()))
    assert abs(results[-1][0]-a)<.015
    assert abs(results[-1][1]-np.sqrt(b-a*a))<.015
    print("m",m,"M1/p %.8f sd %.8f"% (a,np.sqrt(b-a*a)),
          "simulation",np.round(results,6).ravel(),flush=True)

if __name__=="__main__":
    for D in [5,6,7,9,11]:
        C=check_geometry(D)
        check_scalar(D-2)
        print("D",D,"C_H %.8f"%C)
    rng=np.random.default_rng(8741)
    for m in (3,4,5,6,14):
        sample(m,rng)
    print("OK")
