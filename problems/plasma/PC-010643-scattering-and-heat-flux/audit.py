"""Exact focused electron transport. SI, with energies quoted in eV."""
from math import exp,tanh,sqrt,log
from scipy.integrate import quad
from scipy.constants import electron_mass as m, elementary_charge as e
from scipy.special import beta
from itertools import product
R=5*6.957e8
Q=.035

def angular(A):
    L=1/tanh(A)-1/A
    return L,1-2*L/A

def check(x,u,A,W0,E,p,q):
    W=W0*x**(-p)
    v=sqrt(2*e*(W+E)/m)
    L,K=angular(A)
    n0=1-u/(L*sqrt(2*e*(W0+E)/m))
    nd=n0*x**(-2)
    J=u*x**(-2)
    nb=J/(v*L)
    U=J/(nd+nb)
    T=W/(2/p+1)
    z=quad(lambda mu:exp(A*(mu-1)),-1,1,epsabs=1.e-14)[0]
    def kern(mu):
        return .5*m*nb*(v*v+U*U-2*U*v*mu)*(v*mu-U)*exp(A*(mu-1))/z
    beam=quad(kern,-1,1,epsabs=1.e-36,epsrel=1.e-11)[0]
    # Isotropic bound core: independently integrate over squared speed.
    s=2/p-1.5
    def core_integrand(y):
        return -U*nd*(.5*m*U**2+5/3*e*W*y)*y**.5*(1-y)**s/beta(1.5,s+1)
    core=quad(core_integrand,0,1,epsabs=1.e-32,epsrel=1.e-10)[0]
    assert abs((beam+core)/q-1)<2.e-9
    assert abs(nd*U-nb*(v*L-U)) < J*1.e-12
    # Kinetic residual evaluated by differences, at fixed energy.
    r=R*x
    def f(y,mu):
        return y**(-2)/(E+W0*y**(-p))*exp(A*(mu-1))
    B=v/r*(1-p*W/(2*(W+E)))
    assert B>0
    D=B/A
    h=1.e-5
    for mu in [-.8,-.1,.2,.8]:
        def g(t):return A*(1-t*t)*f(x,t)
        lhs=v*mu*(f(x*(1+h),mu)-f(x*(1-h),mu))/(2*h*r)+B*g(mu)
        rhs=D*(g(mu+h)-g(mu-h))/(2*h)
        assert abs(lhs-rhs) < 1.e-6*B*f(x,mu)
    return D

def transport(x,u,A,W0=250.,E=470.,p=.5,test=False):
    W=W0*x**(-p)
    v=sqrt(2*e*(E+W)/m)
    L,K=angular(A)
    n0=1-u/(L*sqrt(2*e*(W0+E)/m))
    assert n0>0
    nd=n0*x**(-2)
    J=u*x**(-2)
    nb=J/(v*L)
    U=J/(nd+nb)
    T=W/(2/p+1)
    qb=.5*m*nb*((v*v+3*U*U)*v*L-U*(v*v*(1+2*K)+U*U))
    qc=-.5*m*nd*U*(U*U+5*e*T/m)
    q=qb+qc
    assert q>0
    if test: check(x,u,A,W0,E,p,q)
    return q,U,nb/(nd+nb)

def normalized(x,u,A,W0=250.,E=470.,p=.5,test=False):
    g=transport(1,u,A,W0,E,p,test)[0]
    return transport(x,u,A,W0,E,p,test)[0]/g


for E in [50.,100.,250.,470.]:
 for A in [.5,.75,1.,2.,3.,12.]:
    H=normalized(7,6.e5,A,250.,E,.5)
    print("E A H shell fractions",E,A,H,*[transport(x,6.e5,A,250.,E,.5)[2] for x in (1.,7.)])
