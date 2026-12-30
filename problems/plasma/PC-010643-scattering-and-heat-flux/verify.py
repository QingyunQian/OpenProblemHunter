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

for u,A in product([3e5,6e5],[3.,12.]):
    g=transport(1,u,A,test=True)[0]
    print("U0, A, initial density (cm^-3)",u,A,round(Q/g/1.e6,4))
    print("R/Rsun, U (km/s), beam fraction, q (W/m^2), index from base")
    for x in [1,3,5,7,10,14]:
        q,U,f=transport(x,u,A,test=True)
        print(x*5,round(U/1.e3,4),round(f,6),format(q*Q/g,'.8g'),
              round(-log(q/g)/log(x),6) if x>1 else '-')
print("R/Rsun, actual fast/slow, weak/strong at 300, weak/strong at 600, fast/slow at strong")
for x in [3,5,7,10,14]:
    a,b,c,d=[normalized(x,u,A) for u,A in product([3e5,6e5],[3.,12.])]
    print(x*5,*[round(v,7) for v in (d/a,b/a,d/c,c/a)])
    assert abs(d/a-d/c*c/a)<1.e-14
for W,E,p in product([100.,250.,400.],[250.,470.,900.],[.35,.5,.75]):
    a,b,c,d=[normalized(7,u,A,W,E,p,True) for u,A in product([3e5,6e5],[3.,12.])]
    print("W0 E p actual scatter300 scatter600",W,E,p,*[round(v,7) for v in (d/a,b/a,d/c)])

# Boundary-value check. Identical outward angular SHAPE at the inner
# boundary and no incident beam at the outer boundary. Only the net
# injections are rescaled to match the specified U0 and heat flux.
import numpy as np
from scipy.sparse import diags,eye,kron
from scipy.sparse.linalg import spsolve
def bvp(n,A,B0=5.,edge=20.):
    nr=6*n
    def ss(x):
        return log(x)+.5*log((470+250/sqrt(x))/720)
    d=2/n
    h=ss(edge)/nr
    mu=np.linspace(-1+d/2,1-d/2,n)
    # Angular face flux to the right. Fits exp(A mu) exactly.
    fac=(1-(mu[:-1]+d/2)**2)/(d*np.expm1(A*d))
    l=np.exp(A*d)*fac
    r=fac
    diag=np.r_[l,0.]+np.r_[0.,r]
    angular_op=diags([-l,diag,-r],[-1,0,1])
    I=eye(nr)
    rp=I-diags(np.ones(nr-1),-1)
    rm=I-diags(np.ones(nr-1),1)
    M=(kron(I,angular_op)+kron(rp,diags(np.maximum(mu,0)/h))
       +kron(rm,diags(np.maximum(-mu,0)/h))).tocsc()
    v=np.where(mu>0,np.exp(B0*(mu-1)),0.)
    src=np.zeros((nr,n))
    src[0]=mu*v/h
    g=spsolve(M,src.ravel(),use_umfpack=False).reshape(nr,n)
    assert g.min()>-1.e-10
    faces=np.where(mu>0,np.vstack((v,g)),np.vstack((g,np.zeros(n))))
    J=faces@mu
    assert np.ptp(J)<1.e-8*J.mean()
    def moments(x):
        w=ss(x)/h
        i=int(w)
        y=faces[i]+(w-i)*(faces[i+1]-faces[i])
        y/=sum(y)
        return y@mu,y@(mu**2)
    def flux(x,u):
        L0,_=moments(1)
        L,K=moments(x)
        W=250/sqrt(x)
        V=sqrt(2*e*(470+W)/m)
        core=(1-u/(L0*sqrt(2*e*720/m)))/x**2
        b=u/(x**2*L*V)
        U=u/(x*x*(core+b))
        q=.5*m*b*((V*V+3*U*U)*V*L-U*(V*V*(1+2*K)+U*U))-.5*m*core*U*(U*U+e*W/m)
        assert min(q,core)>0
        return q
    return np.array([[flux(x,u)/flux(1,u) for x in (3,7,14)] for u in (3.e5,6.e5)])
print("Mixed inflow BVP. Nmu, outward concentration, outer x, weak/strong at 300,600, actual fast/slow. Columns at 15,35,70 Rsun")
for n,B,Rx in [(24,5,20),(48,5,20),(96,5,20),(48,2,20),(96,2,20),(48,12,20),(96,12,20),(48,5,40)]:
    c=bvp(n,3,B,Rx)
    d=bvp(n,12,B,Rx)
    print(n,B,Rx,np.round(np.vstack((d/c,d[1]/c[0])),7))
print("PASS")

for u in [3.e5,6.e5]:
    for A in [3.,12.,40.,100.]:
        q,U,f=transport(7,u,A)
        approx=e*u/49*(470+125/sqrt(7))
        print('u,A,relative correction',u,A,q/approx-1)

for u in [300000.,600000.]:
    for A in [3.,12.,40.,100.]:
        for x in [1.,7.]:
            q,U,f=transport(x,u,A)
            W=250/sqrt(x)
            K=angular(A)[1]
            assert abs(q*x*x/(e*u)-(470+W/2+m*U*U/e-f*((470+W)*(1+2*K)-W/2)))<1.e-9
        print('normalized correction',u,A,normalized(7,u,A)*49*595/(470+125/sqrt(7))-1)
