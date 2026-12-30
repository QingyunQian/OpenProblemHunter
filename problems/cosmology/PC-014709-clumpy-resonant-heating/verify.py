"""Li et al. 3D prescription, integrated on mass-carrying IGM trajectories."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from math import exp,log,sqrt,pi,erf,inf
from scipy.constants import astronomical_unit as AU, c, parsec, physical_constants
hbar=physical_constants['reduced Planck constant in eV s'][0]
H0=67400/(1.e6*parsec)
Om=.315
m2=9.e-14
ep=2.6e-12
def H(a):
    return H0*sqrt(Om/a**3+1-Om)
def omega(m):
    return m/hbar

# All densities expressed in units of the z=2 homogeneous baryon count.
# The per-baryon conversion cancels the common unknown unit.
def heat(m,xi,a,D):
    nb=D/(3*a)**3
    W=.5*nb                         # Te = 1 eV, one electron per baryon
    rho=5.e9*nb                     # 5 GeV of dark matter per baryon
    t=1/sqrt(omega(m)*H(a)*abs(xi))
    return 1.22*ep**(10/7)*rho**(5/7)*omega(m)*W**(2/7)*t/nb

def details(m,u,s0=.65,alpha=.5):
    a=exp(u)
    s=s0*(5*a)**alpha
    D=(m/m2)**2*(3*a)**3
    y=log(D)/s-s/2
    xi=1-alpha*s*(y+s)/3
    return a,s,D,y,xi

lo,hi=log(1/7),log(1/3)
def integrate(m,s0=.65,alpha=.5,v=1000.,L=0.,order=1.e-10):
    # L=0 omits the unestablished spatial veto. Positive L is illustrative only.\n    # u = log a. If v=0 both coherence gates are open.
    def comp(u):
        a,s,D,y,xi=details(m,u,s0,alpha)
        length=L*AU*5*a/D**(1/3)
        phase_x=omega(m)*length*v/c**2
        phase_t=(v/c)**2*sqrt(omega(m)/(H(a)*abs(xi))) if xi else inf
        return a,s,D,y,xi,phase_x,phase_t
    def kernel(u):
        a,s,D,y,xi,px,pt=comp(u)
        weight=exp(-y*y/2)/sqrt(2*pi)*3*abs(xi)/s
        return weight,weight*int(px<=1 and pt<=1),heat(m,xi,a,D) if xi else 0.
    # For all reported masses xi>0, and H*xi is decreasing.
    assert comp(hi)[4]>0.
    nodes=[]
    if comp(lo)[6]<1<comp(hi)[6]:
        nodes=[brentq(lambda u:comp(u)[6]-1,lo,hi)]
    def integrate_part(which):
        def f(u):
            w,e,q=kernel(u)
            return [w,e,e*q][which]
        return quad(f,lo,hi,epsabs=order,epsrel=order,points=nodes)[0]
    cross,coherent,q=map(integrate_part,range(3))
    cdf=lambda y:.5*(1+erf(y/sqrt(2)))
    assert abs(cross-(cdf(comp(hi)[3])-cdf(comp(lo)[3])))<1.e-8
    return cross,coherent,q,ep*q**(-.7)*1.e12 if q>0 else inf

print('Reference homogeneous heat at 2.6e-12 and limit in 1e-12')
for z in (2,4,6):
    a=1/(1+z)
    m=m2/(3*a)**1.5
    q=heat(m,1,a,1)
    print(z,round(m*1.e13,5),round(q,5),round(2.6*q**(-.7),5))
print('m/(1e-13 eV), crossing mass, coherent mass, heat(eV), limit(1e-12),')
print('limit with frozen lognormal, temporal-only accepted mass and limit at 2.5 km/s, hypothetical limit at 1 AU and 2.5 km/s')
for M in [.4,.6,.8,.9,1.,1.25,1.5,1.75,2.,2.5,3.,3.2,3.5,4.,5.,6.]:
    m=M*1.e-13
    a=integrate(m)
    b=integrate(m,alpha=0.)
    d=integrate(m,v=2500.)
    f=integrate(m,v=2500.,L=1.)
    assert np.allclose(a,integrate(m,order=1.e-7),rtol=1.e-7)
    assert np.allclose(heat(m,1,.2,1),heat(m,1,.2,6))
    print(' '.join('%.5g'%v for v in (M,*a,b[3],d[1],d[3],f[3])))
# Independent change-of-variable check on a branch with no coherence veto.
for m in [9.e-14,2.e-13,3.2e-13]:
    def yof(u):
        return details(m,u)[3]
    def calc(y):
        u=brentq(lambda u:yof(u)-y,lo,hi)
        a,s,D,_,xi=details(m,u)
        return exp(-y*y/2)/sqrt(2*pi)*heat(m,xi,a,D)
    q=quad(calc,yof(lo),yof(hi),epsabs=1.e-11,epsrel=1.e-11)[0]
    assert abs(q-integrate(m,v=0.)[2])<1.e-9
    print('Independent mass-label integration',m,round(q,7))
