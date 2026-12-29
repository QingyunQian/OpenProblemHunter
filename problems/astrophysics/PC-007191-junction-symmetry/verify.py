"""Toy neutral weak link and screened charged-current power. SI."""
from math import sinh,cosh,pi,sqrt,log
mu0=1.256637062e-6
c=299792458.
h=6.62607015e-34
hb=h/(2*pi)
q=1.602176634e-19
n=.08e45
gap=.2e6*q
ef=40.e6*q
xi=50.e-15
f=n*gap**2/ef
B=1.e8
R=1.e4
omega=10.
tau=1.e6*31557600.
v=R/(4*tau)
d=sqrt(h/(2*q*B))
w=2*pi*v/d
k=2*pi/d
sigma=1.e14
london=60.e-15
Jref=n*v
Ddot=omega/(2*tau)
creep=1.e36*.01*Ddot
ohm=4*pi*R**2*1000*(B/(mu0*1000))**2/sigma
print("flux spacing, speed, frequency, current demand",d,v,w,Jref)
print("creep Ohmic input-spin powers (W)",creep,ohm,1.e38*omega*Ddot)
def I(x):
    return (x*cosh(x)**2-1.5*cosh(x)*sinh(x)+.5*x)/(4*sinh(x)**4)
def jc(x):
    return 4*.01*f*xi*I(x)/hb
def watts(x,lock,drag):
    K=k*k+lock/london**2
    J=q*drag*jc(x)
    return 4*pi*R**2*(xi*x)*sigma/2*(mu0*w*J)**2/((K-w*w/c**2)**2+(mu0*sigma*w)**2)
for x in [.25,1.,3.,8.,16.,20.,24.]:
    N=5000
    test=sum((sinh(x*(j+.5)/N)*sinh(x*(1-(j+.5)/N))/sinh(x)**2)**2 for j in range(N))*x/N
    assert abs(test/I(x)-1)<1.e-8
    assert watts(x,1,0)==0.
    print("D overlap, critical speed, demand ratio, London W, no London W",x,I(x),jc(x)/n,jc(x)/Jref,watts(x,1,.03),watts(x,0,.03))
l,r=1.,50.
for _ in range(70):
    z=(l+r)/2
    if jc(z)>Jref:l=z
    else:r=z
print("D critical",l,r)
print("proposed radiative reference erg/s",2.e28*(1.e6/1.e5)**-2*(B/1.e9)**1.5)
# Exact mixed-field upper envelope, all positive conductivities and widths.
def maximum(lock):
    DD=.5*log(30.)
    A=k*k+lock/london**2-w*w/c**2
    j0=q*.03*4*.01*f*xi/hb
    upper=4*pi*R**2*xi*mu0*w*j0**2/(4*A)*DD**3/900
    print('London, conducting optimum S/m, global W bound, vs creep and fixed Ohmic',lock,A/(mu0*w),upper,upper/creep,upper/ohm)
    for i in range(1,501):
        D=i*.05
        assert D*I(D)**2<DD**3/900
        assert watts(D,lock,.03)<upper
        peak=pi*R**2*xi*D*mu0*w*(j0*I(D))**2/A
        assert peak<upper
        if i==20: print('D=1 sigma-optimized leading-order W',peak)
maximum(1)
maximum(0)
# Exact current brackets relative to the fiducial demand.
from math import exp
lower16=(1.-4*.01*16)*jc(16.)/Jref
upper20=4*.01*f*xi/hb*20*exp(-40)/Jref
assert lower16>2.5 and upper20<.0034
print('D=16 exact lower and D>=20 exact upper, demand units',lower16,upper20)
for D in [.25,1.,3.,8.,16.,20.]:
    scale=.01*(D*cosh(D)/sinh(D)-1)
    assert 0<scale<.01*D
    assert I(D)<=min(D/30,D*exp(-2*D))

def bound(g,eps,depth):
    K=k*k+(depth*1e-15)**-2-w*w/c**2
    return pi*R**2*xi*mu0*w*(q*eps*4*g*f*xi/hb)**2*(log(30.)/2)**3/(900*K)
for g,eps,L in [(.01,.03,60),(.01,.15,228),(.1,.15,228),(1,1,60)]:
    val=bound(g,eps,L)
    print('g eps depth W creep ratio critical g',g,eps,L,val,val/creep,g*sqrt(creep/val))
    assert abs(bound(2*g,eps,L)/val-4)<1e-9
