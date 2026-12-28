"""Independent scaling checks of the Maxwell estimates, no material fitting."""
import cmath
from math import pi,sqrt,exp,log,cosh,log10
from random import Random
rng=Random(4530)
def h(s,d):
    return 1/(1+d*(s**.5+s**1.5+s*s))
for _ in range(10000):
    s=10**rng.uniform(-8,8)*cmath.exp(1j*rng.uniform(-pi/2,pi/2))
    d=10**rng.uniform(-6,-1)
    assert (s*h(s,d)).real>0
    x=abs(s)
    assert abs((-1/h(-1j*x,d)).imag/(d*sqrt(x)*(1+x)/sqrt(2))-1)<3.e-12
# Uniform bound on summed distant annuli from the dyadic majorant,
# q=frequency times target radius, u=frequency times source radius.
def majorant(q,N):
    small=sum((2**(-j)+q*2**(-j))**2*exp(-q*2**(-j)) for j in range(1,N))
    large=sum(2**(-j)*(1+q*2**j)**2*exp(-q*2**j) for j in range(1,N))
    return small+large+(1+q*q)*exp(-q)
for N in (4,20,100,200):
    val=max(majorant(2**(k/4),N) for k in range(-120,400))
    print("annuli each side",N-1,"sampled majorant %.9g"%val)
    assert val<10
# One radial slice of the Born integral at beta*gamma=1.
# x K1(x) = integral_0^infty exp(-sqrt(x^2+y^2)) dy
def quadrature(n):
    vals=[0j]*4
    for i in range(n):
        x=24*((i+.5)/n)**2
        dx=48*(i+.5)/n**2
        amp=sum(exp(-sqrt(x*x+(28*(j+.5)/n)**2)) for j in range(n))*28/n
        for k,d in enumerate((0.,.01,.001,.0001)):
            vals[k]+=dx*amp**2*h(-1j*x,d)
    return vals
z=quadrature(1200)
print("K integral",z[0].real,"exact",3*pi**2/32)
assert abs(z[0].real-3*pi**2/32)<3.e-6
for d,v in zip((.01,.001,.0001),z[1:]):
    print("delta",d,"phase coefficient %.9g loss/delta %.9g"%(v.real,v.imag/d))
    assert v.real>.8 and 0<v.imag<2*d
print("inverse loss weight integral",sqrt(2)*pi)
