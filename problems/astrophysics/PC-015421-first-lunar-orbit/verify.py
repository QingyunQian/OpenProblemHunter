"""Earth-Moon early inverse calculation. SI units. No data files."""
from math import pi,sqrt,exp
from itertools import product
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq

G,M,m,R=6.67430e-11,5.9722e24,7.342e22,6.371e6
mu=M*m/(M+m)
year=365.25*86400.
Myr=1.e6*year
L0=3.45e34
C0=.331
A=mu*sqrt(G*(M+m)*R)
K=3*G*m*m/R
def n(x): return sqrt(G*(M+m)/R**3)/x**1.5
def H(x): return A*sqrt(x)
def Hp(x): return A/(2*sqrt(x))
def U(x): return -G*M*m/(2*R*x)
def omega(x,L=L0,c=C0): return (L-H(x))/(c*M*R**2)
def energy(x,L=L0,c=C0): return U(x)+.5*c*M*R**2*omega(x,L,c)**2
def clock(x,L=L0,c=C0): return Hp(x)*x**6/(K*(omega(x,L,c)-n(x)))
def integral(f,a,b):
    return quad(f,a,b,epsabs=0,epsrel=2.e-11)[0]

def damping(x,L=L0,c=C0):
    w=omega(x,L,c)
    return Hp(x)/(w-n(x))*(w/(2*H(x))-(w/2-n(x))/(L-H(x)))

def evection(L,c,kf):
    def f(x):
        j=kf*omega(x,L,c)**2*R**3/(3*G*M)
        return 1.5*j*n(x)/x**2 - 2*pi/year
    return brentq(f,2.9,10.)

for x in (2.9,3.,5.,10.,12.,16.):
    print("x, spin h, orbit h, orbital momentum/1e34",
          x,round(2*pi/(3600*omega(x)),5),round(2*pi/(3600*n(x)),5),round(H(x)/1.e34,6))
    assert omega(x)>n(x)

def interval(a,b,L=L0,c=C0):
    return integral(lambda x:clock(x,L,c),a,b)
for f in (12.,13.,16.):
    print("record",f)
    for x in (3.,10.):
        action=interval(x,f)
        # A common illustrative elapsed age to the record.
        lag=action/(50*Myr)
        heat=energy(x)-energy(f)
        test=integral(lambda r: (omega(r)-n(r))*Hp(r),x,f)
        assert abs(heat/test-1)<1.e-12
        # Integrate outward in units of 50 Myr. Independent of quadrature.
        end=solve_ivp(lambda s,y: [50*Myr*lag/clock(y[0])],(0.,1.),[x],
                      rtol=1.e-10,atol=1.e-11,method="DOP853")
        assert end.success and abs(end.y[0,-1]-f)<1.e-7
        print("x, Myr at .1s, effective lag s at 50 Myr, heat/1e30, i_f/i0",
              x,*[round(z,7) for z in (action/(.1*Myr),lag,heat/1.e30,
                                         exp(-integral(damping,x,f)))])
    print("fractional difference rel 3", round(interval(3,10)/interval(3,f),7))
    print("relative symmetric error threshold",round(interval(3,10)/(interval(3,f)+interval(10,f)),7))

print("3->10 extra heat/1e30",round((energy(3)-energy(10))/1e30,6),
      "equivalent 50 Myr flux",round((energy(3)-energy(10))/(4*pi*R**2*50*Myr),5))
print("resonance nominal",round(evection(L0,C0,.94),6))
for L,c,kf in product([3.2e34,3.7e34],[.31,.38],[.8,1.1]):
    assert omega(2.9,L,c)>n(2.9)
    print("L/1e34,c,kf,resonance,heat/1e30,i10/i3",L/1.e34,c,kf,
          round(evection(L,c,kf),4),round((energy(3,L,c)-energy(10,L,c))/1e30,5),
          round(exp(-integral(lambda y: damping(y,L,c),3.,10.)),5))
for x in (3,10):
    lo=energy(x,3.2e34,.38)-energy(12,3.2e34,.38)
    hi=energy(x,3.7e34,.31)-energy(16,3.7e34,.31)
    print("x0, record-heat bounds / 1e30 J",x,round(lo/1e30,6),round(hi/1e30,6))
    if x==3: nearmin=lo
    else: print("separation /1e30 J",round((nearmin-hi)/1e30,6))
print("pressure support q, circularization x")
for q in (0.,1.,2.,2.5,2.8,3.):
    print(q,round(10*(1-q*.5**2),4))
print("PASS")
