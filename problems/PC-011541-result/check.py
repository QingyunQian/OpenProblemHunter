def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt
w,t,y=[2*pi*x for x in (6.716,5.6,.095)]
def f(a):
    r=4*a-2*y
    return r*((2*a-r)**2+w*w)-2*a*t*t
lo,hi=.45,.46
check(f(lo)<0<f(hi))
for _ in range(48):
    a=(lo+hi)/2
    if f(a)>0:hi=a
    else:lo=a
r=4*a-2*y
z=sqrt(w*w+4*a*a-y*y-2*r*y)
for p in (-r,-y+1j*z,-y-1j*z):
    check(abs(p*((p+2*a)**2+w*w)+2*a*t*t)<1e-8)
from math import acos, sin, cos
charge=160.2176634
D=2*a
check(2*w*w-t*t-2*y*y/3>0)
check(abs(r/(2*pi)-.101241646)<1e-8 and abs(D-.914962615)<1e-8)
check(abs(2*(.480+y/(2*pi))-1.15)<1e-12)
print("D, population GHz, resonance GHz, energy rate",*[round(x,9) for x in (D,r/(2*pi),z/(2*pi),y)])
def count(h,l):
    return (sqrt(h)-sqrt(l))**2/(2*charge)
req=2*charge*D
bound=count(270,236)
check(293.18<req<293.19 and count(34,0)<.106106<D)
check(.00356884<bound<.00356886 and D-bound>.91139)
print("minimum contrast pA, mean and contrast envelope per ns",round(req,6),round(bound,10))
for j in range(1001):
    weight=j/1000
    low=270-34*weight
    high=low+34
    d=count(high,low)
    check(0<d<=bound+1e-14)
    check(abs(high*weight+low*(1-weight)-270)<1e-10)
    q=sqrt(high*low)/charge
    phase=acos(1-(D-d)/q)
    rate=(high+low)/(2*charge)-q*complex(cos(phase),-sin(phase))
    check(abs(rate.real-D)<1e-13)
    if j==500:
        check((high,low)==(287,253) and 273<D/d<274 and .00334367<d<.00334370)
        check(1.095<phase<1.096 and .2379<rate.imag/(2*pi)<.2381)
        print("equal weights count, deficit factor, phase, shift GHz",*[round(x,8) for x in (d,D/d,phase,rate.imag/(2*pi))])
print("1001 occupation weights checked")
