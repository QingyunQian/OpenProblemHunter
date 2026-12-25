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
current=270/160.2176634
y0=sqrt(current**2-(current-2*a)**2)
r0,r1=current+y0,current-y0
check(abs((sqrt(r0)-sqrt(r1))**2/2-2*a)<1e-12)
print("lambda, neutral rate, counts, population GHz, resonance GHz, energy rate",*[round(x,10) for x in (a,2*a,current,r/(2*pi),z/(2*pi),y)])
print("conditional rates and currents (pA)",*[round(x,8) for x in (r0,r1,r0*160.2176634,r1*160.2176634)])
check(abs(r/(2*pi)-.101241646)<1e-8 and abs(2*a-.914962615)<1e-8)
check(abs(2*(.480+y/(2*pi))-1.15)<1e-12 and 0<2*a<current)
