def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt
w,t,y=[2*pi*x for x in (6.716,5.6,.19)]
def f(a):
    r=4*a-2*y
    return r*((2*a-r)**2+w*w)-2*a*t*t
lo,hi=.91,.92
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
check(2*a>current and abs(r/(2*pi)-.20244)<.00001)
print("neutral rate, counts, population and resonance GHz",*[round(x,7) for x in (2*a,current,r/(2*pi),z/(2*pi))])
