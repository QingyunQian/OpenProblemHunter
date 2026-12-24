def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,log,pi
a=pi/6
def h(x):return -sum(p*log(p) for p in [sin(x)**2,cos(x)**2])
d=sin(2*a)*log(3)
for N in [100,1000,10000]:
    for t in [-1,.25,1]:
        y=N*(h(a+t/N)-h(a))
        check(abs(y-d*t)<3/N and 1-cos(t/N)**N<1/N)
    print(N,round(y,8),round(d,8))
