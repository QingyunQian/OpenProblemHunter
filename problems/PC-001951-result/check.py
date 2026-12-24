def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp,phase
from math import sqrt
maximum=0
minimum=1
for i in range(4001):
    x=.999+i*.002/4000
    s,h=1+99/(100-x*x),1-.5/(x*x)
    e=[]
    for a in (.6,.75):
        b=sqrt(s*s*x*x-s/h*a*a)
        q=b/(s*sqrt(x*x-a*a))
        r=(1-q)/(1+q)
        check(abs(q-1)<.0015)
        u=exp(-10j*b)
        t=(1-r*r)*u/(1-r*r*u*u)
        minimum=min(minimum,abs(t)**2)
        e.append(phase(t*exp(20j*sqrt(x*x-a*a))))
    maximum=max(maximum,abs(e[0]-e[1]))
check(maximum<.05 and minimum>.99999)
print("relative error %.8f min power %.9f"%(maximum,minimum))
