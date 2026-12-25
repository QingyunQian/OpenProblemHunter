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

def response(x,a):
    s,h=1+99/(100-x*x),1-.5/x**2
    b=sqrt(s*s*x*x-s*a*a/h)
    q=b/(s*sqrt(x*x-a*a))
    r=(1-q)/(1+q)
    return (1-r*r)*exp(-10j*b)/(1-r*r*exp(-20j*b))
for a in (.6,.75):
    h0=1e-6
    slope=-phase(response(1+h0,a)/response(1-h0,a))/(2*h0)
    formula=10*(8+8/99+(8-4/99)*a*a)/(4*sqrt(1-a*a))
    check(abs(slope-formula)<2.e-7)
    print('center delays %.8f %.8f'%(slope,20/sqrt(1-a*a)))
def ref(x):return 20*(sqrt(x*x-.36)-sqrt(x*x-.75**2))
drift=max(abs(ref(x)-ref(1)) for x in [.999,1.001])
check(drift<maximum)
print("reference drift %.9f"%drift)
