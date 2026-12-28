from math import tanh,cosh
from scipy.optimize import brentq
def peak(a):
    return brentq(lambda x:x*tanh(x/2)-2*(1+a/(4*cosh(x/2)**2)),1.,15.)
x0=peak(0.)
print("x0, intercept coefficient",x0,(2-4/x0**2)/x0)
for a in [0.01,0.1,0.5,1.0]:
    x=peak(a)
    t=tanh(x/2)
    h=1/(4*cosh(x/2)**2)
    dx=2*h/(t+2*x*h+2*a*h*t)
    f=x+a*t/2
    df=(1+a*h)*dx+t/2
    print("a, single-temperature, slope factors",a,f/x0,(f-a*df)/x0)
