from scipy.special import k0,k1
from scipy.optimize import brentq
def f(x): return k0(x)-x*k1(x)/2
def h(x):return x**(2/3)*f(x)
def dlog(x):return 2/3 +(-x*k1(x)+x*x*k0(x)/2)/f(x)
a=brentq(f,.1,5)
b=brentq(dlog,.001,.8*a)
print('sign reversal',a,'flat point',b)
for y in [.5,.75,1,1.5,2]:
    print(y,'times peak separation, signal/peak',h(y*b)/h(b))
