def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt,exp,expm1
for k in range(-8,9):
    a=F(k,10)
    for r in (F(1),F(2),F(7,3)):
        s=(r*r+a*a)/(1-a*a)
        m=(r*r+a*a)*(1+r*r)/(2*r*(1-a*a)**2)
        j=a*m
        q=m-j
        check(q*q-s*(1+s)/4==(j-s*q)**2/(s*(1+s)))
def f(q):return (sqrt(1+16*q*q)-1)/2
for i in range(1,41):
    for j in range(1,41):
        x,y=i/31,j/31
        check(f(x+y)-f(x)-f(y)>=8*x*y/(1+16*(x+y)**2)**1.5-1e-12)
# Delta=1, ell0=0. Compare singular coefficient with direct ell,b sum,
# summing radial modes and the magnetic geometric progression analytically.
A=sum(exp(-p)/p**2/(-expm1(-2*p))/(-expm1(-p)) for p in range(1,40))
def asym(t):
    return t*sum(exp(-p*(1+t*l))*(-expm1(-p*(1-t)*(2*l+1)))/p/(-expm1(-2*p))/(-expm1(-p*(1-t))) for p in range(1,30) for l in range(int(32/t)))
check(abs(asym(.005)-A)<abs(asym(.01)-A)<.02)
print('51 rational squares, 1600 mergers, gas leading pole passed')
