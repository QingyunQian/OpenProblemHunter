# SPDX-License-Identifier: Apache-2.0
"""Tree pole moments for PC-2999. Run with Python 3 and mpmath."""
from fractions import Fraction as F
from mpmath import mp as m
m.dps=48
b=(1310,1540,-10318,-4697,15680)
a=[sum((1,-2,1)[j]*b[i-j] for j in range(3) if 0<=i-j<len(b)) for i in range(7)]
A=sum(F(c,i+2) for i,c in enumerate(a))
B=sum(F(c,i+4) for i,c in enumerate(a))
C=sum(F(c,i) for i,c in enumerate(a) if i)
print(a,A,B,C)
print("prefactor, flat, AdS",*[m.nstr(y,13) for y in (m.mpf(a[0])/2/A,m.exp(m.mpf(C.numerator)/C.denominator/a[0]),m.exp(m.mpf(C.numerator)/C.denominator/a[0])*2/3)])
def f(p):
    return m.polyval(a[::-1],p)*p
for r in [2,4,6]:
    h=m.mpf(10)**(-r)
    t=m.quad(lambda x:f(x)/(x*x+h*h),[0,h,m.sqrt(h),1])
    u=m.quad(lambda x:f(x)/x**2,[h,m.sqrt(h),1])
    slope=(t-u)/h
    target=a[1]*(1-m.pi/2)
    print("h, (AdS - flat) / h, predicted",m.nstr(h,6),m.nstr(slope,12),m.nstr(target,12))
    assert abs(slope-target)<3*abs(a[2])*h*m.log(1/h)
