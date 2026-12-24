def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,exp,log,sqrt
from cmath import exp as ce
for n in (3,7,18):
    for d in range(1,n):
        check(abs(sum(ce(2j*pi*d*m/n) for m in range(n)))<1e-10)
for k in range(8):
    for degree in (12,43,80):
        check(sum(min(j+1,2) for j in range(degree+k+2))==2*(degree+k+1)+1)
for t in (10,20,40):
    h2=2*pi*pi/t
    lam=2*pi/h2*exp(-pi*pi/h2)
    check(abs(lam/(t/pi*exp(-t/2))-1)<1e-12)
    print('loglog R',t,'unit net scale squared over spectral floor %.6g'%(exp(-t)/lam))
