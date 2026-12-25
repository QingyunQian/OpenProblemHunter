def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb, factorial, pi
from cmath import exp
z=exp(4j*pi/3)
check(abs(-(1+z)*(2j*(1+z)+(1-z)/3**.5)/(z-1)**2-1j)<1e-12)
b=[]
for r in range(19):
    e=lambda j:F(3,2)**j/factorial(j)
    b.append((int(r==0)-e(r)-sum(e(j)*b[r-j] for j in range(1,r+1)))/3)
    h=lambda j:F(-1,2)**j
    check(sum((1+2*h(j))*b[r-j]/factorial(j) for j in range(r+1))==(h(r)-1)/factorial(r))
    n=2*r+1
    n+=(1-n)%3
    p=lambda v:sum(b[j]*v**j for j in range(r+1))
    diff=sum((-1)**(r-j)*comb(r,j)*p(n+3*j) for j in range(r+1))
    check(diff==3**r*factorial(r)*b[r])
check(b[:4]==[0,F(-1,2),F(-1,8),F(1,16)])
print("impact multiplier i, quotient and step-three differences through degree",r)
