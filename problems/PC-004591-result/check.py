def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for i in range(1,30):
    for j in range(1,30):
        a,b=F(i,30),F(j,30)
        x=(b*(1-a)-(1-b))/(1-a*b)
        y=a*x+(1-a)
        check(b*y-(1-b)==x)
        check(y-x==2*(1-a)*(1-b)/(1-a*b)>0)
from math import sqrt
for j in range(1001):
    t=1+j/200
    check(abs(t-sqrt(6))/sqrt(t)<=sqrt(6)-1+1e-12)
print("841 rational stroke pairs and 1001 temperature weights checked")
