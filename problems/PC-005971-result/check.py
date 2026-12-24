def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sin,pi
j=F(1,48)-F(1,768)
check(4*j>F(78,1000))
error=F(4,2000)+F(8,10000)+F(8,20000)*F(10001,10000)*F(10002,10000)
check(4*j-error>F(6,100) and error<F(1,100))
for i in range(101):
    b=F(i,100)
    for k in range(-50,51):
        c=F(k,50)
        check((1-b-b*c)**2+b*b*(1-c*c)+4*b*(1-b)==1+2*b*(1-b)*(1-c))
N=2048
x=sum(4*sin(sin(2*pi*i/N))*sin(6*pi*i/N) for i in range(N))/N
check(.078<x<.079)
print('core coefficient %.9f, error/area < 0.00321'%x)
