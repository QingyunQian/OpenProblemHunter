"""Enclose E[a] using rational intervals for the Haar Schmidt gap u."""
from fractions import Fraction as F
from math import isqrt
p=F(1,5)
c=(1-p)**2
B=(1-c)/4
b=(1-3*p/2)**2*(1-p*p)
den=10**10
W=list(map(F,['1','5/4','3/2','2','5/2','3','4','5','6']))
def bound(u,v):
    y=(1-u*u)/4
    up=F(isqrt(y.numerator*den**2//y.denominator)+1,den)
    A=(1-p)*(1+u)/2+p*p/4
    D=(1-p)*(1-v)/2+p*p/4
    t=max(0,c*up-B)
    best=max(0,c-B/up)
    if not t:
        return 0
    for h in W:
        x=t*h
        y=t/h
        if A>=x and D>=y and (A-x)*(D-y)>=B*B:
            best=min(best,x+y)
    return best
N=4096
def ceil(x):
    return -((-x)//1)
a=sum(F(ceil(10**7*bound(F(i,N),F(i+1,N))),10**7)
      *((i+1)**3-i**3) for i in range(N))/N**3
print("first-edge probability at most",a,"<",F(217,1000))
print("last-edge probability",b)
print("a+b+3ab at most",a+b+3*a*b)
if not (a<F(217,1000) and a+b+3*a*b<1):
    raise ArithmeticError("insufficient certificate")
