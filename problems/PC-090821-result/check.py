# SPDX-License-Identifier: Apache-2.0
"""Outward-rounded fixed-point certificate, no floating point."""
from math import isqrt
from fractions import Fraction

P=10**460

class I:
    def __init__(self,lo,hi=None):
        self.lo=lo
        self.hi=lo if hi is None else hi
        assert self.lo<=self.hi
    def __add__(a,b):
        return I(a.lo+b.lo,a.hi+b.hi)
    def __sub__(a,b):
        return I(a.lo-b.hi,a.hi-b.lo)
    def __mul__(a,b):
        products=[x*y for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return I(min(products)//P,-((-max(products))//P))
    def __truediv__(a,b):
        assert a.lo>=0 and b.lo>0
        return I((a.lo*P)//b.hi,-((-a.hi*P)//b.lo))
    def root(a):
        assert a.lo>=0
        return I(isqrt(a.lo*P),isqrt(a.hi*P)+1)
    def sq(a):
        return a*a
    def show(a):
        assert a.lo>0
        def out(x):
            s=str(x)
            return s[:1]+'.'+s[1:14]+'e'+str(len(s)-461)
        return out(a.lo),out(a.hi)

def const(n):
    return I(n*P)
one=const(1)
zero=const(0)
def atan_inv(q):
    a=sum(Fraction((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(28))
    b=a+Fraction(1,57*q**57)
    return I(int(a*P),int(b*P)+1)

pi=const(16)*atan_inv(5)-const(4)*atan_inv(239)
def coord(T,D):
    u=const(2*T)*pi/const(D)
    return one/((one+u.sq()).root()+u)

def step(a,b,x):
    r=(b-a)/(one-a*b)
    d=r/(one+(one-r.sq()).root())
    m=(a+d)/(one+a*d)
    assert 0<m.lo and m.hi<P
    y=x-m if x.lo>=m.hi else m-x
    return d.sq(),(y/(one-m*x)).sq()

def fold(a,b,x,k):
    for _ in range(k):
        b,x=step(a,b,x)
        a=zero
        assert 0<b.lo<=b.hi<x.lo<=x.hi<P
    return b,x

for x in [zero,coord(2,360)]:
    s,y=fold(coord(30,360),coord(12,360),x,3)
    print("lower side, s and image (leading digits)",s.show(),y.show())
    # y/(1-s*y) < 0.15862 and s/4 > 1.649e-8.
    assert (y/(one-s*y)).hi*100000 < 15862*P
    assert s.lo*10**11 > 4*1649*P
assert 15862**10000*(10**11)**1027 < 100000**10000*1649**1027
print("lower exponent > 1027/10000")

a,x=fold(zero,coord(12,300).sq(),coord(2,300).sq(),9)
print("upper side, A and X (leading digits)",a.show(),x.show())
# Certify X^2000 > A^217 by short decimal bounds.
def leading(i,upper):
    v=i.hi if upper else i.lo
    p=max(0,len(str(v))-9)
    t=10**p
    return Fraction(((v+t-1)//t if upper else v//t)*t,P)
assert leading(x,False)**2000>leading(a,True)**217
print("upper exponent < 217/2000")
