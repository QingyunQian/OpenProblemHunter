"""Audit rational constants in the orbit and exclusion programs."""
from fractions import Fraction as Q
from math import factorial
def need(a):
    if not a: raise ArithmeticError
def atan_bounds(x):
    s=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(20))
    return s,s+x**41/41
S=2**46
l,r=atan_bounds(Q(1,5))
a,b=atan_bounds(Q(1,239))
need(Q(221069929750888,S)<16*l-4*b<16*r-4*a<Q(221069929750890,S))
need(Q(7,4)**2*3<(16*l-4*b)**2)
need(factorial(18)>S)
h=Q(1,8)
A=[0,5*h];B=[Q(1)]
for k in range(13):
    if k:B.append(sum(j*A[j]*B[k-j] for j in range(1,k+1))/k)
    A.append(4*h*h*B[k]/((k+1)*(k+2)))
need(A[14]*S<8000 and A[14]*S*14/h<800000)
need(4*Q(551,100)<25 and (4*Q(551,100)+4)*h*h/8<Q(51,1000))
need(Q(47,10)**2>22 and Q(83,100)**2>Q(2,3))
need(Q(7,6)**2>Q(4,3) and Q(7,4)**2>3)
need(Q(2771,100)**2<16**2*3)
v=Q(22,100)
need(Q(600,2771)+Q(1,S)<v)
need(Q(1,2)/(1-v/3)<Q(3,5))
need(1+v+Q(3,5)*v*v<Q(5,4))
need(Q(7,6)*Q(5,4)/2<Q(3,4))
print('PASS rational constants including pi, Taylor remainders, growth and interpolation')
