def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import factorial,comb
def at(d,n):return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))
lo,hi=F(314159265,10**8),F(314159266,10**8)
check(lo<16*at(5,10)-4*at(239,9)<16*at(5,9)-4*at(239,10)<hi)
b=900
l,u=F(182574185,10**9),F(182574186,10**9)
check(b*l**4<1<b*u**4)
z,w=F(125331413,10**8),F(125331414,10**8)
check(2*z*z<lo<hi<2*w*w)
def moments(a,x):
 r=[1,x,2,3*x,8]
 y=[1]
 for p in range(1,5):y.append(sum(comb(p,k)*r[p-k]*a**k*y[k] for k in range(p))/(1-a**p))
 return r,y
r,y=moments(l,z)
s,t=moments(u,w)
g=0
for p in range(2,5):
 d=p*lo*r[p-1]*z*(2/hi-F(9,b))/(2*b*u)-2*(p+comb(p,2)*hi**2/4)*s[p-2]/(b*l)**2
 check(d>0)
 g+=comb(4,p)*l**(4-p)*y[4-p]*d
h=F(6802395,1000000)
check(sum(h**j/factorial(j) for j in range(40))>b)
ans=h/8*((1-F(1,b))*t[4]-g)
print("Ceiling in millionths", -((-ans.numerator*10**6)//ans.denominator))
check(ans<F(1134,100))
