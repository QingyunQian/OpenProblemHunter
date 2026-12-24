def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,sin,cos
def J(m,x):
    a=1 if m==0 else x/2
    t=a
    for j in range(1,32):
        t*=-x*x/(4*j*(j+m))
        a+=t
    return a
u=2.404825557695773
v=3.8317059702075125
check(max(abs(J(0,u)),abs(J(1,v)))<1e-13)
def quad(f,r,n):
    return sum(f((j+.5)*r/n)*(j+.5)*r*r/n**2 for j in range(n))
from math import asin
w=1.84118378134066
b=sqrt(6.25-u*u)
h=sqrt(25-v*v)
def der(x):return J(0,x)-J(1,x)/x
check(abs(der(w))<1e-13)
def f(r):
    A,B=J(0,u*r),b*J(1,u*r)/u
    return 2*A*B*(A*A-B*B)
Q=f(.25)*der(.25*w)
t=(2*b-h)/4
check(Q>.05 and sin(t)/t>.96)
for n in [1024,4096]:
    I=quad(lambda r:f(r)*J(1,v*r),.25,n)
    e=(1.001**4-1)*quad(lambda r:J(1,v*r),.25,n)/(.96*I)
    print('Q %.6f I %.9f perturbation %.6f'%(Q,I,e))
    check(e<.06)
check(2*(asin(.005)+asin(.06)+asin(.002261/.0882))<.2)
