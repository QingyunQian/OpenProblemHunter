def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import factorial,pi,prod
class I:
    def __init__(self,l,h=None):
        self.l,self.h=F(l),F(h if h!=None else l)
    def __add__(self,y):
        y=box(y)
        return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,y):return self+-box(y)
    def __rsub__(self,y):return box(y)+(-self)
    def __mul__(self,y):
        y=box(y)
        a=[u*v for u in (self.l,self.h) for v in (y.l,y.h)]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=box(y)
        check(y.l*y.h>0)
        return self*I(1/y.h,1/y.l)
    def __rtruediv__(self,y):return box(y)/self
    def inside(self,x,y):return F(x)<self.l<=self.h<F(y)
    def mag(self):return max(abs(self.l),abs(self.h))
def box(x):return x if type(x)==I else I(x)
def sc(x,o):
    def summ(t):
        check(0<t<1)
        return sum((-1)**i*t**(2*i+o)/factorial(2*i+o) for i in range(16))
    b=F(1,factorial(32))
    t=[summ(z) for z in [x.l,x.h]]
    return I(min(t)-b,max(t)+b)
def pair(n,x):
    a,c=sc(x,1),-sc(x,0)
    b,d=a/x+c,c/x-a
    for i in range(1,n):a,b,c,d=b,(2*i+1)*b/x-a,d,(2*i+1)*d/x-c
    return b,a-n*b/x,d,c-n*d/x
x,X,N=I('.35'),I('.5'),I('1.5')
def scat(n,pol,y):
    def fac(z):return z if pol=='M' else 1/z
    u,v,*_=pair(n,x*N)
    v=v*fac(N)
    p,dp,q,dq=pair(n,x*y)
    A=u*dq-q*v/fac(y)
    B=p*v/fac(y)-dp*u
    p,dp,q,dq=pair(n,X*y)
    u,v=A*p+B*q,(A*dp+B*dq)*fac(y)
    p,dp,q,dq=pair(n,X)
    a,h=u*dp-v*p,u*dq-v*q
    den=a*a+h*h
    return 1-2*a*a/den,2*a*h/den,4*a*a/den
Y=I('.79600295078','.79600295079')
check(scat(1,'E',I(Y.l))[1].h<0<scat(1,'E',I(Y.h))[1].l)
dip=scat(1,'E',Y)
check(dip[1].mag()<F('1e-8'))
m=scat(1,'M',Y)[1]
e=scat(2,'E',Y)[1]
a=-(m/4+3*e/20)
z=-e/5
check(a.inside('.0000579','.0000581') and z.inside('.0000380','.0000382'))
def cross(y):
    return 2*sum((2*l+1)*scat(l,p,y)[2] for l in range(1,4) for p in ('E','M'))
def tail(n):
    x=F(1,2)
    chi=prod(F(2*i-2,x) for i in range(2,n+1))/(2*x)
    h=4*x**(n+1)/(prod(range(1,2*n+2,2))*chi)
    return 4*(2*n+1)*h*h
t=2*tail(4)
print('tail below %.5g'%float(t))
for y in (Y,I(1)):
    q=cross(y)
    print('cross section',float(q.l),float(q.h+t))
    check(q.h+t<F('4.5e-7') if y is Y else q.l>F('.0017'))
for v in (a,z):
    print('stiffness N/m',*[float(e)*4*pi*1e5/299792458 for e in (v.l,v.h)])
