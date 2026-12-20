"""Continuum mean-number bounds. Elementary rounded diagnostics."""
import math as m
T=m.pi
b=.25
w2=(2/(3*b))**3
p=.1
q=p+m.sqrt(3)*b
E=lambda v:m.sqrt(1+v*v)
C=lambda v:m.sqrt((1+E(v))/(2*E(v)))
h=T*(E(p)+E(q)-2)/2
rho=p*q/((1+E(p))*(1+E(q)))
def tail(x,k):
    if k<=0:
        return m.exp(x)
    if k<=x:
        return m.exp(x)-sum(x**j/m.factorial(j) for j in range(k))
    return x**k/m.factorial(k)/(1-x/(k+1))
for a in (.16,1.2):
    x=3*a*T/8
    y=a*(2+2*3*T/8)
    z=a*(4*T+8+4*3*T/8)
    def R(n):
        return m.sqrt(2*w2)*T*(z*tail(x,n)+y*y*tail(x,n-1))
    print('a',a,'area %.9f mean upper %.8e'%(x,R(0)**2))
    for N in (4,8,12,16,20,24):
        print('orders through',N,'HS error <= %.8e mean error <= %.8e'%
              (R(N),(2*R(0)+R(N))*R(N)))
    if a==.16:
        lo=x*C(p)*C(q)*(1-h*h/2-rho)-tail(x,2)
        assert lo>0
        print('p<=.1 h %.8f spinor correction %.8f uniform lower %.8f mean lower %.8e'%
              (h,rho,w2*lo**2,w2*lo**2*4*m.pi*p**3/3))
