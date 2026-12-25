def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt,cos,pi,sin,log
c=.375
p=(1-c*c)/2
def a(T,B):
    return .04+.035/(1+(T/(.84+4*B**2))**5)
def zf(a,t):
    return p+(1-p)*exp(-a*t)
def rate(W,t):return -log(zf(W,t))/t
def lf(W,B,t,n):
    r=.8516*B
    s=0
    for j in range(n):
        x=(j+.5)*pi/(2*n)
        U=W*sin(x)/cos(x)
        for h in [-1,1]:
            f=r*r+2*h*sqrt(p)*U*r+U*U
            s+=U*U*(1-p)/f*(1-cos(sqrt(f)*t))/(2*n)
    return s
check(1.4<(rate(.075,2.2)-rate(.04,2.2))/(c*.035)<1.5)
for t in (1.,2.2,4.,6.):
    print(t,round((rate(.075,t)-rate(.04,t))/(c*.035),6))
for b in (.08,.2,.5,1):
    print(b,' '.join('%.5f'%(c*a(T,b)) for T in (.1,1,1.5,2)))
for b in (0,1,5,50):
    check(abs(lf(.04,b,8,60000)-lf(.04,b,8,30000))<.0005)
    print(b,[round(lf(.04,b,t,60000),5) for t in (2.2,5,8)])

import math
f=1/(1+(2/.84)**5)
gap=2*.08617333*math.log((1+3*f)/(1-f))
check(.0087<gap<.0089)
y=.1
b=(1-y*y/2)/(1+y*y)**2.5
bound=.04*(1-b)/(2*b)
check(bound<.000607 and bound/.035<.0174)
print('thermal equivalent gap %.8f meV, dipole bound %.9f, ratio %.7f'%(gap,bound,bound/.035))
