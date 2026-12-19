from math import comb,cos,sin,sqrt,exp,pi
from cmath import exp as ce
for M in (32,128,512):
    x=.8/sqrt(M)
    w=[comb(M,i)/2**M for i in range(M+1)]
    d=sum(sqrt(w[i]*w[i-1]*(2*i+5)*(2*i+4)) for i in range(1,M+1))
    l,r=pi/2,pi/(2*(1-x))
    for _ in range(50):
        t=(l+r)/2
        if sin(2*t)+(1-x)*sin(2*(1-x)*t)>0:l=t
        else:r=t
    prev=2
    for i in range(101):
        t=pi*i/100
        v=abs(sum(p*ce(2j*x*j*t) for j,p in enumerate(w)))
        if v>=prev or abs(v-cos(x*t)**M)>1e-12:raise ArithmeticError
        prev=v
    print(M,"relative amplitude",d/(M+5.5),"turn",l,"final overlap",prev,"limit",exp(-.32*pi*pi))

from math import pi,cos,exp
for c in (.2,.5,1.):
    for T in (.2,.6,1.,1.4):
        ratio=exp(-c*c*pi*(pi-2*T)/2)
        if not 0<ratio<1 or abs(cos(2*T)-cos(2*(pi-T)))>1e-12:raise ArithmeticError
        if abs(ratio-exp(-c*c*(pi-T)**2/2)/exp(-c*c*T*T/2))>1e-12:raise ArithmeticError
print("12 equal-size pairs distinguished by radiation time")
