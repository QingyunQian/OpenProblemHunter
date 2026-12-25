def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,sqrt,hypot,pi,log,exp
def h(x):return x/hypot(x,sqrt(2))*2/(hypot(x,sqrt(2))+x)**2
def a(x):return 1-x/hypot(x,sqrt(2))
def H(x,y):return (h(abs(x-y))+h(x+y))/2
for x in (.02,.1,1.,3.,10.):
 N=8192
 q=[cos(2*pi*(j+.5)/N) for j in range(N)]
 check(abs(sum((1-c)*c/(1-c+x*x) for c in q)/N+h(x))<2e-12)
for n in (0,4,18):
 d=.25
 z=sum(a(d*abs(n-j))-a(d*(n+j+1)) for j in range(50000))/(2*n+1)
 check(abs(z-(1+2*sum(a(j*d) for j in range(1,n+1)))/(2*n+1))<1e-7)
for step in (.1,.05,.025):
 xx=[exp(step*(j+.5))for j in range(round(-20/step),round(12/step))]
 I=step*sum(h(x)**2 for x in xx)
 J=step*sum(h(x)**2*(1-x/(hypot(x,sqrt(2))+sqrt(2))) for x in xx)
 P=step**2*sum(h(x)*h(y)*H(x,y) for x in xx for y in xx)
 print('inverse and correction',round(1/I,8),round((1+(J+P)/I)/I,6))
 check(abs(I-(.75-log(2)))<1e-10)
for L in (20,80,320,1280):
 step=.15
 x=[exp(step*(j+.5)) for j in range(-120,60)]
 w=[step]*len(x)
 x.append(0.)
 w.append(L-18)
 A=sum(t for t,s in zip(w,x) if s<=1)
 B=sum(t*h(s)**2 for t,s in zip(w,x))
 v=[t*((s<=1)/sqrt(A)-h(s)/sqrt(B)) for t,s in zip(w,x)]
 q=-sum(b*c*H(s,r) for b,s in zip(v,x) for c,r in zip(v,x))/sum(b*b/t for b,t in zip(v,w))
 print("log length and Z=1 test quotient",L,round(q,6))
 check(q>0)
