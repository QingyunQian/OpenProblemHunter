def check(value):
    if not value: raise ArithmeticError("test failed")

from math import tan,radians,sqrt
for nu in (2.5,3.5):
 H=2.1*4.135667697/nu*tan(radians(66.2))
 u=(H/2.5)**2
 a=.5*u/(u-1.5)
 f=lambda x:(1-x)/(1+x/a)
 check(u-1>4 and abs(f(u)+.5)<1e-12)
 print(nu,round(H,4),round(a,6),round(150*(u-1)/(1+u/.64),2))
 for T in range(1,150):
  t=T/150
  check(abs(f((1-t)/(1+t/a))-t)<1e-12)
  if t<a:
   check(abs(f((1+t)/(1-t/a))+t)<1e-12)
   if T==30:print('30 mK edges',*[round(2.5*sqrt(x),5) for x in ((1-t)/(1+t/a),(1+t)/(1-t/a))])
