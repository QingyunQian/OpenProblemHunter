def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,exp,sqrt,tanh
I=.0009
R=.0002
for d in (.050,.080):
 for T in (4.5,300):
  V=pi*d/2*tanh(d/(2*8.617333262e-5*T))
  print(d,T,V,I*R/V,V/I)
for x in (.2,.4,.6,.8,1.0):
 y=exp(-x/.5)
 print(x,5*y,.18*y,.9/y)
 check(abs((.9/y)*(.2*y)-.18)<1e-12)
r=R/(.0005*(1-exp(-.4)))
g=1/(.0005**2*r)
check(1.21<r<1.22)
print('rails',r,g)
for m in range(1,21):
 for n in range(1,10):
  c=n/m
  check(n*(pi*.050/2)/c>=pi*.050/2-1e-14)
