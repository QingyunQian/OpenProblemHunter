def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,expm1,sin,pi,cos
for T in (80,300,600):
 n=lambda w:1/expm1(1.438776877*w/T)
 m=(n(1983-18.5)+n(1983+18.5))/2
 D=m-n(1983)
 check(D>0)
 if T==300:check(2.8e-7<D<3.1e-7)
 print(T,'thermal',format(D,'.7g'))
c=.0299792458
for split in (0,18.5,37,74):
 for t in (.2,.45,.90):
  x=pi*c*split*t
  v=exp(-2*pi*c*8*t)*sin(x)**2
  check(abs(v-exp(-2*pi*c*8*t)*(1-cos(2*x))/2)<1e-12)
  if split==37 and t==.45:check(.507<v<.508)
  if split==37 and t==.9:check(v<1e-5)
  print(split,t,round(v,7))
