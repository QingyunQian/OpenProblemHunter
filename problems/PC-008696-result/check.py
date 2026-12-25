def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,cos,sqrt,log1p,exp,cosh
N=8192
for w in (4,8,16,32):
 for m in (1,2,7):
  s=sum((2-2*cos(m*2*pi*j/N))/sqrt((1+.12*cos(2*pi*j/N))*(1-.28*cos(2*pi*j/N))) for j in range(N))/N
  delta=s/(4*pi*w)
  check(1/(2*pi*w*sqrt(1.12*1.28))<=delta<=1/(2*pi*w*sqrt(.88*.72)))
 print(w,round(delta,9))
def k0(x):
 return sum(exp(-x*cosh((j+.5)/2048)) for j in range(8192))/2048
for s in (10,40,160,320):
 r=1-k0(sqrt(s*s+4))/k0(s)
 check(0<r<1)
 print(s,"image ratio to asymptote",round(r*s/2,6))
check(abs(r*s/2-1)<.01)
