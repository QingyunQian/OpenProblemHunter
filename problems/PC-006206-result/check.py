def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt
from cmath import exp
from fractions import Fraction as Q
for d in range(2,33):
 b=d-1
 A=b*b*(16*b-d*d)
 D=8*b*b*(8*b-d*d)
 check((D>0)==(d<=6))
 for k in range(7):
  x=Q(k,3)
  check(16*b*(b*b*x*x+b)*(x*x+b)-d*d*b*b*(x+1)**4==(x-1)**2*(A*(x-1)**2+D*x))
 z=[exp(1j*pi*j*(j+d%2)/d)/sqrt(d) for j in range(d)]
 for j in range(d):
  check(abs(abs(sum(z[k]*exp(-2j*pi*k*j/d) for k in range(d)))**2-1)<2e-12)
 if d<=7: print(d,D,Q(32*b*b,d**3))
for k in range(51):
 e=k/100
 a=1-2*e
 u=sqrt(1-a*a)
 y=min(a*a,.5,1-(u/(1-2*u*u))**2) if u<.5 else 0.
 def g(p): return 1 if p>=1-e else (sqrt((1-e)*p)+sqrt(e*(1-p)))**2
 def f(x): return g((1+x)/2)**2+g((1-x)/2)**2
 opt=1+u*u+(1-2*u*u)*y+2*u*sqrt(1-y)
 check(abs(2*f(sqrt(y))-opt)<2e-12)
 for j in range(101):
  x=j/100
  best=max(f(t*sqrt(1-x*x)/100) for t in range(101))
  check(f(x)+best<=opt+1e-11)
print("qubit direct-click meshes passed")
