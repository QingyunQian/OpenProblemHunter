def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,exp
for rho in (.25,.5,1.):
 for n in (100,1000,10000,1000000):
  N=int(n*rho)
  W=N**4
  upper=N*(N/(2*W**2)+N*(N-1)/(sqrt(pi)*W))
  short=1/N+2*n*(8*pi)**.25*sqrt(N**-2/N)
  split=1-(n+1)/N*(1-(1-1/(n+1))**N)
  if n>=10000:check(upper<split<1-short)
  print(rho,n,round(upper,8),round(short,6),round(split,8))
 if n==1000000:check(abs(split-1+(1-exp(-rho))/rho)<1e-5)
# Check midpoint identity for two Gaussian arrivals by direct integration.
from math import erf
for u in (.04,.5,1.,3.):
 q=0
 for j in range(80000):
  x=-10+(j+.5)/4000
  q+=exp(-(x*x+(x-u)**2)/4)*(1-erf(x/sqrt(2)))/sqrt(2*pi)/4000
 check(abs(q-exp(-u*u/8)*(1-erf(u/4)))<1.e-9)

# N=M=2. Integrate twice the two identical ordered overlap deficits.
W=100
def gap(v):
    return 4*exp(-v)*(1-exp(-v*v/(8*W*W))*(1-erf(v/(4*W))))
def quadrature(n):
    h=40/n
    return h/3*(gap(0)+gap(40)+sum((4 if j%2 else 2)*gap(j*h) for j in range(1,n)))
v=quadrature(20000)
old=1/W**2+1/(sqrt(pi)*W)
new=1/W**2+2/(sqrt(pi)*W)
check(abs(v-quadrature(10000))<1e-11 and old<v<new)
print("two-photon regression",round(v,10),"old",round(old,10),"corrected",round(new,10))
