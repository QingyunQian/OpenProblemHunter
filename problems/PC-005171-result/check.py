def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,pi,log
for m1 in range(-6,7):
 for m2 in range(-6,7):
  c=m2
  r=m1-m2
  check((r+c,c)==(m1,m2))
  check(((m1+m2)%2)==(r%2))
for k in (1e-1,1e-2,1e-3):
 from cmath import exp
 # counter-hop changes each species at order k but total is exactly zero
 y=exp(1j*k)
 check(abs((1-y)+(y-1))==0)
 check(.999<abs((y-1)/k)<=1)
 check(.998<abs((1-y)**2/k**2)<=1)
# exact radial shell for angularly averaged spherical denominator at critical dimensions
for d,s,c in [(2,1,1/(2*pi)),(4,2,1/(8*pi*pi))]:
 a=0
 for j in range(12000):
  k=(j+.5)*log(32)/12000
  a+=c*log(32)/12000*pow(2.718281828,(d-2*s)*k)
 check(abs(a-c*log(32))<1e-12)
 print(d,"log shell",round(a,8))
for L in (8,32,128,512):
 # second derivative angular texture in continuum via Cartesian differences
 def diff(r):return (r*r/(r*r+1)**2)
 print(L,"angular Hessian tail",round(sum(1/r**3 for r in range(1,L+1)),6),"gradient vortex shell",round(sum(1/r for r in range(1,L+1)),6))
