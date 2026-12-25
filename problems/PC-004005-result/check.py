def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sin,cos
from cmath import exp
b=.2/((1.7-2.8)**2-.2**2)
check(abs(b-.2/1.17)<1e-14)
for chi in (-1,1):
 for i in range(21):
  t=i*pi/40
  for j in range(32):
   p=j*pi/16
   w=[abs((1j*s*b)*cos(t)/b+chi*exp(1j*p)*sin(t))**2/2 for s in (1,-1)]
   check(abs(sum(w)-1)<1e-14)
   check(abs(w[0]-w[1]-chi*sin(2*t)*sin(p))<1e-14)
   if i==10 and j%8==0:print(chi,j,round(w[0],8),round(w[1],8))
 # scalar spin analyzers, finite plaquette curvature via tangent inner product
 for s in (-1,1):
  g=(1j*s).conjugate()*chi/2
  check(1j*(g-g.conjugate())==s*chi)
print("phase scans and analyzer difference passed")
