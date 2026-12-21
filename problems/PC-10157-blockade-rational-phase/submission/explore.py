from numpy.polynomial import Polynomial as Poly
import numpy as np
for k in range(1,5):
 for p in range(1,9):
  for q in range(1,9):
   x=Poly([0,1])
   y=x+p; z=y+q
   S=x+y+z; E=x*y+x*z+y*z; P=x*y*z
   F=(E+k*k)**2-k*k*S**2-2*P*S
   for t in F.roots():
    if abs(t.imag)>1e-9 or S(t.real)<1e-4:continue
    t=t.real; d=-(E(t)+k*k)/S(t)
    if abs(d)<k-.0001 and abs(t-round(t))>.20:
     print(k,p,q,t,d,S(t),F.coef)
