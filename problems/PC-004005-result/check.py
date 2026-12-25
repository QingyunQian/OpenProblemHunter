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

from itertools import product
from fractions import Fraction as Q
from math import prod
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
for chi in (1,-1):
    u=(1,0,0)
    v=(Q(1,2),1,0)
    w=(1,0,chi)
    lines=(u,v,w)
    keep=[]
    for signs in product([-1,1],repeat=3):
        if all(dot(x,y)*(i*j-1)==0 for x,i in zip(lines,signs) for y,j in zip(lines,signs)):
            # common sign gives O=+I or -I. Axial n is unchanged.
            if prod(signs)==1:keep.append(signs)
    check(keep==[(1,1,1)])
for chi,halfturn,target in [(1,False,Q(12,13)),(-1,False,Q(-4,5)),(1,True,Q(-12,13))]:
    r=-1 if halfturn else 1
    u=(r,0,0)
    v=(Q(r,2),1,0)
    w=(r,0,r*chi)
    for xi in (Q(0),Q(1,2),Q(-1,3)):
        h=dot(w,(xi,0,1))
        forward=u[0]*v[1]*r
        check(forward==1 and u[1]*v[0]==0)
        for j in range(32):
            phase=j*pi/16
            vals=[abs(1j*s*forward+float(h)*exp(1j*phase))**2/4 for s in (1,-1)]
            check(abs(sum(vals)-float((1+h*h)/2))<1e-12)
            check(abs((vals[0]-vals[1])/sum(vals)-float(2*h/(1+h*h))*sin(phase))<1e-12)
        if xi==Q(1,2):
            check(2*h/(1+h*h)==target)
            print("chirality",chi,"half-turn",halfturn,"yield",(1+h*h)/2,"Pz",target)
