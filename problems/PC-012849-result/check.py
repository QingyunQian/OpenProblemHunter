def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
h=1.054571817e-34;m=9.1093837e-31;e=1.602176634e-19;c=299792458
P=e*h*1000*1.e8/(2*m*c*c)
T=1.e-12
for b in (1e-4,1.e-3,2.e-3):
 values=[]
 for s in (-1,1):
  for t in (-1,1):
   p=1.e-26*t+3.e-27*s-s*t*P
   j=s*1000*h+t*9*h
   values.append(s*t*((j+b*p/2)-(j-b*p/2))/4)
 check(abs(sum(values)/b/P+1)<1.e-9)
 print(b,round(b*P/h,5))
a=h*T/m
w=sqrt(1001*a/2)
check(240.70<w*1e9<240.72)
check(2*(100e-9)**2<1000*a)
count=2*(5*w*m/(T*P))**2
check(2.257e10<count<2.259e10)
check(abs(count/(25*m*h*1001/(T*P*P))-1)<1e-13)
print("width nm %.8f five-sigma count per plane %.2f"%(w*1e9,count))
for x in (.25,.9,1.,1.3,3.):
    w1,w2=w*x,w/x
    check(25*(w1*w1+w2*w2)*(m/(T*P))**2 >= count*(1-1e-13))
# Equal opposite momenta, distinct single-origin couples, zero differences.
for separation in (-5,2,7):
    z=[(separation-O)*3+(-O)*(-3) for O in (-13,0,9)]
    check(z==[3*separation]*3)
print("two-origin cancellation and single-origin separation dependence checked")
print(P,P/m,P*T/m,P/e/T,round(count))

ordinary=e*1.e8*T**2/(2*m)
angle=P*T/m/ordinary
check(8.78e-6<ordinary<8.81e-6 and 1.28e-6<angle<1.30e-6)
print("field displacement um",round(ordinary*1e6,5),"angle urad",round(angle*1e6,6))
# Four circulating point elements with j=(-y,x), E=(1,0) in scaled units.
ring=[(1,0),(0,1),(-1,0),(0,-1)]
moment=sum(x*x+y*y for x,y in ring)/2
check(-sum(y*(-y) for x,y in ring)==moment)
