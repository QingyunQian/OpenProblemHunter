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
count=2*(5*1.e-7*m/(T*P))**2
check(3.89e9<count<3.91e9)
print(P,P/m,P*T/m,P/e/T,round(count))

ordinary=e*1.e8*T**2/(2*m)
angle=P*T/m/ordinary
check(8.78e-6<ordinary<8.81e-6 and 1.28e-6<angle<1.30e-6)
print("field displacement um",round(ordinary*1e6,5),"angle urad",round(angle*1e6,6))
# Four circulating point elements with j=(-y,x), E=(1,0) in scaled units.
ring=[(1,0),(0,1),(-1,0),(0,-1)]
moment=sum(x*x+y*y for x,y in ring)/2
check(-sum(y*(-y) for x,y in ring)==moment)
