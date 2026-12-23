def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
R=Q(9,10)
def moment(n):
 return 2*R**(n+1)/(n+1)
a=3/(4*R)
check(a*(moment(0)-moment(2)/R**2)==1)
check(a*a*(moment(0)-2*moment(2)/R**2+moment(4)/R**4)==Q(2,3))
check(a*(moment(2)-moment(4)/R**2)==R**2/5)
check(Q(1,3)*10/(27*R**2)==Q(1000,6561))
for mask in range(1<<12):
 pts=[i for i in range(12) if mask>>i&1]
 for h in (2,3,4):
  m=z=0
  for t in range(-8,13):
   b=sum(t<i<=t+2 for i in pts)
   c=sum(t+h<i<=t+h+2 for i in pts)
   m+=max(b-1,0)
   z+=int(b*c>0)
  check(m+z<=2*sum(j-i<=6 for i,j in zip(pts,pts[1:])))
print("Parabolic moments, cubic constant and 4096 finite window configurations passed")
