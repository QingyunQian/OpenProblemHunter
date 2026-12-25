def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,exp,sin
o=8.533
def intensity(x,g,k):
 D=lambda y:k-1j*y
 return abs(D(x-o)/(D(x)*D(x-o)+g*g))**2+abs(g/(D(x)*D(x+o)+g*g))**2
def calc(P,k,W,N):
 g=sqrt(1.774*P)
 d=(sqrt(o*o+4*g*g)-o)/2
 def avg(j):
  return sum(intensity(j*d+i*W/N,g,k)*exp(-4*0.69314718056*(i/N)**2) for i in range(-3*N,3*N+1))
 a,b=avg(1),avg(-1)
 return d,(a-b)/(a+b)
for P in (0,.5,1,3.7):
 for k in (.35,.7,1.4):
  print(P,k,*(round(calc(P,k,W,220)[1],5) for W in (.1,.5,1,2,5)))
for P in (.5,1,3.7):
 for k in (.35,.7,1.4):
  for w in (.5,1,2,5):
   d,x=calc(P,k,w,220)
   check(abs(x-calc(P,k,w,440)[1])<1e-7)
   if (P,k,w)==(3.7,.7,.5):
    check(abs(x+.55688)<.00002 and .70<d<.72)
print("leakage",round((sin(4*pi*10/1.561)/(4*pi*10/1.561))**2,8))
