def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import isqrt
K=F(2235,1000)
C=F(158,100)
def root(x):
 return F(isqrt(x.numerator*10**24//x.denominator)+1,10**12)
def atomic(b,h,m,N=4096):
 b,h,m=map(F,(b,h,m))
 R=h*h
 def w(u):return 1-b*u*u-(m if u>=h else m*u*u/R*(3-2*u/h))
 if 1/(b-C**2/(4*K))>16: raise ValueError
 S=F()
 for i in range(4*N):
  u=F(i,N)
  v=u+F(1,N)
  A=w(u)
  B=C*v
  if A+B**2/(4*K)<=0: continue
  z=(4*B+root(16*B**2+60*K*A))/(10*K)
  # at critical root z0 the value is z0^4(2K z0-B)/3
  S+=z**4*(2*K*z-B)/3
 return 8*F(355,113)*S/N+3*m*m/(4*R)
# Machin bounds for pi
def at(d,n):return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))
pi=F(314159,100000)
check(pi<16*at(5,10)-4*at(239,9)<16*at(5,9)-4*at(239,10)<F(355,113))
check(K**3<F(3,10)**3*(3*pi*pi/F("1.456"))**2)
rows=[('1.055','.75','.45','1.055'),('.8','.8','.55','1.181'),('.55','.9','.72','1.345')]
for a,b,c,d in rows:
 Q=atomic(a,b,c)
 check(Q<F(d))
 print("Atomic upper ceiling in millionths", -((-Q.numerator*10**6)//Q.denominator))
for n in range(3,8):
 for p in range(2,9-n):
  check(min(n*F(a)+p*F(d) for a,b,c,d in rows)<F("1.19")*(n+p-1))
check(F("1.055")*9<8*F("1.19"))
check(F(".4995")<F("1836.15")/(2*(1+F("1836.15"))))
from fractions import Fraction as F
def verify(u,p,n,target):
 u=F(u);target=F(target)
 # r = u*x/(1-x), s analogously
 def grid(a,b):
  A=F(1)-a;B=F(1)-b
  D=lambda x: x*x+(1-x)**2
  m=F(1,2) if a<=F(1,2)<=b else min(D(a),D(b))
  f=lambda x:(1-x)**2/D(x)
  return f(b),f(a),f(a)**2/2+b*A*(1+f(a))/(u*m)
 stack=[((F(0),F(1)),(F(0),F(1)),(F(-1),F(1)))]
 count=0
 while stack:
  count+=1
  I,J,T=box=stack.pop()
  if I[0]>J[1]:continue
  a,b=T
  g,h,x=grid(*I);i,j,y=grid(*J)
  cross=(h*j if b>=0 else g*i)*b
  q=(x+y+(p-1)*cross)*p*n-2*(n+p-1)*target
  if q<=0:continue
  if J[1]<1 and I[1]<1:
   r=u*I[0]/(1-I[0]);R=u*I[1]/(1-I[1])
   s=u*J[0]/(1-J[0]);S=u*J[1]/(1-J[1])
   d2=max(v*v+w*w-2*v*w*a for v in (r,R) for w in (s,S))
   if q*q*d2<=(p*(p-1))**2:continue
  k=max(range(3),key=lambda k:(box[k][1]-box[k][0])/(5 if k==2 else 1))
  l,r=box[k];m=(l+r)/2
  if r-l<F(1,10**9):raise ArithmeticError(box)
  for x in [(l,m),(m,r)]:stack.append(box[:k]+(x,)+box[k+1:])
 print(u,p,n,target,count,flush=True)
for args in [('1.4',3,1,'.45'),('1.4',2,2,'1.12'),('.85',3,2,'1.12'),('.85',4,2,'1.12'),('.85',5,2,'1.12'),('.85',6,2,'1.12'),('1.32',2,1,'.4995')]:verify(*args)
