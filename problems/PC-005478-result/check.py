def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,tanh,exp
T=273.16;kb=1.380649e-23;e=1.602176634e-19
eps=88*8.8541878128e-12
n=3.4e-8*1000*6.02214076e23
k=sqrt(2*n*e**2/(kb*T*eps));D=eps*k
C=.05;V=.005
def evalh(h,s):
 a=tanh(h*k/2)
 y=D*a**s
 yp=y*s*k*(1-a*a)/(2*a)
 g=V*V*(C*D/(C+D)-C*y/(C+y))
 p=V*V*yp*(C/(C+y))**2
 w=(h-1.e-9)/3.e-10
 f=-.0001*exp(-w*w/2)
 return f+g,w*f/3.e-10+p,g,p
print(1/k,D)
for s in (1,-1):
 l=9.e-10;r=1.1e-9
 for j in range(64):
  m=(l+r)/2
  if evalh(m,s)[1]>0:l=m
  else:r=m
 print(s,round((m-1.e-9)*1e15,6),round(evalh(m,s)[2]*1e10,6))
 check(abs(evalh(m,s)[1])<1.e-6)
 check(evalh(m-1e-12,s)[1]>0>evalh(m+1e-12,s)[1])
 for h in (1.e-9,2.e-8,1.e-6):
  d=h*1e-5
  p=(evalh(h-d,s)[2]-evalh(h+d,s)[2])/(2*d)
  check(abs(p-evalh(h,s)[3])<1.e-5*abs(p)+1e-8)

vt=kb*T/e
a=.005/vt
d=(sqrt(1+2*a*a)-1)/(2*a)
check(0<d<.5 and abs(vt*d/(.5-d*d)-.005)<1.e-13)
print("thermal voltage mV and compensating difference",vt*1000,d)
for C in (.01,.05,.10):
    changes=[]
    for V in (.005,.010,vt):
        changes.append(-1e6*evalh(1.e-9,-1)[2])
    check(abs(changes[1]-4*changes[0])<1.e-12)
    print('capacitance',C,'deepening percent %.5f %.5f %.5f'%tuple(changes))
