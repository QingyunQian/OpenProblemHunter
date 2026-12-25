def check(value):
    if not value: raise ArithmeticError("test failed")

from math import log,exp,sqrt
def mix(V,E,s,t,N,shift=.5):
 b=197.32698*sqrt(1-(1+V/511)**-2)/E
 a=.20
 m=[(1.,s*s),(.45*(E/20),s*s+1.5**2),(.6*(1-exp(-t/10)),s*s+.8**2+.04*min(t,20))]
 S=sum(q for q,z in m)
 return [(q/(S*N),z+a*a*exp((2*j+2*shift)*log(b/a)/N)) for q,z in m for j in range(N)]
def tail(P,x):return sum(q*exp(-x*x/(2*v)) for q,v in P)
def root(P,f=.90):
 l=0;r=80
 for _ in range(38):
  x=(l+r)/2
  if tail(P,x)>1-f:l=x
  else:r=x
 return (l+r)/2
for k in ((300,20,.25,0),(300,20,.25,20),(80,20,.25,20),(300,40,.25,20),(300,20,2,20)):
 p=mix(*k,256)
 print(k,round(root(p),6),round(root(p,.99),6),round(tail(p,2),6))
 lo=mix(*k,1024,0)
 hi=mix(*k,1024,1)
 for q in (.9,.99):
  a=root(lo,q);b=root(hi,q);z=root(p,q)
  check(a<=z<=b and b-a<.08 and abs(tail(p,z)-(1-q))<1.e-8)
  print('bracket',q,round(a,4),round(b,4))
 check(abs(tail(p,0)-1)<1.e-12)
