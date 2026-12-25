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

# Egerton radial kernel as a second positive Gaussian mixture.
def eg(V,E,s,t,n,extend=False):
    a=.20
    b=197.32698*sqrt(1-(1+V/511)**-2)/E
    ymax=9 if extend else 8
    umax=26 if extend else 22
    m=[(1.,s*s),(.45*(E/20),s*s+1.5**2),(.6*(1-exp(-t/10)),s*s+.8**2+.04*min(t,20))]
    qsum=sum(q for q,v in m)
    p=[]
    for j in range(n):
        x=(j+.5)/n
        y=ymax*x*x
        for k in range(2*n):
            u=umax*(k+.5)/(2*n)
            w=x*exp(-y*y-a*a*(exp(u)-1)/(b*y)**2)
            if w<1.e-25:continue
            p.append((w,(b*y)**2*exp(-u)/2))
    norm=sum(w for w,v in p)
    return [(w*q/(norm*qsum),v+z) for w,v in p for q,z in m]
prev=None
for n,ext in ((80,False),(160,False),(240,True)):
    p=eg(300,20,.25,20,n,ext)
    check(abs(tail(p,0)-1)<1.e-10)
    now=root(p),root(p,.99),tail(p,2)
    print('Egerton n',n,'R90 %.7f R99 %.7f Q(2) %.7f'%now)
    if prev and ext:check(max(abs(x-y) for x,y in zip(prev,now))<.002)
    prev=now

direct=[(1/1024,.25**2+.2**2*exp((2*j+1)*log(197.32698*sqrt(1-(1+300/511)**-2)/20/.2)/1024)) for j in range(1024)]
print("Gaussian control, direct only R90 %.5f"%root(direct))
