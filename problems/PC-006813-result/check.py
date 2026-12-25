def check(value):
    if not value: raise ArithmeticError("test failed")

from random import Random
from math import asin,exp,pi,sin,cos,sqrt
from bisect import bisect_left
from functools import lru_cache
rng=Random(6813)
V=(.92,-.92,.38,-.38)
truth=[.04*(-1)**(i//3)+.012*((i*7)%5-2) for i in range(16)]
# independent Poisson counts. Omitted tails below floating point precision
def table(m):
 p=exp(-m)
 c=[p]
 for k in range(1,600):
  p*=m/k
  c.append(c[-1]+p)
  if k>m and p<1e-19:break
 check(c[-1]>1-2e-13)
 c[-1]=1.
 return c
@lru_cache(maxsize=100000)
def fit(c):
 a,b,g,h=c
 n=sum(c)
 x=V
 z=sum(x[i]*c[i] for i in range(4))*4/(n*sum(v*v for v in x))
 A=V[0]*(a-b)
 B=V[0]**2*(a+b)
 C=V[2]*(g-h)
 D=V[2]**2*(g+h)
 def score(y):
  return (A-B*y)*(1-V[2]**2*y*y)+(C-D*y)*(1-V[0]**2*y*y)
 if score(1)>=0:y=1
 elif score(-1)<=0:y=-1
 else:
  l,r=-1.,1.
  for _ in range(33):
   y=(l+r)/2
   if score(y)>0:l=y
   else:r=y
  y=(l+r)/2
 return asin(min(1,max(-1,z))),asin(y)
def run(dose,f,n=2400):
 data=[]
 conn=1.
 ave=0.
 info=0.
 for i in range(1,16):
  mu=2*dose*((1-f) if i%2 else f)
  delta=truth[i]-truth[i-1]
  u=sin(delta)
  info+=mu*sum(v*v*cos(delta)**2/(1+v*u) for v in V)/4
  data.append((delta,[table(mu*(1+v*u)/4) for v in V]))
  conn*=1-exp(-mu)
  ave+=conn/15
 stats=[0.]*6
 for _ in range(n):
  e=t=x=y=g=0.
  for idx,(delta,tabs) in enumerate(data):
   c=tuple(bisect_left(b,rng.random()) for b in tabs)
   if not any(c):
    x+=(15-idx)*pi*pi/3
    y+=(15-idx)*pi*pi/3
    break
   a,b=fit(c)
   e=(e+a-delta+pi)%(2*pi)-pi
   t=(t+b-delta+pi)%(2*pi)-pi
   x+=e*e
   y+=t*t
   g+=cos(t)
  for j,z in enumerate((x/16,y/16,g/15)):
   stats[j]+=z/n
   stats[3+j]+=z*z/n
 se=[sqrt(max(0,stats[3+i]-stats[i]**2)/(n-1)) for i in range(3)]
 for j in (0,1):
  check(stats[j]+6*se[j]+1e-10>=15/16*(1-ave)*pi*pi/3)
 check(abs(stats[2])<=ave+6*se[2]+1e-10)
 print('%5g %.2f %.5f %.5f %.4f %.4f %.4f %.4f %.3f'%(dose,f,ave,conn,sqrt(stats[0]),sqrt(stats[1]),stats[2],max(se),info))
print('dose bridge_fraction mean_connected endpoint_connected projection_RMS likelihood_RMS likelihood_cos max_SE_of_MSE_or_cos total_edge_FI')
for alpha,f in [(.5,.05),(.5,.2),(.5,.5),(.2,.5),(.05,.5)]:
 V=tuple(2*sqrt(alpha*(1-alpha))*v for v in (.92,-.92,.38,-.38))
 fit.cache_clear()
 print('beam split',alpha)
 for d in (.125,1,4,16,64):
  run(d,f)

print('additional equal-fluence runs, 4800 trials, last column total information')
for o in (.50,.40,.30,.218):
 V=tuple(2*o*v for v in (.92,-.92,.38,-.38))
 fit.cache_clear()
 print('amplitude overlap',o)
 for d in ((2,3,4,5,6,7,8,9,10,12,14) if o>=.4 else (6,8,10,12,14,16,18,20,22,24,26,28,32,36)):
  run(d,.5,n=4800)
floor=sum((p-truth[0])**2 for p in truth)/16
for m in (1,4,16):
 print('snapshots',m,'averaged principal phase RMS %.6f'%sqrt(15*pi**2/48/m+floor),'constant-fill RMS %.6f'%sqrt(floor))
