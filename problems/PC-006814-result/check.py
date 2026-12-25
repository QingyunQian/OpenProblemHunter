def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sin,cos,sqrt,log
from random import Random
from cmath import exp
rng=Random(6814)
N=16
points=[(i,j) for i in range(4) for j in range(4)]
masks=[('corner',[(0,0),(1,0),(0,1)]),('square',[(0,0),(1,0),(0,1),(1,1)]),('row',points[:4]),('two rows',points[:8]),('parity',[(i,j)for i,j in points if (i+j)%2==0]),('three rows',points[:12]),('ideal',points)]
trials=240000
s={m:0 for m in [3,4,8,12,16]}
for j in range(trials):
 z=0
 for r in range(1,N):
  t=rng.random()*2*pi
  z+=complex(cos(t),sin(t))
  if r+1 in s: s[r+1]+=min(1,abs(z)**2)
K={m:s[m]/trials for m in s}
err=sqrt(log(2*len(s)/1e-6)/(2*trials))
check(abs(K[3]-(4/3-sqrt(3)/pi))<err)
print('kappa',[(m,round(k,6)) for m,k in K.items()],'simultaneous bound',round(err,7))
for name,M in masks:
 m=len(M)
 vals=[1-abs(sum(exp(2j*pi*(a*i+b*j)/4) for i,j in M))**2/m**2 for a,b in points[1:]]
 check(abs(sum(vals)-N*(m-1)/m)<1e-10)
 if min(vals)<1e-9:
  print(name,'null',sum(t<1e-9 for t in vals))
  continue
 mult=2*(m-1)/m*sum(1/v for v in vals)/len(vals)
 ratio=mult/K[m]
 check(ratio+1e-10>=2*(N-1)/N/K[m])
 C=0.5
 vz=(1-2*C**2+2*C**4)/(4*C**4)*(N-1)
 dc=(N-1)/4
 direct=sum(N*(m-1)/(2*K[m]*m*v) for v in vals)/N
 check(abs(direct/dc-ratio)<1e-12 and abs(direct/vz-ratio/10)<1e-12)
 full=(N-1)**2/(2*N*K[N])
 doses=[direct/base*loss for base in (vz,dc,full) for loss in (1,N/m)]
 if m==N: check(abs(doses[-1]-1)<1e-12)
 if name=="two rows":
  check(doses[1]*K[m]/(K[m]-err)<1<doses[2]*K[m]/(K[m]+err))
 print(name,'paper, DC, full phase (each delivered, upstream)',*(round(t,7) for t in doses))
# Independently form detector derivatives for a finite set of irregular probes
for name,M in masks:
 m=len(M)
 phases=[exp(2j*pi*rng.random()) for _ in M]
 total=0
 for a,b in points:
  z=[e*exp(-2j*pi*(a*i+b*j)/4) for e,(i,j) in zip(phases,M)]
  S=sum(z)
  pp=abs(S)**2/(N*m)
  total+=pp
  deriv=[-2*(S.conjugate()*v).imag/(N*m) for v in z]
  check(abs(sum(deriv))<1e-12)
  for t,v in enumerate(z):
   h=1e-5
   d=(abs(S+v*(exp(1j*h)-1))**2-abs(S+v*(exp(-1j*h)-1))**2)/(2*h*N*m)
   check(abs(d-deriv[t])<2e-9)
 check(abs(total-1)<1e-12)
