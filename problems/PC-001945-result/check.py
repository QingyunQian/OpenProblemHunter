def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp
from math import sin,cos,pi
s1=sin(pi/3)**2
s2=sin(pi/4)**2
C=cos(pi/3)
N=50
K=range(-N//2+1,N//2+1)
F=range(-12,13)
rho=len(F)/N
check(rho==.5)
for t in (0.,.5,1.,2.,4.,8.,16.):
 def propag(r,k):return exp(1j*(2*pi*k*r/N+2*t*cos(2*pi*k/N)))
 total=0
 for r in range(N):
  u=sum(propag(r,k) for k in K)/N
  h=sum(propag(r,k) for k in F)/N
  g=rho-2*(1-C)*(u.conjugate()*h).real+(1-C)**2*rho*abs(u)**2
  check(abs(g-sum(abs(propag(r,k)-(1-C)*u)**2 for k in F)/N)<1e-12)
  p1=rho*s1
  p2=g*s2
  joint=s1*s2*(rho*rho-abs(h)**2)
  # independent two-fermion exterior product norm
  det=sum(abs(propag(r,k)-propag(r,l))**2 for k in F for l in F if k<l)/N**2
  check(abs(s1*s2*det-joint)<1e-12)
  check(-1e-12<=joint<=min(p1,p2)+1e-12)
  check(p1+p2-joint<=1+1e-12)
  total+=g-rho
  if r in (1,3,7,12) and t in (0,1,4,8):
   print(r,int(t),round(p2,8),round(joint,8),round(joint-p1*p2,8))
  if t==0 and r:check(abs(p2-rho*s2)<1e-12)
 check(abs(total+p1)<1e-12)
print("integrated depletion and exterior products passed")

from math import pi,cos
n=.5+1/pi
h=.25+1/pi
for N in [1000,10000]:
    # half filling, antiperiodic momentum grid
    def C(r):return sum(cos(2*pi*(i+.5)*r/N) for i in range(-N//4,N//4))/N
    a=C(0)+C(1)
    b=(C(0)+2*C(1)+C(2))/2
    shift=-b+a/4
    check(abs(a-n)<1/N**2 and abs(b-h)<1/N**2)
    check(abs(shift+1/8+3/(4*pi))<1/N**2)
    check(abs(a*a-b*b-a*(a+shift)+(b-.5*a)**2)<1.e-12)
    print('two-site N',N,'initial %.8f change %.8f joint %.8f'%(a,shift,a*a-b*b))
