def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import sqrt
u=(1/sqrt(2),1/sqrt(2))
w=(1/sqrt(2),1j/sqrt(2))
def inner(x,y):return sum(a.conjugate()*b for a,b in zip(x,y))
def kron(x,y):return tuple(a*b for a in x for b in y)
def G(x):return (0,-1j*x[2],1j*x[1],0)
def G2(x):return (0,x[1],x[2],4*x[3])
z=[kron(x,y) for x,y in product((u,w),repeat=2)]
for n in [2,3,4,8,16,32,64,128,256]:
 m2=0j
 photons=0j
 norm=0j
 for x,y in product(z,repeat=2):
  c=inner(x,y)
  norm+=c**n
  m2+=n*inner(x,G2(y))*c**(n-1)+n*(n-1)*inner(x,G(y))**2*c**(n-2)
  photons+=n*inner(x,(0,y[1],y[2],2*y[3]))*c**(n-1)
 check(abs(norm/16-((1+inner(u,w).real*0+(inner(u,w)**n).real)/2)**2)<1e-12)
 f=4*m2/norm
 h=photons/norm
 check(abs(f.imag)+abs(h.imag)<1e-8)
 check(abs(f-(.5*n*n+5.5*n))<=50*n*n*2**(-n/2)+1e-8)
 check(abs(h-n)<=15*n*2**(-n/2)+1e-10)
 print(n,round(norm.real/16,7),round(h.real,7),round(f.real,7),6*(n+1))

from math import sin,cos,pi
for phase in (pi/6,pi/3,pi/2,2*pi/3):
    z=(1/sqrt(2),complex(cos(phase),sin(phase))/sqrt(2))
    pairs=[kron(x,y) for x,y in product((u,z),repeat=2)]
    coeff=sum(abs(inner(t,G(t)))**2 for t in pairs)
    check(abs(coeff-sin(phase)**2/2)<1e-12)
    print("quadratic coefficient",round(coeff,8))
for n in range(5):
    for k in range(n+1):
        check(4*(n-2*k)**2<=16*n)
