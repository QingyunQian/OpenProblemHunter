def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import sqrt, exp
from itertools import product
from math import pi
# c=1, common energy scale set to 1. Film moments integrated analytically.
chi=.70+.23j
n=sqrt(1+chi)
r=(n-1)/(n+1)
def fields(k,L,right=False):
 t=(1-r)/(1-r*r*exp(2j*n*k*L))
 pairs=((t,1j*n*k),(t*r*exp(2j*n*k*L),-1j*n*k))
 if right: return [(a*exp(b*L),-b) for a,b in pairs]
 return pairs
def kernel(u,v,L):
 total=0j
 for (a,x),(b,y),(c,z) in product(fields(u,L),fields(v,L),fields(u+v,L,True)):
  s=x+y+z
  total+=a*b*c*(L if abs(s*L)<1e-12 else (exp(s*L)-1)/s)
 return total
def H(k,L):
 B=min(L**.5*abs(chi)/chi.imag,(k*chi.imag)**(-.5))
 return .5*k*abs(chi)*L**.5*B
for L in (.002,.05,.25,1.,4.):
 a=[1,1,-.5]
 u=[.9,1.,1.1]
 actual=0.
 bound=0.
 for m in range(5):
  k=1.8+.1*m
  z=0j
  con=plus=0.
  for i in range(3):
   j=m-i
   if not 0<=j<3: continue
   C=a[i]*a[j]
   M=kernel(u[i],u[j],L)
   residual=(1+H(u[i],L))*(1+H(u[j],L))*(1+H(k,L))-1
   check(abs(M-L*exp(1j*k*L))<=L*residual+1e-12)
   con+=C
   plus+=abs(C)*residual
   z+=C*M
  check(abs(z)<=L*(abs(con)+plus)+1e-12)
  if m==2:check(con==0 and abs(z)<=L*plus+1e-12)
  actual+=(k/2*abs(z))**2
  bound+=(k/2*L*(abs(con)+plus))**2
 print("L",L,"film / phase-aware bound",round(actual/bound,9))
 check(actual<=bound*(1+1e-10))
 if L<.003: check(actual/bound>.94)
for b in (.25,1,1.5,2,3):
 h=min(1,b/2)
 N=5000
 val=2*h/N*sum((1-h*(i+.5)/N)**2 for i in range(N))
 check(abs(val-2*(h-h*h+h**3/3))<1e-8)
print("all output pairs and triangular bandwidth integrals passed")

# Transmission-side check on lossless films beyond the Neumann range.
for chi in (3.,8.,15.):
    n=sqrt(1+chi)
    r=(n-1)/(n+1)
    k,L=2.,1.
    q=k*chi*L/2
    check(q>=1)
    for side in (False,True):
        pairs=fields(k,L,side)
        for j in range(101):
            z=L*j/100
            F=sum(a*exp(b*z) for a,b in pairs)
            check(abs(F)<=exp(2*q).real)
            check(abs(F-exp(1j*k*(L-z if side else z)))<=q*exp(2*q).real)
print("lossless large-contrast transfer checks passed")
