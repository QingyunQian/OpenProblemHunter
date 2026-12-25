def check(value):
    if not value: raise ArithmeticError("test failed")

from math import log,exp,sqrt
def need(det,T,d0):
 return -log((T*T-4*det)/(T*T-4*d0))
v=10**(-1.1)
D=.74**-2
T=v+D/v
for d0 in [1,1.24**2]:
 L=need(D,T,d0)
 print(T,L,L*1.2**4,need(16,50,2)/L)
 print('maximum det',2+(50**2-8)/4*(1-exp(-L*1.2**4)))
 check(L*1.2**4<need(16,50,2))
 check(sqrt(2+(50**2-8)/4*(1-exp(-L*1.2**4)))<3.18)
for x in (1e-6,.001,.1,1,20,100):
 for r in (1.01,1.2,2,5):
  check(log(1+x*r**4)<=r**4*log(1+x)+1e-12)

r=300/250
L=need(D,T,1.)
newmax=sqrt(2+(50**2-8)/4*(1-exp(-L*r**8)))
check(4.31<newmax<4.312)
for a in (1.e-7,.001,.1,1.,100.):
    check(log(1+a*r**8)<=r**8*log(1+a)+1.e-12)
print('angle-level bound %.8f, cycles %.6f to %.6f'%(newmax,175e3*250e-9,370e3*300e-9))
