def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
from cmath import exp
for s,u,t,v in product(range(2),repeat=4):
    def d(a,b):
        return (-1)**(a*v+u*b)*exp(1j*2**.5*u*v)
    check(abs(d(1-s,1-t)-(-1)**(v+u)*d(s,t))<1e-14)
for n in range(16,260,2):
    m=n//8
    p={(0,1,'X'),(0,-1,'X')}
    for j in range(m):
        p ^= {(x,-a,'Z') for x,a,o in p if o=='X'}
        p={(x+a,a,o) for x,a,o in p}
    check(p=={(m,1,'X'),(-m,-1,'X')}|
          {(a*(2*j-m),-a,'Z') for j in range(m) for a in (-1,1)})
q=16
check(F(q*q*(q*q-1),q**4-1)==F(256,257))
print("16 collision inputs, 122 open chains, front bias 255/257")

from math import cos,sin,sqrt
from cmath import exp
theta=sqrt(2)
# Off-diagonal u flip elements for the two v sectors, after stripping Z_t
A=[[exp(1j*theta*(1-2*u)*v) for u in range(2)] for v in range(2)]
s=sum(x.conjugate()*y for x,y in zip(*A))/2
check(abs(s-cos(theta))<1e-14)
check(abs(1-abs(s)**2-sin(theta)**2)<1.e-14 and abs(s)<1)
print('alternative squared weights %.9f %.9f'%((1+abs(s))/2,(1-abs(s))/2))
