def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,sqrt,atan2,pi
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def vec(r,t): return (r*cos(t),r*sin(t),1.)
for g in (1.01,1.25,sqrt(2)):
    s=0.
    for layer in range(400):
        t=pi*layer/27
        r=sqrt(s)
        m=sqrt(s+g*g)
        w=[x/m for x in (r*cos(t),r*sin(t),g)]
        v=[-sin(t),cos(t),0]
        bad=(g*cos(t)/m,g*sin(t)/m,-r/m)
        B=[bad]+[[(x+k*y)/sqrt(2) for x,y in zip(w,v)] for k in (-1,1)]
        check(all(abs(dot(u,z)-int(i==j))<1e-12 for i,u in enumerate(B) for j,z in enumerate(B)))
        for e in (.01,-.21,.3):
            q=vec(r,t+e)
            p=dot(bad,(q[0],q[1],g))**2/((2+g*g)*(1+s))
            check(p<=e**4/(4*(1+s))+1e-26)
        s=1+2*s/(g*g)
        for x in B[1:]:
            check(abs((x[0]**2+x[1]**2)/x[2]**2/s-1)<1e-12)
    check(s>=399.99)
    print("400 split levels verified at gamma %.8f"%g)
# Conservative rational envelope using pi^4<100, H_n<=1+ceil(log_2 n).
from fractions import Fraction as F
for M in [16,64,256,1024]:
    N=M**4
    bound=F(50*(1+(N-1).bit_length()),M**3)+F(2*M,N+1)
    check(bound<1)
    print("M",M,"upper envelope %.9g"%bound)
