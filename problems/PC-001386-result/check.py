def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import exp, log
# Algebraic identity with two parallel currents, a return edge and same-shore mobility.
for h in range(1,30):
    m=[F(1),F(3),F(h,10),F(2)]
    f=[F(2),F(3),F(1,3),F(-4)]
    c=[1,1,-1,0]
    D=F(h,7)
    M=sum(m)
    W=sum(x*y*z for x,y,z in zip(m,f,c))
    q=W/M
    S=D+sum(x*y*y for x,y in zip(m,f))
    check(S*M-W**2==M*D+M*sum(x*((y-q*z)**2+q*q*(1-z*z)) for x,y,z in zip(m,f,c)))
p0,p1,g,T=.4,.25,1.5,2.
r=log(p0/p1)/(g*T)
q=-log(1-r)
old=0.
for j in range(101):
    p=p0*exp(-g*r*T*j/100)
    gap=q+log((1-p)/p)
    check(old<gap and abs(g*p-g*exp(-gap)*(1-p)-g*r*p)<1e-14)
    old=gap
check(abs(p-p1)<1e-14)
print("29 exact defects and 101 waveform points passed")
