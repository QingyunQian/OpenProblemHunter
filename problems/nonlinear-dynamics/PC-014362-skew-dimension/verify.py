"""Exact geometry, cone, entropy-regime and transversality checks."""
from fractions import Fraction as F
r,a,b,d = F(1,5),F(8,25),F(4,25),F(1,100)
rho,lo = a+d,b-d
c = F(9,20)
starts=[F(1+10*i,40) for i in range(4)]
assert all(0 < x < x+r < 1 for x in starts)
assert all(x+r < y for x,y in zip(starts,starts[1:]))
assert 2*c*c < (1-rho)**2 and c>rho
assert rho< F(1,2) and r*rho/lo<1
m=F(1,10)
assert d+b*m < m*(a-d*m)
assert a-d*m > F(1,4) and a*b<F(1,4)
assert a*b>d*d
# A(0)A(1) and A(1)A(0) differ in entry (1,1) by d^2
assert d*d>0
print("PASS: bunching",r*rho/lo,"translation margin",2-2*rho/(1-rho),
      "cone factor",a-d*m,"det upper bound",a*b)
