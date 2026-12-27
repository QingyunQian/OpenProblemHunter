"""Rational checks of the second-order identities and simultaneous sign bounds."""
from fractions import Fraction as F
from math import gcd
P=1
for q in range(3,13):
    P=P*q//gcd(P,q)
n=1+100*P**2
m=n+P
K=n**3

def mu(j):
    return F(4-j*j,3)

checks=0
for q in range(3,13):
    assert P%q==0 and n%q==m%q==1
    assert all(i%q for i in (n+m,2*n,2*m))
    # Multiplying C by s gives polynomials of degree at most two in x=s^2.
    for x in (F(0),F(1,2),F(1)):
        y=1-x
        assert -x*n*m+x*y+(n-y)*(m-y)==y*(n-1)*(m-1)
    # D/s and Ddot/s, with cot^2 <= q^2/4 by concavity of sine.
    assert mu(n)+mu(m)<0
    upper_D=F(q*q,4)*(n-1)*(m-1)-2*K
    upper_V=-2*K*mu(P)-F(4,9)*(n*n-1)*(m*m-1)
    assert upper_D<0 and upper_V<0
    checks+=sum(gcd(p,q)==1 for p in range(1,(q+1)//2))
print("P =",P,"n =",n,"m =",m)
print("All",checks,"reduced rotations with 3 <= q <= 12 passed simultaneous leading sign checks.")
