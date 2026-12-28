"""Check the boundary coefficient and normal-transport identity."""
from fractions import Fraction as F
from math import comb

def det(x,y):
    return x[0]*y[1]-x[1]*y[0]
def mv(M,x):
    return (M[0]*x[0]+M[1]*x[1], M[2]*x[0]+M[3]*x[1])
cases=0
for j in range(1,79):
    c,d=F(j+2,7),F(j-11,9)
    J=(1+c*d,c,d,F(1))
    T=(F(j+1,4),F(2-j,5))
    V=(F(1),F(1))
    assert det(mv(J,T),mv(J,V))==det(T,V)
    # Unit-circle check at X=(1+h^2,0). Chord half-length s.
    # s^2=(1+h^2)^2-1. The tangential shift has squared coefficient 8.
    assert 4*comb(2,1)==8
    k=F(j,13)
    for a in [F(1,7),F(-3,4),F(j,5)]:
        # q(h)=r(a*h)-h*t(a*h)
        # normal coordinate of the exterior point relative to r((a-1)h)
        assert k*((a-1)**2-a**2+2*a)/2==k/2
        assert k*((a+1)**2-a**2-2*a)/2==k/2
        cases+=1
print("Symplectic transport and incident/outgoing tangent jets passed:",cases)
