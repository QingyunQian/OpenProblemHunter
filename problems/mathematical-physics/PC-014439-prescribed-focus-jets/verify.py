"""Test linear normal forms, finite-part scaling, and nontrivial jet transport."""
from math import sqrt, asinh, log
from fractions import Fraction as Q

for n in range(1,101):
    x,y,u,v=(n%7-2,n%5-1,n%11-2,n%13-7)
    z1,z2=complex(x,u),complex(y,v)
    p=-1j*(z1-1j*z2)/sqrt(2)
    q=(z1+1j*z2)/sqrt(2)
    assert abs((abs(p)**2-abs(q)**2)/2-(x*v-y*u))<1e-11
    assert abs((p*q).real-(x*u+y*v))<1e-11
print("PASS 100 unitary normal-form fixtures")

def finite_part(a,s,G,dy,c):
    d=sqrt(s*s+G*G)
    return dy*(asinh(c*a/d)+log(d))
for a in (1,.125,.0078125):
    for dy in (.3,1,2):
        got=finite_part(a,1.e-12,2.e-12,dy,.25)
        assert abs(got-dy*log(2*.25*a))<1.e-12
    print("core scale",a,"finite derivative",finite_part(a,1.e-12,2.e-12,1,.25))

# Rational transition germs g_j(s,r) = c_j*r + d_j*s + e_j*s^2.
fixtures=[(Q(1),Q(0),Q(0)),(Q(3,2),Q(-5),Q(2,7)),(Q(1,3),Q(11),Q(-7,5))]
def E(j,s,r):
    c,d,e=fixtures[j]
    return c*r+d*s+e*s*s
def inv(j,s,r):
    c,d,e=fixtures[j]
    return (r-d*s-e*s*s)/c
def transition(i,j,s,r):
    return E(j,s,inv(i,s,r))
def S(s,r):
    return 13*s-5*r+7*s*r+3*r*r
def Sj(j,s,y):
    return S(s,inv(j,s,y))
for s in [Q(1,2),Q(-1,7),Q(0)]:
    for r in [Q(1,8),Q(3),Q(0)]:
        for i in range(3):
            for j in range(3):
                y=transition(i,j,s,r)
                assert Sj(i,s,r)==Sj(j,s,y)
                for k in range(3):
                    assert transition(j,k,s,y)==transition(i,k,s,r)
print("PASS three-chart action transport and transition cocycles")
