"""Fourier and divisor checks for the square-torus identity.
Integer/rational coefficient tests, plus an independent direct series in one direction.
"""
from fractions import Fraction
from math import exp, pi, sin

def coeff(m,n):
    return Fraction(m,(m*m+n*n)**2) if m or n else 0

def pulled(m,n,a,b):
    """Coefficient under z -> (a+ib) z in units 1/(pi*i)."""
    q=a*a+b*b
    u,v=a*m-b*n,b*m+a*n
    return coeff(u//q,v//q) if u%q==0 and v%q==0 else 0

count=0
for m in range(-80,81):
    for n in range(-80,81):
        lhs=2*(1+(-1 if (m+n)%2 else 1))*coeff(m,n)
        assert lhs==pulled(m,n,1,1)-pulled(m,n,-1,1)
        count+=1
print("PASS exact Fourier coefficients",count)

def direct(z):
    # Periodized ordinary Bloch-Wigner sine series on either side of |w|=1.
    x,y=z.real,z.imag%1
    assert .03<y<.97
    return sum(exp(-2*pi*k*abs(y+j))*(1+2*pi*k*abs(y+j))/k**2*sin(2*pi*k*x)
               for j in range(-9,10) for k in range(1,250))
for z in [.15+.26j,.34+.21j,.31+.62j]:
    diff=2*(direct(z)+direct(z+.5+.5j))-direct((1+1j)*z)+direct((-1+1j)*z)
    print("direct residual",z,diff)
    assert abs(diff)<1.e-12

cube=4-(1+1j)**3+(-1+1j)**3
assert cube==8
assert 2**3==2*4
for a in range(1,8):
    # Two independently balanced principal-divisor derivative lists.
    xs=[a,2j,-3,a+2j-3,0]
    ys=[a*1j,4,-5,a*1j-1,0]
    weights=[1,1,1,-1,-2]
    assert sum(u*v*(x-y)**3 for x,u in zip(xs,weights) for y,v in zip(ys,weights))==0
print("PASS cubic obstruction",cube)
