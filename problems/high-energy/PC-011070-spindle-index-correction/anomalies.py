"""Two checks for PC-11070. One formal degree counts one Chern class."""
from fractions import Fraction as F
from cmath import exp, pi
from itertools import product
from math import gcd

def bulk(m,n,A,B,x,j,p):
    a,b = F(1,n),F(1,m)
    def U(z):
        y = x+z*j/2
        return A*y**3/6 - B*y*(p+z*z*j*j)/24
    val = (U(a)-U(b))/j
    rr = A*(a-b)/2
    rj = (A/8-B/24)*(a*a-b*b)
    jj = (A-B)*(a**3-b**3)/24
    grav = B*(a-b)/2
    assert val == rr*x*x/2 + rj*x*j + jj*j*j/2 - grav*p/24
    if not B and A:
        assert 3*(rr-rj*rj/jj) == 3*A*(a-b)**3/(8*(a*a+a*b+b*b))
    return val

def poles(m,n,q,x,j,p):
    k = (q*(m-n)-(m+n))/2
    assert k.denominator == 1
    out = 0j
    for d,other,sgn in [(n,m,1),(m,n,-1)]:
        if d == 1:
            continue
        ell = (int(k)*next(t for t in range(1,d) if other*t%d == 1))%d
        w = sgn*j/d
        X = q*x+(q-sgn)*j/(2*d)
        for s in range(1,d):
            z = exp(2j*pi*s/d)
            r = 1/z
            h = 1-r
            out += z**ell/d*((X**2/2-p/24)/h-X*r*w/h**2
                             +r*(1+r)*w*w/(2*h**3))
    return out

resid = 0
count = 0
for m,n in [(7,1),(11,5),(13,7),(17,5)]:
    assert gcd(m,n) == 1 and (m-n)%6 == 0
    for x,j,p in product(map(F,[-2,0,1]),map(F,[-1,1,3]),map(F,[0,5])):
        for A,B in [(F(0),F(1)),(F(1),F(0)),(F(8,9),F(0))]:
            bulk(m,n,A,B,x,j,p)
        for q in [F(1),F(-1,3)]:
            # Check each adjoint weight separately, before summing over charges.
            y = bulk(m,n,q**3,q,x,j,p)
            resid = max(resid,abs(y+poles(m,n,q,x,j,p)))
            count += 1
print("bulk coefficients and cubic extremum: exact")
print("charge-resolved cancellation tests",count,"maximum absolute residual",resid)
assert resid < 1e-10
