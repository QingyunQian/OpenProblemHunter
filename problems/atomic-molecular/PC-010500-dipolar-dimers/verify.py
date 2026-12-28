"""Standard-library verification of strong-coupling estimates."""
from math import sqrt, cos
from itertools import product
J,V=1.,.5
A=.75*J-V
d=V-.25*J
gap=A*(1-2**-1.5)/2
t=.000001
q=4*t/(gap-4*t)
assert q<1/8 and 4*t<d/(4*13**3)
for r in range(4,101):
    assert 4*t*q**(2*r-2)<d/(4*(4.5*(r+1))**3)
print("gap %.10g tail ratio %.10g small-separation margin %.9g"%(gap,q,d/(4*13**3)-4*t))
D1=A*(1-1/8)
D2=A*(1-2**-1.5)
invM=1/D1+4/D2
print("second-order binding coefficient",4*invM,"inverse mass/t^2",invM)
# Relative lattice in a box. Work in the positive sign convention for -H.
def lowest(t,k,R=6):
    hops=[(dx,dy,2*t*cos(k*dx/2)) for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]]
    sites=[(x,y) for x,y in product(range(-R,R+1),repeat=2) if x or y]
    v={p:1. if sum(a*a for a in p)==1 else 0. for p in sites}
    for _ in range(90):
        z={(x,y):A*v[x,y]/(x*x+y*y)**1.5+
           sum(w*v.get((x+dx,y+dy),0.) for dx,dy,w in hops) for x,y in sites}
        norm=sqrt(sum(a*a for a in z.values()))
        v={p:a/norm for p,a in z.items()}
    return norm
for tau in (.002,.001,.0005):
    E=lowest(tau,0.)
    assert abs(E-lowest(tau,0.,8))<1.e-12
    # Along (k,0), use exact 2x2 second-order eigenvalue below instead
    # of extracting curvature by iterating a nearly degenerate power method.
    print("t",tau,"binding correction/t^2 %.9f"%((E-A)/tau**2))
assert abs((E-A)/(4*invM*tau**2)-1)<1.e-3
def shift(k):
    c=cos(k/2)
    x=4*c*c/D1+8/D2
    y=4/D1+8*c*c/D2
    return .5*(x+y+sqrt((x-y)**2+4*(8*c/D2)**2))
k=1.e-3
assert abs(2*(shift(0)-shift(k))/k**2-invM)<1e-4
