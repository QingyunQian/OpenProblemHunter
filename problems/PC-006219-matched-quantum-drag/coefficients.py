"""Use real-space Cartesian derivatives, independent of the Fourier proof."""
from fractions import Fraction as F
from math import comb, factorial as fact
import sympy as s

x,y,z=s.symbols('x y z',real=True)
r=[x,y,z]
u=sum(t*t for t in r)
poly=0
for i in range(3):
    for j in range(3):
        g=(3*r[i]*r[j]-int(i==j)*u)/u**s.Rational(5,2)
        b=s.cancel(s.diff(g,x,2)*u**s.Rational(9,2))
        poly+=b**2
# Average x^(2i)y^(2j) on a circle and integrate rho^(2i+2j+1)/(rho^2+z^2)^9.
c=F()
for (p,q,m),a in s.Poly(poly,x,y,z).terms():
    if p%2 or q%2: continue
    i,j=p//2,q//2
    assert p+q+m==8 and int(a)==a
    ang=F(fact(p)*fact(q),4**(i+j)*fact(i)*fact(j)*fact(i+j))
    radial=F(fact(i+j)*fact(7-i-j),2*fact(8))
    c+=int(a)*ang*radial/8   # 2pi/(4pi)^2 after stripping 1/pi
assert c==F(3,16)*fact(7)/2**8
print("lateral", c, "half space", c/7)
geom=c/(7*12)
printed=F(21,1024)
intrinsic=F(45,2**7*4)
assert geom/printed==F(15,7) and 2*geom==intrinsic
print("geometry ratio",geom/printed,"combined",intrinsic/printed)
d=F(2,64)*F(1,6)*F(comb(4,2),32)*F(1,4)
te=F(1,2)*F(1,16)*F(1,6)*F(3,8)*F(1,4)
assert d==F(1,4096) and te==4*d/2
print("TE",te,"Eq.20",d/2)
assert F(3,2)*F(360,16)==F(135,4)
print("induced",63-45,"equilibrium",F(135,4),"v2",F(135,2))
