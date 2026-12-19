"""Additional tests of the two geometric comparisons, with exact rationals."""
from fractions import Fraction as F
from math import comb,sqrt,pi,log,exp
from itertools import product

# Entries are (coefficient, powers of r,s,u) for volume divided by (4pi/3)^2.
terms=[(1,0,6,0),(3,1,5,0),(3,0,5,1),(3,2,4,0),(9,1,4,1),
       (3,0,4,2),(6,2,3,1),(6,1,3,2)]
for r,s,u in product(range(7),repeat=3):
    A=r+u+2*s
    D=r-u
    # Integral of d (A-d)^2 (d^2+2Ad-3D^2) by degree-five exact
    # closed Newton-Cotes, on [r+u,A].
    def integrand(d):return d*(A-d)**2*(d*d+2*A*d-3*D*D)
    integral=F(2*s,90)*sum(c*integrand(r+u+F(s*j,2))
                              for j,c in enumerate((7,32,12,32,7)))
    if F(3,16)*integral!=sum(c*r**a*s**b*u**d for c,a,b,d in terms):
        raise ArithmeticError("lens")
def moment(k):return F(1,comb(k+5,5))
def step(v):
    return [sum(c*moment(b)*moment(d+j)*x for c,a,b,d in terms
                for j,x in enumerate(v) if a==i) for i in range(3)]
v=[F(1)]*3
for _ in range(12):v=step(v)
upper=max(y/x for x,y in zip(v,step(v)))
lo=3/(4*pi*sqrt(float(upper)))
# One-site comparison by disjoint cylinders of radius b.
b=F(5,32)
# beta(3/2,5) by integration
beta=sum((-1)**k*comb(4,k)*F(2,3+2*k) for k in range(5))
# Effective volume is pi times the square root of this rational.
vol2=(20*b*b*beta)**2*b*(1-2*b)**11
hi=log(2)/(pi*sqrt(float(vol2)))
print("343 exact lens integrals; operator bound",float(upper))
print("beta",beta,"volume-square/pi^2",vol2)
print("eta bounds",lo,hi,"void bounds",exp(-pi*hi/42),exp(-pi*lo/42))
print("directed rational checks with pi<22/7, pi>3.14, log 2 <0.694")
if (F(4,3)*F(22,7)*F(188,100))**2*upper>=1:raise ArithmeticError
if F(122*314,100)**2*vol2<=F(694,1000)**2:raise ArithmeticError
if sum(F(694,1000)**j / __import__("math").factorial(j) for j in range(6))<=2:
    raise ArithmeticError
print("1.88 < eta_c < 122 verified")
