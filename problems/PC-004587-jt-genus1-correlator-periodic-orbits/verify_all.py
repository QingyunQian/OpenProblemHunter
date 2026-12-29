from math import pi,sqrt
from fractions import Fraction as F
from itertools import permutations
def det(A):
    return sum((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])*
               A[0][p[0]]*A[1][p[1]]*A[2][p[2]] for p in permutations(range(3)))
def B(x,y,z=pi**2):
    return 2*(x*x+x*y+y*y)+4*z*(x+y)+3*z*z
t=[F(1,3),F(1),F(5,2)]
expected=-8*((t[1]-t[0])*(t[2]-t[0])*(t[2]-t[1]))**2
# Both sides are polynomials of degree <=6 in z.
for z in range(7):
    assert det([[B(x,y,z) for x in t] for y in t])==expected
print('Vandermonde test determinant',expected)
r=[]
for a,b in ((1.,1.),(2.,2./3)):
    assert abs(1/a+1/b-2)<1e-14
    # moments of exp(-x/a) dx in the squared-length variable
    u,v,w=a,a*a,2*a**3
    U,V,W=b,b*b,2*b**3
    value=(3*pi**4*u*U+4*pi**2*(v*U+u*V)+w*U+2*v*V+u*W)/12
    assert abs(value-a*b*B(a,b)/12)<1e-12
    r.append(value)
    print('temperatures and rescaled target',a,b,value)
print('minimum max error for diagonal measures',abs(r[1]-r[0])/2)
