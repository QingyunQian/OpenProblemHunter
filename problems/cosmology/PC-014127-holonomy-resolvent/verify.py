"""Independent symbolic row checks, holonomy polynomial identity and packet bound."""
import sympy as s
v, a, x, P = s.symbols("v a x P", positive=True)
c = s.cos(2*x)
f = s.Function("f")(c)
G = s.sin(x)**2/a**2
C = -3*v*G + P**2/(2*v)
A = 3*G+P**2/(2*v**2)
p = v**s.Rational(2,3)
d, b = P/v, s.sin(2*x)/a
h = (C-P*d)/2
e = -s.sqrt(p)*f/2
g = 4*c/v
U = -s.sqrt(p)*(f/4+a*a*A*s.diff(f,x)/(-2*s.sin(2*x))/2)
def B(z):
    return a*(s.diff(C,x)*s.diff(z,v)-s.diff(C,v)*s.diff(z,x))/2
rows = [2*h+P*d-C, B(h)+3*b*P**2/(4*v), B(e)+b*U, B(b)+g*h/2,
        g*e+2*c*f/p, B(d)-3*b*P/(2*v), s.sqrt(p)*c*f*d-P*c*f/p]
for z in rows:
    assert s.simplify(s.trigsimp(z)) == 0
print("PASS 7 symbolic bracket coefficients for arbitrary f")
z = s.Symbol('z')
for j in range(1,41):
    fj = z*sum((1-z*z)**i for i in range(j))
    assert s.expand(z*fj-1+(1-z*z)**j) == 0
print("PASS 40 exact finite-holonomy identities")
# normalized dx measure on the circle. Product defect has integral
# 2*pi*binomial(2j,j)/4**j, hence O(j**-1/2).
from math import comb, pi
for j in [4,16,64,256,1024,4096]:
    defect = 2*pi*(comb(2*j,j)/4**j)
    assert defect < 2*pi/j**0.5
    print(j, "defect integral divided by packet width", round(defect*j**0.25,6))
