"""Symbolic checks in radial normalization (twice the kinetic energy)."""
import sympy as s
r=s.Symbol("r",positive=True)
w,u,v=[s.Function(t)(r) for t in ("w","u","v")]
d=lambda f:s.diff(f,r)
# Difference of two radial equations.
assert s.simplify(d(u**2*d(v/u)) - (u*d(d(v))-v*d(d(u))))==0
# Euler operator applied to a normalized component.
assert s.expand(d(d(w*u))/w-u*d(d(w))/w-2*d(w)/w*d(u)-d(d(u)))==0
# density loss from modulation with a new orbital g
g=s.Function("g")(r)
h=g**2/(2*w**2)
assert s.simplify(-2*(h*d(w)**2 + d(h)*w*d(w)) - (g**2*d(d(w))/w - d(g**2*d(w)/w)))==0
for a in [s.Rational(3,4),s.Rational(-1,2)]:
    c=a*(a-1)+2*a
    assert c<2
    print("power",a,"radial coefficient",c)
z=s.symbols("Z",positive=True)
f=r*s.exp(-z*r)
assert s.simplify(d(d(f))/f+2*z/r-z**2)==0
print("Wronskian, normalization, modulation and hydrogenic cusp passed")
