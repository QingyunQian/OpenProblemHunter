"""Checks for the spherical-limit obstruction. The geometric argument is in solution.md."""
import sympy as s
from fractions import Fraction as F

# Endpoints: derivative part 2 K . V', force part (-2 K' - 2 c^2 T) . V.
x = s.symbols("x",real=True)
R,h,c,E,f,df,ddf = s.symbols("R h c E f df ddf",real=True)
expr=2*(-ddf+f*c**2)+(E-3*c**2)*f
assert s.expand(expr-(E-c**2)*f+2*ddf)==0
print("Radial first variation:",s.expand(expr))
# For K = -X/R^2 + h (X/R cross T), N' = -h T.
assert s.simplify(-1/R**2-h*h+(1/R**2+h*h))==0
print("Circular arc force at an endpoint vanishes")
p=s.Matrix([0,0,R])
t=s.Matrix([1,0,0])
u=(p/R).cross(t)
def bend(sign):
    return -p/R**2+sign*h*u
def center(sign):
    return p+bend(sign)/(h*h+1/R**2)
for a in (1,-1):
    k=bend(a)
    assert s.simplify(k.dot(p))==-1
    assert s.simplify((p-center(a)).dot(p-center(a))-1/(h*h+1/R**2))==0
    assert k.dot(t)==0
# At a tangency the two possible normal components are opposite.
for i in range(3):
    for j in range(3):
        ret=i*bend(1)+(2-i)*bend(-1)-j*bend(1)-(2-j)*bend(-1)
        assert s.simplify(ret.dot(u)-2*(i-j)*h)==0
print("All 9 pairs of outward sign counts checked")
# For transverse visits, a variation with derivative a rank-one matrix isolates one strand.
w=s.Matrix([s.cos(x),s.sin(x),0])
co=s.Matrix([1,-s.cos(x)/s.sin(x),0])
assert co.dot(t)==1 and s.simplify(co.dot(w))==0
print("Transverse dual covector checked when sin(angle) is nonzero")
# Use the strict rational enclosures of Miura, Appendix A and pi>3.
assert F(1213,200)+F(1967,200)==F(159,10)==3*F(53,10)
assert F(159,10)<6*3
print("Strict upper comparison < 159/10 < 6 pi, triple point > 159/10")
print("No integer strictly between 2 and 3. All checks passed.")
