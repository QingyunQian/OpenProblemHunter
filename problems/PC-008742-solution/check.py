# SPDX-License-Identifier: Apache-2.0
"""Exact checks of the round-graph counterexample, projection order and charge."""
import sympy as sp
x, z, B, b, m, r, w, f, g, l, d = sp.symbols('x z B b m r w f g l d', real=True)
def check(expr):
    assert sp.factor(expr) == 0, sp.factor(expr)

def lap(h):
    return sp.diff((1-x*x)*sp.diff(h,x),x)

def ends(h):
    return h.subs(x,1)-h.subs(x,-1)

omega = w/(B-b*x)
check((1-lap(sp.log(omega)))/omega**2-(B**2-b**2)/w**2)
F = 1-2*m*omega**2/w**3
check((F-lap(sp.log(omega)))/omega**2-(B**2-b**2-2*m/w)/w**2)
area_primitive = w**2/b/(B-b*x)
check(sp.diff(area_primitive,x)-omega**2)
area = ends(area_primitive)
check(area-2*w**2/(B**2-b**2))
Z = w*sp.diff(area,b)/(2*area)
check(Z-w*b/(B**2-b**2))
check(sp.diff(omega,x,2)-2*sp.diff(omega,x)**2/omega)
print('PASS Gauss curvature, STCMC, area, dipole, umbilicity')

# f is displacement, l = Laplacian(f), g = squared gradient(f)
rad = 1/z+f
v = (1-2*m/rad-l/rad+g/rad**2)/rad**2+d*z**4
expected = z**2+(-2*m-l-2*f)*z**3+(3*f*f+3*f*l+g+6*m*f+d)*z**4
check(sp.series(v-expected,z,0,5).removeO())
check(sp.integrate(x*(3*x**2+3*x*lap(x)+1-x*x),(x,-1,1)))
print('PASS expansion through order four, zero quadratic dipole')

# d = div N. Translation f = b*x with dN = 3m grad f
check(((1-2*m/r+d/(3*r**2))+r*2*d/(3*r**3))-(1-2*m/r+d/r**2))
check(-sp.integrate(x*3*m*b*lap(x),(x,-1,1))/(4*m)-b)
check(sp.integrate(3*m*b*(1-x*x),(x,-1,1))/(4*m)-b)
print('PASS Bondi coefficient and translation normalization')
