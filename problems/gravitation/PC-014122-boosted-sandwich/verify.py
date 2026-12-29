"""Exact algebra checks for the variable-boost construction. Python 3."""
from fractions import Fraction as Q
from itertools import product

# Radius r=1, a radial variation of boost c, and arbitrary variations dz, dr.
for b,c,z,dz,dr in product((Q(1),Q(1,5),Q(1,100)),(Q(0),Q(1,2),Q(3,4)),
                          (Q(-1),Q(2,7),Q(1)),range(-2,3),range(-2,3)):
    du=b*(dz-z*c*dr)
    dv=-(dz+z*c*dr)/(2*b)
    assert -2*du*dv == dz**2-(z*c*dr)**2
    assert 1-(z*c)**2 >= Q(7,16)

# L=-log(1+rho^2) and its transverse radial Laplacian.
for r in (Q(1,12),Q(1),Q(9),Q(54321)):
    dL=-2*r/(1+r*r)
    ddL=2*(r*r-1)/(1+r*r)**2
    assert ddL+dL/r == -4/(1+r*r)**2

# Exponents of R with logarithms suppressed, this is arithmetic not a fit.
c=Q(3,4)
metric=-2*c
scaled_derivative=max(metric,1-3*c)
deficit=metric-2
mass=3+deficit
assert (metric,scaled_derivative,deficit,mass)==(Q(-3,2),Q(-5,4),Q(-7,2),Q(-1,2))
print("boost and transverse Laplacian identities passed")
print("metric, scaled derivative, DEC deficit, mass:",metric,scaled_derivative,deficit,mass)
