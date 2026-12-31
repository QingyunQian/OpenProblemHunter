"""Finite tests of the deformation and replacement steps.
The proof is analytic. This file has no CLE simulation.
"""
import sympy as s
from fractions import Fraction as Q

t,z=s.symbols('t z', real=True)
x,y=s.symbols('x y', real=True)
w=x+s.I*y
for j in range(1,8):
    for c in [1,s.I]:
        P=z+t*c*z**(j+1)/(j+1)
        A=s.diff(P,z).subs(z,w)
        assert s.expand(s.diff(A*s.conjugate(A),t).subs(t,0)-2*s.re(c*w**j))==0
print('Squared conformal scale differentials for both monomial directions checked')

# The two MFPP bounds for a local stretch in [a,b] are
# a^2 b^(theta-2) and b^2 a^(theta-2).
a,b,d,r=s.symbols('a b d r',positive=True)
lo=a**2*b**(d-2)
hi=b**2*a**(d-2)
assert s.simplify(lo.subs({a:r,b:r})-r**d)==0
assert s.simplify(hi.subs({a:r,b:r})-r**d)==0
print('Both local tube comparison limits checked')

# Two consecutive unit-time diamonds have four shortest paths.
# One linear observable ties the two paths with opposite choices,
# while changing just one of the two differing arcs breaks the tie.
paths=[(i,j) for i in [-1,1] for j in [-1,1]]
mom={p:Q(p[0]+p[1],2) for p in paths}
assert mom[(1,-1)]==mom[(-1,1)]
assert mom[(-1,-1)]!=mom[(1,-1)]
assert min(mom.values())<max(mom.values())
print('Replacement on a single component is necessary in the diamond example')
