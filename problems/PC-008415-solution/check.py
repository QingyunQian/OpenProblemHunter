# SPDX-License-Identifier: Apache-2.0
"""Local radial Hamilton-Jacobi and trial-spinor trace identities."""
import sympy as s
x,d=s.symbols("x d")
g=s.symbols("g0:6")
p=s.symbols("p0:6")
P=1+d*x*x/4+sum(p[n]*x**n for n in (3,4,5))
V=s.expand(2*P.diff(x)**2-3*P**2)
assert s.expand(V.coeff(x,2)-d*(d-3)/2)==0
for n in (3,4,5):
    c=V.coeff(x,n)
    assert s.expand(c.diff(p[n])-2*(n*d-3))==0
    if n==3:
        assert s.expand(c-6*(d-1)*p[n])==0
    print("order",n,"coefficient",c)
v=-2*P.diff(x)
assert s.expand(v.diff(x)*v+3*P*v-V.diff(x))==0
assert s.expand(P.diff(x)*v+3*P**2+V)==0
print("scalar and metric flow identities passed")
# In a radial frame take the full Dirac trace for the reference Killing data.
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-s.I],[s.I,0]])
Z=s.diag(1,-1)
E=s.eye(2)
gamma=[s.kronecker_product(X,j) for j in (X,Y,Z)]
time=s.I*s.kronecker_product(Z,E)
r=gamma[2]
c,b=s.symbols("c b",real=True)
T=c*s.eye(4)-b*r
def tr(M):
    return s.expand(s.trace(T*M*T)/4)
assert s.expand(tr(s.eye(4))-c**2-b**2)==0
assert s.expand(tr(r)+2*c*b)==0
for A in gamma[:2]:
    for B in gamma:
        assert tr(r*A*B*time)==0
    assert tr(r*A*gamma[0]*gamma[1])==0
    assert s.expand(s.trace(T*r*A*T*A*r)/4-c**2+b**2)==0
print("spinor trace and reference angular term passed")
# In vacuum compare the intrinsic sphere counterterm to the traced boundary term.
z=s.symbols("z",positive=True)
f=(1/z-z)/2
N=(1/z+z)/2
remainder=2/f+2*(f-N)-N/f**2
assert s.limit(remainder*f**2,z,0)==0
print("vacuum sphere mismatch after area multiplication",s.factor(remainder*f**2))
