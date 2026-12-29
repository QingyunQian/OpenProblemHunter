"""Exact checks of the cut projection, orbital correction and origin cocycle."""
import sympy as s
z,N,D,Q,V=s.symbols("z N D Q V")
# z=1/r, D=div C, Q=grad |C|^2, V=C div C
zeta = z*z*Q/32-z*D/2-z*z*V/2-3*z*z*(2*N/3-Q/16-V/2)/2
assert s.expand(zeta - (-z*D/2+z*z*(-N+Q/8+V/4))) == 0
assert s.expand(-zeta+z*z*Q/16-z*D/2-z*z*(N-Q/16-V/4)) == 0
print("projected connection coefficient OK")

def vec(name):
    return s.Matrix(s.symbols(name+"0:3"))
a,p,j,K,w,U=map(vec,"apjKwU")
E,t,r=s.symbols("E t r", nonzero=True)
def check(value):
    assert all(s.cancel(v)==0 for v in value)
# Even the raw boost can diverge.
raw = K+r*U
spin = E*j-K.cross(p)
rawj = (spin+raw.cross(p))/E
x=(K-raw)/E
check(rawj+x.cross(p)-j)
kp = K-E*a+t*p
jp = (spin+kp.cross(p))/E
check(jp-j+a.cross(p))
assert s.expand(jp.dot(p)-j.dot(p))==0
print("divergent orbital removal and all four translation components OK")
# Evaluate the infinitesimal change of generators on the unit sphere.
n=s.Matrix([s.Rational(2,3),s.Rational(-1,3),s.Rational(2,3)])
assert n.dot(n)==1
f=t-a.dot(n)
for i in range(3):
    e=s.eye(3)[:,i]
    dy=e-n[i]*n
    rot=-e.cross(n)
    assert s.expand(-dy.dot(a)+n[i]*f-(-a[i]+t*n[i]))==0
    assert s.expand(-rot.dot(a)+a.cross(n)[i])==0
print("generator translation signs OK")
