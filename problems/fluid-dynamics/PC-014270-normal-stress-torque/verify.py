"""Wall Taylor coefficients, angular averages and wall constitutive identities.
SPDX-License-Identifier: Apache-2.0
"""
import sympy as s
x,y,z = s.symbols("x y z")
def fld(name):
    return s.Function(name)(x,z)
a,b,c,d = map(fld, "abcd")
u = s.Matrix([a*y+b*y**2, -(a.diff(x)+c.diff(z))*y**2/2
              -(b.diff(x)+d.diff(z))*y**3/3, c*y+d*y**2])
def curl(v):
    return s.Matrix([v[2].diff(y)-v[1].diff(z), v[0].diff(z)-v[2].diff(x),
                     v[1].diff(x)-v[0].diff(y)])
grad = u.jacobian([x,y,z])
stretch = grad*curl(u)
assert s.expand(grad.trace())==0
assert stretch.subs(y,0)==s.zeros(3,1)
assert s.expand(stretch[1].diff(y).subs(y,0))==0
p,q,r = [s.Function(n)(x,y,z) for n in ("p","q","r")]
torque = curl(s.Matrix([p.diff(x),q.diff(y),r.diff(z)]))
assert s.expand(torque[1]-(p-r).diff(x,z))==0
print("Stretching wall trace = 0. Its normal component has no linear term.")
print("Normal component of the dimensional curl-div of diagonal stress =",torque[1])
t,A,B = s.symbols("t A B",real=True)
v = (s.sin(2*t)/2*(A*s.cos(2*t)+B*s.sin(2*t)))**2
# Exact periodic quadrature: degree 8 with 16 angles
mean = s.simplify(sum(v.subs(t,s.pi*j/8) for j in range(16))/16)
assert s.expand(mean-(A**2+3*B**2)/32)==0
print("Rotation mean per unit fourth power of wavenumber =", mean)
ax,az,wx,wz = s.symbols("ax az wx wz",real=True)
v = s.Matrix([ax,0,az])
G = v*s.Matrix([[0,1,0]])
M = s.Matrix([[0,wx,0],[wx,0,wz],[0,wz,0]])
def anis(C):
    return C[0,0]-C[2,2]+2*s.I*C[0,2]
assert s.expand(anis(G*M+M*G.T)-2*(ax+s.I*az)*(wx+s.I*wz))==0
assert s.expand(anis(G*G.T)-(ax+s.I*az)**2)==0
print("Tangential anisotropy generated at the wall by the upper-convected terms verified.")
