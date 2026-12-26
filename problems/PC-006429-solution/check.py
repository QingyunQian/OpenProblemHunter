# SPDX-License-Identifier: Apache-2.0
"""Exact logarithmic obstruction and flat stress-balance checks."""
import sympy as s
x,y,z,t,lam,xi=s.symbols("x y z t lam xi")
v=s.Matrix([x,y,z])
d,e,f,l,m,n=s.symbols("d e f l m n")
F=s.Matrix([[d,l,m],[l,e,n],[m,n,f]])
Z=F.trace()
Y=(v.T*F*v)[0]
box=lambda expr:sum(s.diff(expr,i,2) for i in v)-s.diff(expr,t,2)
U=s.integrate(lam*(1-lam)*(lam*t)**2*(Y-Z*t*t)/8,(lam,0,1))
V0=s.expand(-(box(U)-xi*Z*t*t/2)/6)
V=s.expand(V0-(v.dot(v)-t*t)*box(V0)/8)
S=s.hessian(V,(x,y,z))/2
assert s.simplify(480*S-F+2*(1-5*xi)*Z*s.eye(3))==s.zeros(3)
assert s.simplify(s.diff(V,t,2)-2*S.trace())==0
D=-2*S+2*(1-4*xi)*S.trace()*s.eye(3)
assert s.simplify(D.trace()-4*(1-6*xi)*S.trace())==0
print("trace log coefficient at xi=1",s.factor(D.trace().subs(xi,1)))
assert s.simplify(D.subs(xi,1).trace()+25*Z/24)==0
w,k=s.symbols("w k",positive=True)
rho=3*w*(1+k*k)
p=w*k*k
A2=rho+p
assert s.simplify(rho+A2/2+p-3*A2/2)==0
print("rho+p after compensation",s.expand(rho+A2/2+p-3*A2/2))
for j in (8,32,64,128):
    print("j=%d second derivative size %.5g, weighted H^2.4 size %.5g"%
          (j,2**(-j/4),2**(3*j/20)))
