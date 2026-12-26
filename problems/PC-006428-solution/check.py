# SPDX-License-Identifier: Apache-2.0
"""Check transport, trace kernel and finite curvature ambiguity."""
import sympy as s
x,y,z,t,q,l,xi=s.symbols("x y z t q l xi")
D,E,F=s.symbols("D E F")
Z=D+E+F
Y=D*x*x+E*y*y+F*z*z
box=lambda f:sum(s.diff(f,a,2) for a in (x,y,z))-s.diff(f,t,2)
U=s.integrate(l*(1-l)*(l*t)**2*(Y-Z*t*t)/8,(l,0,1))
V0=-(box(U)-xi*Z*t*t/2)/6
V=V0-(x*x+y*y+z*z-t*t)*box(V0)/8
S=s.hessian(V,[x,y,z])/2
J=-2*S+2*(1-4*xi)*s.eye(3)*S.trace()
assert s.simplify(J.trace()+s.Rational(3,2)*(xi-s.Rational(1,6))**2*Z)==0
assert s.simplify(J-J.trace()*s.eye(3)/3+(s.diag(D,E,F)-Z*s.eye(3)/3)/240)==s.zeros(3)
print("trace",s.factor(J.trace()),"tracefree multiplier -1/240")
for m in range(7):
    f=(q+l*t)**(m+4)/s.factorial(m+4)
    assert s.simplify(s.diff(f,q,m).subs(q,0)-(l*t)**4/24)==0
    # h_ij=(1+t^(m+4)/(m+4)!) delta_ij, flat FLRW
    a=s.sqrt(1+t**(m+4)/s.factorial(m+4))
    H=s.diff(a,t)/a
    R=6*(s.diff(H,t)+2*H**2)
    dR=-s.diff(R,t,2)-3*H*s.diff(R,t)
    coeff=s.expand(s.series(-6*dR,t,0,m+1).removeO()).coeff(t,m)*s.factorial(m)
    print("stage",m,"R-squared trace response",coeff)
    assert coeff==18
