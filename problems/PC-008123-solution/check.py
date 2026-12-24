# SPDX-License-Identifier: Apache-2.0
from sympy import symbols,sqrt,Rational as Q,expand,Poly,diff,simplify
d=sqrt(3)
h=d/16
u,v,w,a,e=symbols("u v w a e", real=True)
def r(x):return 1-a*x**2
def y(x):return x+x**3/16
def D(x,z):return d+(z-x)/2+h*(x*x+z*z+4*x*z)
def n(x):return (d+h*x*x)**2+x*x/4-r(x)**2-r(x)-1-y(x)**2
def delta(x,z):
    return (-(r(x)-1)*(r(z)-1)-y(x)*y(z)
            +d*(y(x)*(r(z)-1)-(r(x)-1)*y(z)))/2

assert expand(n(u).subs(a,Q(1,8)+e**2/3)).coeff(u,2)==e**2
for t in (1,-1):
    a2=(D(u,0) if t==1 else D(0,u))**2
    assert expand(r(u)**2+y(u)**2+n(u)+1+r(u)-t*d*y(u)-a2)==0
mix = expand(D(u,v)**2-D(u,0)**2-D(0,v)**2+d**2)
G = Poly(expand(-mix/2-delta(u,v)),u,v)
assert G.coeff_monomial(u*v)==0
assert all(1<=i<=3 and 1<=j<=3 for i,j in G.monoms())
print("mixed normal inner products")
for ij,c in G.terms():
    print(ij,c)
# Direct squared distance of the two complete arcs.
dot=(-r(u)*r(v)-y(u)*y(v)+d*(y(u)*r(v)-r(u)*y(v)))/2
norm=lambda x:r(x)**2+y(x)**2+n(x)
assert expand(norm(u)+norm(v)-2*(dot+G.as_expr())-D(u,v)**2)==0
P=expand(D(u,v)+D(v,w)+D(w,u))
assert expand(P-3*d-2*h*(u+v+w)**2)==0
assert all(expand(diff(P,t).subs(w,-u-v))==0 for t in [u,v,w])
assert simplify(diff(D(u,v),u,v)-d/4)==0
print("squared distance, stationarity and twist identities verified")
