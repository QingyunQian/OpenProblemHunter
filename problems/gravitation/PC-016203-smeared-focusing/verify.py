"""Exact symbolic checks of the null-cut data and smearing."""
import sympy as s
u,v,y,alpha,eps,b=s.symbols("u v y alpha eps b", real=True)
def wave(f):
    return s.diff(f,y,2)-2*s.diff(f,u,v)
def cut(f):
    return f.subs({u:0,v:0})
phi = u+v**2*y/2
T = s.diff(phi,y)**2-2*s.diff(phi,u)*s.diff(phi,v)
assert s.expand(T+2*v*y-v**4/4)==0
assert wave(phi)==0 and wave(T)==0
F = 1+2*alpha*eps**2*T
assert cut(F)==1 and cut(s.diff(phi,v))==0
p = cut(s.diff(F,v))
assert p==-4*alpha*eps**2*y
theta=b*p
theta_total=theta+p
rate=theta*(p-theta)
rate_proper=rate-s.diff(theta_total,y)*s.integrate(theta,(y,0,y))
assert s.expand(rate_proper-b*(1-3*b)*p**2/2)==0
print("PASS massless and scalar-curvature wave equations, cut and transport")
for z in [rate,rate_proper]:
    print("rate coefficient", s.cancel(z/p**2).subs(b,s.Rational(1,6)))
    for n in range(1,13):
        w=(1-y**2)**n
        assert s.integrate(w*theta_total,(y,-1,1))==0
        moment=s.integrate(w*y*y,(y,-1,1))/s.integrate(w,(y,-1,1))
        assert moment==s.Rational(1,2*n+3)
print("PASS 24 weighted moment fixtures")
