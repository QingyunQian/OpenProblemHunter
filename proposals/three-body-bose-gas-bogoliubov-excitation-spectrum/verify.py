"""Constrained local second variation and torus dispersion. Requires SymPy."""
import sympy as s
X,Y=s.symbols("X Y",real=True)
b,r,k,t=s.symbols("b r k t",positive=True)
density=((r+X)**2+Y**2)
lag=b*density**3/6-b*r**4*density/2
H=s.simplify(s.hessian(lag,(X,Y)).subs({X:0,Y:0})/2)
assert H==s.diag(2*b*r**4,0)
plus,minus=k*k+H[0,0].subs(r,1),k*k+H[1,1]
A,B=(plus+minus)/2,(plus-minus)/2
assert s.simplify(A-(k**2+b))==0 and B==b
E=s.sqrt(s.expand(A*A-B*B))
assert s.limit(E/k,k,0,dir="+")==s.sqrt(2*b)
remainder=E-(k*k+b-b*b/(2*k*k))
assert s.limit(k**4*remainder,k,s.oo)==b**3/2
print("Interaction blocks",H,"A and B",A,B)
print("Dispersion",E,"continuum slope",s.sqrt(2*b))
print("UV residual times k^4 tends to",b**3/2)
print("PASS torus Hessian, not a many-body spectral certificate")
