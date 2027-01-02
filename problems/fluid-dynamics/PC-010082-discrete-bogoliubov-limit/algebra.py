"""Small symbolic checks for the averaging argument. No simulated kinetics."""
import sympy as s
from itertools import product
a,b,m,C,u,v,x,y=s.symbols("a b m C u v x y", real=True)
# Given (A+m) as diagonal and m as pairing, eliminate pairing.
A=s.symbols("A",positive=True)
nu=s.sqrt(A*(A+2*m))
u2=((A+m)/nu+1)/2
v2=((A+m)/nu-1)/2
uv=-m/(2*nu)
assert s.simplify(u2-v2)==1 and s.simplify(u2*v2-uv**2)==0
assert s.simplify(2*(A+m)*uv+m*(u2+v2))==0
assert s.simplify((A+m)*(u2+v2)+2*m*uv-nu)==0
print("Bogoliubov diagonalization OK")
# Signed products have integer coefficients even with repeated shells.
def norm(js,cs):
    v=s.symbols('v0:'+str(len(js)))
    P=s.Poly(s.prod(sum(e*c*t for e,c,t in zip(mask,cs,v))
                   for mask in product((1,-1),repeat=len(js))),*v)
    out=0
    for powers,c in P.terms():
        assert all(k%2==0 for k in powers)
        out+=c*s.prod((j*(j+2*a))**(k//2) for j,k in zip(js,powers))
    f=s.Poly(out,a,domain=s.ZZ)
    assert not f.is_zero and f.degree()<=8
    return f.degree()
print("sample norm degrees", [norm(*pair) for pair in [
    ([1],[3]),([1,2],[2,-1]),([1,2,4],[1,1,-1]),([1,2,5,10],[1,-1,1,-1])]])
# Averaging of Df G gives symplectic commutator half-sum after zero-mode projection.
# Example in canonical (x,y) coordinates, F=x*x*y, G=x*y*y.
def X(h):return s.Matrix([h.diff(y),-h.diff(x)])
F,G=x*x*y,x*y*y
U,V=X(F),X(G)
C=U.jacobian([x,y])*V-V.jacobian([x,y])*U
assert s.simplify(C-X(U[0]*V[1]-U[1]*V[0]))==s.zeros(2,1)
print("Hamiltonian commutator OK")
# Non-diagonal resonances can mix directions on two shells.
p=[(1,1),(-1,2),(-1,1),(1,2)]
assert all(p[0][j]+p[1][j]==p[2][j]+p[3][j] for j in [0,1])
assert [i*i+j*j for i,j in p]==[2,5,2,5]
print("direction-changing shell pair OK")
