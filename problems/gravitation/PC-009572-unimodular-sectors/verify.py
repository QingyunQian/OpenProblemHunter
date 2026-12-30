"""Check the classical flower symbol and an illustrative local pencil."""
import sympy as s
from itertools import permutations,product
i=s.I
T=[-i*s.Matrix([[0,1],[1,0]])/2,-i*s.Matrix([[0,-i],[i,0]])/2,
   -i*s.diag(1,-1)/2]
j=s.symbols('j',real=True)
C=(1-j**2)/(1+j**2)
S=2*j/(1+j**2)
def h(a,x):
    return C*s.eye(2)+2*x*S*T[a]
for (a,b,c),(x,y) in product(permutations(range(3)),product((-1,1),repeat=2)):
    L=h(a,x)*h(b,y)*h(a,-x)*h(b,-y)
    W=h(b,y)*h(a,x)*h(b,-y)*h(a,-x)
    assert s.cancel(-s.trace(T[c]*(L-W))-s.LeviCivita(a,b,c)*x*y*(2*C*S)**2)==0
print("PASS 24 signed cubic commutator identities")
p,k,g,c=s.symbols("p k g c",positive=True)
V=p**s.Rational(3,2)
E=3*s.sqrt(p)*s.sin(c)**2/k
def PB(F,G):
    return k*g*(F.diff(c)*G.diff(p)-F.diff(p)*G.diff(c))/3
K=PB(E,V)/g**2
edge=PB(c,K)/(k*g)
assert s.trigsimp(edge-s.sin(2*c)/(2*g))==0
H=E-3*(1+g**2)*s.sqrt(p)*edge**2/k
assert s.simplify(s.limit(H/c**2,c,0)+3*s.sqrt(p)/(k*g**2))==0
assert s.simplify(H.subs(c,s.pi/2)-3*s.sqrt(p)/k)==0
print("PASS extrinsic-curvature bracket and opposite signs")
# An illustrative two-vertex pencil. Its aggregate has an extra eigenvector
# which the individual constraints must remove.
B=s.diag(s.Rational(1,3),s.Rational(2,3),s.Rational(1,2))
A=s.diag(2,2,5)
D=s.Matrix([[0,0,0],[0,0,1],[0,1,0]])
A1=B*A+D
A2=A-A1
assert A1*A2!=A2*A1
for L,expected in [(2,1),(5,0)]:
    R=(A1-L*B).col_join(A2-L*(s.eye(3)-B))
    assert len(R.nullspace())==expected
print("PASS illustrative noncommuting two-vertex pencil")

B=s.eye(2)/2
A1=s.diag(1,2)
A2=s.diag(2,1)
assert A1+A2==3*s.eye(2)
assert not (A1-3*B).nullspace()
print('aggregate rank two, joint rank zero')
