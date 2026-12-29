"""Exact checks of projected holonomies, brackets and spectrum response."""
import sympy as s
from sympy import Matrix as M, eye, trace, sin, cos, pi, sqrt, simplify
I=s.I
tau=[-I*M([[0,1],[1,0]])/2,-I*M([[0,-I],[I,0]])/2,-I*M.diag(1,-1)/2]
def T(v):
    return sum((v[i]*tau[i] for i in range(3)),s.zeros(2))
n=M([s.Rational(1,3),s.Rational(2,3),s.Rational(-2,3)])
a,b=s.symbols('a b',real=True)
def insert(v,q):
    R=eye(2)*cos(q)+2*T(n)*sin(q)
    return R.T.conjugate()*T(v)*R
X=insert(M([1,2,3]),a)
Y=insert(M([0,3,2]),b)
assert s.trigsimp(-2*trace(T(n)*X)-n.dot(M([1,2,3])))==0
# Right logarithmic projection to second order for two ordered insertions.
V=X**2/2+Y**2/2+Y*X
assert (V-(X+Y)**2/2-(Y*X-X*Y)/2).applyfunc(s.simplify)==s.zeros(2)
print("SU(2) first insertion and ordered second insertion passed")

A=M(3,3,s.symbols('a0:9'))
u=M([0,0,1])
P=eye(3)-u*u.T
Q=s.zeros(3)
v=0
# Exact quadrature through azimuthal degree four.
for j in range(8):
    m=M([cos(pi*j/4),sin(pi*j/4),0])
    e=(u+m)/sqrt(2)
    y=e.dot(A*e)
    Q+=(m*m.T-P/2)*y
    v+=y/8
assert simplify(2*v-u.dot(A*u)-trace(P*A)/2)==0
assert (Q-P*(A+A.T)*P/2+P*trace(P*A)/2).applyfunc(simplify)==s.zeros(3)
print("scalar and tensor projections passed on an arbitrary 3x3 matrix")
z=s.symbols('z')
F=(sin(z)/z-2*sin(z/2)/z)**2
assert s.limit(F/z**4,z,0)==s.Rational(1,64)
print("edge multiplier starts at (k*ell)^4/1024")

K,H,p,c,g,kap,v,V=s.symbols("K H p c g kap v V", nonzero=True)
B=(-3*g**2+2*c*H+kap*(-v**2/2+p*V))/2
C=-3*g**2+kap*(v**2/2+p*V)
assert s.expand(B-c*H+kap*v**2/2-C/2)==0
# Perpendicular momentum, scalar clock, spatial perturbation and gauge generator.
q,f,r=s.symbols("q f r")
def gauge(expr):
    return s.expand(s.diff(expr,q)*B+s.diff(expr,f)*v+s.diff(expr,r)*H)
assert gauge((v*q-B*f)**2)==0
assert gauge(2*p*(q-c*r)+kap*p*v*f)==p*s.expand(C) or s.simplify(
    gauge(2*p*(q-c*r)+kap*p*v*f)-p*C)==0
assert s.expand(v*(c*r-kap*v*f/2)-B*f-c*(v*r-H*f)+C*f/2)==0
print("scalar bracket and physical reduction passed")
J=M([[0,1],[-1,0]])
a,b,t=s.symbols('a b t')
w=M([a,b])
kick=eye(2)+t*J*w*w.T
assert (kick.T*J*kick-J).applyfunc(s.expand)==s.zeros(2)
# Arbitrary normalized reference covariance and transfer for a response test.
for name,vec in [("scalar",M([1,0])),("tensor",M([2,3]))]:
    row=M([[1,1]])
    L=eye(2)+t*J*vec*vec.T
    variance=(row*L*L.T*row.T)[0].expand()
    assert variance.coeff(t,2)>0
    print(name,"variance test polynomial",variance)
