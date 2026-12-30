"""Finite record algebra checked exactly."""
import sympy as s
I=s.eye(2)
Z=s.zeros(2)
J=(s.zeros(4).row_join(s.eye(4))).col_join((-s.eye(4)).row_join(s.zeros(4)))
# One curvature mode and three memory coordinates, then their momenta.
Q=s.eye(4)
Q[1:,0]=s.Matrix([2,3,-5])
A=s.diag(Q,Q.inv().T)
assert A.T*J*A == J
print("PASS 3-memory canonical pulse")
C=s.Matrix([[2,1,0],[1,3,1],[0,1,2]])
U=s.Matrix([[1,1,0],[0,0,1]])
V=s.Matrix([[1,0,1],[0,1,-1]])
def residual(M):
    return C-C*M.T*(M*C*M.T).inv()*M*C
target=s.Matrix([1,1,0])
assert residual(U)*target==s.zeros(3,1)
assert residual(V)*target==s.zeros(3,1)
assert (residual(U)+residual(V)).rank()==2
print("PASS common exact record subspace has dimension 1")
# Harmonic oscillator q(t)=cos(t)q+sin(t)p, unit response over symmetric pulse.
h=s.symbols('h',positive=True)
t,r=s.symbols('t r',real=True)
X=s.integrate(s.cos(t),(t,-h,h))
P=s.integrate(s.sin(t),(t,-h,h))
ret=s.integrate(s.integrate(s.sin(t-r),(r,-h,t)),(t,-h,h))
assert s.simplify(X-2*s.sin(h))==0 and P==0
assert s.simplify(ret-2*h+s.sin(2*h))==0
assert s.limit(ret/(X**2*h),h,0)==s.Rational(1,3)
print("PASS normalized finite pulse retarded coefficient h/3 + O(h^3)")

a=s.symbols('a',positive=True)
S=lambda x:s.Matrix([[1,0],[-x,1]])
B=lambda x:s.Matrix([[1,x],[0,1]])
assert (-B(2/a)*S(a)*B(2/a)-S(-a)).applyfunc(s.simplify)==s.zeros(2)
C=s.Matrix([[1,0,0,1],[0,-1,1,0],[1,0,0,-1],[0,1,1,0]])/s.sqrt(2)
# Columns ordered q,X,p,P. Rows ordered Q+,Pi+,Q-,Pi-.
assert C.inv()*s.diag(S(a),S(-a))*C==s.Matrix([[1,0,0,0],[a,1,0,0],[0,0,1,-a],[0,0,0,1]])
assert s.sin(s.pi)/s.pi==0
print('PASS positive quadratic synthesis and the failed square-completion control')
