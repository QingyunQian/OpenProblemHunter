"""Reduce the radial action explicitly and check the two useful Lovelock components."""
import sympy as s
from itertools import combinations
T,R,X,Y,Z=range(5)
alpha,k=s.symbols('alpha k')
q=s.symbols('q')
U,V=s.Function('U')(q),s.Function('V')(q)
d=lambda f:s.diff(f,q)
K={(T,R):-d(d(U))/U}
for i in (X,Y,Z):
    K[T,i]=-d(U)*d(V)/U/V
    K[R,i]=-d(d(V))/V
for i,j in combinations((X,Y,Z),2):
    K[i,j]=(k-d(V)**2)/V**2
def gravity(axes):
    scalar=2*sum(K[i,j] for i,j in combinations(axes,2))
    gb=8*sum(K[i,j]*K[l,m]+K[i,l]*K[j,m]+K[i,m]*K[j,l] for i,j,l,m in combinations(axes,4))
    return scalar+alpha*gb/2
def E(i):
    return -gravity([a for a in range(5) if a!=i])/2
B=s.simplify(U*V**3*s.diff(gravity(range(5)),k)/6)
assert s.simplify(B-U*V-alpha*(-2*d(d(U*V))+2*d(U)*d(V)))==0
print('Curvature coefficient: UV + alpha*(-2(UV)"" + 2 U-prime V-prime)')
e=s.factor((E(R)-E(T)).subs(k,0))
assert s.simplify(e-3*(d(U)*d(V)/U-d(d(V)))/V*(1-2*alpha*d(V)**2/V**2))==0
print('Radial NEC factor verified')
t=s.symbols('t')
K[R,Y]+=t
coef=s.diff(E(X),t)
assert s.simplify(coef+1+2*alpha*K[T,Z])==0
print('Coefficient of radial tensor principal part',-coef)
