"""Exact algebra checks for the square map, twist coordinates and Newton step."""
import sympy as sp
x,y,t,P,s,w=sp.symbols("x y t P s w",nonzero=True)
X=sp.Matrix([x,y])
H=lambda p: sp.Matrix([p[1],p[0]+p[1]**2])
G=sp.simplify(H(H(t*X))/t)
V=sp.Matrix([y**2,x**2])
assert G==sp.Matrix([x+t*y**2,y+t*(x+t*y**2)**2])
assert G.diff(t).subs(t,0)==V
assert sp.simplify(G.jacobian(X).det())==1
level=y**3-x**3
assert sp.expand(sp.Matrix([level]).jacobian(X).dot(V))==0
dZ=s*P*V
dI=X/(P*s)
assert sp.simplify(sp.Matrix.hstack(dZ,dI).det()-level)==0
assert (w*s).diff(s)/(P*s)==w/(P*s)
print("scaled square, determinant, cubic, symplectic frame and shear verified")
a,b,da,db,q=sp.symbols("a b da db q",nonzero=True)
M=sp.Matrix([[a,0],[b,1/a]])
assert M.det()==1
assert (M.inv()*sp.Matrix([da,db]))[1]==a*db-b*da
A=sp.Matrix([[1+da,q],[db,(1+q*db)/(1+da)]])
assert sp.simplify(A.det())==1
# Difference of line integrands, with a periodic derivative removed.
Y,E1,E2,D1=sp.symbols("Y E1 E2 D1")
assert sp.expand((Y+E2)*(a+D1)-Y*a-(b*E1+Y*D1)-(a*E2-b*E1+E2*D1))==0
print("triangular error and zero-mode identity verified")
from math import isqrt
worst=None
for k in range(1,100001):
    # Consecutive candidates for the integer nearest k*(sqrt(5)-1)/2.
    lo=(isqrt(5*k*k)-k)//2
    for p in (lo,lo+1):
        norm=abs(p*p+p*k-k*k)
        assert norm>=1
        worst=norm if worst is None else min(norm,worst)
print("integer norm through k=100000, minimum",worst)
