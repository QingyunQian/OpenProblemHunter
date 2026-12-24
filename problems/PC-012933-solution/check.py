# SPDX-License-Identifier: Apache-2.0
"""Direct coordinate checks for stationary scale-invariant metrics."""
from sympy import (symbols, Function, exp, Matrix, simplify, factor, diff,
                   zeros, sqrt, expand)

t,w,x=symbols("t w x", real=True)
X=[t,w,x]
I=range(3)

def eq(a,b):
    assert simplify(a-b)==0, factor(a-b)

def ricci(e,g):
    gi=g.inv().applyfunc(simplify)
    I=range(3)
    ga=[[[simplify(sum(gi[s,l]*(diff(g[l,i],X[j])+diff(g[l,j],X[i])-diff(g[i,j],X[l])) for l in I)/2) for j in I] for i in I] for s in I]
    ric=Matrix(3,3,lambda i,j:sum(diff(ga[l][i][j],X[l])-diff(ga[l][i][l],X[j])+sum(ga[l][i][j]*ga[h][l][h]-ga[l][i][h]*ga[h][j][l] for h in I) for l in I))
    return (e.inv().T*ric*e.inv()).applyfunc(factor)


def bracket(f,h):
    return h.jacobian(X)*f-f.jacobian(X)*h

def triple(g,P,L,K):
    for f in [P,L,K]:
        J=f.jacobian(X)
        lie=J.T*g+g*J+sum((f[i]*g.diff(X[i]) for i in I), zeros(3))
        assert lie.applyfunc(simplify)==zeros(3)
    for d in [bracket(L,P)-P,bracket(P,K)+2*L,bracket(L,K)+K]:
        assert d.applyfunc(simplify)==zeros(3,1)

def funcs(names):
    return [Function(name)(x) for name in names]

B,A,U=funcs("BAU")
e=Matrix([[exp(w),0,B],[0,1,A],[0,0,1]])
sgn=Matrix.diag(-1,1,1)
g=e.T*sgn*e*exp(2*U)
R=ricci(e,g)
for s in [-1,1]:
    z=s*B-A
    eq(R[0,0]+2*s*R[0,1]+R[1,1],z**2+z.diff(x)+z*U.diff(x))
R=R.subs({U:0,A:0}).doit()
eq((sgn*R).trace(),-2+B**2/2)
a,b=symbols("a b")
k=Matrix([1,a,b])
eq(expand((k.T*R*k)[0]).subs(a**2,1-b**2),(b-B)**2+a*B.diff(x))
print("counterexample and sign lemma verified",flush=True)

C,E,F=funcs("CEF")
q=t-w
e=Matrix([[1,0,0],[0,1,0],[C/q,E/q,1]])
sgn=Matrix([[0,-F/q**2,0],[-F/q**2,0,0],[0,0,1]])
g=e.T*sgn*e
R=ricci(e,g)
for i,Y,s in [(0,C,1),(1,E,-1)]:
    d=Y.diff(x)
    eq(q**2*R[i,i],-Y*d.diff(x)+Y*d*F.diff(x)/F-d**2+s*d)
c,h,l=symbols("c h l")
R=R.subs({C:c,E:h}).doit()
d=F.diff(x)
eq(2*q*F**2*R[0,2],c*((c+h)*d+F*d.diff(x)-d**2))
eq(2*q*F**2*R[1,2],-h*((c+h)*d-F*d.diff(x)+d**2))
for i,j,V in [(c,h,l),(0,0,F)]:
    triple(g.subs({C:i,E:j,F:V}),Matrix([1,1,0]),Matrix([-t,-w,(i-j)/2 if i!=j else 0]),Matrix([t**2,w**2,-i*t+j*w]))
print("two-coordinate Ricci identities, Killing fields and brackets verified",flush=True)

F,H,G=funcs("FHG")
e=Matrix.diag(1/w,1/w,1)
sgn=Matrix([[-F,G,1],[G,H,0],[1,0,0]])
g=e.T*sgn*e
R=ricci(e,g)
eq(R[2,2],-sqrt(H).diff(x,2)/sqrt(H))
eq(R[2,1].subs(H,h).doit(),G.diff(x,2)/2)
R=R.subs({H:h,G:c}).doit()
s=symbols('s')
k=Matrix([1,s,(F-2*c*s-h*s**2)/2])
poly=expand((k.T*R*k)[0]).as_poly(s)
assert poly.degree()==2
eq(poly.nth(2),h*F.diff(x,2)/2)
triple(g.subs({F:l,H:h,G:0}),Matrix([1,0,0]),Matrix([-t,-w,0]),Matrix([t**2,2*t*w,-2*h*w]))
print("marginal Ricci identities, Killing fields and brackets verified")
