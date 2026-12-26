# SPDX-License-Identifier: Apache-2.0
"""Check changes of variables, axis indicial matrices and magnetic response."""
import sympy as t
R=t.Rational
Q,G,X,c,b,L,P,H=t.symbols("Q G X c b L P H", real=True)
u,v,h,U,V,D=t.symbols("u v h U V D", real=True)
# u and v below denote velocities of log(P/G) and log Q.  H=P_y.
C=c+2*L*X**2/t.sqrt(3)
J=b+4*c*X+8*L*X**3/(3*t.sqrt(3))
W=P/G*(Q+4*X**2+4*C**2/Q+J**2/Q**2)
K=u*u+v*v-u*v+4*h*h/Q

def dy(expr):
    pairs=[(P,H),(H,-8),(Q,Q*v/P),(G,G*(H-u)/P),(X,h/P),
           (u,U/P),(v,V/P),(h,D/P)]
    return sum(t.diff(expr,k)*d for k,d in pairs)

def check(expr):
    expr=t.expand(t.cancel(expr).as_numer_denom()[0])
    assert t.expand(expr.subs(H**2,16-16*P))==0,expr

def equations(q,g,x,q1,g1,x1,q2,g2,x2):
    A=g*q2+g1*q1+q*(2*g2-g1**2/g)+4*g*x1**2
    B=H*g1+P*g2-P*g1**2/g-q+8*g-R(8,3)*x*x
    B-=R(4,3)*(C*C+P*g*x1*x1)/q
    F=H*x1+P*x2-P*x1*q1/q+(q*x+C*(4*L*x/t.sqrt(3)+J/q))/g
    E=(q**3+g*P*q1**2-16*q*q*g-2*q*q*H*g1+P*g1**2*q*q/g
       +q*q1*(P*g1-H*g)+4*q*C**2+J**2+4*q*(P*g*x1**2+x**2*q))
    return [A,B,F,E]

A,B,F,E=equations(Q,G,X,dy(Q),dy(G),dy(X),dy(dy(Q)),dy(dy(G)),dy(dy(X)))
check(P*E/G/Q**2-(K+W-16))
check(A*P**2/(G*Q)-(V-2*U+K-16))
check(P*F-(D-v*h+Q*t.diff(W,X)/8))
# EL residual in u variable: 2U-V+W. EL residual in v:
ev=2*V-U+4*h*h/Q+Q*t.diff(W,Q)
check(-3*P*B/G-(2*(2*U-V+W)+ev))
print("energy and Euler-Lagrange combinations passed")

# Indicial matrices in coordinates (G,G',Q,Q',X,X') or (G,G',Q/y,(Q/y)',(X-X0)/y,X')
y,x0,g,a,r,f,m=t.symbols('y x0 g a r f m')
def axes(vanish):
    if vanish:
        q=y*a
        q1=a+y*r
        x=x0+y*f
        C0=2*L*(x*x-x0*x0)/t.sqrt(3)
        J0=8*L*(x**3-x0**3-3*x0**2*(x-x0))/(3*t.sqrt(3))
        Cq=t.cancel(C0/q)
        Jq=t.cancel(J0/q)
    else:
        q,q1,x=a,r,f
        Cq=C.subs(X,x)/q
        Jq=J.subs(X,x)/q
    # y times the G'' and X'' equations
    G2=(-H*g+P*g*g/G+q-8*G+R(8,3)*x*x+
          R(4,3)*(q*Cq**2+P/q*G*m**2))/(4*(1-y))
    X2=(m*(P*q1/q-H)-q*(x+Cq*(4*L*x/t.sqrt(3)+Jq))/G)/(4*(1-y))
    if vanish:
        A2=-2*r-g*q1/G-2*a*G2/G+q*g*g/G**2-4*m*m
        F1=m-f
    else:
        A2=-y*g*q1/G-2*q*G2/G+y*q*(g/G)**2-4*y*m*m
        F1=y*m
    def at0(e):
        return t.cancel(e.subs({H:4-8*y,P:4*y*(1-y)})).subs(y,0)
    F0=t.Matrix([y*g,G2,y*r,A2,F1,X2]).applyfunc(at0)
    T=F0.jacobian([G,g,a,r,f,m])
    Z=t.Symbol("z")
    got=t.factor(T.charpoly(Z).as_expr())
    want= Z**3*(Z+1)**2*(Z+2) if vanish else Z**4*(Z+1)**2
    assert t.expand(got-want)==0
    print("vanishing K" if vanish else "nonvanishing K",got)

axes(False)
axes(True)
# Constant magnetic solution and linearized electric equation
sg=t.symbols("sg")
A0,B0,F0,E0=equations(Q,G,X,0,0,0,0,0,0)
base={X:0,b:0,c:sg*t.sqrt(3)*Q/2,G:Q/4}
def sub(expr):
    return t.expand(expr.subs(base)).subs(sg**2,1)
assert all(sub(e)==0 for e in (A0,B0,F0,E0))
assert t.simplify(sub(t.diff(F0,X))/4-(4+2*L*sg))==0
assert t.simplify(sub(t.diff(F0,b))/4-sg*t.sqrt(3)/2/Q)==0
print("magnetic indicial frequency and source passed")
