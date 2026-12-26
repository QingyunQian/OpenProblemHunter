# SPDX-License-Identifier: Apache-2.0
"""Exact checks of the full-integral reduction and the two branch curves."""
import sympy as s
u1,u2,u3,v1,v2,v3,w1,w2,w3=s.symbols('u1:4 v1:4 w1:4')
params=[u1,u2,u3,v1,v2,v3,w1,w2,w3]
g,X,Y,B,H,q=s.symbols('g X Y B H q')
a,v,t,h=s.symbols('a v t h')
A1,A2,b1,b2,c1,c2=g*X,g*Y,g*B*q,g*B*(1-q),g*g*H,g-1
f1=A1+A2+A1*A2
f2=(A1*(1+A2+b1+b2+c2)+A2*(1+u1*w2*(w3*b1+b2)+c2)
    +b1*v1*(1+u1*u3*v2*w2*b2+c2)+u2*v1*(u1*v3*c1+b2*(1+c2)))
f3=((1+A2+b1+b2+c2)*
    (A1*(c1+b2*(1+A2+u3*v1*v2*b1+c2)+w3*b1*(1+A2+c2))
    +(1+c2)*(w3*A2*b1+(A2+u3*v1*v2*b1)*b2))
    +c1*(A2*(1+u1*(w3*b1+b2)+c2)
    +u3*v1*(u2*w1*b2*(1+c2)+b1*(1+u1*v2*b2+c2))))
K=1+(w3-1)*q
L=u3*v1*v2*q*(1-q)
r=v1*(q+u2*(1-q))
z=u3*v1*(q+u2*w1*(1-q))
G=u1*w2
d=u1*u2*v1*v3
U=X*(1+Y+B)+Y
V=Y*B*K+B*B*L
assert s.expand(f1-g*(X+Y+g*X*Y))==0
assert s.expand(f2-g**2*(U+G*V+r*B+d*H))==0
assert s.expand(f3-g**4*(U*(V+B*K)+B*V+B**2*L+H*(U+u1*V+z*B)))==0
assert s.Matrix([A1,A2,b1,b2,c1,c2]).jacobian([X,Y,B,q,H,g]).det()==-B*g**6
assert s.expand(s.Matrix([U,V]).jacobian([X,Y]).det()-B*K*(1+Y+B))==0
assert s.Matrix([B*a*v,B*v,B*h,B]).jacobian([a,v,h,B]).det()==B**3*v
print('PASS scaled six-fold integrand and Jacobians')

k,l=s.symbols('k l')
b=t*v
y0=(1-l*t)/k
y=v*y0
x=(b*a*v-y)/(1+y+b)
C=a*v*v+(a*k+1)*v+l
Q=k*k*a*t+(1-l*t)*(1+(k-l)*t)
D=(a*k+1)**2-4*a*l
lo,hi=1/(k*a*v+l),1/l
W=(a*k+1+a*v)/(l*(1+a*v))
assert s.cancel((x+y)*(1+y+b)-v*v*Q/k**2)==0
assert s.cancel((x+y+x*y)/(x*y)-k*(1+a*v)/(k*a*v+l)*t*(W-t)/((t-lo)*(hi-t)))==0
assert s.cancel((W-lo)*l*(1+a*v)*(k*a*v+l)-k*a*C)==0
assert s.expand(s.discriminant(Q,t)-k*k*D)==0
assert s.expand(s.discriminant(C,v)-D)==0
print('PASS letter collision, logarithm and common discriminant')
D=D.subs({k:K,l:L})
P=(v*(a+G)+r)*(v*(a+u1)+z)-d*C.subs({k:K,l:L})
f=dict(zip(params,[2,3,5,7,11,13,17,19,23]))
D=D.subs(f)
E=s.discriminant(s.expand(P.subs(f)),v)
for J in [D,E]:
    assert [s.degree(J,x) for x in (a,q)]==[2,2]
    disc=s.Poly(s.discriminant(J,a),q)
    assert disc.degree()==4 and disc.is_sqf
R=s.Poly(s.resultant(D,E,a),q)
assert R.degree()==8 and R.is_sqf
print('PASS two smooth (2,2) curves with transverse intersection')
