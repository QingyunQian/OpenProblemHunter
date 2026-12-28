# SPDX-License-Identifier: Apache-2.0
"""Generic cut identities, 4D, with stripped tree vertices and row-major bispinors."""
import sympy as s
w,z,x,y,t,u=s.symbols("w z x y t u")
def L(z):
    return s.Matrix([1,z])
I=s.Matrix([0,1])
def pair(a,b): return a[0]*b[1]-a[1]*b[0]
def G(M): return [M[1,1],-M[1,0],-M[0,1],M[0,0]]
def q(a,b): return a*b.T
def chart(a): return s.Matrix(s.symbols(a+"0:2"))
q1=[0,0,1,0]

def eq(a,b):
    assert s.cancel(a-b)==0,(a,b)
def jac(rows): return s.Matrix(rows).det(method='domain-ge')
def res(f,z,a):
    if a == s.oo:
        v=s.Dummy('v')
        return s.factor(s.residue(-f.subs(z,1/v)/v**2,v,0))
    return s.factor(s.residue(f,z,a))
def R(r): return 20*r**3-30*r**2+12*r-2
def N(r): return (r**4+(1-r)**4)/(r*(r-1))
def T(t,u):
    return (t**4*(t-1)**4+(u-1)**4*t**4+(t-1)**4*(t-u)**4)/(t*(t-1)*(t-u)**4)

# Bipartite DB. The Jacobian splits after moving the coordinate row past four constraints.

p=chart('i'); qj=chart('j'); B=chart('B');E=chart('E');C=chart('C');D=chart('D')
a=q(I,B+qj);b=q(I,B);c=q(L(t),C);d=q(L(t),D);e=q(L(u),E);f=q(L(u),E-p);g=c-d
j1=s.Matrix([G(c),G(b),G(a),q1]).det(method='domain-ge')
j2=s.Matrix([G(d),G(e),G(f),[-g1 for g1 in G(g)]]).det(method='domain-ge')
white=pair(D,C)*pair(p,E)*pair(qj,B)

jw=s.factor(C[0]*white/(j1*j2))
eq(jw,-1/(t-u)**2)
eps=s.Matrix([[0,1],[-1,0]])
tr=s.trace(q(I,qj)*eps*b.T*eps*c*eps*d.T*eps*e*eps*q(L(u),p).T*eps)
eq(tr,white*(t-u))
trace_cut=s.cancel(jw*(t-u)/2)
pt=1/(t*(1-t)*(t-u)**2)
tree=s.factor(jw*pt*sum(i**4 for i in (t*(u-1),t*(t-1),(t-1)*(t-u))))
eq(tree,T(t,u))
for f,a1,a2 in [(trace_cut,-s.S.Half,s.S.Half),(tree,R(u),-R(u))]:
    eq(res(f,t,u),a1)
    eq(res(f,t,s.oo),a2)
    print("i,j,j-i:",a1,a2,s.expand(a2-a1))
eq(res(tree,t,0),-1)
eq(res(tree,t,1),1)
eq(res(1/(t*(t-1)),t,u),0)
eq(res(1/(t*(t-1)),t,s.oo),0)
eq(R(2),62)

# Non-bipartite DB.
p=chart('b'); qj=chart('c')
A=chart('A'); D=chart('D'); C=chart('C'); V=chart('V')
e50=q(I,D); e45=q(I,D+qj); e01=q(L(t),A)
e23=q(L(x),C);e12=q(L(x),C+p);e34=q(I,V); e14=e45-e34
j1=s.Matrix([G(e50),G(e45),G(e01),q1]).det(method='domain-ge')
j2=s.Matrix([G(e23),G(e34),G(e12),[-g for g in G(e14)]]).det(method='domain-ge')
white=pair(qj,D)*pair(p,C)*pair(D+qj,V)

eq(A[0]*white,j1*j2)
eq((t**4+(1-t)**4)/(t*(1-t)),-N(t))
for pole,value in [(0,-1),(1,1),(s.oo,0)]:
    eq(res(N(t),t,pole),value)
print("two-flow residues of N:", -1,1,0)

# Box-triangle with black vertices 0,2,3.

A=chart('A'); D=chart('D'); b=chart('b')
C=chart('C'); V=chart('V')
e0=q(I,D); e1=q(I,D-b); e4=q(L(w),A)
e2=q(L(z),C); e3=q(L(w),V); e5=q(L(w),A-V)
j1=s.Matrix([G(e0),G(e1),G(e4),q1]).det(method='domain-ge')
j2=s.Matrix([G(e2),G(e3),[-g for g in G(e5)],q1]).det(method='domain-ge')
a1=pair(b,D-b);a4=pair(A,V-A)

# e23 has lower-left entry z*C[0] with C proportional to 1/(z-w).
eq(s.diff(z/(z-w),z)*(z-w),-w/(z-w))
eq(-w*A[0]*C[0]*a1*a4,(z-w)*j1*j2/(z-w)**2)
eq(j1,-A[0]*a1)
kernel=(x-y)/((z-x)*(z-y))

# Rebuild black cyclic denominators after cancelling the common spectator chains.
def cyclic(cols):
    return s.prod(pair(a,b) for a,b in zip(cols,cols[1:]+cols[:1]))
zero,one,X,Y,W,Z=L(0),L(1),L(x),L(y),L(w),L(z)
def den_ratio(B):
    return s.factor(cyclic([one,I]+B+[X,zero])/
               (cyclic([one,I,-W])*cyclic(B+[Z,W,-I])*cyclic([X,zero,W,-Z])))
eq(den_ratio([Y]),kernel/(w*(w-1)*(w-z)**2))
eq(den_ratio([]),1/((z-x)*w*(w-1)*(w-z)**2))
eq(j2,w*C[0]*(z-w)*a4)
jac_white=s.factor(-w*A[0]*C[0]*a1*a4/((z-w)*j1*j2))
eq(jac_white,1/(w-z)**2)

from itertools import product
edges=[(0,1),(1,2),(2,3),(3,4),(4,0),(2,4)]
def angle_products(ext):
    out=[]
    for orientation in product((0,1),repeat=6):
        neg=[[] for _ in range(5)]
        for v,q0 in ext:
            neg[v].append(q0)
        for e,L0,idx in zip(edges,[I,I,Z,W,W,W],orientation):
            neg[e[idx]].append(L0 if idx==0 else -L0)
        if list(map(len,neg))==[2,1,2,2,1]:
            out.append(s.factor(s.prod(pair(*neg[v]) for v in (0,2,3))))
    return out

triples=angle_products([(0,one),(3,zero)])
doubles=angle_products([(2,Y),(3,X)])
empty_doubles=angle_products([(1,I),(3,X)])
assert len(triples)==3 and len(doubles)==len(empty_doubles)==2
print("BT 023 three products:",triples)
print("BT 023 two products:",doubles)
F=s.factor(jac_white*sum(i**4 for i in triples)/(w*(w-1)*(w-z)**2))
eq(F,T(1-w,1-z))
assert F.subs({w:3,z:7}) != T(3*s.S.One,7*s.S.One)
eq(den_ratio([])*jac_white*sum(i**4 for i in triples),F/(z-x))
F2=((z-y)**4*(w-x)**4+(w-y)**4*(z-x)**4)/((x-y)**4*w*(w-1)*(w-z)**4)
eq(jac_white*sum(i**4 for i in doubles)/((x-y)**4*w*(w-1)*(w-z)**2),F2)
eq(den_ratio([])*jac_white*sum(i**4 for i in empty_doubles),s.limit(kernel*F2,y,s.oo))
eq(res(F,w,z),-R(1-z))
eq(res(F,w,s.oo),R(1-z))
eq(res(F,w,0),-1)
eq(res(F,w,1),1)
eq(R(1-z),-R(z)-2)
eq(pair(zero,I)*pair(one,Z)/(pair(zero,one)*pair(I,Z)),1-z)
for g,ax,ay in [(F,T(1-w,1-x),T(1-w,1-y)),(F2,1/(w*(w-1)),1/(w*(w-1)))]:
    eq(g.subs(z,x),ax)
    eq(g.subs(z,y),ay)
    eq(s.limit(kernel*g*z,z,s.oo),0)
    eq(s.limit(s.limit(kernel*g,y,s.oo)*z,z,s.oo),s.limit(ay,y,s.oo))
    v=s.Symbol('v')
    poly=s.cancel(g*(w-z)**4).subs(z,w+v)
    co=sum(s.expand(poly).coeff(v,i)*(-1)**(3-i)*
           (1/(w-x)**(4-i)-1/(w-y)**(4-i)) for i in range(4))
    eq(co,ay-ax)
eq(s.limit(F,z,s.oo),N(w))
print("BT 023: three-flow inner residue T(1-w,1-y)-T(1-w,1-x), two-flow zero")
print("w residues x,y,infinity are R(1-x),-R(1-y),R(1-y)-R(1-x)")
print("B empty: replace T(1-w,1-y) by N(w)")
