"""Exact field-equation test at the minimal p=-25 point, rational in u.
The angular reduction z=0 is made only AFTER all derivatives are taken.
"""
import sympy as s
import itertools
u,z=s.symbols("u z")
P=-25
x=-135
a=s.Integer(32670)
y=-13365
q=162
R=u+q
V=(u-x)*(u**2+352*u+a)
W=4*y**3/(a*x)+(3*s.Integer(q)**2/4-3*s.Integer(y)/2)*u+3*q*u**2/2+u**3/2
U=s.cancel((V*R**3/4-W**2)/(u*R)**2)
assert W.subs(u,x)==0 and s.cancel(W.subs(u,0)+y*q)==0
At=u/R
Ap=s.factor((W-W.subs(u,0))/(u*R)+y/R-(u+2*q)/2)
assert Ap.subs(u,x)==s.Rational(9,2)
S=s.Matrix([0,0,0,-z,1])
T=s.Matrix([1,0,0,0,0])
g=s.diag(-At**2,R/(4*V),R/(4*(1-z**2)),R*(1-z**2)/4,0)+U*S*S.T-W/R**2*(S*T.T+T*S.T)
A=At*T+Ap*S
R5=range(5)
def d(i,f):
    return s.diff(f,(u,z)[i-1]) if i in (1,2) else s.Integer(0)
def ev(f):return s.factor(f.subs(z,0))
def simp(f):return s.cancel(f)
gi=g.inv().applyfunc(s.factor)
assert (g*gi-s.eye(5)).applyfunc(s.cancel)==s.zeros(5)
assert s.cancel(g.det()+R**2/256)==0
from functools import lru_cache
@lru_cache(None)
def cs(i,j,k):
    return s.factor(sum(gi[i,t]*(d(j,g[k,t])+d(k,g[j,t])-d(t,g[j,k])) for t in R5)/2)
@lru_cache(None)
def c0(i,j,k):return ev(cs(i,j,k))
F=s.Matrix(5,5,lambda i,j:d(i,A[j])-d(j,A[i]))
FF=(gi*F*gi).applyfunc(s.factor)
F2=s.factor(sum(F[i,j]*FF[i,j] for i in R5 for j in R5))
for i in R5:
    for j in range(i,5):
        ric=sum(ev(d(k,cs(k,i,j))-d(j,cs(k,i,k)))+
                sum(c0(k,i,j)*c0(l,k,l)-c0(l,i,k)*c0(k,j,l) for l in R5) for k in R5)
        matter=-4*g[i,j]+s.Rational(3,2)*((F*gi*F.T)[i,j]-g[i,j]*F2/6)
        assert simp(ric-ev(matter))==0,(i,j)
    lhs=sum(d(k,R*FF[k,i]/32) for k in R5)
    rhs=sum(s.LeviCivita(i,b,c,f,h)*F[b,c]*F[f,h] for b,c,f,h in
            itertools.permutations([n for n in R5 if n!=i]))/8
    assert simp(ev(lhs-rhs))==0,i
print("p=-25: 15 Einstein and 5 Maxwell-CS components vanish identically.")
print("X^I=1 and identical fields imply the two scalar differences vanish.")
print("A_psi",Ap,"det(g)=-R^2/256")

# Timelike exterior, Lucietti-Ovchinnikov, (62), (133)-(136), ell=1, r^2=u.
c0,c2,c4=s.Poly(V,u).all_coeffs()[1:]
assert c2**2==3*(c0-1)*c4
assert s.cancel(3*u/(c0-1+3*u)-At)==0
assert s.cancel(W-(2*(c0-1)*c2+(3*(c0-1)**2+9*c2)*u+18*(c0-1)*u**2+18*u**3)/36)==0
v=V/u**2
P3=-(2*u*s.diff(v,u)+4*v-4)/4
assert s.cancel(At*W/u**2+P3/3-Ap)==0
print("Exterior local minimal BPS data matched, c0 c2 c4",c0,c2,c4)
