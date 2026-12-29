"""Spinor QED backscattering. Exact simplex integration and error bounds."""
import sympy as s
from math import factorial,prod
a=s.Rational(1,4)
eps=s.Rational(1,10**10)
eta=s.Rational(1,10**6)
x=s.symbols('x:3')
w=[*x,1-sum(x)]
l=s.Matrix(s.symbols("l:4"))
C=s.diag(-1,-1,1,-1)
p=s.Matrix([a,0,0,s.I*a])
b=s.Matrix([-a,0,0,0])
def tr(h):
    def g(i,j):
        return s.expand(h[i].dot(h[j]))
    return 1-sum(g(i,j) for i in range(4) for j in range(i))+g(0,1)*g(2,3)-g(0,2)*g(1,3)+g(0,3)*g(1,2)
def poly(v):return s.Poly(v,*x,domain=s.QQ)
def integ(P):
    return sum(c*prod(map(factorial,k))/factorial(3+sum(k)) for k,c in P.terms())
def box(j):
    seq=[p,b,b]
    seq.insert(j,p.conjugate())
    P=[s.zeros(4,1)]
    for q in seq[:3]:P.append(P[-1]+q)
    T=sum((v*y for v,y in zip(P,w)),s.zeros(4,1))
    u=poly(sum(y*v.dot(v) for v,y in zip(P,w))-T.dot(T))
    f=s.Poly(tr([(C**i)*(l+P[i]-T) for i in range(4)]),*l)
    A=poly(f.coeff_monomial(1))
    B=poly(sum(f.coeff_monomial(t**2) for t in l)/2) # angular average is A + B|l|^2/2
    quartic=sum(f.coeff_monomial(t**4)*3 for t in l)
    quartic+=sum(f.coeff_monomial(l[i]**2*l[k]**2) for i in range(4) for k in range(i))
    assert quartic==0
    r=poly(-1)
    for h in range(8):r+=((-u)**h)*((h+1)*A+B)
    return integ(r)
S=sum(box(j) for j in (1,2,3))
print("central simplex sum",S,float(S))
# |h_i| <= sqrt(5)*a < 0.56 in Hermitian norm.
# |A| <= 1+6H^2+3H^4 < 4. |2N2| <= 2*(6+18H^2) < 24.
t=a*a
err=3*s.Rational(1,6)*t**8*(4*(9-8*t)/(1-t)**2+24/(1-t))
d=1-a/2
# Report in units eta^2 ||h||_2^2/(16 pi^2).
spread=4*9*eps/d**5/3
z=eta/d
tail=4*s.Rational(1,6)*16/d**4*z**2*(5-3*z**2)/(1-z**2)**2
E=err+spread+tail
print("simplex, smearing, all higher orders",*[float(v) for v in (err,spread,tail)])
print("enclosure",float(S-E),float(S+E))
assert abs(S)>E
