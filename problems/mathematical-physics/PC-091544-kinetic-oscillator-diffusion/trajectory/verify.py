"""Exact, finite checks. The limit statements use the manuscript, never a truncation."""
import sympy as s
x,t,a,w,h,k=s.symbols("x t Omega W h k", positive=True)
b=x**2*(1-x)**2
assert all(r.subs(x,j)==0 for j in (0,1) for r in [b,s.diff(b,x)])
energy=s.integrate((b.diff(x,2)+a*t*b.diff(x)+a**2*t*t*b)**2,(x,0,1))
assert energy.subs(t,0)==s.Rational(4,5)
assert s.integrate(b,(x,0,1))==s.Rational(1,30)
print("Pulse normalizer numerator:",s.factor(energy),". Pulse integral:",s.integrate(b,(x,0,1)))
u=s.symbols("u")
assert s.limit((1-s.exp(-u**2))/u**2,u,0)==1
print("Replica coefficient: (1-exp(-u^2))/u^2 tends to one.")
n=4
K=s.Matrix(n,n,lambda i,j: -int(abs(i-j)==1))
X=s.diag(*range(n))
V=s.I*(K*X-X*K)
E=s.diag(*[s.exp(-s.I*j*k) for j in range(n)])
twist=E*K*s.conjugate(E)
assert twist.diff(k).subs(k,0)==V and V[0,1]==-s.I
assert twist.diff(k,2).subs(k,0).trace()==0
print("Left twist derivative and velocity normalization checked.")
g=s.symbols("g:4",real=True)
p=s.symbols("p:4",real=True)
H=K+w*s.diag(*g)
def L(F):
    return a*sum((p[i]*F.diff(g[i])-(g[i]+p[i])*F.diff(p[i])+F.diff(p[i],2)
                   for i in range(n)),s.zeros(n))+s.I*(H*F-F*H)
F=s.Matrix(n,n,lambda i,j:g[i]*p[j]**2+g[j]**2*p[i]+g[0]*p[1]*p[i]+2*s.I*p[j])
for j in range(n):
    e=s.diag(*[int(i==j) for i in range(n)])
    d=F.diff(p[j])
    # General inhomogeneous equation L F = B. Then
    # iW[e,F] = Omega*d - Ld + L^2 d/Omega + d_g B - L d_p B /Omega.
    B=L(F)
    check=a*d-L(d)+L(L(d))/a+B.diff(g[j])-L(B.diff(p[j]))/a-s.I*w*(e*F-F*e)
    assert check.applyfunc(s.expand)==s.zeros(n)
print("Kinetic commutator identities with nonzero forcing checked for every vertex.")
drift=s.Matrix([[0,1],[-1,-1]])
assert (s.eye(2)*4-drift.T*drift).is_positive_definite
assert 4*2*3<=25
print("Drift and degree-two multiplier margins checked.")
