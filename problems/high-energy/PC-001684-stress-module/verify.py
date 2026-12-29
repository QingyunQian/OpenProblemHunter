"""Boundary checks of the graviton tower and its quadrupole."""
import sympy as s

q,y=s.symbols("q y")
def chi(l):
    return sum(y**i for i in range(-l,l+1))
lhs=q**3*(chi(2)-q*chi(1))/((1-q)*(1-q*y)*(1-q/y))
rhs=q**3/(1-q)*(y**3/(1-q*y)-y**(-2)/(1-q/y))/(y-1)
assert s.cancel(lhs-rhs)==0
print("All-spin character identity: exact")

t,x,p=s.symbols("t x p",real=True)
g=s.diag(-1,1,s.sin(x)**2)
ginv=g.inv()
coords=[t,x,p]
G=lambda i,j,k: sum(ginv[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])
   -s.diff(g[j,k],coords[l]))/2 for l in range(3))
Y=s.sin(x)**2*s.exp(2*s.I*p-3*s.I*t)
T=s.zeros(3)
T[0,0]=Y
for a in [1,2]:
    T[0,a]=T[a,0]=s.I*s.diff(Y,coords[a])/2
    for b in [1,2]:
        H=s.diff(Y,coords[a],coords[b])-sum(G(c,a,b)*s.diff(Y,coords[c]) for c in (1,2))
        T[a,b]=g[a,b]*Y/2-(H+3*g[a,b]*Y)/2
assert s.simplify(s.trace(ginv*T))==0
for j in range(3):
    div=sum(ginv[i,i]*(s.diff(T[i,j],coords[i])-sum(G(k,i,i)*T[k,j]+G(k,i,j)*T[i,k]
            for k in range(3))) for i in range(3))
    assert s.trigsimp(s.simplify(div))==0
for a in T:
    assert s.simplify(s.diff(a,t)+s.Rational(3,2)*s.diff(a,p))==0
print("Quadrupole trace, divergence and helical Lie derivative: zero")
for m in (2,3,4,10):
    print("m",m,"small-core scalar onset",s.Rational(m+1,m),"axial",s.Rational(m+2,m))
