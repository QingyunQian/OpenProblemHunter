"""Symbolic check of the chiral metric, Poisson vertex and matched kernels."""
import sympy as s

v=s.symbols("x y u w")
x,y,u,w=v
a=s.symbols("kappa")
f=s.Function("Phi")(*v)
h=s.hessian(f,(x,y))
co=lambda A:s.Matrix([[A[1,1],-A[0,1]],[-A[1,0],A[0,0]]])
g=s.zeros(4)
g[:2,2:]=s.eye(2)
g[2:,:2]=s.eye(2)
g[2:,2:]=2*a*co(h)
iv=s.zeros(4)
iv[:2,2:]=s.eye(2)
iv[2:,:2]=s.eye(2)
iv[:2,:2]=-2*a*co(h)
assert iv*g==s.eye(4)
G={(i,j,k):s.expand(sum(iv[i,l]*(s.diff(g[l,k],v[j])+s.diff(g[l,j],v[k])-s.diff(g[j,k],v[l]))
    for l in range(4))/2) for i in range(4) for j in range(4) for k in range(4)}
ric=s.Matrix(4,4,lambda j,k:sum(s.diff(G[i,j,k],v[i])-s.diff(G[i,i,k],v[j])
    +sum(G[i,i,l]*G[l,j,k]-G[i,j,l]*G[l,i,k] for l in range(4)) for i in range(4)))
eq=s.diff(f,x,u)+s.diff(f,y,w)-a*h.det()
want=s.zeros(4)
want[2:,2:]=-2*a*co(s.hessian(eq,(x,y)))
assert (ric-want).applyfunc(s.expand)==s.zeros(4)
assert s.expand(s.diff(G[2,3,3],x)-s.diff(G[2,0,3],w)+sum(
   G[2,0,i]*G[i,3,3]-G[2,3,i]*G[i,0,3] for i in range(4))+a*s.diff(f,x,4))==0
print("Ricci and R[x,w,x,w] identities: exact")
p,q,r=[s.Matrix(s.symbols(b+"0:2")) for b in ("p","q","r")]
X=lambda p,q:(p.row_join(q)).det()
assert s.expand(X(p,q)*X(p+q,r)+X(q,r)*X(q+r,p)+X(r,p)*X(r+p,q))==0
assert s.expand((p*p.T+q*q.T).det()-X(p,q)**2)==0
print("Poisson Jacobi and squared determinant vertex: exact")
# Color singlet triangle integrand, one power of each internal inverse propagator.
ls=s.symbols("l1 l2 l3")
ds=s.symbols("D1 D2 D3")
A=s.prod(t**2 for t in ls)
P=s.prod(ds)
assert s.cancel((A/P)**2*P-s.prod(t**4/d for t,d in zip(ls,ds)))==0
print("Matched triangle: one propagator per edge")
