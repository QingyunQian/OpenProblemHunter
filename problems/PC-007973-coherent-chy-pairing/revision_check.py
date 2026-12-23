"""Exact CHY tests, with the undoubled dot products and Pf' of README."""
from fractions import Fraction as F
from math import prod

def require(b):
    if not b:
        raise ArithmeticError("CHY identity failed")

def outer(u,v):
    return tuple(x*y for x in u for y in v)

def dot(x,y):
    return F(x[0]*y[3]+x[3]*y[0]-x[1]*y[2]-x[2]*y[1],2)

def pf(a):
    # Recursive signed matching, independent of matrix inversion
    if not a:return F(1)
    return sum((-1)**(j+1)*x*pf(minor(a,0,j))
               for j,x in enumerate(a[0]) if j and x)

def minor(a,i,j):
    keep=[s for s in range(len(a)) if s not in (i,j)]
    return [[a[s][t] for t in keep] for s in keep]

def case(m):
    N=4+m
    I=range(N)
    z=[F(j*j+2*j) for j in I]
    # lambda=(1,z); solve sum u=sum z*u=0 for the last two dotted spinors.
    u=[(2+j*j,3-j-j**3) for j in range(N-2)]
    a,b=z[-2:]
    v=tuple(sum((b-z[j])*u[j][c] for j in range(N-2))/(a-b) for c in range(2))
    u+=[v]
    u+=[tuple(-sum(w[c] for w in u) for c in range(2))]
    k=[outer((1,z[j]),u[j]) for j in I]
    require(all(any(x) and not dot(x,x) for x in k))
    require(all(sum(col)==0 for col in zip(*k)))
    for i in I:
        require(sum(dot(k[i],k[j])/(z[i]-z[j]) for j in I if i!=j)==0)
    def eps(neg):
        return [outer((1,z[j]),(1,7)) if j in neg else outer((0,1),u[j]) for j in I]
    def matrix(labels,e):
        for i in I:require(not dot(k[i],e[i]) and not dot(e[i],e[i]))
        a=list(labels)
        r=len(a)
        H=[[F(0)]*(2*r) for _ in range(2*r)]
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                if x!=y:
                    h=z[x]-z[y]
                    H[i][j]=dot(k[x],k[y])/h
                    H[r+i][r+j]=dot(e[x],e[y])/h
                    c=dot(e[x],k[y])/h
                else:
                    c=-sum(dot(e[x],k[t])/(z[x]-z[t]) for t in I if t!=x)
                H[r+i][j]=c
                H[j][r+i]=-c
        require(all(H[i][j]==-H[j][i] for i in range(2*r) for j in range(2*r)))
        return H
    def reduced(e,i,j):
        return 2*(-1)**(i+j)*pf(minor(matrix(I,e),i,j))/(z[i]-z[j])
    def pt(a):
        return 1/prod(z[x]-z[y] for x,y in zip(a,a[1:]+a[:1]))
    def mark(e):return pf(matrix(range(4,N),e))
    e=eps({0,1})
    for f in (eps({0,1}),eps({0,2})):
        D=mark(e)
        require(D and D==mark(f))
        v,w=reduced(e,0,1),reduced(f,0,2)
        require(v and w)
        r=pt([0,1,2,3])
        s=pt([0,2,1,3])
        lhs=(r*D*v)*(s*mark(f)*w)/(r*s*D**2)
        rhs=reduced(e,1,N-1)*reduced(f,2,N-1)
        require(lhs==rhs)
        e1=list(e)
        e1[-1]=tuple(x+3*y for x,y in zip(e[-1],k[-1]))
        require(mark(e1)==D and reduced(e1,1,2)==v)
        e1[-1]=k[-1]
        require(mark(e1)==reduced(e1,0,1)==0)
        print("m",m,"D",D,"Pf1",v,"Pf2",w,"gravity",rhs)
for m in (1,2,3):case(m)
print("All scattering equations, alternate deletions, Ward and marked-factor tests passed")
