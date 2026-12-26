# SPDX-License-Identifier: Apache-2.0
"""Consistency tests of the inverse-soft construction over a prime field."""
from random import Random

p = 1000000007
class J:
    """First jets a + b t at t = 0."""
    def __init__(self,a,b=0):
        if isinstance(a,J):
            self.a, self.b = a.a, a.b
        else:
            self.a,self.b=a%p,b%p
    def __add__(self,o):
        v=J(o)
        return J(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return J(-self.a,-self.b)
    def __sub__(self,o): return self+-J(o)
    def __rsub__(self,o):return J(o)+-self
    def __mul__(self,o):
        v=J(o)
        return J(self.a*v.a,self.a*v.b+self.b*v.a)
    __rmul__=__mul__
    def __pow__(self,k):
        if k<0:
            z=pow(self.a,-1,p)
            return J(z,-self.b*z*z)**(-k)
        if k==0: return J(1)
        return J(pow(self.a,k,p),k*pow(self.a,k-1,p)*self.b)
    def __truediv__(self,o):return self*J(o)**(-1)
    def __rtruediv__(self,o):return J(o)*self**(-1)
    def __eq__(self,o):return self.a==J(o).a and self.b==J(o).b

def product(xs):
    r=J(1)
    for x in xs:r*=x
    return r

def br(a,b):return a[0]*b[1]-a[1]*b[0]
def scale(c,a):return tuple(c*x for x in a)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def check(L,T):
    assert all(sum(l[i]*t[j] for l,t in zip(L,T))==0 for i in (0,1) for j in (0,1))

def seed(L,T,r):
    """Eq. (5) stripped of i*delta^8. Overall sign irrelevant for these tests."""
    check(L,T)
    a=lambda i,j:br(L[i],L[j])
    b=lambda i,j:br(T[i],T[j])
    s=lambda i,j:a(i,j)*b(j,i)
    if r:
        def part(w,x,y,z,u):
            return -s(w,x)*s(y,z)/(a(w,z)*a(z,y)*a(y,u)*a(u,x)*a(x,w))*(
                2*b(w,z)**2*b(w,y)*b(x,z)/(a(x,y)*b(z,u)*b(w,u))
                -(b(w,x)**2*a(x,u)**2*a(u,w)**2+b(y,z)**2*a(z,u)**2*a(u,y)**2)/
                 (a(w,x)*a(x,y)*a(y,z)*a(z,u)*a(u,w)))
        return part(0,1,2,3,4)+part(0,2,1,3,4)
    e=a(0,1)*b(1,2)*a(2,3)*b(3,0)-b(0,1)*a(1,2)*b(2,3)*a(3,0)
    total=0
    for i in range(5):
        for j in range(i):
            u,v,w=[l for l in range(5) if l!=i and l!=j]
            total+=(b(i,j)**2*b(u,v)*b(u,w)*b(v,w)/e)**2/s(i,j)
    return total

def generate(rng):
    L=[tuple(J(rng.randrange(1,p)) for _ in (0,1)) for _ in range(6)]
    T=[tuple(J(rng.randrange(1,p)) for _ in (0,1)) for _ in range(4)]
    T += [tuple(-sum(br(L[j],L[k])*T[k][d] for k in range(4))/br(L[j],L[i]) for d in (0,1))
          for i,j in [(4,5),(5,4)]]
    check(L,T)
    return L,T

def slopes(rng,L,T):
    # random solution of the four homogeneous momentum constraints
    Z=[[L[k][i]*T[k][j] for k in range(6)] for i in (0,1) for j in (0,1)]
    for i in range(4):
        Z[i]=[x/Z[i][i] for x in Z[i]]
        for j in range(4):
            if j!=i: Z[j]=[x-Z[j][i]*y for x,y in zip(Z[j],Z[i])]
    B=[J(rng.randrange(1,p)),J(rng.randrange(1,p))]
    return [-sum(row[4+i]*B[i] for i in range(2)) for row in Z]+B

def jets(L,T,a,r,ref):
    R=range(6-r)
    mat={}
    for s in R:
        z=1/a[s]+J(0,1)
        H=[1-x*z for x in a]
        hard=[i for i in range(6) if i!=s]
        A=[scale(h,l) for h,l in zip(H,L)]
        u=hard[ref]
        value=0
        for i in hard:
            if i==u: continue
            W=T[:]
            W[i]=add(T[i],scale(br(A[u],A[s])/br(A[u],A[i]),T[s]))
            W[u]=add(T[u],scale(br(A[i],A[s])/br(A[i],A[u]),T[s]))
            factor=-br(T[s],T[i])/br(L[s],A[i])*(br(A[u],A[i])/br(A[u],L[s]))**2
            value+=factor*seed([A[k] for k in hard],[W[k] for k in hard],r)
        mat[s]=value*product(H[j]**3 for j in R if j!=s)
    return mat

def interpolate(j,a):
    R=list(j)
    x=[1/b for b in a]
    def P(z):
        return sum(J(j[i].a)*product((z-x[l])/(x[i]-x[l]) for l in R if l!=i) for i in R)
    def D(z):return product(z-x[l] for l in R)
    values=[]
    for i in R:
        z=x[i]+J(0,1)
        values.append((P(0)+D(0)*(j[i].b-P(z).b)/J(D(z).b)).a)
    assert len(set(values))==1,values
    return values[0]

rng=Random(4663)
for case in range(3):
    L,T=generate(rng)
    for r in (0,1):
        vals=[]
        for _ in range(3):
            a=slopes(rng,L,T)
            mat=jets(L,T,a,r,0)
            assert mat==jets(L,T,a,r,-1)
            vals.append(interpolate(mat,a))
        assert vals[0] and len(set(vals))==1, vals
        print('PASS sample',case,'n_minus',r,'F6',vals[0])
