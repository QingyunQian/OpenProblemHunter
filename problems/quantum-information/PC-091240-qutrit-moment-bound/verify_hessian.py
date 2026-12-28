"""Exact Hessian on a conjugation slice. t^3=t+1/3, j^2=-3."""
from fractions import Fraction as F
from itertools import product
class E:
    def __init__(self,x=0):
        self.a=x if type(x)==tuple else (F(x),F(0),F(0))
    def __add__(s,t):
        if not isinstance(t,E):t=E(t)
        return E(tuple(x+y for x,y in zip(s.a,t.a)))
    __radd__=__add__
    def __neg__(s):return E(tuple(-x for x in s.a))
    def __sub__(s,t):return s+(-t)
    def __rsub__(s,t):return (-s)+t
    def __mul__(s,t):
        if not isinstance(t,E):t=E(t)
        a,b,c=s.a
        x,y,z=t.a
        return E((a*x+(b*z+c*y)/3,a*y+b*x+b*z+c*y+c*z/3,a*z+b*y+c*x+c*z))
    __rmul__=__mul__
    def __eq__(s,t):return (s-t).a==(0,0,0)
    def __truediv__(s,t):
        if not isinstance(t,E):t=E(t)
        p,q,r=t.a
        co=[(t*E(tuple(F(i==j) for j in range(3)))).a for i in range(3)]
        A=[list(row)+[b] for row,b in zip(zip(*co),s.a)]
        for i in range(3):
            m=next(m for m in range(i,3) if A[m][i])
            A[i],A[m]=A[m],A[i]
            A[i]=[x/A[i][i] for x in A[i]]
            for j in range(3):
                if j!=i:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
        u=E(tuple(row[-1] for row in A))
        assert t*u==s
        return u
t=E((F(0),F(1),F(0)))
lo,hi=F(1),F(2)
for _ in range(100):
    m=(lo+hi)/2
    if m**3-m>F(1,3):hi=m
    else:lo=m
def pos(x):
    a,b,c=x.a
    return a+min(b*lo,b*hi)+min(c*lo**2,c*hi**2)>0
def val(x):return sum(float(v)*float(lo)**i for i,v in enumerate(x.a))
# Pair representation u+jv. Work in the 6 by 6 real regular representation.
def mat(fn):return tuple(tuple(fn(i,j) for j in range(6)) for i in range(6))
def rep(fn):
    def ent(i,j):
        a,b=fn(i%3,j%3)
        return F(a if i//3==j//3 else (-3*b if i<3 else b))
    return mat(ent)
def plus(*xs):return tuple(tuple(map(sum,zip(*rs))) for rs in zip(*xs))
def mul(X,Y):
    return tuple(tuple(sum(a*b for a,b in zip(row,col) if a!=0 and b!=0) for col in zip(*Y)) for row in X)
def scale(X,c):return tuple(tuple(c*x for x in row) for row in X)
def comm(X,Y):return plus(mul(X,Y),scale(mul(Y,X),-1))
def tr(X):return (X[0][0]+X[1][1]+X[2][2])
def pair(X,Y):
    return sum(X[i][j]*Y[j][i] for i in range(3) for j in range(6))
I=mat(lambda i,j:F(i==j))
W=[(1,0),(F(-1,2),F(1,2)),(F(-1,2),F(-1,2))]
B=[[rep(lambda i,j:(i==j==b,0)) for b in range(3)]]
for a in range(2):
    B.append([scale(rep(lambda i,j:W[(a*(i*i-j*j)+b*(i-j))%3]),F(1,3)) for b in range(3)])
gens=[]
for a,b in ((0,1),(0,2),(1,2)):
    gens.extend([rep(lambda i,j:((i==a and j==b)-(i==b and j==a),0)),rep(lambda i,j:(0,int({i,j}=={a,b})))])
for b in [1,2]:gens.append(rep(lambda i,j:(0,int(i==j==0)-int(i==j==b))))
D=[(i,g) for i in (1,2) for g in gens]
G=[[scale(I,E()) for _ in range(3)] for i in range(3)]
H=[[E() for _ in D] for i in D]
for labels in product(range(3),repeat=3):
    A=[b[i] for b,i in zip(B,labels)]
    Y=plus(*A,scale(I,-1))
    Y2=mul(Y,Y)
    q=tr(mul(Y2,Y))/3
    assert q in (0,F(1,3))
    x=t if q else E(1)
    d=E(1)/(3*x*x-1)
    P=scale(plus(Y2,scale(Y,x),scale(I,x*x-1)),d)
    R=scale(mul(plus(Y,scale(I,2*x)),plus(I,scale(P,-1))),d)
    assert tr(P)==1 and mul(Y,P)==scale(P,x)
    for a,b in enumerate(labels): G[a][b]=plus(G[a][b],P)
    V=[comm(g,A[l]) for l,g in D]
    L=[mul(mul(P,v),R) for v in V]
    for i,(l,g) in enumerate(D):
        for j,(m,h) in enumerate(D):
            if j>i: break
            hs=pair(L[i],V[j])+pair(L[j],V[i])
            if l==m:hs+=pair(P,scale(plus(comm(g,V[j]),comm(h,V[i])),F(1,2)))
            H[i][j]+=hs
            H[j][i]=H[i][j]
aa=G[0][0][1][1]
bb=G[0][0][0][0]-aa
assert pos(bb)
for g,row in zip(G,B):
    for x,u in zip(g,row):
        assert x==plus(scale(I,aa),scale(u,bb))
print("gradient coefficients, sum convention",val(aa),val(bb))
idx=[]
for i in range(len(H)):
    if H[i][i]==0:
        assert all(H[i][j]==0 for j in range(i,len(H)))
        continue
    assert pos(-H[i][i])
    idx.append(i)
    print("pivot",i,val(H[i][i]))
    for j in range(i+1,len(H)):
        a=H[j][i]/H[i][i]
        for k in range(i+1,len(H)):H[j][k]=H[j][k]-a*H[i][k]
assert len(idx)==10
print("negative Hessian dimension 10")
