def check(value):
    if not value: raise ArithmeticError("test failed")

# Small exact rational determinant test of the subdivision and both tails.
from fractions import Fraction as F
from math import pi
from itertools import permutations
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def conj(x):return (x[0],-x[1])
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
def quot(x,y):
    a,b=mul(x,conj(y))
    s=y[0]**2+y[1]**2
    return (F(a,s),F(b,s))
Z=(0,0)
def det(A,D):
    n=len(A)
    out=[Z]*(n+1)
    for p in permutations(range(n)):
        neg=sum(p[j]>p[i] for i in range(n) for j in range(i))
        poly=[((-1)**neg,0)]
        for i,j in enumerate(p):
            u,v=A[i][j],D[i][j]
            poly=[add(mul(x,u),mul(y,v)) for x,y in zip(poly+[Z],[Z]+poly)]
        out=list(map(add,out,poly))
    return out
def test(L,expected):
    n=len(L)
    ix=range(n)
    B=F(8)
    I=[[(int(i==j),0) for j in ix] for i in ix]
    def scale(M,c):return [[mul(x,c) for x in row] for row in M]
    def plus(P,Q):return [list(map(add,x,y)) for x,y in zip(P,Q)]
    def ok(A,h):
        G=[]
        for i in ix:
            row=[]
            for j in ix:
                z=(-4*h*h*(i==j),0)
                for k in ix:z=add(z,mul(conj(A[k][i]),A[k][j]))
                row.append(z)
            G.append(row)
        for k in ix:
            if G[k][k][0]<=0:return False
            for i in range(k+1,n):
                f=quot(G[i][k],G[k][k])
                for j in range(k+1,n):G[i][j]=sub(G[i][j],mul(f,G[k][j]))
        return True
    def split(t,h):
        A=plus(L,scale(I,(0,-t)))
        if ok(A,h):return [(A,scale(I,(0,-1)),h,1)]
        return split(t-h/2,h/2)+split(t+h/2,h/2)
    panels=split(F(0),B)
    panels.append((I,scale(L,(0,1)),1/B,-1))
    order=16
    error=F(2*n*len(panels),2**order)
    total=F(0)
    for A,D,h,sign in panels:
        c=det(A,D)+[Z]*(order+1)
        r=[]
        for j in range(order):
            z=mul((j+1,0),c[j+1])
            for k in range(1,min(j,n)+1):z=sub(z,mul(c[k],r[j-k]))
            r.append(quot(z,c[0]))
            if j%2==0:total-=sign*r[j][1]*2*h**(j+1)/(j+1)
    check(error<F(1,20))
    # Enclose pi rather than relying on rounding
    check(abs(total-expected*F(314159,100000))+error+F(n,100000)<F(1,10))
    print(n,len(panels),'%.8f'%float(total/pi),expected)
test([[(1,0),(1,0),(0,0)],[(0,0),(1,1),(1,0)],[(0,0),(0,0),(-1,0)]],1)
test([[(1,1),(1,0)],[(1,0),(-1,1)]],0)
test([[(F(1,64),0),(2,0)],[(0,0),(1,0)]],2)

# Sharper panel count on a family with growing real part and fixed gap.
# Scaled L is diagonal. Enforce the extra pivot threshold in the proof.
def mesh(size,shift):
    B=4*size
    def leaves(t,h):
        v=1+(t-shift)**2
        if v>=10*h*h:
            check(v>4*h*h and h>=F(1,8))
            return 1
        check(abs(t)<=abs(shift)+4*h and h>F(1,4))
        return leaves(t-h/2,h/2)+leaves(t+h/2,h/2)
    return leaves(F(0),F(B))
for size in (4,64,1024,16384):
    counts=[mesh(size,g) for g in (0,1,-1)]
    check(max(counts)<=6*(size.bit_length()+5))
    print('real scale',size,'central leaves',counts)
# Residual test for a rounded scalar series division.
T=2**45
q=[F(3),F(-1,2)]
rhs=[F(1,7),F(2,5),F(1,11)]
z=[]
for j,a in enumerate(rhs):
    z.append(F(round(T*(a-(q[1]*z[j-1] if j else 0))/q[0]),T))
res=sum(abs(q[0]*z[j]+(q[1]*z[j-1] if j else 0)-a) for j,a in enumerate(rhs))
check(res<=len(z)*q[0]/T)
print('scalar division residual',res)
