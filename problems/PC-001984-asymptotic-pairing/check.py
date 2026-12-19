from math import cos,sin,sqrt,hypot
from random import Random
from fractions import Fraction as F
rng=Random(1984)
def gram(A):
    x,y=zip(*A)
    return sum(a*a for a in x),sum(a*b for a,b in A),sum(b*b for b in y)
def eig(G):
    a,b,c=G
    return ((a+c-hypot(a-c,2*b))/2,(a+c+hypot(a-c,2*b))/2)
def apply(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def diag(d):return [[v if i==j else 0 for j in range(len(d))] for i,v in enumerate(d)]
npositive=short=0
m=2.
for j in range(300):
    w=rng.uniform(.04,.3)
    offsets=[0.,.2*w if j%3 else 1.2*w,1.6*w,2*w]
    M_F=diag([m+x for x in offsets])
    Pi=diag([int(abs(x)<=w) for x in offsets])
    t=rng.random()*6
    Q=[[sqrt(m)*cos(t),-sqrt(m)*sin(t)],[sqrt(m)*sin(t),sqrt(m)*cos(t)],
       [rng.uniform(-.2,.2) for _ in range(2)],[rng.uniform(-.2,.2) for _ in range(2)]]
    a=max(abs(z-m) for z in eig(gram(Q)))
    res=[[u-m*v for u,v in zip(row,q)] for row,q in zip(apply(M_F,Q),Q)]
    B=gram(res)
    b2=eig(B)[1]
    lower=m-a-b2/w**2
    observed=eig(gram(apply(Pi,Q)))[0]
    if observed+1e-10<lower:raise ArithmeticError
    npositive+=lower>0
    k=max(0,2-sum(Pi[i][i] for i in range(4)))
    short+=k>0
    if k*w*w*(m-a)>B[0]+B[2]+1e-10:raise ArithmeticError
    A=sum(abs(x-m) for x in eig(gram(Q)))
    if k*m>A+(B[0]+B[2])/w**2+1e-10:raise ArithmeticError
if (npositive,short)!=(200,100):raise ArithmeticError
print("strict band bounds and rank defects",npositive,short)
for R in (2,8,32,128):
    m=F(2)
    end=F(1,R)
    residual=m*R*end**3/3
    for w in (end/2,3*end/4,end,2*end):
        projected=m*R*min(w,end)
        if projected<m-residual/w**2:raise ArithmeticError
    print("continuum R and integrated residual squared",R,residual)
