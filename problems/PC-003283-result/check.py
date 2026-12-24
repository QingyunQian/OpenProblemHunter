def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Noncommuting real symmetric instance. M has eigenvalues 1 and 4.
M=[[F(5,2),F(3,2)],[F(3,2),F(5,2)]]
B=[[2,0],[0,-1]]
D=[[1,2],[2,3]]
def apply(A,x):return [sum(a*b for a,b in zip(row,x)) for row in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def S(x):return [(3*x[0]+x[1])/F(2),(x[0]+3*x[1])/F(2)]
def K(v):
    x,y,z,l,m=[v[i:i+2] for i in range(0,10,2)]
    return [a+b-c-d for a,b,c,d in zip(apply(D,x),l,apply(M,l),m)]+[a-b/3 for a,b in zip(l,m)]+[a+b for a,b in zip(apply(B,z),m)]+[a+b-c for a,b,c in zip(y,x,apply(M,x))]+[a-b-c/3 for a,b,c in zip(z,x,y)]
def inertia(A):
    # exact symmetric elimination, rotating a pair if diagonal is zero
    c=[0,0,0]
    while A:
        n=len(A)
        i=next((i for i in range(n) if A[i][i]),None)
        if i is None:
            p=next(((i,j) for i in range(n) for j in range(i) if A[i][j]),None)
            if p is None:c[2]+=n;break
            i,j=p
            A[i]=[a+b for a,b in zip(A[i],A[j])]
            for row in A:row[i]+=row[j]
        d=A[i][i]
        c[int(d<0)]+=1
        J=[j for j in range(n) if j!=i]
        A=[[A[j][k]-A[j][i]*A[i][k]/d for k in J] for j in J]
    return c
def mat(n,f):return [f([F(i==j) for j in range(n)]) for i in range(n)]
for j in range(-4,5):
    D[0][0]=j
    a=inertia(mat(2,lambda x:[p+q for p,q in zip(apply(D,x),S(apply(B,S(x))))]))
    b=inertia(mat(10,K))
    check(b==[a[0]+4,a[1]+4,a[2]])
check(apply(B,M[0])!=apply(M,B[0]))
print("nine exact noncommuting saddle inertia comparisons passed")
# Scalar scaled KKT instances. Bound the resolvent by row sums using exact rationals.
from fractions import Fraction as Fr
for lam in (Fr(1,8),Fr(3,4),Fr(1)):
    for d0 in (Fr(-2),Fr(1,7),Fr(2)):
        q0=1-lam
        rho=3*(abs(d0)+1)
        K0=[[d0,0,0,-rho*q0,-rho],[0,0,0,rho,rho/2],[0,0,1,0,rho],[-rho*q0,rho,0,0,0],[-rho,rho/2,rho,0,0]]
        a0=d0+(1-q0/2)**2
        rows=[[Fr(x) for x in row]+[Fr(i==j) for j in range(5)] for i,row in enumerate(K0)]
        for j in range(5):
            k=next(i for i in range(j,5) if rows[i][j])
            rows[j],rows[k]=rows[k],rows[j]
            rows[j]=[x/rows[j][j] for x in rows[j]]
            for i in range(5):
                if i!=j:rows[i]=[x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
        check(rows[0][5]==1/a0 and max(sum(abs(x) for x in row[5:]) for row in rows)<=7/abs(a0))
print("9 exact scaled saddle inverses and row-sum bounds")
