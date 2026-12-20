if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import product
from fractions import Fraction as Q
from random import Random
rng=Random(90497)
def mat(m,n):
    return [[Q()for _ in range(n)]for _ in range(m)]
def edge(A,i,j,c):
    A[i][i]+=c
    A[j][j]+=c
    A[i][j]-=c
    A[j][i]-=c
def test_network(n):
    m=4
    A=mat(n+m,n+m)
    for i in range(n-1):
        edge(A,i,i+1,Q(rng.randint(1,9),3))
    for i in range(n):
        edge(A,i,n+(i%4),Q(rng.randint(1,9),4))
    edge(A,0,n,1)
    edge(A,n-1,n,1)
    lower=-A[0][n]*A[0][1]*A[1][n+1]/(A[0][0]*A[1][1])
    for k in range(n):
        for i,j in product(range(k+1,n+m),repeat=2):
            A[i][j]-=A[i][k]*A[k][j]/A[k][k]
    for i in range(n,n+m):
        assert sum(A[i][n:])==0
        assert all(A[i][j]<=0 for j in range(n,n+m)if i!=j)
    assert -A[n][n+1]>=lower>0
for n in range(3,17):
    for _ in range(5):test_network(n)
print('positive Gaussian network tests',70)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def gram(x):return [[dot(a,b)for a in zip(*x)]for b in zip(*x)]
def sq(M):return sum(dot(r,r)for r in M)
def add(X,Y,t):return [[a+t*b for a,b in zip(x,y)]for x,y in zip(X,Y)]
for rank in [1,2,3]:
    for _ in range(40):
        S=[[Q(rng.randint(-5,5)) if j==i<rank else Q() for j in range(7)]for i in range(3)]
        D=[[a*Q(rng.randint(-2,2),2) for a in row]for row in S]
        for i in range(rank):
            D[i][3+i]=S[i][i]/2
        change=add(gram(add(S,D,Q(1,2))),gram(add(S,D,-Q(1,2))),-1)
        assert sq(change)>=2*sum(dot(s,s)*dot(d,d)for s,d in zip(S,D))
        assert sq(change)*2>=sq(gram(D))
        assert sq(D)**2<=6*sq(change)
print('rank-deficient and full Gram tests',120)
